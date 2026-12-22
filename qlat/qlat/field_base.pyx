# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_base``
==========================\n
Type-erased base classes for lattice fields, selected fields, and selected
points.  The concrete user-facing classes are ``Field``, ``SelectedField`` and
``SelectedPoints`` in ``qlat.field_types``, ``qlat.selected_field_types`` and
``qlat.selected_points_types``.  All three carry a type-erased C++ handle and
an element type (``ElemType`` class object); no per-element Cython classes are
generated.\n
Documentation: ``docs/qlat/qlat_field_base.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from qlat_utils.everything cimport DataType as CppDataType, dtype_from_name
from qlat_utils.types cimport DataType, data_type_from_enum
from . cimport everything as cc
from .geometry cimport Geometry
from .field_selection cimport (
        PointsSelection,
        FieldSelection,
        SelectedShufflePlan,
        )
from .fields_io cimport (
        ShuffledFieldsReader,
        ShuffledFieldsWriter,
        ShuffledBitSet,
        )
from .field_utils cimport CommPlan

from cpython cimport Py_buffer
from cpython.buffer cimport PyBUF_FORMAT

import numpy as np

class q:
    from qlat_utils import (
        timer,
        displayln_info,
    )
    from .mpi_utils import (
        glb_sum,
    )
    from .field_type_dict import (
        field_ctypes_complex,
        field_ctypes_complex_f,
        field_ctypes_complex_or_complex_f,
        field_ctypes_double,
        field_ctypes_float,
        field_ctypes_double_or_float,
        field_ctypes_long,
        field_ctypes_char,
    )

### -------------------------------------------------------------------
### dtype canonicalization helpers

cdef object _canonicalize_ctype(object dtype):
    """
    Accept an ElemType class (canonical or Int64t/Int32t/Int8t alias), a
    DataType singleton, a DataType/ElemType name string, or a NumPy leaf
    dtype.  Returns the canonical ElemType class object.
    """
    cdef object cls
    cdef object npdt
    if dtype is None:
        raise TypeError("dtype/element type is required; use e.g. q.ElemTypeRealD or q.DataType.RealD")
    if isinstance(dtype, DataType):
        return _canonicalize_ctype((<object>dtype).to_str())
    if isinstance(dtype, type) and issubclass(dtype, ElemType):
        cls = dtype
    elif isinstance(dtype, ElemType):
        cls = type(dtype)
    elif isinstance(dtype, str):
        name = dtype.strip().lower()
        if name in ("colormatrix",):
            return ElemTypeColorMatrix
        if name in ("wilsonmatrix",):
            return ElemTypeWilsonMatrix
        if name in ("nonrelwilsonmatrix",):
            return ElemTypeNonRelWilsonMatrix
        if name in ("isospinmatrix",):
            return ElemTypeIsospinMatrix
        if name in ("spinmatrix",):
            return ElemTypeSpinMatrix
        if name in ("wilsonvector",):
            return ElemTypeWilsonVector
        if name in ("complexd", "cd"):
            return ElemTypeComplexD
        if name in ("complexf", "cf"):
            return ElemTypeComplexF
        if name in ("reald", "double", "rd"):
            return ElemTypeRealD
        if name in ("realf", "float", "rf"):
            return ElemTypeRealF
        if name in ("long", "int64t"):
            return ElemTypeLong
        if name in ("int", "int32t"):
            return ElemTypeInt
        if name in ("char", "int8t"):
            return ElemTypeChar
        if name in ("coordinate",):
            return ElemTypeCoordinate
        if name in ("coordinated",):
            return ElemTypeCoordinateD
        # Otherwise resolve as a NumPy dtype spelling (e.g. the canonical
        # NumPy names) without embedding those strings in qlat source.
        cls = None
    else:
        cls = None
    if cls is None:
        try:
            npdt = np.dtype(dtype)
        except Exception:
            raise ValueError(f"invalid dtype/element type: {dtype!r}") from None
        if npdt == np.dtype(np.complex128):
            return ElemTypeComplexD
        if npdt == np.dtype(np.complex64):
            return ElemTypeComplexF
        if npdt == np.dtype(np.float64):
            return ElemTypeRealD
        if npdt == np.dtype(np.float32):
            return ElemTypeRealF
        if npdt == np.dtype(np.int64):
            return ElemTypeLong
        if npdt == np.dtype(np.int32):
            return ElemTypeInt
        if npdt.kind in ("i", "u", "b"):
            return ElemTypeChar
        raise ValueError(f"invalid dtype/element type: {dtype!r}")
    if cls is ElemTypeInt64t:
        return ElemTypeLong
    if cls is ElemTypeInt32t:
        return ElemTypeInt
    if cls is ElemTypeInt8t:
        return ElemTypeChar
    if cls in (
        ElemTypeColorMatrix,
        ElemTypeWilsonMatrix,
        ElemTypeNonRelWilsonMatrix,
        ElemTypeIsospinMatrix,
        ElemTypeSpinMatrix,
        ElemTypeWilsonVector,
        ElemTypeComplexD,
        ElemTypeComplexF,
        ElemTypeRealD,
        ElemTypeRealF,
        ElemTypeLong,
        ElemTypeInt,
        ElemTypeChar,
        ElemTypeCoordinate,
        ElemTypeCoordinateD,
    ):
        return cls
    raise ValueError(f"invalid dtype/element type: {dtype!r}")

cdef CppDataType _ctype_to_cpp(object ctype) except *:
    cdef object name_obj
    cdef bytes name
    if not isinstance(ctype, type):
        raise ValueError(f"invalid element type: {ctype!r}")
    name_obj = ctype.__name__
    if not isinstance(name_obj, str) or not name_obj.startswith("ElemType"):
        raise ValueError(f"invalid element type: {ctype!r}")
    name = as_bytes(name_obj[len("ElemType"):])
    return dtype_from_name(name)

cdef object _new_field_obj(object ctype, object geo=None, cc.Int multiplicity=0):
    from .field_types import Field
    return Field(dtype=ctype, geo=geo, multiplicity=multiplicity)

cdef object _new_selected_field_obj(object ctype, object fsel=None, cc.Int multiplicity=0):
    from .selected_field_types import SelectedField
    return SelectedField(dtype=ctype, fsel=fsel, multiplicity=multiplicity)

cdef object _new_selected_points_obj(object ctype, object psel=None, cc.Int multiplicity=0):
    from .selected_points_types import SelectedPoints
    return SelectedPoints(dtype=ctype, psel=psel, multiplicity=multiplicity)

### -------------------------------------------------------------------

cdef class FieldBase:
    """
    Base class of lattice fields defined on every site of a ``Geometry``.
    #
    The NumPy buffer interface (``np.asarray(f)``, equivalently ``f[:]``)
    exposes a writeable, zero-copy view with shape
    ``(local_volume, multiplicity, *elem_shape)``, C-contiguous. Axis 0 is the
    **flat local site index**, with the first coordinate varying fastest
    (matching ``geo.coordinate_from_index``); a ``Coordinate`` is not an
    accepted index. See ``docs/qlat/field_indexing.md``.
    """

    def __cinit__(self):
        self._ctype = None
        self.view_count = 0

    cdef void _init_from_geo(self, object ctype, object geo, cc.Int multiplicity) except *:
        self._ctype = ctype
        if geo is None:
            self.xx = cc.Field(_ctype_to_cpp(ctype))
        else:
            self.xx = cc.Field((<Geometry>geo).xx, multiplicity, _ctype_to_cpp(ctype))

    @property
    def ctype(self):
        return self._ctype

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    @property
    def total_site(self):
        cdef Coordinate x = Coordinate()
        x.xx = self.xx.get_geo().total_site()
        return x

    @property
    def n_sites(self):
        return cc.field_n_sites(self.xx)

    @property
    def multiplicity(self):
        return self.xx.get_multiplicity()

    @property
    def sizeof_m(self):
        return self._ctype.sizeof_m

    @property
    def geo(self):
        cdef Geometry geo = Geometry()
        geo.xx = self.xx.get_geo()
        return geo

    def _new_like(self, object geo=None, cc.Int multiplicity=0):
        cls = type(self)
        from .field_types import Field
        if cls is Field:
            return cls(dtype=self._ctype, geo=geo, multiplicity=multiplicity)
        if multiplicity == 0:
            # Domain wrappers (GaugeField, Prop, ...) have a fixed default
            # multiplicity and reject an explicit 0; let them use the default.
            try:
                return cls(dtype=self._ctype, geo=geo)
            except TypeError:
                return cls(geo)
        try:
            return cls(dtype=self._ctype, geo=geo, multiplicity=multiplicity)
        except TypeError:
            return cls(geo, multiplicity)

    def init_from_geo(self, geo=None, cc.Int multiplicity=0):
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if geo is None:
            self.xx = cc.Field(_ctype_to_cpp(self._ctype))
        else:
            self.xx = cc.Field((<Geometry>geo).xx, multiplicity, _ctype_to_cpp(self._ctype))

    def _cc_fill_buffer(self, Buffer buf):
        cdef cc.DataView view = self.xx.view()
        buf.set_data_view(view)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef cc.DataView view = self.xx.view()
        cdef cc.Int ndim = view.shape.size()
        cdef Buffer buf = Buffer(self, ndim)
        buf.set_data_view(view)
        buf.set_buffer(buffer, flags)
        self.view_count += 1

    def release_buffer(self, Buffer buf):
        self.view_count -= 1

    @q.timer
    def copy(self, cc.Bool is_copying_data=True):
        if not self.xx.is_initialized():
            return self._new_like()
        if is_copying_data:
            f = self._new_like()
            f @= self
            return f
        return self._new_like(self.geo, self.multiplicity)

    @q.timer
    def cast_from(self, FieldBase other):
        """
        other can be Field but of different type
        """
        cdef cc.Long size_per_site = other.multiplicity * other.sizeof_m
        cdef cc.Long mult = size_per_site // self.sizeof_m
        assert mult * self.sizeof_m == size_per_site
        self._init_from_geo(self._ctype, other.geo, <cc.Int>mult)
        self[:].ravel().view(dtype=np.int8)[:] = other[:].ravel().view(dtype=np.int8)

    @q.timer
    def get_data_sig(self, RngState rng):
        """
        get a signature of the real_d or complex_d field
        """
        if self.ctype in q.field_ctypes_complex:
            fc = _new_field_obj(ElemTypeComplexD)
            fc.cast_from(self)
            fu = _new_field_obj(ElemTypeRealD, fc.geo, fc.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fc[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_complex_f:
            fcf = _new_field_obj(ElemTypeComplexF)
            fcf.cast_from(self)
            fu = _new_field_obj(ElemTypeRealD, fcf.geo, fcf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fcf[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_double:
            fr = _new_field_obj(ElemTypeRealD)
            fr.cast_from(self)
            fu = _new_field_obj(ElemTypeRealD, fr.geo, fr.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fr[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_float:
            frf = _new_field_obj(ElemTypeRealF)
            frf.cast_from(self)
            fu = _new_field_obj(ElemTypeRealD, frf.geo, frf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (frf[:] * fu[:]).sum()
        else:
            raise ValueError(f"get_data_sig: {self.ctype}")
        return q.glb_sum(sig)

    def mview(self):
        return memoryview(np.asarray(self).reshape(-1))

    def __iadd__(self, f1):
        """
        f1 can be Field, SelectedField, SelectedPoints
        """
        if isinstance(f1, FieldBase):
            assert f1.ctype is self.ctype
            self._cc_iadd(f1)
        elif isinstance(f1, SelectedFieldBase):
            assert f1.ctype is self.ctype
            f1._sync_fsel()
            self._cc_acc_field_sfield(f1, f1.fsel)
        elif isinstance(f1, SelectedPointsBase):
            assert f1.ctype is self.ctype
            f1._sync_psel()
            self._cc_acc_field_spfield(f1, f1.psel.geo, f1.psel)
        else:
            raise Exception(f"Field += type mismatch {type(self)} {type(f1)}")
        return self

    def __isub__(self, f1):
        """
        f1 can be Field, SelectedField, SelectedPoints
        """
        if isinstance(f1, FieldBase):
            assert f1.ctype is self.ctype
            self._cc_isub(f1)
        elif isinstance(f1, SelectedFieldBase):
            assert f1.ctype is self.ctype
            f1n = f1.copy()
            f1n *= -1.0
            f1n._sync_fsel()
            self._cc_acc_field_sfield(f1n, f1n.fsel)
        elif isinstance(f1, SelectedPointsBase):
            assert f1.ctype is self.ctype
            f1n = f1.copy()
            f1n *= -1.0
            f1n._sync_psel()
            self._cc_acc_field_spfield(f1n, f1n.psel.geo, f1n.psel)
        else:
            raise Exception(f"Field -= type mismatch {type(self)} {type(f1)}")
        return self

    def __imul__(self, factor):
        """
        factor can be int, float, complex, or a ComplexD field
        """
        if isinstance(factor, (int, float)):
            self._cc_imul_double(float(factor))
        elif isinstance(factor, complex):
            if self.ctype in q.field_ctypes_complex:
                self._cc_imul_complex(factor)
            elif factor.imag == 0.0:
                self._cc_imul_double(float(factor.real))
            else:
                raise ValueError(
                        f"Field.__imul__: cannot multiply {self.ctype}"
                        f" by the complex factor {factor}")
        elif isinstance(factor, FieldBase):
            assert factor.ctype in [ ElemTypeComplexD, ElemTypeRealD ]
            factor._sync_()
            if factor.ctype is ElemTypeComplexD:
                self._cc_imul_complex_field(factor)
            else:
                self._cc_imul_real_field(factor)
        else:
            raise TypeError(f"Field.__imul__: unsupported factor type {type(factor)}")
        return self

    def crc32(self):
        return self._cc_crc32()

    def save_direct(self, path, *args, **kwargs):
        """
        Generic save for Field object
        save Field directly (without any conversion of endianness or precision)
        possible way to call:
        f.save_direct(path)
        f.save_direct(sfw, fn)
        """
        cdef cc.Long n_bytes
        if isinstance(path, str):
            assert len(args) == 0
            n_bytes = self.write_direct(path, **kwargs)
        elif isinstance(path, ShuffledFieldsWriter):
            sfw = path
            fn, = args
            n_bytes = self.write_sfw_direct(sfw, fn, **kwargs)
        else:
            raise Exception("Field.save_direct")
        if n_bytes == 0:
            q.displayln_info(f"WARNING: Field.save_direct({path},*{args},**{kwargs}) n_bytes=0")
        return n_bytes

    def load_direct(self, path, *args, **kwargs):
        """
        Generic load for Field object
        load Field directly (without any conversion of endianness or precision)
        Field geo and multiplicity will be determined during loading
        possible way to call:
        f.load_direct(path)
        f.load_direct(sfr, fn)
        """
        cdef cc.Long n_bytes
        if isinstance(path, str):
            assert len(args) == 0
            n_bytes = self.read_direct(path, **kwargs)
        elif isinstance(path, ShuffledFieldsReader):
            sfr = path
            fn, = args
            n_bytes = self.read_sfr_direct(sfr, fn, **kwargs)
        else:
            raise Exception("Field.load_direct")
        if n_bytes == 0:
            q.displayln_info(f"WARNING: Field.load_direct({path},*{args},**{kwargs}) n_bytes=0")
        return n_bytes

    def save_64(self, path, *args, **kwargs):
        """
        Generic save for 64-bit size element Field object
        save 64-bit Field (do conversion of endianness)
        """
        f = self.copy()
        from .fields_io import ShuffledFieldsWriter
        if isinstance(path, str):
            f.to_from_endianness("big_64")
        elif isinstance(path, ShuffledFieldsWriter):
            f.to_from_endianness("little_64")
        return f.save_direct(path, *args, **kwargs)

    def save_double(self, path, *args, **kwargs):
        """
        Generic save for double element Field object
        save double Field as double (do conversion of endianness)
        """
        return self.save_64(path, *args, **kwargs)

    def save_float_from_double(self, path, *args, **kwargs):
        """
        Generic save for double element Field object
        save double Field as float (do conversion of endianness and precision)
        """
        ff = _new_field_obj(ElemTypeRealF)
        ff.float_from_double(self)
        from .fields_io import ShuffledFieldsWriter
        if isinstance(path, str):
            ff.to_from_endianness("big_32")
        elif isinstance(path, ShuffledFieldsWriter):
            ff.to_from_endianness("little_32")
        return ff.save_direct(path, *args, **kwargs)

    def load_64(self, path, *args, **kwargs):
        """
        Generic load for 64-bit size element Field object
        load 64-bit Field (do conversion of endianness)
        """
        ret = self.load_direct(path, *args, **kwargs)
        if ret > 0:
            from .fields_io import ShuffledFieldsReader
            if isinstance(path, str):
                self.to_from_endianness("big_64")
            elif isinstance(path, ShuffledFieldsReader):
                self.to_from_endianness("little_64")
        return ret

    def load_double(self, path, *args, **kwargs):
        """
        Generic load for double Field object
        load double Field (do conversion of endianness)
        """
        return self.load_64(path, *args, **kwargs)

    def load_double_from_float(self, path, *args, **kwargs):
        """
        Generic load for double Field object
        load double Field from float(do conversion of endianness or precision)
        """
        ff = _new_field_obj(ElemTypeRealF)
        ret = ff.load_direct(path, *args, **kwargs)
        if ret > 0:
            from .fields_io import ShuffledFieldsReader
            if isinstance(path, str):
                ff.to_from_endianness("big_32")
            elif isinstance(path, ShuffledFieldsReader):
                ff.to_from_endianness("little_32")
            self.double_from_float(ff)
        return ret

    def float_from_double(self, FieldBase f):
        """
        self needs to have element type ElemTypeRealF
        """
        assert self.ctype is ElemTypeRealF
        f._sync_()
        cc.convert_field_float_from_double(self.xx, f.xx)

    def double_from_float(self, FieldBase ff):
        """
        self can be any FieldBase subtype but need to be actually contains double precision numbers
        """
        assert ff.ctype is ElemTypeRealF
        ff._sync_()
        cc.convert_field_double_from_float(self.xx, ff.xx)

    def to_from_endianness(self, tag):
        """
        Convert between the native endianness and the endianness specified by ``tag``
        tag can be ``"big_32", "big_64", "little_32", "little_64"``
        """
        assert isinstance(tag, str)
        if tag == "big_32" or tag == "big_64":
            cc.field_to_from_endianness(self.xx, True)
        elif tag == "little_32" or tag == "little_64":
            cc.field_to_from_endianness(self.xx, False)
        else:
            raise ValueError(f"Field.to_from_endianness: invalid tag {tag!r}")

    def as_field(self, ctype=ElemTypeComplexD):
        """
        return new Field(ctype) with the same content
        """
        f = _new_field_obj(ctype)
        f.cast_from(self)
        return f

    def from_field(self, f):
        """
        assign from f with the same content but possibly different type
        """
        self.cast_from(f)
        return f

    def __setitem__(self, idx, val):
        cdef object arr = np.asarray(self)
        arr[field_check_key(idx)] = val

    def __getitem__(self, idx):
        cdef object arr = np.asarray(self)
        return arr[field_check_key(idx)]

    def get_elems(self, idx):
        return self[idx]

    def get_elem(self, idx, m=0):
        return self[idx, m]

    def set_elems(self, idx, val):
        self[idx] = val

    def set_elem(self, idx, m, val):
        self[idx, m] = val

    def get_elems_xg(self, xg_arr):
        """
        xg_arr can be xg_arr, xg_list, or xg.
        NOTE: ``xg_arr`` must be identical on all MPI processes (collective
        operation).
        """
        cdef PointsSelection psel = PointsSelection(self.total_site, xg_arr)
        sp = _new_selected_points_obj(self.ctype, psel, self.multiplicity)
        sp @= self
        return sp

    def set_elems_xg(self, xg_arr, val):
        cdef PointsSelection psel = PointsSelection(self.total_site, xg_arr)
        sp = _new_selected_points_obj(self.ctype, psel, self.multiplicity)
        np.asarray(sp).ravel()[:] = np.asarray(val).ravel()
        self @= sp

    def get_elem_xg(self, xg_arr, cc.Int m):
        cdef PointsSelection psel = PointsSelection(self.total_site, xg_arr)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, 1)
        cc.set_selected_points(sp.xx, self.xx, psel.xx, m)
        return sp

    def set_elem_xg(self, xg_arr, cc.Int m, val):
        cdef Geometry geo = self.geo
        cdef cc.Int multiplicity = self.multiplicity
        cdef PointsSelection psel = PointsSelection(self.total_site, xg_arr)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, 1)
        np.asarray(sp).ravel()[:] = np.asarray(val).ravel()
        cc.set_field_selected(self.xx, sp.xx, geo.xx, psel.xx, multiplicity, m)

    def shift(self, shift=None, cc.Bool is_reflect=False):
        """
        return new shifted Field
        self is not changed.
        """
        cdef FieldBase f1 = <FieldBase>self.copy(is_copying_data=False)
        cdef Coordinate c_shift
        if shift is None:
            if not is_reflect:
                f1.xx = self.xx
                return f1
            c_shift = Coordinate()
        else:
            c_shift = <Coordinate>shift
        cc.field_shift(f1.xx, self.xx, c_shift.xx)
        if is_reflect:
            cc.reflect_field(f1.xx)
        return f1

    def read_direct(self, fn, new_size_node=None):
        cdef bytes fn_b = as_bytes(fn)
        cdef Coordinate c_new
        if new_size_node is None:
            c_new = Coordinate()
        else:
            c_new = <Coordinate>new_size_node
        return cc.read_field(self.xx, fn_b, c_new.xx)

    def write_direct(self, fn, new_size_node=None):
        cdef bytes fn_b = as_bytes(fn)
        cdef Coordinate c_new
        if new_size_node is None:
            c_new = Coordinate()
        else:
            c_new = <Coordinate>new_size_node
        return cc.write_field(self.xx, fn_b, c_new.xx)

    def read_sfr_direct(self, ShuffledFieldsReader sfr, fn):
        cdef bytes fn_b = as_bytes(fn)
        return cc.read(sfr.xx, fn_b, self.xx)

    def write_sfw_direct(self, ShuffledFieldsWriter sfw, fn, *, cc.Bool skip_if_exist=False):
        cdef bytes fn_b = as_bytes(fn)
        if skip_if_exist:
            if sfw.has(fn):
                return 0
        return cc.write(sfw.xx, fn_b, self.xx)

    def set_zero(self):
        return cc.set_zero(self.xx)

    def set_unit(self, coef=1.0):
        cdef cc.PyComplexD c = <cc.PyComplexD>coef
        return cc.set_unit(self.xx, cc.ccpy_d(c))

    @q.timer
    def set_rand(self, RngState rng, cc.RealD upper=1.0, cc.RealD lower=0.0):
        return cc.set_u_rand(self.xx, rng.xx, lower, upper)

    @q.timer
    def set_rand_g(self, RngState rng, cc.RealD center=0.0, cc.RealD sigma=1.0):
        return cc.set_g_rand(self.xx, rng.xx, center, sigma)

    def qnorm(self):
        return cc.qnorm(self.xx)

    def qnorm_field(self):
        cdef Geometry geo = self.geo
        cdef FieldBase f_n = <FieldBase>_new_field_obj(ElemTypeRealD, geo, 1)
        cc.qnorm_field(f_n.xx, self.xx)
        return f_n

    def glb_sum(self):
        """
        return SelectedPoints with n_points=1
        """
        from .c import get_psel_single
        cdef PointsSelection psel = get_psel_single(self.total_site)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, self.multiplicity)
        cc.field_glb_sum(sp.xx, self.xx)
        return sp

    def glb_sum_tslice(self, *, cc.Int t_dir=3):
        """
        return SelectedPoints with n_points=total_site[t_dir]
        """
        from .c import get_psel_tslice
        cdef PointsSelection psel = get_psel_tslice(self.total_site, t_dir=t_dir)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, self.multiplicity)
        cc.field_glb_sum_tslice(sp.xx, self.xx, t_dir)
        return sp

    def glb_max(self):
        from .c import get_psel_single
        cdef PointsSelection psel = get_psel_single(self.total_site)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, self.multiplicity)
        cc.field_glb_max(sp.xx, self.xx)
        return sp

    def glb_min(self):
        from .c import get_psel_single
        cdef PointsSelection psel = get_psel_single(self.total_site)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel, self.multiplicity)
        cc.field_glb_min(sp.xx, self.xx)
        return sp

    def swap(self, FieldBase f1):
        cc.qswap(self.xx, f1.xx)

    def swap_cast(self, FieldBase f1):
        if f1.ctype is not ElemTypeChar:
            raise ValueError("Field.swap_cast requires a Char field")
        cc.qswap_cast(self.xx, f1.xx)

    def swap_sp_cast(self, SelectedPointsBase f1, Geometry geo=None):
        """
        Only swap data. Does NOT affect f1.psel at all.
        Return a new Geometry carrying the previous field geometry (or the
        swapped-in geometry when `geo` is supplied).
        """
        if f1.ctype is not ElemTypeChar:
            raise ValueError("Field.swap_sp_cast requires a Char SelectedPoints")
        f1._sync_psel()
        cdef Geometry geo_new = Geometry()
        if geo is None:
            geo_new.xx = cc.qswap_cast(self.xx, f1.xx)
        else:
            geo_new.xx = cc.qswap_cast(self.xx, f1.xx, geo.xx)
        return geo_new

    def __imatmul__(self, other):
        """
        other can be Field, SelectedField, SelectedPoints
        field geo does not change if already initialized
        Preserve original data if not assigned.
        """
        cdef FieldBase other_f
        cdef SelectedFieldBase other_sf
        cdef SelectedPointsBase other_sp
        cdef Geometry other_geo
        if isinstance(other, FieldBase):
            other_f = <FieldBase>other
            assert other_f.ctype is self.ctype
            cc.assign_field(self.xx, other_f.xx)
        elif isinstance(other, SelectedFieldBase):
            other_sf = <SelectedFieldBase>other
            assert other_sf.ctype is self.ctype
            other_sf._sync_fsel()
            cc.set_field_selected(self.xx, other_sf.xx, other_sf.fsel.xx)
        elif isinstance(other, SelectedPointsBase):
            other_sp = <SelectedPointsBase>other
            assert other_sp.ctype is self.ctype
            other_sp._sync_psel()
            other_geo = other_sp.psel.geo
            cc.set_field_selected(self.xx, other_sp.xx, other_geo.xx, other_sp.psel.xx)
        else:
            raise Exception(f"Field @= type mismatch {type(self)} {type(other)}")
        return self

    ### -------------------------------------------------------------
    ### low-level Cython bindings

    def _sync_(self):
        return None

    def _cc_iadd(self, FieldBase f1):
        cc.py_field_iadd(self.xx, f1.xx)

    def _cc_isub(self, FieldBase f1):
        cc.py_field_isub(self.xx, f1.xx)

    def _cc_imul_double(self, cc.RealD factor):
        cc.py_field_imul_double(self.xx, factor)

    def _cc_imul_complex(self, object factor):
        cdef cc.PyComplexD pz = <cc.PyComplexD>factor
        cc.py_field_imul_complex(self.xx, cc.ccpy_d(pz))

    def _cc_imul_real_field(self, FieldBase f1):
        cc.py_field_imul_real_field(self.xx, f1.xx)

    def _cc_imul_complex_field(self, FieldBase f1):
        cc.py_field_imul_complex_field(self.xx, f1.xx)

    def _cc_crc32(self):
        return cc.field_crc32(self.xx)

    def _cc_to_from_endianness(self, tag):
        if tag in ("big_32", "big_64"):
            cc.field_to_from_endianness(self.xx, True)
        elif tag in ("little_32", "little_64"):
            cc.field_to_from_endianness(self.xx, False)
        else:
            raise ValueError(f"Field._cc_to_from_endianness: invalid tag {tag!r}")

    def _cc_convert_double_from_float(self, FieldBase f1):
        cc.convert_field_double_from_float(self.xx, f1.xx)

    def _cc_to_realf(self, FieldBase f_new):
        cc.convert_field_float_from_double(f_new.xx, self.xx)

    def _cc_set_double_from_complex(self, FieldBase cf):
        cc.set_double_from_complex(self.xx, cf.xx)

    def _cc_set_complex_from_double(self, FieldBase sf):
        cc.set_complex_from_double(self.xx, sf.xx)

    def _cc_set_abs_from_complex(self, FieldBase cf):
        cc.set_abs_from_complex(self.xx, cf.xx)

    def _cc_set_ratio_double(self, FieldBase sf1, FieldBase sf2):
        cc.set_ratio_double(self.xx, sf1.xx, sf2.xx)

    def _cc_less_than_double(self, FieldBase sf2, FieldBase mask):
        cc.less_than_double(self.xx, sf2.xx, mask.xx)

    def _cc_invert_double(self):
        cc.invert_double(self.xx)

    def _cc_multiply_double(self, FieldBase factor):
        cc.multiply_double(self.xx, factor.xx)

    def _cc_refresh_expanded(self):
        cc.py_refresh_expanded_field(self.xx)

    def _cc_refresh_expanded_plan(self, CommPlan comm_plan):
        cc.refresh_expanded(self.xx, comm_plan.xx)

    def _cc_refresh_expanded_1(self):
        cc.refresh_expanded_1(self.xx)

    def _cc_acc_field_sfield(self, SelectedFieldBase sf, FieldSelection fsel):
        cc.acc_field(self.xx, sf.xx, fsel.xx)

    def _cc_acc_field_spfield(self, SelectedPointsBase sp, Geometry geo, PointsSelection psel):
        cc.acc_field(self.xx, sp.xx, geo.xx, psel.xx)

    def _cc_fft(self, fields, fft_dirs, fft_is_forwards, mode_fft):
        cdef cc.std_vector[cc.Field] vec
        cdef cc.std_vector[int] dirs
        cdef cc.std_vector[int] forwards
        cdef int i
        cdef object f
        vec = cc.std_vector[cc.Field]()
        for f in fields:
            if not isinstance(f, FieldBase):
                raise TypeError(f"fft: expected Field, got {type(f)}")
            vec.push_back((<FieldBase>f).xx)
        for i in range(len(fft_dirs)):
            dirs.push_back(fft_dirs[i])
        for i in range(len(fft_is_forwards)):
            forwards.push_back(fft_is_forwards[i])
        cc.py_fft_complex_fields_vec(vec, dirs, forwards, mode_fft)
        for i in range(len(fields)):
            (<FieldBase>fields[i]).xx = vec[i]

    def _cc_split_fields(self, fields):
        cdef cc.std_vector[cc.Field] vec
        cdef int i
        vec.resize(len(fields))
        for i in range(len(fields)):
            vec[i] = (<FieldBase>fields[i]).xx
        cc.split_fields_vec(vec, self.xx)
        for i in range(len(fields)):
            (<FieldBase>fields[i]).xx = vec[i]

    def _cc_merge_fields(self, fields):
        cdef cc.std_vector[cc.Field] vec
        cdef object f
        vec = cc.std_vector[cc.Field]()
        for f in fields:
            if not isinstance(f, FieldBase):
                raise TypeError(f"merge_fields: expected Field, got {type(f)}")
            vec.push_back((<FieldBase>f).xx)
        cc.merge_fields_vec(self.xx, vec)

    def _cc_merge_fields_ms(self, fields, ms):
        cdef cc.std_vector[cc.Field] vec
        cdef cc.std_vector[cc.Int] m_vec
        cdef object f
        cdef int i
        vec = cc.std_vector[cc.Field]()
        for f in fields:
            if not isinstance(f, FieldBase):
                raise TypeError(f"merge_fields_ms: expected Field, got {type(f)}")
            vec.push_back((<FieldBase>f).xx)
        m_vec.resize(len(ms))
        for i in range(len(ms)):
            m_vec[i] = ms[i]
        cc.merge_fields_ms_vec(self.xx, vec, m_vec)

    def set_m(self, FieldBase f1, cc.Int m, cc.Int m1):
        """
        Set components `m` from `f1`'s components `m1`.
        """
        cdef FieldBase fc
        cdef FieldBase f1c
        if self.ctype is ElemTypeChar:
            fc = self
            f1c = f1
        else:
            fc = <FieldBase>_new_field_obj(ElemTypeChar)
            self.swap_cast(fc)
            f1c = <FieldBase>_new_field_obj(ElemTypeChar)
            f1.swap_cast(f1c)
        cdef cc.Int sizeof_m = self.ctype.sizeof_m
        cc.set_field_m(fc.xx, f1c.xx, m, m1, sizeof_m)
        if self.ctype is not ElemTypeChar:
            self.swap_cast(fc)
            f1.swap_cast(f1c)

    def __getnewargs__(self):
        return ()

    def __getstate__(self):
        """
        Only work when single node (or if all nodes has the same data).
        """
        geo = self.geo
        multiplicity = self.multiplicity
        data_arr = self[:]
        return [ self._ctype, data_arr, geo, multiplicity ]

    def __setstate__(self, state):
        """
        Only work when single node (or if all nodes has the same data).
        """
        if self.view_count > 0:
            raise ValueError("can't load while being viewed")
        if len(state) == 3:
            data_arr, geo, multiplicity = state
            ctype = self._ctype
        else:
            ctype, data_arr, geo, multiplicity = state
        ctype = _canonicalize_ctype(ctype)
        self._init_from_geo(ctype, geo, multiplicity)
        self[:] = data_arr

    def __len__(self):
        return self.n_sites

### -------------------------------------------------------------------

cdef class SelectedFieldBase:

    def __cinit__(self):
        self._ctype = None
        self.view_count = 0
        self.fsel = None

    cdef void _init_from_fsel(self, object ctype, object fsel, cc.Int multiplicity) except *:
        self._ctype = ctype
        if fsel is None:
            self.fsel = None
        else:
            self.fsel = <FieldSelection>fsel
        if self.fsel is not None and multiplicity > 0:
            self.xx = cc.SelectedField(self.fsel.xx, multiplicity, _ctype_to_cpp(ctype))
        else:
            self.xx = cc.SelectedField(_ctype_to_cpp(ctype))
        self._sync_fsel()

    @property
    def ctype(self):
        return self._ctype

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def _sync_fsel(self):
        if self.fsel is None:
            cc.clear_selected_field_selection(self.xx)
        else:
            cc.share_selected_field_selection(self.xx, self.fsel.xx)

    def _cc_sync_fsel(self):
        self._sync_fsel()

    def _cc_fill_buffer(self, Buffer buf):
        cdef cc.DataView view = self.xx.view()
        buf.set_data_view(view)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef cc.DataView view = self.xx.view()
        cdef cc.Int ndim = view.shape.size()
        cdef Buffer buf = Buffer(self, ndim)
        buf.set_data_view(view)
        buf.set_buffer(buffer, flags)
        self.view_count += 1

    def release_buffer(self, Buffer buf):
        self.view_count -= 1

    def _sync_(self):
        self._sync_fsel()

    def _new_fsel_like(self, object fsel=None, cc.Int multiplicity=0):
        from .selected_field_types import SelectedField
        cls = type(self)
        if cls is SelectedField:
            return cls(dtype=self._ctype, fsel=fsel, multiplicity=multiplicity)
        if multiplicity == 0:
            try:
                return cls(dtype=self._ctype, fsel=fsel)
            except TypeError:
                return cls(fsel)
        try:
            return cls(dtype=self._ctype, fsel=fsel, multiplicity=multiplicity)
        except TypeError:
            return cls(fsel, multiplicity)

    def init_from_fsel(self, fsel=None, cc.Int multiplicity=0):
        if multiplicity > 0 and self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        self._init_from_fsel(self._ctype, fsel, multiplicity)

    @q.timer
    def cast_from(self, SelectedFieldBase other):
        cdef cc.Long size_per_site = other.multiplicity * other.sizeof_m
        cdef cc.Long mult = size_per_site // self.sizeof_m
        assert mult * self.sizeof_m == size_per_site
        self._init_from_fsel(self._ctype, other.fsel, <cc.Int>mult)
        self[:].ravel().view(dtype=np.int8)[:] = other[:].ravel().view(dtype=np.int8)

    @property
    def n_elems(self):
        self._sync_fsel()
        return self.xx.get_n_elems()

    @property
    def total_site(self):
        cdef Coordinate total_site = Coordinate()
        total_site.xx = self.xx.get_geo().total_site()
        return total_site

    @property
    def multiplicity(self):
        return self.xx.get_multiplicity()

    @property
    def sizeof_m(self):
        return self._ctype.sizeof_m

    @property
    def geo(self):
        cdef Geometry geo = Geometry()
        geo.xx = self.xx.get_geo()
        return geo

    @q.timer
    def get_data_sig(self, RngState rng):
        if self.ctype in q.field_ctypes_complex:
            fc = _new_selected_field_obj(ElemTypeComplexD)
            fc.cast_from(self)
            fu = _new_selected_field_obj(ElemTypeRealD, fc.fsel, fc.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fc[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_complex_f:
            fcf = _new_selected_field_obj(ElemTypeComplexF)
            fcf.cast_from(self)
            fu = _new_selected_field_obj(ElemTypeRealD, fcf.fsel, fcf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fcf[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_double:
            fr = _new_selected_field_obj(ElemTypeRealD)
            fr.cast_from(self)
            fu = _new_selected_field_obj(ElemTypeRealD, fr.fsel, fr.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fr[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_float:
            frf = _new_selected_field_obj(ElemTypeRealF)
            frf.cast_from(self)
            fu = _new_selected_field_obj(ElemTypeRealD, frf.fsel, frf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (frf[:] * fu[:]).sum()
        else:
            raise ValueError(f"get_data_sig: {self.ctype}")
        return q.glb_sum(sig)

    def __iadd__(self, f1):
        cdef SelectedFieldBase f1t = <SelectedFieldBase>f1
        assert isinstance(f1, SelectedFieldBase)
        assert f1t.ctype is self.ctype
        self._sync_fsel()
        f1t._sync_fsel()
        cc.py_sfield_iadd(self.xx, f1t.xx)
        return self

    def __isub__(self, f1):
        cdef SelectedFieldBase f1t = <SelectedFieldBase>f1
        assert isinstance(f1, SelectedFieldBase)
        assert f1t.ctype is self.ctype
        self._sync_fsel()
        f1t._sync_fsel()
        cc.py_sfield_isub(self.xx, f1t.xx)
        return self

    def __imul__(self, factor):
        assert isinstance(factor, (int, float))
        self._sync_fsel()
        cc.py_sfield_imul_double(self.xx, float(factor))
        return self

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def get_elems(self, idx):
        return self[idx]

    def get_elem(self, idx, m=0):
        return self[idx, m]

    def set_elems(self, idx, val):
        self[idx] = val

    def set_elem(self, idx, m, val):
        self[idx, m] = val

    def save_direct(self, path, *args, **kwargs):
        cdef cc.Long n_bytes
        if isinstance(path, str):
            assert len(args) == 0
            n_bytes = self.write_direct(path, **kwargs)
        elif isinstance(path, ShuffledFieldsWriter):
            sfw = path
            fn, = args
            n_bytes = self.write_sfw_direct(sfw, fn, **kwargs)
        else:
            raise Exception("SelectedField.save_direct")
        if n_bytes == 0:
            q.displayln_info(f"WARNING: SelectedField.save_direct({path},*{args},**{kwargs}) n_bytes=0")
        return n_bytes

    def load_direct(self, path, *args, **kwargs):
        cdef cc.Long n_bytes
        if isinstance(path, str):
            assert len(args) == 0
            n_bytes = self.read_direct(path, **kwargs)
        elif isinstance(path, ShuffledFieldsReader):
            sfr = path
            fn, = args
            n_bytes = self.read_sfr_direct(sfr, fn, **kwargs)
        else:
            raise Exception("SelectedField.load_direct")
        if n_bytes == 0:
            q.displayln_info(f"WARNING: SelectedField.load_direct({path},*{args},**{kwargs}) n_bytes=0")
        return n_bytes

    def save_64(self, path, *args, **kwargs):
        f = self.copy()
        from .fields_io import ShuffledFieldsWriter
        if isinstance(path, str):
            f.to_from_endianness("big_64")
        elif isinstance(path, ShuffledFieldsWriter):
            f.to_from_endianness("little_64")
        return f.save_direct(path, *args, **kwargs)

    def save_double(self, path, *args, **kwargs):
        return self.save_64(path, *args, **kwargs)

    def save_float_from_double(self, path, *args, **kwargs):
        ff = _new_selected_field_obj(ElemTypeRealF, self.fsel)
        ff.float_from_double(self)
        from .fields_io import ShuffledFieldsWriter
        if isinstance(path, str):
            ff.to_from_endianness("big_32")
        elif isinstance(path, ShuffledFieldsWriter):
            ff.to_from_endianness("little_32")
        return ff.save_direct(path, *args, **kwargs)

    def load_64(self, path, *args, **kwargs):
        ret = self.load_direct(path, *args, **kwargs)
        if ret > 0:
            from .fields_io import ShuffledFieldsReader
            if isinstance(path, str):
                self.to_from_endianness("big_64")
            elif isinstance(path, ShuffledFieldsReader):
                self.to_from_endianness("little_64")
        return ret

    def load_double(self, path, *args, **kwargs):
        return self.load_64(path, *args, **kwargs)

    def load_double_from_float(self, path, *args, **kwargs):
        ff = _new_selected_field_obj(ElemTypeRealF, self.fsel)
        ret = ff.load_direct(path, *args, **kwargs)
        if ret > 0:
            from .fields_io import ShuffledFieldsReader
            if isinstance(path, str):
                ff.to_from_endianness("big_32")
            elif isinstance(path, ShuffledFieldsReader):
                ff.to_from_endianness("little_32")
            self.double_from_float(ff)
        return ret

    def float_from_double(self, SelectedFieldBase f):
        assert self.ctype is ElemTypeRealF
        self.fsel = f.fsel
        f._sync_fsel()
        self._sync_fsel()
        cc.convert_field_float_from_double(self.xx, f.xx)

    def double_from_float(self, SelectedFieldBase ff):
        assert ff.ctype is ElemTypeRealF
        self.fsel = ff.fsel
        ff._sync_fsel()
        self._sync_fsel()
        cc.convert_field_double_from_float(self.xx, ff.xx)

    def to_from_endianness(self, tag):
        assert isinstance(tag, str)
        self._sync_fsel()
        if tag in ("big_32", "big_64"):
            cc.sfield_to_from_endianness(self.xx, True)
        elif tag in ("little_32", "little_64"):
            cc.sfield_to_from_endianness(self.xx, False)
        else:
            raise ValueError(f"SelectedField.to_from_endianness: invalid tag {tag!r}")

    def glb_sum_tslice(self, *, t_dir=3):
        """
        return SelectedPoints(self.ctype, get_psel_tslice(self.total_site, t_dir=t_dir))
        """
        from .c import get_psel_tslice
        cdef PointsSelection psel = get_psel_tslice(self.total_site, t_dir=t_dir)
        cdef SelectedPointsBase sp = <SelectedPointsBase>_new_selected_points_obj(self.ctype, psel)
        if self.ctype in q.field_ctypes_double or self.ctype in q.field_ctypes_long:
            self._sync_fsel()
            cc.field_glb_sum_tslice(sp.xx, self.xx, self.fsel.xx, t_dir)
        else:
            raise ValueError(f"SelectedField.glb_sum_tslice: unsupported element type {self.ctype}")
        return sp

    def qnorm(self):
        self._sync_fsel()
        return cc.qnorm(self.xx)

    def qnorm_field(self):
        cdef SelectedFieldBase f_n = <SelectedFieldBase>_new_selected_field_obj(ElemTypeRealD, self.fsel)
        self._sync_fsel()
        cc.qnorm_field(f_n.xx, self.xx)
        return f_n

    @q.timer
    def set_rand(self, RngState rng, cc.RealD upper=1.0, cc.RealD lower=0.0):
        self._sync_fsel()
        return cc.set_u_rand(self.xx, self.fsel.xx, rng.xx, lower, upper)

    @q.timer
    def set_rand_g(self, RngState rng, cc.RealD center=0.0, cc.RealD sigma=1.0):
        self._sync_fsel()
        return cc.set_g_rand(self.xx, self.fsel.xx, rng.xx, center, sigma)

    def set_zero(self):
        return cc.set_zero(self.xx)

    def swap(self, SelectedFieldBase f1):
        cdef object fsel = self.fsel
        self._sync_fsel()
        f1._sync_fsel()
        self.fsel = f1.fsel
        f1.fsel = fsel
        cc.qswap(self.xx, f1.xx)

    def swap_cast(self, SelectedFieldBase f1):
        if f1.ctype is not ElemTypeChar:
            raise ValueError("SelectedField.swap_cast requires a Char SelectedField")
        cdef object fsel = self.fsel
        self._sync_fsel()
        f1._sync_fsel()
        self.fsel = f1.fsel
        f1.fsel = fsel
        cc.qswap_cast(self.xx, f1.xx)

    def swap_sp_cast(self, SelectedPointsBase f1, Geometry geo=None):
        if f1.ctype is not ElemTypeChar:
            raise ValueError("SelectedField.swap_sp_cast requires a Char SelectedPoints")
        self._sync_fsel()
        f1._sync_psel()
        cdef Geometry geo_new = Geometry()
        if geo is None:
            geo_new.xx = cc.qswap_cast(self.xx, f1.xx)
        else:
            geo_new.xx = cc.qswap_cast(self.xx, f1.xx, geo.xx)
        return geo_new

    def __imatmul__(self, other):
        """
        won't change self.fsel
        """
        cdef SelectedFieldBase other_sf
        cdef FieldBase other_f
        cdef SelectedPointsBase other_sp
        self._sync_fsel()
        if isinstance(other, SelectedFieldBase):
            other_sf = <SelectedFieldBase>other
            other_sf._sync_fsel()
            cc.set_selected_field(self.xx, other_sf.xx, self.fsel.xx, other_sf.fsel.xx)
        elif isinstance(other, FieldBase):
            other_f = <FieldBase>other
            cc.set_selected_field(self.xx, other_f.xx, self.fsel.xx)
        elif isinstance(other, SelectedPointsBase):
            other_sp = <SelectedPointsBase>other
            other_sp._sync_psel()
            cc.set_selected_field(self.xx, other_sp.xx, self.fsel.xx, other_sp.psel.xx)
        else:
            raise Exception(f"SelectedField @= type mismatch {type(self)} {type(other)}")
        return self

    @q.timer
    def copy(self, cc.Bool is_copying_data=True):
        cdef SelectedFieldBase f
        if self.fsel is None:
            f = <SelectedFieldBase>self._new_fsel_like(None, 0)
            if is_copying_data and self.xx.is_initialized():
                f.xx = self.xx
            return f
        f = <SelectedFieldBase>self._new_fsel_like(self.fsel, 0)
        if is_copying_data:
            if self.multiplicity <= 0:
                return f
            f @= self
            return f
        fsel = self.fsel.copy()
        if self.multiplicity <= 0:
            return self._new_fsel_like(fsel, 0)
        return self._new_fsel_like(fsel, self.multiplicity)

    def shift(self, shift=None, cc.Bool is_reflect=False):
        """
        return new shifted SelectedField
        self is not changed.
        """
        cdef SelectedFieldBase f1 = <SelectedFieldBase>self.copy(is_copying_data=False)
        cdef Coordinate c_shift
        if shift is None:
            if not is_reflect:
                f1.xx = self.xx
                f1._sync_fsel()
                return f1
            c_shift = Coordinate()
        else:
            c_shift = <Coordinate>shift
        f1.fsel = FieldSelection()
        self._sync_fsel()
        cc.field_shift(f1.xx, f1.fsel.xx, self.xx, self.fsel.xx, c_shift.xx, is_reflect)
        f1._sync_fsel()
        return f1

    def read_direct(self, fn):
        cdef bytes fn_b = as_bytes(fn)
        self._sync_fsel()
        if self.fsel is None:
            self.fsel = FieldSelection()
            self._sync_fsel()
        cdef cc.Long total_bytes = cc.read_selected_field(self.xx, fn_b, self.fsel.xx)
        self._sync_fsel()
        if self.fsel is not None:
            assert self.xx.get_n_elems() == self.fsel.xx.n_elems
        return total_bytes

    def write_direct(self, fn):
        cdef bytes fn_b = as_bytes(fn)
        self._sync_fsel()
        assert self.fsel is not None
        assert self.xx.get_n_elems() == self.fsel.xx.n_elems
        cdef cc.Long total_bytes = cc.write_selected_field(self.xx, fn_b, self.fsel.xx)
        return total_bytes

    def read_sfr_direct(self, ShuffledFieldsReader sfr, fn):
        cdef bytes fn_b = as_bytes(fn)
        cdef cc.Long total_bytes = 0
        cdef ShuffledBitSet sbs
        self._sync_fsel()
        if self.fsel is None:
            if self.view_count > 0:
                raise ValueError("can't re-init while being viewed")
            self.fsel = FieldSelection()
            self._sync_fsel()
            total_bytes = cc.read(sfr.xx, fn_b, self.xx, self.fsel.xx)
            self._sync_fsel()
            if total_bytes == 0:
                return 0
        else:
            sbs = sfr.get_cache_sbs(self.fsel)
            total_bytes = cc.read(sfr.xx, fn_b, sbs.xx, self.xx)
            self._sync_fsel()
            if total_bytes == 0:
                return 0
            if sbs.xx.fsel.n_elems != self.fsel.xx.n_elems:
                raise Exception(f"read_sfr_direct: sbs.xx.fsel.n_elems={sbs.xx.fsel.n_elems} ; self.fsel.xx.n_elems={self.fsel.xx.n_elems}")
        if self.xx.get_n_elems() != self.fsel.xx.n_elems:
            raise Exception(f"read_sfr_direct: self.xx.n_elems={self.xx.get_n_elems()} ; self.fsel.xx.n_elems={self.fsel.xx.n_elems}")
        return total_bytes

    def write_sfw_direct(self, ShuffledFieldsWriter sfw, fn, *, cc.Bool skip_if_exist=False):
        cdef bytes fn_b = as_bytes(fn)
        if skip_if_exist:
            if sfw.has(fn):
                return 0
        self._sync_fsel()
        assert self.fsel is not None
        assert self.xx.get_n_elems() == self.fsel.xx.n_elems
        cdef ShuffledBitSet sbs = sfw.get_cache_sbs(self.fsel)
        if sbs.xx.fsel.n_elems != self.fsel.xx.n_elems:
            raise Exception(f"write_sfw_direct: sbs.xx.fsel.n_elems={sbs.xx.fsel.n_elems} ; self.fsel.xx.n_elems={self.fsel.xx.n_elems}")
        if self.xx.get_n_elems() != self.fsel.xx.n_elems:
            raise Exception(f"write_sfw_direct: self.xx.n_elems={self.xx.get_n_elems()} ; self.fsel.xx.n_elems={self.fsel.xx.n_elems}")
        cdef cc.Long total_bytes = cc.write(sfw.xx, fn_b, sbs.xx, self.xx)
        return total_bytes

    def _cc_isub(self, SelectedFieldBase f1):
        self._sync_fsel()
        f1._sync_fsel()
        cc.py_sfield_isub(self.xx, f1.xx)

    def _cc_iadd(self, SelectedFieldBase f1):
        self._sync_fsel()
        f1._sync_fsel()
        cc.py_sfield_iadd(self.xx, f1.xx)

    def _cc_imul_double(self, cc.RealD factor):
        self._sync_fsel()
        cc.py_sfield_imul_double(self.xx, factor)

    def _cc_convert_double_from_float(self, SelectedFieldBase f1):
        self._sync_fsel()
        f1._sync_fsel()
        cc.convert_field_double_from_float(self.xx, f1.xx)

    def _cc_to_realf(self, SelectedFieldBase f_new):
        self._sync_fsel()
        f_new._sync_fsel()
        cc.convert_field_float_from_double(f_new.xx, self.xx)

    def _cc_to_from_endianness(self, tag):
        self.to_from_endianness(tag)

    def _cc_glb_sum_tslice(self, sp, FieldSelection fsel, cc.Int t_dir):
        self._sync_fsel()
        cc.field_glb_sum_tslice((<SelectedPointsBase>sp).xx, self.xx, fsel.xx, t_dir)

    def to_numpy(self):
        return np.asarray(self).copy()

    def from_numpy(self, arr):
        v_arr = np.asarray(self)
        assert arr.shape[0] == v_arr.shape[0]
        v_arr.ravel()[:] = arr.ravel()

    def __getnewargs__(self):
        return ()

    def __getstate__(self):
        fsel = self.fsel
        multiplicity = self.multiplicity
        data_arr = self[:]
        return [ self._ctype, data_arr, multiplicity, fsel ]

    def __setstate__(self, state):
        if self.view_count > 0:
            raise ValueError("can't load while being viewed")
        if len(state) == 3:
            data_arr, multiplicity, fsel = state
            ctype = self._ctype
        else:
            ctype, data_arr, multiplicity, fsel = state
        ctype = _canonicalize_ctype(ctype)
        self._init_from_fsel(ctype, fsel, multiplicity)
        self[:] = data_arr

    def __len__(self):
        return self.n_elems

### -------------------------------------------------------------------

cdef class SelectedPointsBase:

    def __cinit__(self):
        self._ctype = None
        self.view_count = 0
        self.psel = None

    cdef void _init_from_n_points(self, object ctype, cc.Long n_points, cc.Int multiplicity, str points_dist_type) except *:
        self._ctype = ctype
        self.psel = None
        self.xx = cc.SelectedPoints(n_points, multiplicity, cc.read_points_dist_type(as_bytes(points_dist_type)), _ctype_to_cpp(ctype))

    cdef void _init_from_sp_ssp(self, object ctype, object sp, object ssp, cc.Bool is_reverse) except *:
        self._ctype = ctype
        self.psel = None
        if ssp is None:
            self.xx = (<SelectedPointsBase>sp).xx
            self.psel = (<SelectedPointsBase>sp).psel
            return
        cdef SelectedPointsBase sp_dst = <SelectedPointsBase>(<SelectedShufflePlan>ssp).shuffle_sp(type(self), sp, is_reverse=is_reverse)
        self.xx = sp_dst.xx
        self.psel = sp_dst.psel

    cdef void _init_from_sf_ssp(self, object ctype, object sf, object ssp) except *:
        self._ctype = ctype
        self.psel = None
        self.xx = cc.SelectedPoints(_ctype_to_cpp(ctype))
        assert len(ssp.psel_send_list) == 1
        assert len(ssp.psel_recv_list) == 1
        self.psel = PointsSelection((<SelectedFieldBase>sf).fsel, ssp)
        if self.psel == ssp.psel_recv_list[0]:
            self.psel = ssp.psel_recv_list[0]
        (<SelectedFieldBase>sf)._sync_fsel()
        cc.shuffle_selected_field(self.xx, (<SelectedFieldBase>sf).xx, (<SelectedShufflePlan>ssp).xx)
        self._sync_psel()

    cdef void _init_from_psel(self, object ctype, object psel, cc.Int multiplicity) except *:
        self._ctype = ctype
        if psel is None:
            self.psel = None
        else:
            self.psel = <PointsSelection>psel
        if self.psel is not None and multiplicity != 0:
            self.xx = cc.SelectedPoints(self.psel.xx, multiplicity, _ctype_to_cpp(ctype))
        else:
            self.xx = cc.SelectedPoints(_ctype_to_cpp(ctype))
            self._sync_psel()

    @property
    def ctype(self):
        return self._ctype

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def _sync_psel(self):
        cdef PointsSelection empty
        if self.psel is None:
            empty = PointsSelection()
            cc.share_selected_points_selection(self.xx, empty.xx)
        else:
            cc.share_selected_points_selection(self.xx, self.psel.xx)

    def _cc_sync_psel(self):
        self._sync_psel()

    def _cc_fill_buffer(self, Buffer buf):
        cdef cc.DataView view = self.xx.view()
        buf.set_data_view(view)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef cc.DataView view = self.xx.view()
        cdef cc.Int ndim = view.shape.size()
        cdef Buffer buf = Buffer(self, ndim)
        buf.set_data_view(view)
        buf.set_buffer(buffer, flags)
        self.view_count += 1

    def release_buffer(self, Buffer buf):
        self.view_count -= 1

    def _sync_(self):
        self._sync_psel()

    def _new_psel_like(self, *args, **kwargs):
        from .selected_points_types import SelectedPoints
        kwargs['dtype'] = self._ctype
        cls = type(self)
        if cls is SelectedPoints:
            return cls(*args, **kwargs)
        try:
            return cls(*args, **kwargs)
        except TypeError:
            return cls(*args)

    def init_from_n_points(self, cc.Long n_points, cc.Int multiplicity, str points_dist_type):
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        self._init_from_n_points(self._ctype, n_points, multiplicity, points_dist_type)

    def init_from_psel(self, PointsSelection psel, cc.Int multiplicity=0):
        if self.view_count > 0 and multiplicity != 0:
            raise ValueError("can't re-init while being viewed")
        self._init_from_psel(self._ctype, psel, multiplicity)

    def init_from_sp_ssp(self, SelectedPointsBase sp, SelectedShufflePlan ssp=None, cc.Bool is_reverse=False):
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if sp.ctype is not self._ctype:
            raise ValueError(f"SelectedPoints.init_from_sp_ssp: element type mismatch {self._ctype} vs {sp.ctype}")
        if ssp is None:
            self._init_from_psel(self._ctype, sp.psel, sp.multiplicity)
            self @= sp
            return
        self._init_from_sp_ssp(self._ctype, sp, ssp, is_reverse)

    def init_from_sf_ssp(self, SelectedFieldBase sf, SelectedShufflePlan ssp):
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if sf.ctype is not self._ctype:
            raise ValueError(f"SelectedPoints.init_from_sf_ssp: element type mismatch {self._ctype} vs {sf.ctype}")
        self._init_from_sf_ssp(self._ctype, sf, ssp)

    @q.timer
    def cast_from(self, SelectedPointsBase other):
        cdef cc.Long size_per_site = other.multiplicity * other.sizeof_m
        cdef cc.Long mult = size_per_site // self.sizeof_m
        assert mult * self.sizeof_m == size_per_site
        self._init_from_psel(self._ctype, other.psel, <cc.Int>mult)
        self[:].ravel().view(dtype=np.int8)[:] = other[:].ravel().view(dtype=np.int8)

    @q.timer
    def get_data_sig(self, RngState rng):
        if self.ctype in q.field_ctypes_complex:
            fc = _new_selected_points_obj(ElemTypeComplexD)
            fc.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, fc.psel, fc.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fc[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_complex_f:
            fcf = _new_selected_points_obj(ElemTypeComplexF)
            fcf.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, fcf.psel, fcf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fcf[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_double:
            fr = _new_selected_points_obj(ElemTypeRealD)
            fr.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, fr.psel, fr.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fr[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_float:
            frf = _new_selected_points_obj(ElemTypeRealF)
            frf.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, frf.psel, frf.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (frf[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_long:
            fl = _new_selected_points_obj(ElemTypeLong)
            fl.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, fl.psel, fl.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fl[:] * fu[:]).sum()
        elif self.ctype in q.field_ctypes_char:
            fch = _new_selected_points_obj(ElemTypeChar)
            fch.cast_from(self)
            fu = _new_selected_points_obj(ElemTypeRealD, fch.psel, fch.multiplicity)
            fu.set_rand(rng, 1.0, -1.0)
            sig = (fch[:] * fu[:]).sum()
        else:
            raise ValueError(f"get_data_sig: {self.ctype}")
        sig = q.glb_sum(sig)
        if self.points_dist_type == "g":
            return sig / self.geo.num_node
        return sig

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def get_elems(self, idx):
        return self[idx]

    def get_elem(self, idx, m=0):
        return self[idx, m]

    def set_elems(self, idx, val):
        self[idx] = val

    def set_elem(self, idx, m, val):
        self[idx, m] = val

    @property
    def points_dist_type(self):
        return as_str_std(cc.show(cc.spoints_points_dist_type(self.xx)))

    @points_dist_type.setter
    def points_dist_type(self, value):
        cc.spoints_set_points_dist_type(self.xx, cc.read_points_dist_type(as_bytes(value)))

    @property
    def n_points(self):
        return self.xx.get_n_points()

    @property
    def multiplicity(self):
        return self.xx.get_multiplicity()

    @property
    def sizeof_m(self):
        return self._ctype.sizeof_m

    @property
    def geo(self):
        if self.psel is not None:
            return self.psel.geo
        return Geometry()

    def __iadd__(self, SelectedPointsBase f):
        assert f.ctype is self.ctype
        self._sync_psel()
        f._sync_psel()
        cc.spoints_iadd_direct(self.xx, f.xx)
        return self

    def __isub__(self, SelectedPointsBase f):
        assert f.ctype is self.ctype
        self._sync_psel()
        f._sync_psel()
        cc.spoints_isub_direct(self.xx, f.xx)
        return self

    def __imul__(self, f):
        cdef double fd
        cdef cc.PyComplexD fc
        self._sync_psel()
        if isinstance(f, (int, float)):
            fd = f
            cc.spoints_imul_direct(self.xx, fd)
        elif isinstance(f, complex):
            fc = f
            cc.spoints_imul_direct(self.xx, cc.ccpy_d(fc))
        else:
            raise Exception(f"SelectedPoints.__imul__(self, f={f})")
        return self

    def __imatmul__(self, other):
        """
        won't change self.psel
        """
        cdef SelectedPointsBase other_sp
        cdef SelectedFieldBase other_sf
        cdef FieldBase other_f
        self._sync_psel()
        if isinstance(other, SelectedPointsBase):
            other_sp = <SelectedPointsBase>other
            assert other_sp.ctype is self.ctype
            other_sp._sync_psel()
            cc.set_selected_points(self.xx, other_sp.xx, self.psel.xx, other_sp.psel.xx)
        elif isinstance(other, SelectedFieldBase):
            other_sf = <SelectedFieldBase>other
            assert other_sf.ctype is self.ctype
            other_sf._sync_fsel()
            cc.set_selected_points(self.xx, other_sf.xx, self.psel.xx, other_sf.fsel.xx)
        elif isinstance(other, FieldBase):
            other_f = <FieldBase>other
            assert other_f.ctype is self.ctype
            cc.set_selected_points(self.xx, other_f.xx, self.psel.xx)
        else:
            raise Exception(f"SelectedPoints @= type mismatch {type(self)} {type(other)}")
        return self

    @q.timer
    def copy(self, cc.Bool is_copying_data=True):
        cdef SelectedPointsBase f
        if self.psel is not None:
            f = <SelectedPointsBase>self._new_psel_like(psel=self.psel)
            if is_copying_data:
                if not self.xx.is_initialized():
                    return f
                f @= self
                return f
            psel = self.psel.copy()
            if self.xx.is_initialized() and self.multiplicity > 0:
                return self._new_psel_like(psel=psel, multiplicity=self.multiplicity)
            return self._new_psel_like(psel=psel)
        f = <SelectedPointsBase>self._new_psel_like()
        if is_copying_data:
            if not self.xx.is_initialized():
                return f
            f.xx = self.xx
            return f
        if self.xx.is_initialized():
            return self._new_psel_like(n_points=self.n_points, multiplicity=self.multiplicity, points_dist_type=self.points_dist_type)
        return f

    def set_zero(self):
        return cc.set_zero(self.xx)

    def swap(self, SelectedPointsBase f1):
        cdef object psel = self.psel
        self._sync_psel()
        f1._sync_psel()
        self.psel = f1.psel
        f1.psel = psel
        cc.qswap(self.xx, f1.xx)

    def swap_cast(self, SelectedPointsBase f1):
        if f1.ctype is not ElemTypeChar:
            raise ValueError("SelectedPoints.swap_cast requires a Char SelectedPoints")
        cdef object psel = self.psel
        self._sync_psel()
        f1._sync_psel()
        self.psel = f1.psel
        f1.psel = psel
        cc.qswap_cast(self.xx, f1.xx)

    def save(self, path, cc.Bool is_sync_node=True):
        cdef bytes path_b = as_bytes(path)
        self._sync_psel()
        cc.save_selected_points(self.xx, path_b, is_sync_node)

    def load(self, path, cc.Bool is_sync_node=True):
        cdef bytes path_b = as_bytes(path)
        cc.load_selected_points(self.xx, path_b, is_sync_node)
        self._sync_psel()

    @q.timer
    def bcast(self, cc.Int root=0):
        """
        Call ``self.psel.bcast(root)``
        Note: will set ``self.psel`` to ``None`` if ``self.psel.n_points == 0``
        """
        cdef cc.Int ret
        self._sync_psel()
        ret = cc.bcast(self.xx, root)
        assert ret == 0
        if self.psel is None:
            self.psel = PointsSelection()
        self.psel.bcast(root)
        if self.psel.n_points == 0:
            self.psel = None
        self._sync_psel()
        return self

    def save_str(self, cc.Bool is_sync_node=True):
        """
        only return str at node root
        """
        self._sync_psel()
        return as_bytes_std(cc.save_selected_points_str(self.xx, is_sync_node))

    def load_str(self, bytes content, cc.Bool is_sync_node=True):
        """
        only need str at node 0
        """
        cdef std_string content_std_str = as_bytes(content)
        cc.load_selected_points_str(self.xx, content_std_str, is_sync_node)
        self._sync_psel()

    def to_numpy(self):
        return np.asarray(self).copy()

    def from_numpy(self, arr):
        """
        need to be already initialized with ctype and psel;
        arr.shape[0] == n_points
        """
        v_arr = np.asarray(self)
        assert arr.shape[0] == v_arr.shape[0]
        v_arr.ravel()[:] = arr.ravel()

    def _lat_data_info(self):
        ctype = self._ctype
        if ctype in q.field_ctypes_complex:
            return data_type_from_enum(dtype_from_name(as_bytes("ComplexD"))), self.sizeof_m // sizeof(cc.ComplexD)
        if ctype in q.field_ctypes_complex_f:
            return data_type_from_enum(dtype_from_name(as_bytes("ComplexF"))), 1
        if ctype is ElemTypeRealD:
            return data_type_from_enum(dtype_from_name(as_bytes("RealD"))), 1
        if ctype is ElemTypeRealF:
            return data_type_from_enum(dtype_from_name(as_bytes("RealF"))), 1
        if ctype is ElemTypeLong:
            return data_type_from_enum(dtype_from_name(as_bytes("Long"))), 1
        if ctype is ElemTypeInt:
            return data_type_from_enum(dtype_from_name(as_bytes("Int"))), 1
        raise ValueError(f"SelectedPoints.to_lat_data: unsupported element type {ctype}")

    def to_lat_data(self):
        dt, v_size = self._lat_data_info()
        cdef LatData ld = LatData(dtype=dt)
        self._sync_psel()
        cc.lat_data_from_selected_points(ld.xx, self.xx)
        return ld

    def from_lat_data(self, ld):
        cdef LatData ld1
        cdef cc.LatInfo info
        if not isinstance(ld, LatData):
            raise TypeError(
                f"{type(self).__name__}.from_lat_data: ld must be a LatData; "
                f"got {type(ld).__name__}")
        ld1 = <LatData>ld
        dt, v_size = self._lat_data_info()
        if ld1.dtype != dt:
            raise ValueError(
                f"{type(self).__name__}.from_lat_data: expected dtype "
                f"{dt.to_str()}; got {ld1.dtype.to_str()}")
        info = ld1.xx.info()
        if (info.size() != 3
                or cc.as_str_std(info[0].name) != "idx"
                or cc.as_str_std(info[1].name) != "m"
                or cc.as_str_std(info[2].name) != "v"):
            raise ValueError(
                f"{type(self).__name__}.from_lat_data: expected logical dims "
                f"idx/m/v; got {ld1.dim_names()}")
        if int(info[2].size) != v_size:
            raise ValueError(
                f"{type(self).__name__}.from_lat_data: expected v size "
                f"{v_size}; got {int(info[2].size)}")
        cc.selected_points_from_lat_data(self.xx, ld1.xx)
        self._sync_psel()

    def qnorm(self):
        self._sync_psel()
        return cc.qnorm(self.xx)

    def qnorm_field(self):
        cdef SelectedPointsBase f_n = <SelectedPointsBase>_new_selected_points_obj(ElemTypeRealD, self.psel)
        self._sync_psel()
        cc.qnorm_field(f_n.xx, self.xx)
        return f_n

    @q.timer
    def set_rand(self, RngState rng, cc.RealD upper=1.0, cc.RealD lower=0.0):
        self._sync_psel()
        assert self.psel is not None
        return cc.set_u_rand(self.xx, self.psel.xx, rng.xx, lower, upper)

    @q.timer
    def set_rand_g(self, RngState rng, cc.RealD center=0.0, cc.RealD sigma=1.0):
        self._sync_psel()
        assert self.psel is not None
        return cc.set_g_rand(self.xx, self.psel.xx, rng.xx, center, sigma)

    def __getnewargs__(self):
        return ()

    def __getstate__(self):
        return [
            self._ctype,
            self[:],
            self.n_points,
            self.multiplicity,
            self.points_dist_type,
            self.psel,
        ]

    def __setstate__(self, state):
        if self.view_count > 0:
            raise ValueError("can't load while being viewed")
        if len(state) == 5:
            data_arr, n_points, multiplicity, points_dist_type, psel = state
            ctype = self._ctype
        else:
            ctype, data_arr, n_points, multiplicity, points_dist_type, psel = state
        ctype = _canonicalize_ctype(ctype)
        if ctype is not self._ctype:
            self._ctype = ctype
        if psel is not None:
            self._init_from_psel(ctype, psel, multiplicity)
        else:
            self._init_from_n_points(ctype, n_points, multiplicity, points_dist_type)
        self[:] = data_arr

    def __len__(self):
        return self.n_points

### -------------------------------------------------------------------

# Imported at the end of the module: ``field_base_utils`` needs the field
# classes defined above, while the classes above call these helpers.
from .field_base_utils import (
        _hidden_field,
        _hidden_selected_field,
        _hidden_selected_points,
        field_check_key,
        )
