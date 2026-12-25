"""
Module ``qlat.field``
=====================\n
Public pure-Python lattice field API.  ``Field`` subclasses the private
Cython handle ``FieldCore`` and accepts only the canonical ``DataType``
selector (no FieldType/string/NumPy coercion, no ``.ctype``).\n
Memory-type boundary rule (Python layer)
----------------------------------------
* Every Python host access to a handle's data (``np.asarray(f)``, ``f[:]``,
  ``memoryview(f)``, ``f[idx]``, ...) goes through the buffer protocol.  The
  Cython cores' ``__getbuffer__`` moves ``Acc``/``Comm``/``CommAcc`` storage to
  ``Cpu`` before exposing the host pointer, pins the C++ ``Memory`` view count
  for the lifetime of the buffer (``Both`` keeps its dual storage and is
  synced around the view; ``Uvm``/``Cpu`` are left as-is), and
  ``release_buffer`` releases the pin.  Pure-Python operations that read or
  write data in NumPy are therefore covered here and end in ``Cpu`` (or keep
  ``Both``/``Uvm``, which are already host-accessible).
* A pure-Python operation only needs an explicit ``_set_cpu_core()`` when it
  needs host memory through some path other than the buffer protocol (for
  example a host-only Cython helper).  There is no such path in this module;
  audit any new one before adding host access that bypasses the buffer.
* Direct C++-backed Cython calls (``f.copy()``, ``fft_core(...)``, the
  smear/flow/IO wrappers, ...) are not pure-Python operations: they leave the
  memory type to C++ policy (cheap operations preserve, compute operations may
  return or leave ``Acc``).  Do not insert ``set_mem_type("cpu")`` around them.
* ``LatData`` is host-only: it has no memory-type API and is always ``Cpu``.
* The public ``set_mem_type(str)``/``get_mem_type()`` methods (defined on the
  Cython cores) are the explicit user control; internally only
  ``set_mem_type(MemType::Cpu)`` via ``_set_cpu_core()`` is used.
"""

import os

import numpy as np
from qlat_utils import Coordinate, CoordinateD, DataType, LatData

from .field_core import (
    FieldCore,
    SelectedFieldCore,
    SelectedPointsCore,
)
from .field_selection import (
    FieldSelection,
    PointsSelection,
    get_psel_single,
    get_psel_tslice,
)
from .fields_io_core import ShuffledFieldsReaderCore, ShuffledFieldsWriterCore
from .geometry import Geometry, geo_resize

def _check_field_key(idx):
    """Reject Coordinate keys and return the NumPy index for a field view."""
    if isinstance(idx, (Coordinate, CoordinateD)):
        raise TypeError(
            f"field indices are flat local site indices, not {type(idx).__name__}"
            "; use geo.index_from_coordinate(xl) to convert a local coordinate "
            "to a flat local index"
        )
    if isinstance(idx, (tuple, list)):
        for key in idx:
            if isinstance(key, (Coordinate, CoordinateD)):
                raise TypeError(
                    "field indices are flat local site indices; a tuple "
                    "containing a Coordinate would be interpreted by NumPy as "
                    "a fancy index over the site axis. Use "
                    "geo.index_from_coordinate(xl) to convert a local coordinate "
                    "to a flat local index"
                )
    return idx

def _normalize_new_size_node(value):
    if value is None:
        return None
    if isinstance(value, Coordinate):
        return value
    if isinstance(value, (list, tuple, np.ndarray)):
        if len(value) != 4:
            raise ValueError("new_size_node must have four components")
        return Coordinate([int(x) for x in value])
    raise TypeError(
        "new_size_node must be a Coordinate, four-element sequence or None, got "
        f"{type(value).__name__}"
    )

def _validate_io_precision_endian(precision, endian):
    if precision is not None and precision not in ("double", "float"):
        raise ValueError("precision must be None, 'double' or 'float'")
    if not isinstance(endian, str) or endian not in (
        "auto",
        "native",
        "little",
        "big",
    ):
        raise ValueError("endian must be one of auto/native/little/big")

def _local_path(target):
    if not isinstance(target, (str, bytes, os.PathLike)):
        return None
    path = os.fspath(target)
    if isinstance(path, bytes):
        path = os.fsdecode(path)
    return path

def _field_save_impl(
    obj, target, field_name, precision, endian, new_size_node, skip_if_exists
):
    _validate_io_precision_endian(precision, endian)
    if not isinstance(skip_if_exists, bool):
        raise TypeError("skip_if_exists must be a bool")
    nsn = _normalize_new_size_node(new_size_node)
    if isinstance(target, ShuffledFieldsWriterCore):
        if nsn is not None:
            raise ValueError("new_size_node is only valid for local targets")
        if field_name is None:
            raise ValueError("field_name is required for archive targets")
        return obj._save_archive_core(
            target, field_name, precision, endian, skip_if_exists
        )
    path = _local_path(target)
    if path is not None:
        if field_name is not None:
            raise ValueError("field_name is only valid for archive targets")
        if skip_if_exists:
            raise ValueError("skip_if_exists is only valid for archive targets")
        return obj._save_local_core(path, precision, endian, nsn)
    raise TypeError(
        "save target must be a path or ShuffledFieldsWriter, got "
        f"{type(target).__name__}"
    )

def _field_load_impl(obj, source, field_name, precision, endian, new_size_node):
    _validate_io_precision_endian(precision, endian)
    nsn = _normalize_new_size_node(new_size_node)
    if isinstance(source, ShuffledFieldsReaderCore):
        if nsn is not None:
            raise ValueError("new_size_node is only valid for local sources")
        if field_name is None:
            raise ValueError("field_name is required for archive sources")
        return obj._load_archive_core(source, field_name, precision, endian)
    path = _local_path(source)
    if path is not None:
        if field_name is not None:
            raise ValueError("field_name is only valid for archive sources")
        return obj._load_local_core(path, precision, endian, nsn)
    raise TypeError(
        "load source must be a path or ShuffledFieldsReader, got "
        f"{type(source).__name__}"
    )

def _unpickle_field_obj(cls, dtype, geo, multiplicity, data_arr):
    try:
        obj = cls(dtype, geo, multiplicity)
    except TypeError:
        obj = cls(geo, multiplicity)
    obj[:] = data_arr
    return obj

def _unpickle_selected_field_obj(cls, dtype, fsel, multiplicity, data_arr):
    try:
        obj = cls(dtype, fsel, multiplicity)
    except TypeError:
        obj = cls(fsel, multiplicity)
    obj[:] = data_arr
    return obj

def _unpickle_selected_points_obj(
    cls, dtype, psel, multiplicity, points_dist_type, data_arr
):
    try:
        obj = cls(dtype, psel, multiplicity)
    except TypeError:
        obj = cls(psel, multiplicity)
    if psel is None and points_dist_type is not None:
        obj.points_dist_type = points_dist_type
    obj[:] = data_arr
    return obj

class LatDim:
    """One named dimension of a LatData object."""

    __slots__ = ("indices", "name", "size")

    def __init__(self, name, size, indices=None):
        self.name = str(name)
        self.size = int(size)
        self.indices = [str(x) for x in indices] if indices else []

    def __repr__(self):
        return f"LatDim({self.name!r}, {self.size}, {self.indices!r})"

    def __eq__(self, other):
        if not isinstance(other, LatDim):
            return NotImplemented
        return (
            self.name == other.name
            and self.size == other.size
            and self.indices == other.indices
        )

    def __hash__(self):
        return hash((self.name, self.size, tuple(self.indices)))

def lat_dim_number(name, start, end, inc=1):
    """Return a LatDim with numeric labels (mirrors qlat::lat_dim_number)."""
    start = int(start)
    end = int(end)
    inc = int(inc)
    if start == 0 and inc == 1:
        return LatDim(name, end + 1, [])
    labels = []
    i = start
    while i <= end:
        labels.append(str(i))
        i += inc
    return LatDim(name, len(labels), labels)

def get_dtype(value):
    """Resolve a DataType, canonical name or NumPy leaf dtype to DataType."""
    if isinstance(value, DataType):
        return value
    if isinstance(value, str):
        return DataType.from_str(value)
    return DataType.from_numpy(value)

def save_lat_data(path, ld):
    """Save a LatData to ``path`` and return the byte length."""
    if not isinstance(ld, LatData):
        raise TypeError("save_lat_data: expected a LatData object")
    return ld.save(path)

def _wrap_core(core, cls):
    out = cls.__new__(cls)
    out._adopt_core(core)
    return out

def _wrap_fsel_core(core):
    out = FieldSelection.__new__(FieldSelection)
    out._adopt_core(core)
    return out

def _wrap_psel_core(core):
    out = PointsSelection.__new__(PointsSelection)
    out._adopt_core(core)
    return out

class Field(FieldCore):
    """Type-erased lattice field on every site of a Geometry.\n
    Parameters
    ----------
    dtype : DataType
        Canonical element/data type, e.g. ``DataType.RealD``.
    geo : Geometry, optional
        Geometry defining the local lattice; if omitted the field is
        uninitialized until a later operation initializes it.
    multiplicity : int, optional
        Number of elements per site (default 0).
    """

    def __init__(self, dtype, geo=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"Field: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if geo is not None and not isinstance(geo, Geometry):
            raise TypeError(
                f"Field: geo must be a Geometry or None, got {type(geo).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"Field: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("Field: multiplicity must be non-negative")
        self._init_from_geo(dtype, geo, multiplicity)

    @property
    def dtype(self):
        """Return the field's DataType."""
        return self._get_dtype()

    @property
    def geo(self):
        """Return the Geometry of this field."""
        return self._get_geo()

    @property
    def total_site(self):
        """Return the total lattice size as a Coordinate."""
        return self.geo.total_site

    @property
    def multiplicity(self):
        """Return the number of elements per site."""
        return self._get_multiplicity()

    @property
    def n_sites(self):
        """Return the number of local sites."""
        return self._get_n_sites()

    @property
    def sizeof_m(self):
        """Return the byte size of one element."""
        return self._get_sizeof_m()

    @property
    def local_volume(self):
        geo = self.geo
        return int(geo.local_volume) if geo is not None else 0

    @property
    def initialized(self):
        return self._is_initialized()

    def is_initialized(self):
        return self._is_initialized()

    def init_from_geo(self, geo, multiplicity=0):
        if geo is not None and not isinstance(geo, Geometry):
            raise TypeError(
                f"Field: geo must be a Geometry or None, got {type(geo).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"Field: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("Field: multiplicity must be non-negative")
        self._init_from_geo(self.dtype, geo, multiplicity)
        return self

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def __getitem__(self, idx):
        arr = np.asarray(self)
        return arr[_check_field_key(idx)]

    def __setitem__(self, idx, val):
        arr = np.asarray(self)
        arr[_check_field_key(idx)] = val

    def set_zero(self):
        """Set every element of the field to zero (in place)."""
        self._set_zero_core()

    def copy(self):
        """Return an independent deep copy of this field."""
        return _wrap_core(self._copy_core(), type(self))

    def zeros_like(self):
        """Return a fresh zeroed field with the same geometry and multiplicity."""
        return _wrap_core(self._zeros_like_core(), type(self))

    def reinterpret(self, dtype):
        """Return a new independent field with the same bytes viewed as dtype."""
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"Field.reinterpret: dtype must be a DataType, got {type(dtype).__name__}"
            )
        return _wrap_core(self._reinterpret_core(dtype), Field)

    def astype(self, dtype):
        """Return a new independent field numerically converted to dtype."""
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"Field.astype: dtype must be a DataType, got {type(dtype).__name__}"
            )
        return _wrap_core(self._astype_core(dtype), Field)

    def assign(self, other):
        """Assign another field into this field in place; returns None."""
        if not isinstance(other, (FieldCore, SelectedFieldCore, SelectedPointsCore)):
            raise TypeError(
                f"Field.assign: expected a field, got {type(other).__name__}"
            )
        if (
            self.view_count > 0
            and not self._is_initialized()
            and other._is_initialized()
        ):
            raise BufferError(
                "Field.assign: cannot initialize or replace payload while a "
                "buffer view is active"
            )
        self._assign_core(other)

    def sqrt(self):
        """Return a new RealD field with elementwise square roots."""
        return _wrap_core(self._sqrt_core(), Field)

    def qnorm(self):
        from .mpi_utils import glb_sum
        #
        arr = np.asarray(self)
        if np.iscomplexobj(arr):
            local = float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        else:
            local = float(np.sum(arr.astype(np.float64) ** 2))
        return glb_sum(local)

    def crc32(self):
        """Return the decomposition-independent CRC32 checksum."""
        return self._crc32_core()

    def __reduce__(self):
        return (
            _unpickle_field_obj,
            (
                type(self),
                self.dtype,
                self.geo,
                self.multiplicity,
                np.array(self, copy=True),
            ),
        )

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        from .mpi_utils import glb_sum
        #
        view_dtype = self._data_sig_view_dtype_core()
        v = self.reinterpret(view_dtype)
        weights = Field(DataType.RealD, self.geo, v.multiplicity)
        weights.set_rand(rng, 1.0, -1.0)
        arr = np.asarray(v)
        warr = np.asarray(weights)
        sig = np.sum(arr * warr)
        return glb_sum(sig)

    def set_unit(self, coef=1.0):
        """Set every element to the scalar coef (default complex unit)."""
        self._set_unit_core(coef)

    def set_rand(self, rng, upper=1.0, lower=0.0):
        """Fill uniformly from [lower, upper) using rng."""
        self._set_rand_core(rng, float(upper), float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        """Fill with Gaussian random values using rng."""
        self._set_rand_g_core(rng, float(center), float(sigma))

    def qnorm_field(self):
        """Return the per-site RealD field of squared element norms."""
        return _wrap_core(self._qnorm_field_core(), Field)

    def _glb_result(self, psel, kind, t_dir=3):
        core = self._glb_sum_core(psel, kind, int(t_dir))
        return _wrap_core(core, SelectedPoints)

    def glb_sum(self):
        """Return a one-point SelectedPoints with the global sum."""
        psel = get_psel_single(self.total_site)
        return self._glb_result(psel, "sum")

    def glb_sum_tslice(self, *, t_dir=3):
        """Return the time-slice global sums as SelectedPoints."""
        psel = get_psel_tslice(self.total_site, t_dir=int(t_dir))
        return self._glb_result(psel, "sum_tslice", int(t_dir))

    def glb_max(self):
        psel = get_psel_single(self.total_site)
        return self._glb_result(psel, "max")

    def glb_min(self):
        psel = get_psel_single(self.total_site)
        return self._glb_result(psel, "min")

    def shift(self, shift=None, is_reflect=False):
        """Return a new field shifted by the Coordinate shift."""
        if shift is not None and not isinstance(shift, (Coordinate, CoordinateD)):
            raise TypeError(
                f"Field.shift: shift must be a Coordinate or None, got "
                f"{type(shift).__name__}"
            )
        if isinstance(shift, CoordinateD):
            raise TypeError("Field.shift: shift must be a Coordinate")
        return _wrap_core(self._shift_core(shift, bool(is_reflect)), type(self))

    def expanded(self, left, right):
        """Return a halo-expanded copy with left/right expansion."""
        geo_e = geo_resize(self.geo, left, right)
        try:
            out = type(self)(self.dtype, geo_e, self.multiplicity)
        except TypeError:
            out = type(self)(geo_e)
        out.assign(self)
        return out

    def refresh_expanded(self, comm_plan=None):
        """Refresh the halo of an expanded field in place."""
        if comm_plan is None:
            self._refresh_expanded_core()
            return
        from .field_utils_core import CommPlanCore
        #
        if not isinstance(comm_plan, CommPlanCore):
            raise TypeError(
                "Field.refresh_expanded: comm_plan must be a CommPlan or None, "
                f"got {type(comm_plan).__name__}"
            )
        comm_plan._apply_refresh_expanded_core(self)

    def refresh_expanded_1(self):
        """Refresh one layer of the expanded field in place."""
        self._refresh_expanded_1_core()

    def get_xg(self, xg, m=None):
        """Return SelectedPoints at global coordinates xg (all or component m)."""
        psel = PointsSelection(self.total_site, xg)
        mult = self.multiplicity if m is None else 1
        sp = SelectedPoints(self.dtype, psel, mult)
        sp._set_from_field_core(self, psel, m)
        return sp

    def set_xg(self, xg, value, m=None):
        """Scatter value into this field at global coordinates xg."""
        psel = PointsSelection(self.total_site, xg)
        mult = self.multiplicity if m is None else 1
        sp = SelectedPoints(self.dtype, psel, mult)
        np.asarray(sp).ravel()[:] = np.asarray(value).ravel()
        self._set_field_selected_core(sp, psel, m)

    def _require_field_arg(self, other, name, dtype):
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"Field.{name}: expected a Field, got {type(other).__name__}"
            )
        if other.dtype is not dtype:
            raise TypeError(
                f"Field.{name}: expected {dtype.to_str()} Field, got "
                f"{other.dtype.to_str()}"
            )

    def _require_dtype(self, name, dtype):
        if self.dtype is not dtype:
            raise TypeError(
                f"Field.{name}: expected {dtype.to_str()} Field, got "
                f"{self.dtype.to_str()}"
            )

    def assign_real_part(self, cf):
        """In-place replace this RealD field with the real parts of cf."""
        self._require_dtype("assign_real_part", DataType.RealD)
        self._require_field_arg(cf, "assign_real_part", DataType.ComplexD)
        self._set_double_from_complex_core(cf)

    def assign_complex_from_real(self, sf):
        """In-place convert sf into this ComplexD field (zero imaginary part)."""
        self._require_dtype("assign_complex_from_real", DataType.ComplexD)
        self._require_field_arg(sf, "assign_complex_from_real", DataType.RealD)
        self._set_complex_from_double_core(sf)

    def assign_abs(self, cf):
        """In-place replace this RealD field with elementwise abs of cf."""
        self._require_dtype("assign_abs", DataType.RealD)
        self._require_field_arg(cf, "assign_abs", DataType.ComplexD)
        self._set_abs_from_complex_core(cf)

    def assign_ratio(self, sf1, sf2):
        """In-place replace this RealD field with sf1 / sf2 elementwise."""
        self._require_dtype("assign_ratio", DataType.RealD)
        self._require_field_arg(sf1, "assign_ratio", DataType.RealD)
        self._require_field_arg(sf2, "assign_ratio", DataType.RealD)
        self._set_ratio_double_core(sf1, sf2)

    def assign_less_than(self, field, sf2):
        """In-place write 1.0 where field < sf2 and 0.0 elsewhere."""
        self._require_dtype("assign_less_than", DataType.RealD)
        self._require_field_arg(field, "assign_less_than", DataType.RealD)
        self._require_field_arg(sf2, "assign_less_than", DataType.RealD)
        self._assign_less_than_core(field, sf2)

    def reciprocal(self):
        """In-place elementwise 1 / element for this RealD field."""
        self._require_dtype("reciprocal", DataType.RealD)
        self._invert_double_core()

    def multiply(self, factor):
        """In-place elementwise product with another RealD Field."""
        self._require_dtype("multiply", DataType.RealD)
        self._require_field_arg(factor, "multiply", DataType.RealD)
        self._multiply_double_core(factor)

    def __imul__(self, factor):
        if isinstance(factor, (int, float)):
            self._imul_double_core(float(factor))
        elif isinstance(factor, complex):
            if self.dtype in (DataType.ComplexD, DataType.ComplexF):
                self._imul_complex_core(factor)
            elif factor.imag == 0.0:
                self._imul_double_core(float(factor.real))
            else:
                raise ValueError(
                    f"Field.__imul__: cannot multiply {self.dtype.to_str()} "
                    f"by complex factor {factor}"
                )
        elif isinstance(factor, FieldCore):
            if factor.dtype is not DataType.RealD:
                if factor.dtype not in (DataType.ComplexD, DataType.ComplexF):
                    raise TypeError(
                        "Field.__imul__: field factor must be RealD or ComplexD"
                    )
            if factor.dtype in (DataType.ComplexD, DataType.ComplexF):
                self._imul_complex_field_core(factor)
            else:
                self._imul_real_field_core(factor)
        else:
            raise TypeError(
                f"Field.__imul__: unsupported factor type {type(factor).__name__}"
            )
        return self

    def __iadd__(self, other):
        if isinstance(other, FieldCore):
            self._iadd_core(other)
        elif isinstance(other, SelectedFieldCore):
            self._acc_selected_field_core(other)
        elif isinstance(other, SelectedPointsCore):
            self._acc_selected_points_core(other)
        else:
            raise TypeError(
                f"Field.__iadd__: unsupported operand {type(other).__name__}"
            )
        return self

    def __isub__(self, other):
        if isinstance(other, FieldCore):
            self._isub_core(other)
        elif isinstance(other, (SelectedFieldCore, SelectedPointsCore)):
            tmp = other.copy()
            tmp *= -1.0
            if isinstance(tmp, SelectedFieldCore):
                self._acc_selected_field_core(tmp)
            else:
                self._acc_selected_points_core(tmp)
        else:
            raise TypeError(
                f"Field.__isub__: unsupported operand {type(other).__name__}"
            )
        return self

    def save(
        self,
        target,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
        skip_if_exists=False,
    ):
        return _field_save_impl(
            self,
            target,
            field_name,
            precision,
            endian,
            new_size_node,
            skip_if_exists,
        )

    def load(
        self,
        source,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
    ):
        return _field_load_impl(
            self, source, field_name, precision, endian, new_size_node
        )

class SelectedField(SelectedFieldCore):
    """Type-erased selected lattice field.\n
    ``SelectedField(dtype, fsel=None, multiplicity=0)``; a positive
    multiplicity allocates storage on the selected sites while multiplicity
    zero leaves the field uninitialized with the selection attached.
    """

    def __init__(self, dtype, fsel=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedField: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if fsel is not None and not isinstance(fsel, FieldSelection):
            raise TypeError(
                "SelectedField: fsel must be a FieldSelection or None, got "
                f"{type(fsel).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                "SelectedField: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedField: multiplicity must be non-negative")
        self._init_from_fsel(dtype, fsel, multiplicity)

    @property
    def dtype(self):
        return self._get_dtype()

    @property
    def geo(self):
        return self._get_geo()

    @property
    def total_site(self):
        return self.geo.total_site

    @property
    def multiplicity(self):
        return self._get_multiplicity()

    @property
    def n_elems(self):
        return self._get_n_elems()

    @property
    def n_sites(self):
        return self._get_n_sites()

    @property
    def sizeof_m(self):
        return self._get_sizeof_m()

    @property
    def initialized(self):
        return self._is_initialized()

    @property
    def fsel(self):
        return _wrap_fsel_core(self._get_fsel_core())

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def __getitem__(self, idx):
        arr = np.asarray(self)
        return arr[_check_field_key(idx)]

    def __setitem__(self, idx, val):
        arr = np.asarray(self)
        arr[_check_field_key(idx)] = val

    def set_zero(self):
        self._set_zero_core()

    def copy(self):
        return _wrap_core(self._copy_core(), type(self))

    def zeros_like(self):
        return _wrap_core(self._zeros_like_core(), type(self))

    def reinterpret(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedField.reinterpret: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _wrap_core(self._reinterpret_core(dtype), SelectedField)

    def astype(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedField.astype: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _wrap_core(self._astype_core(dtype), SelectedField)

    def assign(self, other):
        if not isinstance(other, (FieldCore, SelectedFieldCore, SelectedPointsCore)):
            raise TypeError(
                f"SelectedField.assign: expected a field, got {type(other).__name__}"
            )
        if (
            self.view_count > 0
            and not self._is_initialized()
            and other._is_initialized()
        ):
            raise BufferError(
                "SelectedField.assign: cannot initialize or replace payload "
                "while a buffer view is active"
            )
        if not self._is_initialized() and other._is_initialized():
            fsel = self._get_fsel_core()
            if fsel is not None and fsel._get_n_elems() > 0:
                self._init_from_fsel(self.dtype, fsel, other.multiplicity)
        self._assign_core(other)

    def sqrt(self):
        return _wrap_core(self._sqrt_core(), SelectedField)

    def set_rand(self, rng, upper=1.0, lower=0.0):
        self._set_rand_core(rng, float(upper), float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        self._set_rand_g_core(rng, float(center), float(sigma))

    def qnorm_field(self):
        return _wrap_core(self._qnorm_field_core(), SelectedField)

    def glb_sum_tslice(self, *, t_dir=3):
        psel = get_psel_tslice(self.total_site, t_dir=int(t_dir))
        return _wrap_core(self._glb_sum_tslice_core(psel, int(t_dir)), SelectedPoints)

    def shift(self, shift=None, is_reflect=False):
        """Return a new shifted SelectedField (selection shifted too)."""
        if shift is not None and not isinstance(shift, (Coordinate, CoordinateD)):
            raise TypeError(
                f"SelectedField.shift: shift must be a Coordinate or None, got "
                f"{type(shift).__name__}"
            )
        if isinstance(shift, CoordinateD):
            raise TypeError("SelectedField.shift: shift must be a Coordinate")
        return _wrap_core(self._shift_core(shift, bool(is_reflect)), type(self))

    def __iadd__(self, other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                f"SelectedField.__iadd__: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        self._iadd_core(other)
        return self

    def __isub__(self, other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                f"SelectedField.__isub__: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        self._isub_core(other)
        return self

    def __imul__(self, factor):
        if isinstance(factor, (int, float)):
            self._imul_double_core(float(factor))
        else:
            raise TypeError(
                f"SelectedField.__imul__: expected int or float, got "
                f"{type(factor).__name__}"
            )
        return self

    def qnorm(self):
        from .mpi_utils import glb_sum
        #
        arr = np.asarray(self)
        if np.iscomplexobj(arr):
            local = float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        else:
            local = float(np.sum(arr.astype(np.float64) ** 2))
        return glb_sum(local)

    def crc32(self):
        """Return the CRC32 checksum of the selected-field payload."""
        return self._crc32_core()

    def __reduce__(self):
        return (
            _unpickle_selected_field_obj,
            (
                type(self),
                self.dtype,
                self.fsel,
                self.multiplicity,
                np.array(self, copy=True),
            ),
        )

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        from .mpi_utils import glb_sum
        #
        view_dtype = self._data_sig_view_dtype_core()
        v = self.reinterpret(view_dtype)
        weights = SelectedField(DataType.RealD, v.fsel, v.multiplicity)
        weights.set_rand(rng, 1.0, -1.0)
        arr = np.asarray(v)
        warr = np.asarray(weights)
        sig = np.sum(arr * warr)
        return glb_sum(sig)

    def save(
        self,
        target,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
        skip_if_exists=False,
    ):
        return _field_save_impl(
            self,
            target,
            field_name,
            precision,
            endian,
            new_size_node,
            skip_if_exists,
        )

    def load(
        self,
        source,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
    ):
        return _field_load_impl(
            self, source, field_name, precision, endian, new_size_node
        )

class SelectedPoints(SelectedPointsCore):
    """Type-erased field on the selected points.\n
    ``SelectedPoints(dtype, psel=None, multiplicity=0)``; a positive
    multiplicity allocates storage on the selected points while multiplicity
    zero leaves the field uninitialized with the selection attached.
    """

    def __init__(self, dtype, psel=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedPoints: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if psel is not None and not isinstance(psel, PointsSelection):
            raise TypeError(
                "SelectedPoints: psel must be a PointsSelection or None, got "
                f"{type(psel).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                "SelectedPoints: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedPoints: multiplicity must be non-negative")
        self._init_from_psel(dtype, psel, multiplicity)

    @property
    def dtype(self):
        return self._get_dtype()

    @property
    def geo(self):
        return self._get_geo()

    @property
    def total_site(self):
        return self.geo.total_site

    @property
    def multiplicity(self):
        return self._get_multiplicity()

    @property
    def n_points(self):
        return self._get_n_points()

    @property
    def n_sites(self):
        return self._get_n_sites()

    @property
    def sizeof_m(self):
        return self._get_sizeof_m()

    @property
    def psel(self):
        return _wrap_psel_core(self._get_psel_core())

    @property
    def points_dist_type(self):
        return self._get_points_dist_type()

    @points_dist_type.setter
    def points_dist_type(self, value):
        if not isinstance(value, str):
            raise TypeError("SelectedPoints: points_dist_type must be a str")
        self._set_points_dist_type(value)

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def __getitem__(self, idx):
        arr = np.asarray(self)
        return arr[_check_field_key(idx)]

    def __setitem__(self, idx, val):
        arr = np.asarray(self)
        arr[_check_field_key(idx)] = val

    def set_zero(self):
        self._set_zero_core()

    def copy(self):
        return _wrap_core(self._copy_core(), type(self))

    def zeros_like(self):
        return _wrap_core(self._zeros_like_core(), type(self))

    def reinterpret(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedPoints.reinterpret: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _wrap_core(self._reinterpret_core(dtype), SelectedPoints)

    def astype(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedPoints.astype: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _wrap_core(self._astype_core(dtype), SelectedPoints)

    def assign(self, other):
        if not isinstance(other, (FieldCore, SelectedFieldCore, SelectedPointsCore)):
            raise TypeError(
                f"SelectedPoints.assign: expected a field, got {type(other).__name__}"
            )
        if (
            self.view_count > 0
            and not self._is_initialized()
            and other._is_initialized()
        ):
            raise BufferError(
                "SelectedPoints.assign: cannot initialize or replace payload "
                "while a buffer view is active"
            )
        if not self._is_initialized() and other._is_initialized():
            psel = self._get_psel_core()
            if psel is not None and psel._get_n_points() > 0:
                self._init_from_psel(self.dtype, psel, other.multiplicity)
        self._assign_core(other)

    def sqrt(self):
        return _wrap_core(self._sqrt_core(), SelectedPoints)

    def set_rand(self, rng, upper=1.0, lower=0.0):
        self._set_rand_core(rng, float(upper), float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        self._set_rand_g_core(rng, float(center), float(sigma))

    def qnorm_field(self):
        return _wrap_core(self._qnorm_field_core(), SelectedPoints)

    def __iadd__(self, other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                f"SelectedPoints.__iadd__: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        self._iadd_core(other)
        return self

    def __isub__(self, other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                f"SelectedPoints.__isub__: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        self._isub_core(other)
        return self

    def __imul__(self, factor):
        if isinstance(factor, (int, float)):
            self._imul_double_core(float(factor))
        elif isinstance(factor, complex):
            self._imul_complex_core(factor)
        else:
            raise TypeError(
                f"SelectedPoints.__imul__: expected int, float, or complex, got "
                f"{type(factor).__name__}"
            )
        return self

    def qnorm(self):
        arr = np.asarray(self)
        if np.iscomplexobj(arr):
            return float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        return float(np.sum(arr.astype(np.float64) ** 2))

    def crc32(self):
        """Return the CRC32 checksum of the selected-points payload."""
        return self._crc32_core()

    def __reduce__(self):
        return (
            _unpickle_selected_points_obj,
            (
                type(self),
                self.dtype,
                self.psel,
                self.multiplicity,
                self.points_dist_type,
                np.array(self, copy=True),
            ),
        )

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        from .mpi_utils import glb_sum
        #
        view_dtype = self._data_sig_view_dtype_core()
        v = self.reinterpret(view_dtype)
        weights = SelectedPoints(DataType.RealD, v.psel, v.multiplicity)
        weights.set_rand(rng, 1.0, -1.0)
        arr = np.asarray(v)
        warr = np.asarray(weights)
        sig = glb_sum(np.sum(arr * warr))
        if self.points_dist_type == "g":
            sig = sig / self.geo.num_node
        return sig

    def save(self, path, is_sync_node=True):
        self._save_core(path, bool(is_sync_node))

    def _capture_load_psel(self):
        psel = self._get_psel_core()
        if psel._get_n_points() > 0:
            return psel, self.points_dist_type
        return None

    def _restore_load_psel(self, saved):
        if saved is None:
            return
        psel, points_dist_type = saved
        if self._get_n_points() != psel._get_n_points():
            raise ValueError(
                "SelectedPoints: loaded point count does not match existing "
                "points selection"
            )
        self._share_psel_core(psel)
        if self.points_dist_type != points_dist_type:
            self.points_dist_type = points_dist_type

    def load(self, path, is_sync_node=True):
        saved = self._capture_load_psel()
        self._load_core(path, bool(is_sync_node))
        self._restore_load_psel(saved)

    def to_bytes(self, is_sync_node=True):
        return self._to_bytes_core(bool(is_sync_node))

    def from_bytes(self, content, is_sync_node=True):
        if not isinstance(content, bytes):
            raise TypeError(
                "SelectedPoints.from_bytes: content must be bytes, got "
                f"{type(content).__name__}"
            )
        saved = self._capture_load_psel()
        self._from_bytes_core(content, bool(is_sync_node))
        self._restore_load_psel(saved)

    def bcast(self, root=0):
        """Broadcast selected points and their selection from ``root``."""
        from qlat_utils import get_id_node, get_num_node
        #
        if not isinstance(root, int) or isinstance(root, bool):
            raise TypeError("SelectedPoints.bcast: root must be an int")
        if get_num_node() == 1:
            return self
        if get_id_node() == root:
            ld = self.to_lat_data()
        else:
            ld = LatData()
        ld.bcast(root)
        saved_psel = self._get_psel_core()._copy_core()
        self._from_lat_data_core(ld)
        psel = saved_psel
        if not psel._is_initialized():
            psel = PointsSelection()
        psel._bcast_core(root)
        if psel._get_n_points() == 0:
            self._share_psel_core(PointsSelection())
        else:
            self._share_psel_core(psel)
        return self

    def to_lat_data(self):
        ld = LatData()
        self._to_lat_data_core(ld)
        return ld

    def from_lat_data(self, ld):
        if not isinstance(ld, LatData):
            raise TypeError(
                "SelectedPoints.from_lat_data: ld must be a LatData, got "
                f"{type(ld).__name__}"
            )
        saved = self._capture_load_psel()
        self._from_lat_data_core(ld)
        self._restore_load_psel(saved)

def merge_fields(f, fs):
    """Merge a non-empty list of same-dtype fields into f in place."""
    if not isinstance(f, FieldCore):
        raise TypeError(f"merge_fields: f must be a Field, got {type(f).__name__}")
    fs = list(fs)
    if not fs:
        raise ValueError("merge_fields: fs must be non-empty")
    for i, item in enumerate(fs):
        if not isinstance(item, FieldCore):
            raise TypeError(
                f"merge_fields: fs[{i}] must be a Field, got {type(item).__name__}"
            )
        if item.dtype is not f.dtype:
            raise TypeError(
                "merge_fields: fields must have the same dtype, got "
                f"{f.dtype.to_str()} and {item.dtype.to_str()}"
            )
    from . import leaf_ops_core
    #
    leaf_ops_core.merge_fields_core(f, fs)

def merge_fields_ms(f, fms):
    """Merge components (field, multiplicity-index) into f in place."""
    if not isinstance(f, FieldCore):
        raise TypeError(f"merge_fields_ms: f must be a Field, got {type(f).__name__}")
    fms = list(fms)
    if not fms:
        raise ValueError("merge_fields_ms: fms must be non-empty")
    for m, item in enumerate(fms):
        if (
            not isinstance(item, (tuple, list))
            or len(item) != 2
            or not isinstance(item[0], FieldCore)
            or not isinstance(item[1], int)
        ):
            raise TypeError(f"merge_fields_ms: fms[{m}] must be a (Field, int) pair")
        if item[0].dtype is not f.dtype:
            raise TypeError("merge_fields_ms: fields must have the same dtype")
    from . import leaf_ops_core
    #
    leaf_ops_core.merge_fields_ms_core(f, fms)

def mk_merged_fields_ms(fms):
    """Return a new Field with multiplicity len(fms) merged from fms."""
    fms = list(fms)
    if not fms:
        raise ValueError("mk_merged_fields_ms: fms must be non-empty")
    for m, item in enumerate(fms):
        if (
            not isinstance(item, (tuple, list))
            or len(item) != 2
            or not isinstance(item[0], FieldCore)
            or not isinstance(item[1], int)
        ):
            raise TypeError(
                f"mk_merged_fields_ms: fms[{m}] must be a (Field, int) pair"
            )
    dtype = fms[0][0].dtype
    geo = fms[0][0].geo
    for item in fms:
        if item[0].dtype is not dtype:
            raise TypeError("mk_merged_fields_ms: fields must have the same dtype")
    f = Field(dtype, geo, len(fms))
    merge_fields_ms(f, fms)
    return f

def split_fields(fs, f):
    """Split f into the preallocated list fs of same-dtype Fields."""
    if not isinstance(f, FieldCore):
        raise TypeError(f"split_fields: f must be a Field, got {type(f).__name__}")
    if not isinstance(fs, list):
        raise TypeError("split_fields: fs must be a list")
    if not fs:
        raise ValueError("split_fields: fs must be non-empty")
    for i, item in enumerate(fs):
        if not isinstance(item, FieldCore):
            raise TypeError(
                f"split_fields: fs[{i}] must be a Field, got {type(item).__name__}"
            )
        if item.dtype is not f.dtype:
            raise TypeError("split_fields: fields must have the same dtype")
    from . import leaf_ops_core
    #
    leaf_ops_core.split_fields_core(fs, f)

def mk_xg_field(geo):
    """Return a Coordinate field whose elements are the global coordinates."""
    if not isinstance(geo, Geometry):
        raise TypeError(
            f"mk_xg_field: geo must be a Geometry, got {type(geo).__name__}"
        )
    f = Field(DataType.Coordinate, geo, 1)
    arr = np.asarray(f)
    lv = int(geo.local_volume)
    for li in range(lv):
        xg = geo.g_coordinate_from_index(li)
        arr[li, ...] = xg.to_list()
    return f
