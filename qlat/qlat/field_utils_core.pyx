# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_utils_core``
=================================\n
Private Cython leaf for communication plans, expansion/shuffle and FFT
operations over clean field handles.
"""

from qlat_utils.everything cimport Coordinate as CppCoordinate
from qlat_utils.coordinate cimport Coordinate as CoordinatePy, CoordinateD as CoordinateDPy
from qlat_utils.types cimport DataType

from .field_core cimport Field, FieldCore
from .geometry cimport Geometry as GeometryPy

cdef std_vector[Field] _field_vec_from_py(object fields) except *:
    cdef std_vector[Field] vec = std_vector[Field]()
    cdef Py_ssize_t i
    for i in range(len(fields)):
        if not isinstance(fields[i], FieldCore):
            raise TypeError(
                "field_utils_core: expected Field, got "
                f"{type(fields[i]).__name__}"
            )
        vec.push_back(field_handle_copy((<FieldCore>fields[i]).xx))
    return vec

cdef class CommPlanCore:
    """C++-backed communication plan handle."""

    def __cinit__(self, *args, **kwargs):
        pass

    def _init_from_marks(self, object marks):
        cdef FieldCore marks_c
        if not isinstance(marks, FieldCore):
            raise TypeError(
                "CommPlanCore: marks must be a Field, got "
                f"{type(marks).__name__}"
            )
        marks_c = <FieldCore>marks
        if marks_c._get_dtype() is not DataType.Char:
            raise TypeError("CommPlanCore: marks must be a Char Field")
        self.xx = make_comm_plan(marks_c.xx)

    def _copy_core(self):
        cdef CommPlanCore out = CommPlanCore()
        out.xx = self.xx
        return out

    def _adopt_core(self, object other):
        cdef CommPlanCore other_c
        if not isinstance(other, CommPlanCore):
            raise TypeError(
                "CommPlanCore: expected CommPlan, got "
                f"{type(other).__name__}"
            )
        other_c = <CommPlanCore>other
        self.xx = other_c.xx

    def _apply_refresh_expanded_core(self, object field):
        cdef FieldCore field_c
        if not isinstance(field, FieldCore):
            raise TypeError(
                "CommPlanCore: field must be a Field, got "
                f"{type(field).__name__}"
            )
        field_c = <FieldCore>field
        refresh_expanded(field_c.xx, self.xx)

def set_marks_field_all_core(
        object marks, object geo, int multiplicity, object tag):
    cdef FieldCore marks_c
    cdef GeometryPy geo_c
    cdef bytes tag_b
    if not isinstance(marks, FieldCore):
        raise TypeError(
            "set_marks_field_all: marks must be a Field, got "
            f"{type(marks).__name__}"
        )
    if not isinstance(geo, GeometryPy):
        raise TypeError(
            "set_marks_field_all: geo must be a Geometry, got "
            f"{type(geo).__name__}"
        )
    marks_c = <FieldCore>marks
    geo_c = <GeometryPy>geo
    tag_b = str(tag).encode()
    py_set_marks_field_all(
        marks_c.xx, geo_c.xx, <Int>multiplicity, tag_b
    )

def set_phase_field_core(object f, object lmom):
    cdef FieldCore f_c
    cdef CoordinateDPy lmom_c
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"set_phase_field: f must be a Field, got {type(f).__name__}"
        )
    if not isinstance(lmom, CoordinateDPy):
        raise TypeError(
            "set_phase_field: lmom must be a CoordinateD, got "
            f"{type(lmom).__name__}"
        )
    f_c = <FieldCore>f
    lmom_c = <CoordinateDPy>lmom
    py_set_phase_field(f_c.xx, lmom_c.xx)

def refresh_expanded_core(object f):
    cdef FieldCore f_c
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"refresh_expanded: f must be a Field, got {type(f).__name__}"
        )
    f_c = <FieldCore>f
    refresh_expanded(f_c.xx)

def refresh_expanded_1_core(object f):
    cdef FieldCore f_c
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"refresh_expanded_1: f must be a Field, got {type(f).__name__}"
        )
    f_c = <FieldCore>f
    refresh_expanded_1(f_c.xx)

def shift_field_core(object f, object shift, bint is_reflect=False):
    cdef FieldCore f_c
    cdef FieldCore out = FieldCore()
    cdef CoordinatePy shift_c
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"field_shift: f must be a Field, got {type(f).__name__}"
        )
    if shift is None:
        shift_c = CoordinatePy()
    elif isinstance(shift, CoordinatePy):
        shift_c = <CoordinatePy>shift
    else:
        raise TypeError(
            f"field_shift: shift must be a Coordinate or None, got "
            f"{type(shift).__name__}"
        )
    f_c = <FieldCore>f
    out._init_from_geo(f_c._get_dtype(), f_c._get_geo(), f_c._get_multiplicity())
    field_shift(out.xx, f_c.xx, shift_c.xx)
    if is_reflect:
        reflect_field(out.xx)
    return out

def shuffle_field_core(object f, object new_size_node):
    cdef FieldCore f_c
    cdef CoordinatePy nsn_c
    cdef std_vector[Field] fs = std_vector[Field]()
    cdef Py_ssize_t i
    cdef FieldCore item
    cdef list out = []
    cdef object dtype
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"shuffle_field: f must be a Field, got {type(f).__name__}"
        )
    if not isinstance(new_size_node, CoordinatePy):
        raise TypeError(
            "shuffle_field: new_size_node must be a Coordinate, got "
            f"{type(new_size_node).__name__}"
        )
    f_c = <FieldCore>f
    nsn_c = <CoordinatePy>new_size_node
    shuffle_field_vec(fs, f_c.xx, nsn_c.xx)
    dtype = f_c._get_dtype()
    for i in range(fs.size()):
        item = FieldCore()
        item._init_from_geo(dtype, None, 0)
        item.xx = fs[i]
        out.append(item)
    return out

def shuffle_field_back_core(object f, object f_list, object new_size_node):
    cdef FieldCore f_c
    cdef CoordinatePy nsn_c
    cdef std_vector[Field] fs = _field_vec_from_py(f_list)
    if not isinstance(f, FieldCore):
        raise TypeError(
            f"shuffle_field_back: f must be a Field, got {type(f).__name__}"
        )
    if not isinstance(new_size_node, CoordinatePy):
        raise TypeError(
            "shuffle_field_back: new_size_node must be a Coordinate, got "
            f"{type(new_size_node).__name__}"
        )
    f_c = <FieldCore>f
    nsn_c = <CoordinatePy>new_size_node
    shuffle_field_back_vec(f_c.xx, fs, nsn_c.xx)

def fft_core(object fields, object out_fields, object fft_dirs,
             object fft_is_forwards, bint is_normalizing=False):
    cdef std_vector[Field] vec = _field_vec_from_py(fields)
    cdef std_vector[int] dirs = std_vector[int]()
    cdef std_vector[int] forwards = std_vector[int]()
    cdef Py_ssize_t i
    cdef FieldCore out_c
    if len(out_fields) != len(fields):
        raise ValueError("fft_core: output field count mismatch")
    for i in range(len(out_fields)):
        if not isinstance(out_fields[i], FieldCore):
            raise TypeError(
                "fft_core: expected Field output, got "
                f"{type(out_fields[i]).__name__}"
            )
    for i in range(len(fft_dirs)):
        dirs.push_back(int(fft_dirs[i]))
    for i in range(len(fft_is_forwards)):
        forwards.push_back(int(fft_is_forwards[i]))
    py_fft_complex_fields_vec(vec, dirs, forwards, <bool>is_normalizing)
    for i in range(len(fields)):
        out_c = <FieldCore>out_fields[i]
        field_handle_take(out_c.xx, vec[i])

def field_sync_to_acc_core(object field):
    """Copy the Cpu side of a dual-buffer Both field to its Acc side.\n
    Private helper for explicit Python host-write boundaries only; no-op for
    fields that are not dual-buffer Both.  Do not call on arbitrary FFT/
    split/merge inputs (C++ may have fresh Acc and stale Cpu data).
    """
    cdef FieldCore f_c
    if not isinstance(field, FieldCore):
        raise TypeError(
            "field_sync_to_acc_core: expected Field, got "
            f"{type(field).__name__}"
        )
    f_c = <FieldCore>field
    field_handle_sync_to_acc(f_c.xx)
