# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_utils``
============================\n
Field utility functions: communication plans, coordinate shifting, and
field shuffling.  The pure-Python helpers (field expansion, halo refresh,
FFT, norms, and element-wise square root) live in
``qlat.field_utils_utils``.\n
Documentation: ``docs/qlat/qlat_field_utils.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .geometry cimport Geometry
from .field_base cimport FieldBase, SelectedFieldBase, SelectedPointsBase
from .field_types cimport Field

import numpy as np

class q:
    from qlat_utils import (
        timer,
    )

cdef class CommMarks(Field):
    """
    Char field used to mark fields for expansion/communication plans.
    """

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeChar:
            raise ValueError(f"CommMarks: dtype must be ElemTypeChar, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"CommMarks: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 0
        super().__init__(dtype=ElemTypeChar, geo=geo, multiplicity=multiplicity)

###

cdef class CommPlan:

    def __imatmul__(self, CommPlan v1):
        self.xx = v1.xx
        return self

    def copy(self, is_copying_data=True):
        x = type(self)()
        if is_copying_data:
            x @= self
        return x

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

###

def make_field_expand_comm_plan(FieldBase comm_marks):
    """
    comm_marks is a Char Field (e.g. ``CommMarks`` or
    ``Field(dtype=ElemTypeChar, ...)``).
    """
    cdef CommPlan cp = CommPlan()
    cp.xx = cc.py_make_comm_plan(comm_marks.xx)
    return cp

def set_marks_field_all(FieldBase comm_marks, Geometry geo, int multiplicity,
                        tag):
    """
    Set the standard expansion marks for ``comm_marks``.
    """
    cdef bytes tag_b = as_bytes(tag)
    cc.py_set_marks_field_all(comm_marks.xx, geo.xx, multiplicity, tag_b)

def mk_phase_field(Geometry geo, lmom):
    """
    lmom is in lattice momentum unit
    exp(i * 2*pi/L * lmom \cdot xg )
    """
    cdef CoordinateD lmom_d = CoordinateD(lmom)
    cdef Field f = Field(dtype=ElemTypeComplexD, geo=geo, multiplicity=1)
    cc.py_set_phase_field(f.xx, lmom_d.xx)
    return f

@q.timer
def sqrt_selected_points_real_d(SelectedPointsBase f):
    if f.ctype is not ElemTypeRealD:
        raise TypeError(f"sqrt_selected_points_real_d: expected RealD SelectedPoints, got {f.ctype}")
    cdef SelectedPointsBase f_ret = <SelectedPointsBase>f.copy(is_copying_data=False)
    cc.set_sqrt_field(f_ret.xx, f.xx)
    return f_ret

@q.timer
def sqrt_selected_field_real_d(SelectedFieldBase f):
    if f.ctype is not ElemTypeRealD:
        raise TypeError(f"sqrt_selected_field_real_d: expected RealD SelectedField, got {f.ctype}")
    cdef SelectedFieldBase f_ret = <SelectedFieldBase>f.copy(is_copying_data=False)
    cc.set_sqrt_field(f_ret.xx, f.xx)
    return f_ret

@q.timer
def sqrt_field_real_d(FieldBase f):
    if f.ctype is not ElemTypeRealD:
        raise TypeError(f"sqrt_field_real_d: expected RealD Field, got {f.ctype}")
    cdef FieldBase f_ret = <FieldBase>f.copy(is_copying_data=False)
    cc.set_sqrt_field(f_ret.xx, f.xx)
    return f_ret

@q.timer
def field_char_shift(FieldBase f, Coordinate shift):
    """
    return `sf`
    `sf` is the new shifted Field.
    `f` is not changed.
    `shift` is the coordinate to shift the field (or None, which means no shift)
    roughly shifted_field[(xg + shift) % total_site] == original_field[xg]
    """
    if f.ctype is not ElemTypeChar:
        raise TypeError(f"field_char_shift: expected Char Field, got {f.ctype}")
    cdef Field sf = Field(dtype=ElemTypeChar)
    cc.field_shift(sf.xx, f.xx, shift.xx)
    return sf

@q.timer
def field_shift(FieldBase f, Coordinate shift):
    cdef Field fc = Field(dtype=ElemTypeChar)
    cdef Field fc_shifted
    f.swap_cast(fc)
    fc_shifted = field_char_shift(fc, shift)
    cdef FieldBase sf = <FieldBase>type(f)(dtype=f.ctype)
    sf.swap_cast(fc_shifted)
    f.swap_cast(fc)
    return sf

@q.timer
def shuffle_field_char(FieldBase f, Coordinate new_size_node):
    """
    return f_list
    """
    if f.ctype is not ElemTypeChar:
        raise TypeError(f"shuffle_field_char: expected Char Field, got {f.ctype}")
    cdef cc.std_vector[cc.Field] fs
    fs = cc.std_vector[cc.Field]()
    cc.shuffle_field_vec(fs, f.xx, new_size_node.xx)
    cdef cc.Int num_field = <cc.Int>fs.size()
    cdef cc.Int i
    cdef Field f1
    cdef list f_list = []
    for i in range(num_field):
        f1 = Field(dtype=ElemTypeChar)
        cc.qswap(f1.xx, fs[i])
        f_list.append(f1)
    return f_list

@q.timer
def shuffle_field_char_back(FieldBase fc, list f_list, Coordinate new_size_node):
    """
    Modify `fc` in place.
    NOTE: `fc` needs to have correct size.
    """
    if fc.ctype is not ElemTypeChar:
        raise TypeError(f"shuffle_field_char_back: expected Char Field, got {fc.ctype}")
    cdef cc.std_vector[cc.Field] fs
    cdef cc.Int num_field = <cc.Int>len(f_list)
    cdef cc.Int i
    cdef Field f1
    fs.resize(num_field)
    for i in range(num_field):
        fs[i] = cc.Field(cc.dtype_from_name(as_bytes("Char")))
        f1 = <Field>f_list[i]
        cc.qswap(f1.xx, fs[i])
    cc.shuffle_field_back_vec(fc.xx, fs, new_size_node.xx)
    for i in range(num_field):
        f1 = <Field>f_list[i]
        cc.qswap(f1.xx, fs[i])

@q.timer
def shuffle_field(FieldBase f, Coordinate new_size_node):
    cdef Field fc = Field(dtype=ElemTypeChar)
    f.swap_cast(fc)
    cdef list fc_list = shuffle_field_char(fc, new_size_node)
    f.swap_cast(fc)
    cdef list f_list = []
    cdef FieldBase f1
    cdef int i
    for i in range(len(fc_list)):
        f1 = <FieldBase>type(f)(dtype=f.ctype)
        f1.swap_cast(<Field>fc_list[i])
        f_list.append(f1)
    return f_list

@q.timer
def shuffle_field_back(FieldBase f, list f_list, Coordinate new_size_node):
    """
    Modify `f` in place
    NOTE: `f` needs to have correct size.
    """
    cdef Field f1
    cdef list fc_list = []
    cdef int i
    for i in range(len(f_list)):
        f1 = Field(dtype=ElemTypeChar)
        (<FieldBase>f_list[i]).swap_cast(f1)
        fc_list.append(f1)
    cdef Field fc = Field(dtype=ElemTypeChar)
    f.swap_cast(fc)
    shuffle_field_char_back(fc, fc_list, new_size_node)
    f.swap_cast(fc)
    cdef FieldBase f1b
    for i in range(len(fc_list)):
        f1b = <FieldBase>f_list[i]
        f1b.swap_cast(<Field>fc_list[i])
