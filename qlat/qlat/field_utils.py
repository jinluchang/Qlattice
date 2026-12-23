"""
Module ``qlat.field_utils``
============================\n
Field utility helpers: communication marks/plans, expansion refresh,
coordinate shifts, shuffling, phase fields and FFTs.
"""

import math

from qlat_utils import Coordinate, CoordinateD, DataType

from .field import Field, _wrap_core
from .field_core import FieldCore
from .field_utils_core import (
    CommPlanCore,
    fft_core,
    set_marks_field_all_core,
    set_phase_field_core,
    shift_field_core,
    shuffle_field_back_core,
    shuffle_field_core,
)
from .geometry import Geometry

def _check_field(obj, name, dtype=None):
    if not isinstance(obj, FieldCore):
        raise TypeError(f"{name}: expected a Field, got {type(obj).__name__}")
    if dtype is not None and obj.dtype is not dtype:
        raise TypeError(
            f"{name}: expected {dtype.to_str()} Field, got {obj.dtype.to_str()}"
        )
    return obj

def _check_coordinate(value, name):
    if not isinstance(value, Coordinate):
        raise TypeError(f"{name}: expected a Coordinate, got {type(value).__name__}")
    return value

class CommMarks(Field):
    """Char field used to mark fields for expansion/communication plans."""

    def __init__(self, geo=None, multiplicity=0):
        super().__init__(DataType.Char, geo, multiplicity)

class CommPlan(CommPlanCore):
    """Communication plan for halo expansion refresh."""

    def copy(self):
        out = CommPlan()
        out._adopt_core(self._copy_core())
        return out

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def assign(self, other):
        if not isinstance(other, CommPlanCore):
            raise TypeError(
                f"CommPlan.assign: expected CommPlan, got {type(other).__name__}"
            )
        self._adopt_core(other._copy_core())

def make_field_expand_comm_plan(comm_marks):
    """Build a CommPlan from a Char Field of expansion marks."""
    _check_field(comm_marks, "make_field_expand_comm_plan", DataType.Char)
    cp = CommPlan()
    cp._init_from_marks(comm_marks)
    return cp

def set_marks_field_all(comm_marks, geo, multiplicity, tag):
    """Set the standard expansion marks on comm_marks for geo."""
    _check_field(comm_marks, "set_marks_field_all", DataType.Char)
    if not isinstance(geo, Geometry):
        raise TypeError(
            f"set_marks_field_all: geo must be a Geometry, got {type(geo).__name__}"
        )
    set_marks_field_all_core(comm_marks, geo, int(multiplicity), tag)

def mk_phase_field(geo, lmom):
    """Return a ComplexD phase field exp(i 2 pi / L * lmom . xg)."""
    if not isinstance(geo, Geometry):
        raise TypeError(
            f"mk_phase_field: geo must be a Geometry, got {type(geo).__name__}"
        )
    if not isinstance(lmom, CoordinateD):
        try:
            lmom = CoordinateD(lmom)
        except Exception as exc:
            raise TypeError(
                f"mk_phase_field: lmom must be a CoordinateD-like value, got "
                f"{type(lmom).__name__}"
            ) from exc
    f = Field(DataType.ComplexD, geo, 1)
    set_phase_field_core(f, lmom)
    return f

def field_shift(f, shift):
    """Return a new field shifted by the Coordinate shift (None = copy)."""
    _check_field(f, "field_shift")
    if shift is not None:
        _check_coordinate(shift, "field_shift")
    return _wrap_core(shift_field_core(f, shift, False), type(f))

def field_char_shift(f, shift):
    """Return a new Char field shifted by shift."""
    _check_field(f, "field_char_shift", DataType.Char)
    return field_shift(f, shift)

def shuffle_field_char(f, new_size_node):
    """Return the list of shuffled Char fields for new_size_node."""
    _check_field(f, "shuffle_field_char", DataType.Char)
    _check_coordinate(new_size_node, "shuffle_field_char")
    cores = shuffle_field_core(f, new_size_node)
    return [_wrap_core(core, Field) for core in cores]

def shuffle_field_char_back(fc, f_list, new_size_node):
    """Unshuffle Char fields f_list back into fc (in place)."""
    _check_field(fc, "shuffle_field_char_back", DataType.Char)
    _check_coordinate(new_size_node, "shuffle_field_char_back")
    for f in f_list:
        _check_field(f, "shuffle_field_char_back", DataType.Char)
    shuffle_field_back_core(fc, list(f_list), new_size_node)

def shuffle_field(f, new_size_node):
    """Return the list of shuffled fields for new_size_node."""
    _check_field(f, "shuffle_field")
    _check_coordinate(new_size_node, "shuffle_field")
    cores = shuffle_field_core(f, new_size_node)
    return [_wrap_core(core, type(f)) for core in cores]

def shuffle_field_back(f, f_list, new_size_node):
    """Unshuffle f_list back into f (in place)."""
    _check_field(f, "shuffle_field_back")
    _check_coordinate(new_size_node, "shuffle_field_back")
    for item in f_list:
        _check_field(item, "shuffle_field_back")
        if item.dtype is not f.dtype:
            raise TypeError("shuffle_field_back: dtype mismatch between f and f_list")
    shuffle_field_back_core(f, list(f_list), new_size_node)

class FastFourierTransform:
    def __init__(self, fft_infos, *, is_normalizing=False, mode_fft=1):
        self.fft_infos = list(fft_infos)
        self.is_normalizing = bool(is_normalizing)
        self.mode_fft = int(mode_fft)

    def copy(self):
        return type(self)(
            list(self.fft_infos),
            is_normalizing=self.is_normalizing,
            mode_fft=self.mode_fft,
        )

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def __mul__(self, fields):
        if isinstance(fields, FieldCore):
            return (self * [fields])[0]
        if not isinstance(fields, (list, tuple)):
            return NotImplemented
        items = list(fields)
        for f in items:
            _check_field(f, "FastFourierTransform")
        if not items:
            return []
        dtype = items[0].dtype
        for f in items[1:]:
            if f.dtype is not dtype:
                raise TypeError("FastFourierTransform: dtype mismatch in fields")
        new_fields = [f.copy() for f in items]
        dirs, forwards = [], []
        for fft_dir, is_forward in self.fft_infos:
            dirs.append(int(fft_dir))
            forwards.append(1 if is_forward else 0)
        fft_core(new_fields, dirs, forwards, self.mode_fft)
        if self.is_normalizing and self.fft_infos:
            total_site = new_fields[0].total_site
            scale_factor = 1
            for fft_dir, is_forward in self.fft_infos:
                scale_factor *= total_site[int(fft_dir)]
            scale = 1.0 / math.sqrt(scale_factor)
            for f in new_fields:
                f *= scale
        return new_fields

def mk_fft(is_forward, *, is_only_spatial=False, is_normalizing=False, mode_fft=1):
    dims = (0, 1, 2) if is_only_spatial else (0, 1, 2, 3)
    fft_infos = [(d, is_forward) for d in dims]
    return FastFourierTransform(
        fft_infos, is_normalizing=is_normalizing, mode_fft=mode_fft
    )
