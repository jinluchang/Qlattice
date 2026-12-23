"""
Module ``qlat_ref.field_utils``
================================\n
Single-node NumPy implementations of the clean qlat field utility helpers:
communication marks/plans, expansion refresh, coordinate shifts, shuffling,
phase fields and FFTs.  The public names and signatures mirror
``qlat.field_utils``; the code is dtype-generic and does not add format
variants.
"""

import math

import numpy as np

from .base import Coordinate, Geometry
from .data_type import DataType
from .field_io import (
    CommPlan,
    Field,
    _expanded_coord_from_index,
)

def _check_field(obj, name, dtype=None):
    if not isinstance(obj, Field):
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
    comm_marks._reinit_from_geo(geo, int(multiplicity))
    # Mirror qlat's set_marks_field_all: mark every expanded (halo) element
    # with 1 and every locally owned compact element with 0.  ``tag`` is
    # ignored by qlat for this mark setter as well.
    arr = np.asarray(comm_marks)
    arr[...] = 0
    if geo.expansion_left.to_tuple() != (
        0,
        0,
        0,
        0,
    ) or geo.expansion_right.to_tuple() != (0, 0, 0, 0):
        node_site = geo.node_site.to_tuple()
        for i in range(arr.shape[0]):
            xl = _expanded_coord_from_index(geo, i)
            if not all(0 <= int(xl[mu]) < int(node_site[mu]) for mu in range(4)):
                arr[i] = 1

def mk_phase_field(geo, lmom):
    """Return a ComplexD phase field exp(i 2 pi / L * lmom . xg)."""
    if not isinstance(geo, Geometry):
        raise TypeError(
            f"mk_phase_field: geo must be a Geometry, got {type(geo).__name__}"
        )
    lm = np.asarray(
        [float(x) for x in (lmom.to_tuple() if hasattr(lmom, "to_tuple") else lmom)],
        dtype=np.float64,
    )
    if lm.shape != (4,):
        raise TypeError("mk_phase_field: lmom must have four components")
    f = Field(DataType.ComplexD, geo, 1)
    xg = geo.xg_arr().astype(np.float64)
    total = np.asarray(geo.total_site.to_tuple(), dtype=np.float64)
    phase = np.zeros(xg.shape[0], dtype=np.float64)
    for mu in range(4):
        if total[mu] != 0:
            phase += (2.0 * math.pi / total[mu]) * lm[mu] * xg[:, mu]
    arr = np.asarray(f)
    arr[:, 0] = np.exp(1j * phase)
    return f

def field_shift(f, shift):
    """Return a new field shifted by the Coordinate shift (None = copy)."""
    _check_field(f, "field_shift")
    if shift is not None:
        _check_coordinate(shift, "field_shift")
    return f.shift(shift, False)

def field_char_shift(f, shift):
    """Return a new Char field shifted by shift."""
    _check_field(f, "field_char_shift", DataType.Char)
    return field_shift(f, shift)

def shuffle_field(f, new_size_node):
    """Return the list of shuffled fields for new_size_node.\n
    The single-process reference has one local node; a serial new_size_node of
    (1,1,1,1) yields one unchanged field.  Splitting into virtual nodes is not
    needed by the single-rank reference and raises NotImplementedError.
    """
    _check_field(f, "shuffle_field")
    _check_coordinate(new_size_node, "shuffle_field")
    ns = new_size_node.to_tuple()
    if tuple(int(x) for x in ns) == (1, 1, 1, 1):
        return [f.copy()]
    raise NotImplementedError(
        "shuffle_field: virtual-node shuffle plans are not ported to the "
        "single-process reference"
    )

def shuffle_field_char(f, new_size_node):
    """Return the list of shuffled Char fields for new_size_node."""
    _check_field(f, "shuffle_field_char", DataType.Char)
    return shuffle_field(f, new_size_node)

def shuffle_field_back(f, f_list, new_size_node):
    """Unshuffle f_list back into f (in place)."""
    _check_field(f, "shuffle_field_back")
    _check_coordinate(new_size_node, "shuffle_field_back")
    for item in f_list:
        _check_field(item, "shuffle_field_back")
        if item.dtype is not f.dtype:
            raise TypeError("shuffle_field_back: dtype mismatch between f and f_list")
    ns = new_size_node.to_tuple()
    if tuple(int(x) for x in ns) == (1, 1, 1, 1):
        if len(f_list) != 1:
            raise ValueError("shuffle_field_back: expected one shuffled field")
        np.asarray(f)[...] = np.asarray(f_list[0])
        return
    raise NotImplementedError(
        "shuffle_field_back: virtual-node shuffle plans are not ported to the "
        "single-process reference"
    )

def shuffle_field_char_back(fc, f_list, new_size_node):
    """Unshuffle Char fields f_list back into fc (in place)."""
    _check_field(fc, "shuffle_field_char_back", DataType.Char)
    shuffle_field_back(fc, f_list, new_size_node)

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
        if isinstance(fields, Field):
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
        if not self.fft_infos:
            return new_fields
        ts = tuple(int(x) for x in new_fields[0].total_site.to_tuple())
        for f in new_fields:
            arr = np.asarray(f)
            trailing = arr.shape[1:]
            grid = arr.reshape(ts + trailing)
            for fft_dir, is_forward in self.fft_infos:
                axis = int(fft_dir)
                if is_forward:
                    grid = np.fft.fft(grid, axis=axis)
                else:
                    grid = np.fft.ifft(grid, axis=axis)
            arr[...] = grid.reshape(arr.shape)
        if self.is_normalizing:
            scale_factor = 1
            total_site = new_fields[0].total_site
            for fft_dir, _ in self.fft_infos:
                scale_factor *= int(total_site[int(fft_dir)])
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

def mk_left_expanded_field(gf):
    """Return a left-expanded copy of gf with its halo refreshed."""
    _check_field(gf, "mk_left_expanded_field", DataType.ColorMatrix)
    gf1 = gf.expanded(1, 0)
    gf1.refresh_expanded_1()
    return gf1
