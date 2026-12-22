# cython: binding=True, embedsignature=True

"""
Module ``qlat.selected_points_types``
======================================\n
Type-erased selected-points class ``SelectedPoints``.  Construct with an
element type and a ``PointsSelection`` (or ``n_points``), e.g.
``SelectedPoints(dtype=RealD, psel=psel, multiplicity=mult)``.\n
Documentation: ``docs/qlat/qlat_selected_points_types.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_base cimport (
        FieldBase,
        SelectedFieldBase,
        SelectedPointsBase,
        _canonicalize_ctype,
        )
from .field_selection cimport (
        PointsSelection,
        FieldSelection,
        SelectedShufflePlan,
        )

import numpy as np

_UNSET = object()

def _try_ctype(object x):
    try:
        return _canonicalize_ctype(x)
    except Exception:
        return None

cdef class SelectedPoints(SelectedPointsBase):
    """
    Type-erased selected points backed by a ``FieldElemType`` C++ handle plus
    a ``PointsSelection``.\n
    Accepted forms::\n
        SelectedPoints(dtype=RealD)
        SelectedPoints(RealD)
        SelectedPoints(dtype=RealD, psel=psel, multiplicity=mult)
        SelectedPoints(RealD, psel, mult)
        SelectedPoints(RealD, n_points, mult, "g")
        SelectedPoints(RealD, sp, ssp)
        SelectedPoints(RealD, sp, ssp, is_reverse)
        SelectedPoints(RealD, sf, ssp)
        SelectedPoints(ctype=RealD, psel=psel, multiplicity=mult)  # alias
    """

    def __getattribute__(self, name):
        # LatData conversion is only defined for the scalar/matrix element
        # groups accepted by SelectedPointsBase._lat_data_info(); Char and the
        # Coordinate types keep the historical "no such method" behavior.
        if name in ("to_lat_data", "from_lat_data"):
            ctype = SelectedPointsBase.ctype.__get__(self)
            if ctype not in (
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
            ):
                raise AttributeError(name)
        return object.__getattribute__(self, name)

    def __init__(self, *args, dtype=None, ctype=None, psel=_UNSET,
                 multiplicity=_UNSET, n_points=_UNSET, points_dist_type=_UNSET,
                 is_reverse=False):
        cdef object ctype_c
        cdef object rest
        cdef object a0
        cdef object a1
        cdef object a2
        cdef object ssp
        cdef object sp
        cdef object sf
        cdef object pdt
        cdef object mult
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if dtype is not None and ctype is not None:
            if _canonicalize_ctype(dtype) is not _canonicalize_ctype(ctype):
                raise ValueError("SelectedPoints: dtype and ctype disagree")
        if dtype is None:
            dtype = ctype
        rest = list(args)
        if len(rest) > 0 and dtype is None:
            c = _try_ctype(rest[0])
            if c is not None:
                dtype = rest.pop(0)
        if dtype is None:
            raise TypeError("SelectedPoints: dtype/element type is required (e.g. SelectedPoints(dtype=RealD))")
        ctype_c = _canonicalize_ctype(dtype)
        if len(rest) == 0:
            if psel is not _UNSET:
                if n_points is not _UNSET:
                    raise TypeError("SelectedPoints: psel and n_points given together")
                mult = 0 if multiplicity is _UNSET else multiplicity
                self._init_from_psel(ctype_c, psel, <cc.Int>mult)
            elif n_points is not _UNSET:
                if points_dist_type is _UNSET or points_dist_type is None:
                    raise ValueError("SelectedPoints: points_dist_type is required with n_points")
                mult = 0 if multiplicity is _UNSET else multiplicity
                self._init_from_n_points(ctype_c, <cc.Long>n_points, <cc.Int>mult, str(points_dist_type))
            else:
                self._init_from_psel(ctype_c, None, 0)
            return
        if psel is not _UNSET or n_points is not _UNSET:
            raise TypeError("SelectedPoints: positional arguments and psel/n_points keywords cannot be mixed")
        a0 = rest[0]
        if isinstance(a0, int):
            if n_points is not _UNSET:
                raise TypeError("SelectedPoints: n_points given twice")
            n_points = a0
            j = 1
            if j < len(rest):
                mult = rest[j]
                j += 1
            else:
                mult = 0 if multiplicity is _UNSET else multiplicity
            if multiplicity is not _UNSET and len(rest) > 1:
                raise TypeError("SelectedPoints: multiplicity given twice")
            if j < len(rest):
                if points_dist_type is not _UNSET:
                    raise TypeError("SelectedPoints: points_dist_type given twice")
                points_dist_type = rest[j]
                j += 1
            if j < len(rest):
                raise TypeError(f"SelectedPoints: too many arguments {args}")
            if points_dist_type is _UNSET or points_dist_type is None:
                raise ValueError("SelectedPoints: points_dist_type is required with n_points")
            self._init_from_n_points(ctype_c, <cc.Long>n_points, <cc.Int>mult, str(points_dist_type))
            return
        if a0 is None:
            if len(rest) > 1 and not isinstance(rest[1], int):
                raise TypeError(f"SelectedPoints: invalid arguments {args}")
            if multiplicity is not _UNSET and len(rest) > 1:
                raise TypeError("SelectedPoints: multiplicity given twice")
            self._init_from_psel(ctype_c, None, 0)
            return
        if isinstance(a0, PointsSelection):
            if len(rest) > 2:
                raise TypeError(f"SelectedPoints: too many arguments {args}")
            psel = a0
            if len(rest) == 2:
                if multiplicity is not _UNSET:
                    raise TypeError("SelectedPoints: multiplicity given twice")
                mult = rest[1]
            else:
                mult = 0 if multiplicity is _UNSET else multiplicity
            self._init_from_psel(ctype_c, psel, <cc.Int>mult)
            return
        if isinstance(a0, SelectedPointsBase):
            sp = a0
            if sp.ctype is not ctype_c:
                raise ValueError(f"SelectedPoints: element type mismatch {ctype_c} vs {sp.ctype}")
            if len(rest) == 1:
                self._init_from_psel(ctype_c, sp.psel, sp.multiplicity)
                self @= sp
                return
            if len(rest) > 3:
                raise TypeError(f"SelectedPoints: too many arguments {args}")
            ssp = rest[1]
            if len(rest) == 3:
                if is_reverse:
                    raise TypeError("SelectedPoints: is_reverse given twice")
                is_reverse = bool(rest[2])
            self._init_from_sp_ssp(ctype_c, sp, ssp, bool(is_reverse))
            return
        if isinstance(a0, SelectedFieldBase):
            sf = a0
            if sf.ctype is not ctype_c:
                raise ValueError(f"SelectedPoints: element type mismatch {ctype_c} vs {sf.ctype}")
            if len(rest) != 2:
                raise TypeError(f"SelectedPoints: selected-field shuffle requires (sf, ssp), got {args}")
            ssp = rest[1]
            self._init_from_sf_ssp(ctype_c, sf, ssp)
            return
        raise TypeError(f"SelectedPoints: invalid arguments {args}")
