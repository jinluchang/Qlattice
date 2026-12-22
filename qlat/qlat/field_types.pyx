# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_types``
===========================\n
Type-erased lattice field class ``Field``.  Construct a field with an element
type, e.g. ``Field(dtype=RealD)`` or ``Field(q.ElemTypeRealD, geo, mult)``.\n
Documentation: ``docs/qlat/qlat_field_types.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_base cimport FieldBase, _canonicalize_ctype
from .geometry cimport Geometry

import numpy as np

def _try_ctype(object x):
    try:
        return _canonicalize_ctype(x)
    except Exception:
        return None

cdef class Field(FieldBase):
    """
    Type-erased lattice field backed by a ``FieldElemType`` C++ handle.\n
    Accepted forms::\n
        Field(dtype=RealD)
        Field(RealD)
        Field(dtype=RealD, geo=geo, multiplicity=mult)
        Field(RealD, geo, mult)
        Field(ctype=RealD, geo=geo, multiplicity=mult)  # alias\n
    ``dtype``/``ctype`` may be an ``ElemType`` class (including the aliases
    ``ElemTypeInt64t``/``ElemTypeInt32t``/``ElemTypeInt8t``), a ``DataType``
    singleton (e.g. ``DataType.RealD``), or a dtype name string.
    """

    def __init__(self, *args, dtype=None, ctype=None, geo=None, multiplicity=None):
        cdef object ctype_c
        cdef object rest
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if dtype is not None and ctype is not None:
            if _canonicalize_ctype(dtype) is not _canonicalize_ctype(ctype):
                raise ValueError("Field: dtype and ctype disagree")
        if dtype is None:
            dtype = ctype
        rest = list(args)
        if len(rest) > 0 and dtype is None:
            c = _try_ctype(rest[0])
            if c is not None:
                dtype = rest.pop(0)
        if dtype is None and len(rest) > 0:
            # allow Field(geo, multiplicity, dtype) legacy-style last dtype?
            c = _try_ctype(rest[-1])
            if c is not None and len(rest) <= 3:
                dtype = rest.pop()
        if dtype is None:
            raise TypeError("Field: dtype/element type is required (e.g. Field(dtype=RealD))")
        ctype_c = _canonicalize_ctype(dtype)
        if len(rest) > 0:
            if geo is not None:
                raise TypeError("Field: geo given twice")
            geo = rest.pop(0)
        if len(rest) > 0:
            if multiplicity is not None:
                raise TypeError("Field: multiplicity given twice")
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"Field: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 0
        if geo is not None and not isinstance(geo, Geometry):
            raise TypeError(f"Field: geo must be a Geometry or None, got {type(geo).__name__}")
        self._init_from_geo(ctype_c, geo, <cc.Int>multiplicity)
