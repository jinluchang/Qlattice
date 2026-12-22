# cython: binding=True, embedsignature=True

"""
Module ``qlat.selected_field_types``
=====================================\n
Type-erased selected-field class ``SelectedField``.  Construct with an element
type and a ``FieldSelection``, e.g.
``SelectedField(dtype=RealD, fsel=fsel, multiplicity=mult)``.\n
Documentation: ``docs/qlat/qlat_selected_field_types.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_base cimport SelectedFieldBase, _canonicalize_ctype
from .field_selection cimport FieldSelection

import numpy as np

def _try_ctype(object x):
    try:
        return _canonicalize_ctype(x)
    except Exception:
        return None

cdef class SelectedField(SelectedFieldBase):
    """
    Type-erased selected field backed by a ``FieldElemType`` C++ handle plus a
    ``FieldSelection``.\n
    Accepted forms::\n
        SelectedField(dtype=RealD)
        SelectedField(RealD)
        SelectedField(dtype=RealD, fsel=fsel, multiplicity=mult)
        SelectedField(RealD, fsel, mult)
        SelectedField(ctype=RealD, fsel=fsel, multiplicity=mult)  # alias\n
    ``multiplicity == 0`` (the default) leaves the field uninitialized while
    ``fsel`` is stored; pass a positive multiplicity to allocate storage.
    """

    def __init__(self, *args, dtype=None, ctype=None, fsel=None, multiplicity=None):
        cdef object ctype_c
        cdef object rest
        if self.view_count > 0:
            raise ValueError("can't re-init while being viewed")
        if dtype is not None and ctype is not None:
            if _canonicalize_ctype(dtype) is not _canonicalize_ctype(ctype):
                raise ValueError("SelectedField: dtype and ctype disagree")
        if dtype is None:
            dtype = ctype
        rest = list(args)
        if len(rest) > 0 and dtype is None:
            c = _try_ctype(rest[0])
            if c is not None:
                dtype = rest.pop(0)
        if dtype is None:
            raise TypeError("SelectedField: dtype/element type is required (e.g. SelectedField(dtype=RealD))")
        ctype_c = _canonicalize_ctype(dtype)
        if len(rest) > 0:
            if fsel is not None:
                raise TypeError("SelectedField: fsel given twice")
            fsel = rest.pop(0)
        if len(rest) > 0:
            if multiplicity is not None:
                raise TypeError("SelectedField: multiplicity given twice")
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"SelectedField: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 0
        if fsel is not None and not isinstance(fsel, FieldSelection):
            raise TypeError(
                f"SelectedField: fsel must be a FieldSelection or None, got {type(fsel).__name__}")
        self._init_from_fsel(ctype_c, fsel, <cc.Int>multiplicity)
