# cython: binding=True, embedsignature=True

from qlat_utils.all cimport *
from qlat.field_core cimport FieldCore
from . cimport everything as cc

import sys

class q:
    from qlat import (
        clean_cache,
    )

def begin_with_cps(Coordinate total_site):
    cdef cc.std_vector[cc.std_string] sargs_v = [as_bytes(x) for x in sys.argv]
    cc.begin_with_cps(sargs_v, total_site.xx)

def end_with_cps(is_preserving_cache = False):
    if not is_preserving_cache:
        q.clean_cache()
    cc.end_with_cps(is_preserving_cache)

def save_cps_prop_double(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.save_cps_prop_double(field.xx, as_bytes(path))
    else:
        raise TypeError(f"save_cps_prop_double: expected Prop, got {type(prop).__name__}")

def load_cps_prop_double(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.load_cps_prop_double(field.xx, as_bytes(path))
    else:
        raise TypeError(f"load_cps_prop_double: expected Prop, got {type(prop).__name__}")
