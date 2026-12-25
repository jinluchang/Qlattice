# cython: binding=True, embedsignature=True

"""Private Cython consumer used by the field_core spike test."""

from .field_core cimport FieldCore

def probe_field_core(FieldCore f):
    """Accept a FieldCore (or pure-Python subclass) and read its C++ handle."""
    cdef FieldCore core = f
    return (
        core.xx.is_initialized(),
        int(core.xx.get_multiplicity()),
        int(core.xx.get_view_count()),
    )
