from . cimport everything as cqlat
from .field_selection cimport FieldSelection, PointsSelection

cdef object _canonicalize_ctype(object dtype)

cdef class FieldBase:

    cdef cqlat.Field xx
    cdef object _ctype
    cdef readonly int view_count
    cdef void _init_from_geo(self, object ctype, object geo, cqlat.Int multiplicity) except *

cdef class SelectedFieldBase:

    cdef cqlat.SelectedField xx
    cdef object _ctype
    cdef readonly int view_count
    cdef public FieldSelection fsel
    cdef void _init_from_fsel(self, object ctype, object fsel, cqlat.Int multiplicity) except *

cdef class SelectedPointsBase:

    cdef cqlat.SelectedPoints xx
    cdef object _ctype
    cdef readonly int view_count
    cdef public PointsSelection psel
    cdef void _init_from_n_points(self, object ctype, cqlat.Long n_points, cqlat.Int multiplicity, str points_dist_type) except *
    cdef void _init_from_sp_ssp(self, object ctype, object sp, object ssp, cqlat.Bool is_reverse) except *
    cdef void _init_from_sf_ssp(self, object ctype, object sf, object ssp) except *
    cdef void _init_from_psel(self, object ctype, object psel, cqlat.Int multiplicity) except *
