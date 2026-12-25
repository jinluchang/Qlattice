from . cimport everything as cqlat_utils


cdef class LatData:
    cdef cqlat_utils.LatData xx


cdef LatData latdata_lat_data_from_any(
        cqlat_utils.LatData any)
