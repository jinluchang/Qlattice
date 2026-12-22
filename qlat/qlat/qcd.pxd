from . cimport everything as cqlat
from .field_types cimport Field

cdef class GaugeField(Field):
    pass

cdef class GaugeTransform(Field):
    pass
