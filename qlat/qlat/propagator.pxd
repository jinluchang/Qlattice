from . cimport everything as cqlat
from .field_types cimport Field
from .selected_field_types cimport SelectedField
from .selected_points_types cimport SelectedPoints

cdef class Prop(Field):
    pass

cdef class SelProp(SelectedField):
    pass

cdef class PselProp(SelectedPoints):
    pass

cdef class FermionField4d(Field):
    pass

cdef class SpinProp(Field):
    pass
