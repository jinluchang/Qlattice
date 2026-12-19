from . cimport everything as cqlat
from .field_types cimport FieldWilsonMatrix, FieldWilsonVector, FieldSpinMatrix
from .selected_field_types cimport SelectedFieldWilsonMatrix, SelectedFieldSpinMatrix
from .selected_points_types cimport SelectedPointsWilsonMatrix, SelectedPointsSpinMatrix

cdef class Prop(FieldWilsonMatrix):

    cdef cqlat.HandleGeneric[cqlat.Prop] xxx(self)

cdef class SelProp(SelectedFieldWilsonMatrix):

    cdef cqlat.HandleGeneric[cqlat.SelProp] xxx(self)

cdef class PselProp(SelectedPointsWilsonMatrix):

    cdef cqlat.HandleGeneric[cqlat.PselProp] xxx(self)

cdef class FermionField4d(FieldWilsonVector):

    cdef cqlat.HandleGeneric[cqlat.FermionField4d] xxx(self)

cdef class SpinProp(FieldSpinMatrix):

    cdef cqlat.HandleGeneric[cqlat.SpinProp] xxx(self)