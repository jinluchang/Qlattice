from .geometry_ops cimport Geometry as CppGeometry

cdef class Geometry:

    cdef CppGeometry xx
