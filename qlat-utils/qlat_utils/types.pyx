# cython: binding=True, embedsignature=True

"""
Module ``qlat_utils.types``
=================================\n
Element type descriptors, the ``DataType`` singleton dtype selector, and buffer
protocol support for lattice QCD data types.\n
Documentation: ``docs/qlat-utils/qlat_types.md``\n
.. note:: Update the documentation when updating this source file.
"""

from . cimport everything as cc
from cpython cimport Py_buffer
from cpython.buffer cimport PyBUF_FORMAT
from cpython.bytes cimport PyBytes_AS_STRING
from cpython.exc cimport PyErr_GetRaisedException, PyErr_SetRaisedException
from cpython.object cimport PyObject
from cpython.pyport cimport PY_SSIZE_T_MAX

from .timer cimport *

import numpy as np

### -------------------------------------------------------------------

cdef class Buffer:

    def __cinit__(self,
                  object obj=None,
                  int ndim=1,
                  int itemsize=1,
                  char* fmt=NULL,
                  char* buf=NULL,
                  ):
        self.obj = obj
        self.ndim = ndim
        self.shape_strides.resize(ndim * 2)
        self.format = fmt
        self.format_holder = None
        self.itemsize = itemsize
        self.buf = buf
        # need to set shape with self.set_dim_size(dim, dim_size)
        # need to call self.update_strides_from_shape()

    cdef void set_buffer(self, Py_buffer *buffer, int flags):
        cdef Py_ssize_t* shape = NULL
        cdef Py_ssize_t* strides = NULL
        if self.ndim != 0:
            shape = &self.shape_strides[0]
            strides = &self.shape_strides[self.ndim]
        buffer.buf = self.buf
        if flags & PyBUF_FORMAT:
            buffer.format = self.format
        else:
            buffer.format = NULL
        buffer.internal = NULL
        buffer.itemsize = self.itemsize
        buffer.len = self.get_len()
        buffer.ndim = self.ndim
        buffer.obj = self
        buffer.readonly = 0
        buffer.shape = shape
        buffer.strides = strides
        buffer.suboffsets = NULL

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        self.set_buffer(buffer, flags)

    def __releasebuffer__(self, Py_buffer *buffer):
        # MUST be exception-neutral: an exception may already be set here, and
        # running Python code would clobber the interpreter's error state.
        cdef PyObject* et = PyErr_GetRaisedException()
        self.obj.release_buffer(self)
        PyErr_SetRaisedException(et)

    cdef void set_dim_size(self, int dim, Py_ssize_t dim_size):
        self.shape_strides[dim] = dim_size

    cdef void set_dim_stride(self, int dim, Py_ssize_t dim_stride):
        self.shape_strides[self.ndim + dim] = dim_stride

    cdef void set_data_view(self, cc.DataView view) except *:
        cdef bytes fmt = cc.as_bytes_std(view.format)
        cdef int dim
        if len(fmt) == 0:
            fmt = b"B"
        self.buf = <char*>view.data_mut
        self.itemsize = view.itemsize
        self.format_holder = fmt
        self.format = PyBytes_AS_STRING(fmt)
        for dim in range(min(self.ndim, <int>view.shape.size())):
            self.set_dim_size(dim, <Py_ssize_t>view.shape[dim])
            self.set_dim_stride(dim, <Py_ssize_t>view.strides[dim])

    cdef void update_strides_from_shape(self):
        cdef Py_ssize_t* shape = NULL
        cdef Py_ssize_t* strides = NULL
        if self.ndim != 0:
            shape = &self.shape_strides[0]
            strides = &self.shape_strides[self.ndim]
        cdef int i
        cdef Py_ssize_t stride = self.itemsize
        cdef Py_ssize_t dim_size
        for i in range(self.ndim - 1, -1, -1):
            strides[i] = stride
            dim_size = shape[i]
            if dim_size == 0:
                stride = 0
            elif stride > PY_SSIZE_T_MAX // dim_size:
                # Saturate rather than overflowing signed Py_ssize_t. Legal
                # zero-size metadata may have huge nonzero trailing dims.
                stride = PY_SSIZE_T_MAX
            else:
                stride *= dim_size

    cdef Py_ssize_t get_len(self):
        cdef int i
        cdef Py_ssize_t ret = self.itemsize
        cdef Py_ssize_t dim_size
        for i in range(self.ndim):
            dim_size = self.shape_strides[i]
            if dim_size == 0:
                ret = 0
            elif ret > PY_SSIZE_T_MAX // dim_size:
                # Saturate rather than overflowing signed Py_ssize_t. A
                # zero-size shape has a legitimate total length of zero.
                ret = PY_SSIZE_T_MAX
            else:
                ret *= dim_size
        return ret

### -------------------------------------------------------------------

# ColorMatrix WilsonMatrix NonRelWilsonMatrix SpinMatrix WilsonVector ComplexD ComplexF RealD RealF Long Int Int64t Int32t Int8t Char

cdef class ElemType:
    name = ""

cdef class ElemTypeColorMatrix(ElemType):
    name = "ColorMatrix"
    sizeof_m = sizeof(cc.ColorMatrix)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 2
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](2, 3)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.ColorMatrix)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeColorMatrix.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeColorMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeColorMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeColorMatrix.shape())
    @staticmethod
    def py_size():
        return ElemTypeColorMatrix.size()

cdef class ElemTypeWilsonMatrix(ElemType):
    name = "WilsonMatrix"
    sizeof_m = sizeof(cc.WilsonMatrix)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 2
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](2, 12)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.WilsonMatrix)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeWilsonMatrix.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeWilsonMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeWilsonMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeWilsonMatrix.shape())
    @staticmethod
    def py_size():
        return ElemTypeWilsonMatrix.size()

cdef class ElemTypeNonRelWilsonMatrix(ElemType):
    name = "NonRelWilsonMatrix"
    sizeof_m = sizeof(cc.NonRelWilsonMatrix)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 2
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](2, 6)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.NonRelWilsonMatrix)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeNonRelWilsonMatrix.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeNonRelWilsonMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeNonRelWilsonMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeNonRelWilsonMatrix.shape())
    @staticmethod
    def py_size():
        return ElemTypeNonRelWilsonMatrix.size()

cdef class ElemTypeIsospinMatrix(ElemType):
    name = "IsospinMatrix"
    sizeof_m = sizeof(cc.IsospinMatrix)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 2
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](2, 2)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.IsospinMatrix)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeIsospinMatrix.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeIsospinMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeIsospinMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeIsospinMatrix.shape())
    @staticmethod
    def py_size():
        return ElemTypeIsospinMatrix.size()

cdef class ElemTypeSpinMatrix(ElemType):
    name = "SpinMatrix"
    sizeof_m = sizeof(cc.SpinMatrix)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 2
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](2, 4)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.SpinMatrix)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeSpinMatrix.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeSpinMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeSpinMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeSpinMatrix.shape())
    @staticmethod
    def py_size():
        return ElemTypeSpinMatrix.size()

cdef class ElemTypeWilsonVector(ElemType):
    name = "WilsonVector"
    sizeof_m = sizeof(cc.WilsonVector)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 1
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](1, 12)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.WilsonVector)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeWilsonVector.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeWilsonVector.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeWilsonVector.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeWilsonVector.shape())
    @staticmethod
    def py_size():
        return ElemTypeWilsonVector.size()

cdef class ElemTypeComplexD(ElemType):
    name = "ComplexD"
    sizeof_m = sizeof(cc.ComplexD)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexD)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.ComplexD)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeComplexD.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeComplexD.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeComplexD.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeComplexD.shape())
    @staticmethod
    def py_size():
        return ElemTypeComplexD.size()

cdef class ElemTypeComplexF(ElemType):
    name = "ComplexF"
    sizeof_m = sizeof(cc.ComplexF)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'Zf'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.ComplexF)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.ComplexF)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeComplexF.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeComplexF.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeComplexF.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeComplexF.shape())
    @staticmethod
    def py_size():
        return ElemTypeComplexF.size()

cdef class ElemTypeRealD(ElemType):
    name = "RealD"
    sizeof_m = sizeof(cc.RealD)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.RealD)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.RealD)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeRealD.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeRealD.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeRealD.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeRealD.shape())
    @staticmethod
    def py_size():
        return ElemTypeRealD.size()

cdef class ElemTypeRealF(ElemType):
    name = "RealF"
    sizeof_m = sizeof(cc.RealF)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'f'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.RealF)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.RealF)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeRealF.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeRealF.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeRealF.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeRealF.shape())
    @staticmethod
    def py_size():
        return ElemTypeRealF.size()

cdef class ElemTypeLong(ElemType):
    name = "Long"
    sizeof_m = sizeof(cc.Long)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'q'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Long)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Long)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeLong.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeLong.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeLong.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeLong.shape())
    @staticmethod
    def py_size():
        return ElemTypeLong.size()

cdef class ElemTypeInt(ElemType):
    name = "Int"
    sizeof_m = sizeof(cc.Int)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'i'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Int)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Int)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeInt.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeInt.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeInt.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeInt.shape())
    @staticmethod
    def py_size():
        return ElemTypeInt.size()

cdef class ElemTypeChar(ElemType):
    name = "Char"
    sizeof_m = sizeof(cc.Char)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'b'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Char)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Char)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeChar.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeChar.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeChar.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeChar.shape())
    @staticmethod
    def py_size():
        return ElemTypeChar.size()

cdef class ElemTypeCoordinate(ElemType):
    name = "Coordinate"
    sizeof_m = sizeof(cc.Coordinate)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'i'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Int)
    @staticmethod
    cdef int ndim():
        return 1
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](1, 4)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Coordinate)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeCoordinate.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeCoordinate.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeCoordinate.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeCoordinate.shape())
    @staticmethod
    def py_size():
        return ElemTypeCoordinate.size()

cdef class ElemTypeCoordinateD(ElemType):
    name = "CoordinateD"
    sizeof_m = sizeof(cc.CoordinateD)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'd'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.RealD)
    @staticmethod
    cdef int ndim():
        return 1
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t](1, 4)
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.CoordinateD)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeCoordinateD.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeCoordinateD.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeCoordinateD.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeCoordinateD.shape())
    @staticmethod
    def py_size():
        return ElemTypeCoordinateD.size()

cdef class ElemTypeInt64t(ElemType):
    name = "Int64t"
    sizeof_m = sizeof(cc.Int64t)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'q'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Int64t)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Int64t)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeInt64t.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeInt64t.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeInt64t.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeInt64t.shape())
    @staticmethod
    def py_size():
        return ElemTypeInt64t.size()

cdef class ElemTypeInt32t(ElemType):
    name = "Int32t"
    sizeof_m = sizeof(cc.Int32t)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'i'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Int32t)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Int32t)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeInt32t.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeInt32t.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeInt32t.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeInt32t.shape())
    @staticmethod
    def py_size():
        return ElemTypeInt32t.size()

cdef class ElemTypeInt8t(ElemType):
    name = "Int8t"
    sizeof_m = sizeof(cc.Int8t)
    @staticmethod
    cdef char* format():
        cdef char* fmt = 'b'
        return fmt
    @staticmethod
    cdef Py_ssize_t itemsize():
        return sizeof(cc.Int8t)
    @staticmethod
    cdef int ndim():
        return 0
    @staticmethod
    cdef cc.std_vector[Py_ssize_t] shape():
        return cc.std_vector[Py_ssize_t]()
    @staticmethod
    cdef Py_ssize_t size():
        return sizeof(cc.Int8t)
    @staticmethod
    def py_format():
        return cc.as_str_c(ElemTypeInt8t.format())
    @staticmethod
    def py_itemsize():
        return ElemTypeInt8t.itemsize()
    @staticmethod
    def py_ndim():
        return ElemTypeInt8t.ndim()
    @staticmethod
    def py_shape():
        return tuple(ElemTypeInt8t.shape())
    @staticmethod
    def py_size():
        return ElemTypeInt8t.size()

### -------------------------------------------------------------------

### -------------------------------------------------------------------
# DataType: Python/Cython singleton wrapper for qlat::DataType.  The class
# mirrors the six C++ enum values by identity; it is deliberately not an int.
# Cython users can cimport DataType from qlat_utils.types and use its cdef
# from_enum()/to_enum() bridge (or data_type_from_enum/data_type_to_enum).

cdef object _DTYPE_CTOR_TOKEN = object()

cdef object _DATA_TYPE_SINGLETONS = None

cdef int _data_type_enum_int(cqlat_utils.DataType value):
    if value == cqlat_utils.DataType.ComplexD:
        return 1
    elif value == cqlat_utils.DataType.RealD:
        return 2
    elif value == cqlat_utils.DataType.ComplexF:
        return 3
    elif value == cqlat_utils.DataType.RealF:
        return 4
    elif value == cqlat_utils.DataType.Long:
        return 5
    elif value == cqlat_utils.DataType.Int:
        return 6
    elif value == cqlat_utils.DataType.ColorMatrix:
        return 7
    elif value == cqlat_utils.DataType.WilsonMatrix:
        return 8
    elif value == cqlat_utils.DataType.NonRelWilsonMatrix:
        return 9
    elif value == cqlat_utils.DataType.IsospinMatrix:
        return 10
    elif value == cqlat_utils.DataType.SpinMatrix:
        return 11
    elif value == cqlat_utils.DataType.WilsonVector:
        return 12
    elif value == cqlat_utils.DataType.Char:
        return 13
    elif value == cqlat_utils.DataType.Coordinate:
        return 14
    elif value == cqlat_utils.DataType.CoordinateD:
        return 15
    raise ValueError("DataType: invalid C++ enum value")

class _DataTypeMember:
    """Descriptor exposing a DataType singleton as a class attribute.\n
    Cython extension types are immutable at the type level, so the six
    singleton class attributes are installed in the class body as descriptors
    that resolve through the module singleton registry.
    """

    def __init__(self, name):
        self.name = name

    def __get__(self, obj, owner=None):
        return _DATA_TYPE_BY_NAME[self.name]

def _unpickle_data_type(name):
    return DataType.from_str(name)

cdef class DataType:
    """Singleton element/data type selector mirroring ``qlat::DataType``.\n
    Values: ``ComplexD``, ``RealD``, ``ComplexF``, ``RealF``, ``Long``,
    ``Int``, ``ColorMatrix``, ``WilsonMatrix``, ``NonRelWilsonMatrix``,
    ``IsospinMatrix``, ``SpinMatrix``, ``WilsonVector``, ``Char``,
    ``Coordinate``, ``CoordinateD`` (plus the ``Int64t``/``Int32t``/
    ``Int8t`` aliases of ``Long``/``Int``/``Char``).  ``to_str()``/
    ``from_str()`` use these member names; ``to_numpy()``/``from_numpy()``
    bridge the leaf NumPy dtypes; ``to_format()``/``to_itemsize()``/
    ``to_shape()`` expose the leaf buffer metadata.
    """

    ComplexD = _DataTypeMember("ComplexD")
    RealD = _DataTypeMember("RealD")
    ComplexF = _DataTypeMember("ComplexF")
    RealF = _DataTypeMember("RealF")
    Long = _DataTypeMember("Long")
    Int = _DataTypeMember("Int")
    ColorMatrix = _DataTypeMember("ColorMatrix")
    WilsonMatrix = _DataTypeMember("WilsonMatrix")
    NonRelWilsonMatrix = _DataTypeMember("NonRelWilsonMatrix")
    IsospinMatrix = _DataTypeMember("IsospinMatrix")
    SpinMatrix = _DataTypeMember("SpinMatrix")
    WilsonVector = _DataTypeMember("WilsonVector")
    Char = _DataTypeMember("Char")
    Coordinate = _DataTypeMember("Coordinate")
    CoordinateD = _DataTypeMember("CoordinateD")
    Int64t = _DataTypeMember("Int64t")
    Int32t = _DataTypeMember("Int32t")
    Int8t = _DataTypeMember("Int8t")

    def __cinit__(self, token=None):
        if token is not _DTYPE_CTOR_TOKEN:
            raise TypeError(
                "DataType values are singletons; use a DataType class "
                "attribute such as DataType.ComplexD or DataType.Char")
        self.value = cqlat_utils.DataType.ComplexD

    def __init__(self, token=None):
        pass

    @staticmethod
    cdef DataType from_enum(cqlat_utils.DataType value):
        cdef DataType dt
        cdef object found
        if _DATA_TYPE_SINGLETONS is not None:
            try:
                found = _DATA_TYPE_SINGLETONS[_data_type_enum_int(value)]
            except KeyError:
                raise ValueError(
                    "DataType.from_enum: invalid C++ enum value") from None
            return <DataType>found
        dt = DataType(_DTYPE_CTOR_TOKEN)
        dt.value = value
        return dt

    cdef cqlat_utils.DataType to_enum(self):
        return self.value

    @classmethod
    def from_str(cls, value):
        if not isinstance(value, str):
            raise TypeError(
                "DataType.from_str: expected str; got %s" %
                type(value).__name__)
        try:
            return _DATA_TYPE_BY_NAME[value]
        except KeyError:
            raise ValueError(
                "DataType.from_str: unsupported DataType name %r; expected "
                "a DataType member name such as ComplexD, Char, or "
                "Coordinate" % value
            ) from None

    @classmethod
    def from_numpy(cls, value):
        cdef object dt
        cdef object name
        if value is None:
            raise TypeError(
                "DataType.from_numpy: None is not a NumPy dtype")
        try:
            dt = np.dtype(value)
        except TypeError:
            raise TypeError(
                "DataType.from_numpy: invalid NumPy dtype %r" % (value,)
            ) from None
        except ValueError:
            raise ValueError(
                "DataType.from_numpy: invalid NumPy dtype %r" % (value,)
            ) from None
        name = dt.name
        try:
            return _DATA_TYPE_BY_NUMPY_NAME[name]
        except KeyError:
            raise ValueError(
                "DataType.from_numpy: unsupported NumPy dtype %r; supported "
                "leaf NumPy dtypes map to ComplexD, RealD, ComplexF, RealF, "
                "Long, Int, or Char" % (value,)
            ) from None

    def to_str(self):
        if self.value == cqlat_utils.DataType.ComplexD:
            return "ComplexD"
        elif self.value == cqlat_utils.DataType.RealD:
            return "RealD"
        elif self.value == cqlat_utils.DataType.ComplexF:
            return "ComplexF"
        elif self.value == cqlat_utils.DataType.RealF:
            return "RealF"
        elif self.value == cqlat_utils.DataType.Int:
            return "Int"
        elif self.value == cqlat_utils.DataType.Long:
            return "Long"
        elif self.value == cqlat_utils.DataType.ColorMatrix:
            return "ColorMatrix"
        elif self.value == cqlat_utils.DataType.WilsonMatrix:
            return "WilsonMatrix"
        elif self.value == cqlat_utils.DataType.NonRelWilsonMatrix:
            return "NonRelWilsonMatrix"
        elif self.value == cqlat_utils.DataType.IsospinMatrix:
            return "IsospinMatrix"
        elif self.value == cqlat_utils.DataType.SpinMatrix:
            return "SpinMatrix"
        elif self.value == cqlat_utils.DataType.WilsonVector:
            return "WilsonVector"
        elif self.value == cqlat_utils.DataType.Char:
            return "Char"
        elif self.value == cqlat_utils.DataType.Coordinate:
            return "Coordinate"
        elif self.value == cqlat_utils.DataType.CoordinateD:
            return "CoordinateD"
        raise RuntimeError("DataType: invalid internal enum value")

    def to_numpy(self):
        try:
            return _DATA_TYPE_TO_NUMPY[self]
        except KeyError:
            raise RuntimeError(
                "DataType.to_numpy: invalid internal DataType value"
            ) from None

    def to_format(self):
        return cc.as_str_std(cqlat_utils.dtype_format(self.value))

    def to_itemsize(self):
        return int(cqlat_utils.dtype_itemsize(self.value))

    def to_shape(self):
        return tuple(cqlat_utils.dtype_shape(self.value))

    def __repr__(self):
        return "DataType." + self.to_str()

    def __str__(self):
        return self.to_str()

    def __eq__(self, other):
        if not isinstance(other, DataType):
            return NotImplemented
        return self.value == (<DataType>other).value

    def __ne__(self, other):
        result = self.__eq__(other)
        if result is NotImplemented:
            return NotImplemented
        return not result

    def __hash__(self):
        return hash(self.to_str())

    def __reduce__(self):
        return (_unpickle_data_type, (self.to_str(),))

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self

# Canonical singleton values (the alias names resolve to the same singletons).
_DATA_TYPE_BY_NAME = {
    "ComplexD": DataType.from_enum(cqlat_utils.DataType.ComplexD),
    "RealD": DataType.from_enum(cqlat_utils.DataType.RealD),
    "ComplexF": DataType.from_enum(cqlat_utils.DataType.ComplexF),
    "RealF": DataType.from_enum(cqlat_utils.DataType.RealF),
    "Long": DataType.from_enum(cqlat_utils.DataType.Long),
    "Int": DataType.from_enum(cqlat_utils.DataType.Int),
    "ColorMatrix": DataType.from_enum(cqlat_utils.DataType.ColorMatrix),
    "WilsonMatrix": DataType.from_enum(cqlat_utils.DataType.WilsonMatrix),
    "NonRelWilsonMatrix": DataType.from_enum(
        cqlat_utils.DataType.NonRelWilsonMatrix),
    "IsospinMatrix": DataType.from_enum(cqlat_utils.DataType.IsospinMatrix),
    "SpinMatrix": DataType.from_enum(cqlat_utils.DataType.SpinMatrix),
    "WilsonVector": DataType.from_enum(cqlat_utils.DataType.WilsonVector),
    "Char": DataType.from_enum(cqlat_utils.DataType.Char),
    "Coordinate": DataType.from_enum(cqlat_utils.DataType.Coordinate),
    "CoordinateD": DataType.from_enum(cqlat_utils.DataType.CoordinateD),
}
for _alias_name, _canonical_name in (
        ("Int64t", "Long"), ("Int32t", "Int"), ("Int8t", "Char")):
    _DATA_TYPE_BY_NAME[_alias_name] = _DATA_TYPE_BY_NAME[_canonical_name]

_DATA_TYPE_SINGLETONS = {
    1: _DATA_TYPE_BY_NAME["ComplexD"],
    2: _DATA_TYPE_BY_NAME["RealD"],
    3: _DATA_TYPE_BY_NAME["ComplexF"],
    4: _DATA_TYPE_BY_NAME["RealF"],
    5: _DATA_TYPE_BY_NAME["Long"],
    6: _DATA_TYPE_BY_NAME["Int"],
    7: _DATA_TYPE_BY_NAME["ColorMatrix"],
    8: _DATA_TYPE_BY_NAME["WilsonMatrix"],
    9: _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"],
    10: _DATA_TYPE_BY_NAME["IsospinMatrix"],
    11: _DATA_TYPE_BY_NAME["SpinMatrix"],
    12: _DATA_TYPE_BY_NAME["WilsonVector"],
    13: _DATA_TYPE_BY_NAME["Char"],
    14: _DATA_TYPE_BY_NAME["Coordinate"],
    15: _DATA_TYPE_BY_NAME["CoordinateD"],
}

_DATA_TYPE_BY_NUMPY_NAME = {
    "complex128": _DATA_TYPE_BY_NAME["ComplexD"],
    "float64": _DATA_TYPE_BY_NAME["RealD"],
    "complex64": _DATA_TYPE_BY_NAME["ComplexF"],
    "float32": _DATA_TYPE_BY_NAME["RealF"],
    "int64": _DATA_TYPE_BY_NAME["Long"],
    "int32": _DATA_TYPE_BY_NAME["Int"],
    "int8": _DATA_TYPE_BY_NAME["Char"],
}

_DATA_TYPE_TO_NUMPY = {
    _DATA_TYPE_BY_NAME["ComplexD"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["RealD"]: np.dtype("float64"),
    _DATA_TYPE_BY_NAME["ComplexF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["RealF"]: np.dtype("float32"),
    _DATA_TYPE_BY_NAME["Long"]: np.dtype("int64"),
    _DATA_TYPE_BY_NAME["Int"]: np.dtype("int32"),
    _DATA_TYPE_BY_NAME["ColorMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["WilsonMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["IsospinMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["SpinMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["WilsonVector"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["Char"]: np.dtype("int8"),
    _DATA_TYPE_BY_NAME["Coordinate"]: np.dtype("int32"),
    _DATA_TYPE_BY_NAME["CoordinateD"]: np.dtype("float64"),
}
