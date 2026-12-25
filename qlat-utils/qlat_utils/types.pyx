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

# MemType name parsing helpers.  They accept both the C++ MemType names
# (Cpu, Acc, Uvm, Both, Comm, CommAcc) and the lowercase show() spellings
# (cpu, acc, uvm, both, comm, comm_acc), case-insensitively and ignoring
# underscores.  No whitespace trimming is performed.

cpdef cqlat_utils.MemType parse_mem_type_name(object mem_type) except *:
    cdef str name
    cdef str normalized
    if not isinstance(mem_type, str):
        raise TypeError(
            "set_mem_type: mem_type must be a str, got %s"
            % type(mem_type).__name__)
    name = mem_type
    normalized = name.lower().replace("_", "")
    if normalized == "cpu":
        return cc.MemType.Cpu
    if normalized == "acc":
        return cc.MemType.Acc
    if normalized == "uvm":
        return cc.MemType.Uvm
    if normalized == "both":
        return cc.MemType.Both
    if normalized == "comm":
        return cc.MemType.Comm
    if normalized == "commacc":
        return cc.MemType.CommAcc
    raise ValueError(
        "set_mem_type: invalid mem_type %r; expected one of Cpu, Acc, Uvm, "
        "Both, Comm, CommAcc" % (name,))

cpdef str mem_type_to_name(cqlat_utils.MemType mem_type):
    if mem_type == cc.MemType.Cpu:
        return "cpu"
    if mem_type == cc.MemType.Acc:
        return "acc"
    if mem_type == cc.MemType.Uvm:
        return "uvm"
    if mem_type == cc.MemType.Both:
        return "both"
    if mem_type == cc.MemType.Comm:
        return "comm"
    if mem_type == cc.MemType.CommAcc:
        return "comm_acc"
    raise ValueError("mem_type_to_name: invalid MemType value")

### -------------------------------------------------------------------

# ColorMatrix WilsonMatrix NonRelWilsonMatrix SpinMatrix WilsonVector ComplexD ComplexF RealD RealF Long Int Int64t Int32t Int8t Char

cdef class FieldType:
    name = ""

cdef class FieldTypeColorMatrix(FieldType):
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
        return cc.as_str_c(FieldTypeColorMatrix.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeColorMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeColorMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeColorMatrix.shape())
    @staticmethod
    def py_size():
        return FieldTypeColorMatrix.size()

cdef class FieldTypeWilsonMatrix(FieldType):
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
        return cc.as_str_c(FieldTypeWilsonMatrix.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeWilsonMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeWilsonMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeWilsonMatrix.shape())
    @staticmethod
    def py_size():
        return FieldTypeWilsonMatrix.size()

cdef class FieldTypeNonRelWilsonMatrix(FieldType):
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
        return cc.as_str_c(FieldTypeNonRelWilsonMatrix.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeNonRelWilsonMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeNonRelWilsonMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeNonRelWilsonMatrix.shape())
    @staticmethod
    def py_size():
        return FieldTypeNonRelWilsonMatrix.size()

cdef class FieldTypeIsospinMatrix(FieldType):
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
        return cc.as_str_c(FieldTypeIsospinMatrix.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeIsospinMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeIsospinMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeIsospinMatrix.shape())
    @staticmethod
    def py_size():
        return FieldTypeIsospinMatrix.size()

cdef class FieldTypeSpinMatrix(FieldType):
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
        return cc.as_str_c(FieldTypeSpinMatrix.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeSpinMatrix.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeSpinMatrix.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeSpinMatrix.shape())
    @staticmethod
    def py_size():
        return FieldTypeSpinMatrix.size()

cdef class FieldTypeWilsonVector(FieldType):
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
        return cc.as_str_c(FieldTypeWilsonVector.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeWilsonVector.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeWilsonVector.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeWilsonVector.shape())
    @staticmethod
    def py_size():
        return FieldTypeWilsonVector.size()

cdef class FieldTypeComplexD(FieldType):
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
        return cc.as_str_c(FieldTypeComplexD.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeComplexD.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeComplexD.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeComplexD.shape())
    @staticmethod
    def py_size():
        return FieldTypeComplexD.size()

cdef class FieldTypeComplexF(FieldType):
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
        return cc.as_str_c(FieldTypeComplexF.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeComplexF.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeComplexF.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeComplexF.shape())
    @staticmethod
    def py_size():
        return FieldTypeComplexF.size()

cdef class FieldTypeRealD(FieldType):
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
        return cc.as_str_c(FieldTypeRealD.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeRealD.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeRealD.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeRealD.shape())
    @staticmethod
    def py_size():
        return FieldTypeRealD.size()

cdef class FieldTypeRealF(FieldType):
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
        return cc.as_str_c(FieldTypeRealF.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeRealF.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeRealF.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeRealF.shape())
    @staticmethod
    def py_size():
        return FieldTypeRealF.size()

cdef class FieldTypeLong(FieldType):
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
        return cc.as_str_c(FieldTypeLong.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeLong.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeLong.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeLong.shape())
    @staticmethod
    def py_size():
        return FieldTypeLong.size()

cdef class FieldTypeInt(FieldType):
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
        return cc.as_str_c(FieldTypeInt.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeInt.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeInt.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeInt.shape())
    @staticmethod
    def py_size():
        return FieldTypeInt.size()

cdef class FieldTypeChar(FieldType):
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
        return cc.as_str_c(FieldTypeChar.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeChar.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeChar.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeChar.shape())
    @staticmethod
    def py_size():
        return FieldTypeChar.size()

cdef class FieldTypeCoordinate(FieldType):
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
        return cc.as_str_c(FieldTypeCoordinate.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeCoordinate.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeCoordinate.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeCoordinate.shape())
    @staticmethod
    def py_size():
        return FieldTypeCoordinate.size()

cdef class FieldTypeCoordinateD(FieldType):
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
        return cc.as_str_c(FieldTypeCoordinateD.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeCoordinateD.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeCoordinateD.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeCoordinateD.shape())
    @staticmethod
    def py_size():
        return FieldTypeCoordinateD.size()

cdef class FieldTypeInt64t(FieldType):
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
        return cc.as_str_c(FieldTypeInt64t.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeInt64t.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeInt64t.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeInt64t.shape())
    @staticmethod
    def py_size():
        return FieldTypeInt64t.size()

cdef class FieldTypeInt32t(FieldType):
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
        return cc.as_str_c(FieldTypeInt32t.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeInt32t.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeInt32t.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeInt32t.shape())
    @staticmethod
    def py_size():
        return FieldTypeInt32t.size()

cdef class FieldTypeInt8t(FieldType):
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
        return cc.as_str_c(FieldTypeInt8t.format())
    @staticmethod
    def py_itemsize():
        return FieldTypeInt8t.itemsize()
    @staticmethod
    def py_ndim():
        return FieldTypeInt8t.ndim()
    @staticmethod
    def py_shape():
        return tuple(FieldTypeInt8t.shape())
    @staticmethod
    def py_size():
        return FieldTypeInt8t.size()

### -------------------------------------------------------------------

### -------------------------------------------------------------------
# DataType: Python/Cython singleton wrapper for qlat::DataType.  The class
# mirrors the six C++ enum values by identity; it is deliberately not an int.
# Cython users can cimport DataType from qlat_utils.types and use its cdef
# from_enum()/to_enum() bridge (or data_type_from_enum/data_type_to_enum).

cdef object _DTYPE_CTOR_TOKEN = object()
cdef object _DATA_TYPE_BY_NAME = None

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
    Values follow the canonical field-type order: ``RealD``, ``RealF``,
    ``ComplexD``, ``ComplexF``, ``Long``, ``Int``, ``Char``, ``CoordinateD``,
    ``Coordinate``, ``ColorMatrix``, ``ColorMatrixF``,
    ``AdjointColorMatrix``, ``AdjointColorMatrixF``, ``WilsonMatrix``,
    ``WilsonMatrixF``, ``NonRelWilsonMatrix``, ``NonRelWilsonMatrixF``,
    ``IsospinMatrix``, ``IsospinMatrixF``, ``SpinMatrix``, ``SpinMatrixF``,
    ``WilsonVector``, ``WilsonVectorF`` (plus the ``Int64t``/``Int32t``/
    ``Int8t`` aliases of ``Long``/``Int``/``Char``).  ``to_str()``/
    ``from_str()`` use these member names; ``to_numpy()``/``from_numpy()``
    bridge the leaf NumPy dtypes; ``to_format()``/``to_itemsize()``/
    ``to_shape()`` expose the leaf buffer metadata.
    """

    RealD = _DataTypeMember("RealD")
    RealF = _DataTypeMember("RealF")
    ComplexD = _DataTypeMember("ComplexD")
    ComplexF = _DataTypeMember("ComplexF")
    Long = _DataTypeMember("Long")
    Int = _DataTypeMember("Int")
    Char = _DataTypeMember("Char")
    CoordinateD = _DataTypeMember("CoordinateD")
    Coordinate = _DataTypeMember("Coordinate")
    ColorMatrix = _DataTypeMember("ColorMatrix")
    ColorMatrixF = _DataTypeMember("ColorMatrixF")
    AdjointColorMatrix = _DataTypeMember("AdjointColorMatrix")
    AdjointColorMatrixF = _DataTypeMember("AdjointColorMatrixF")
    WilsonMatrix = _DataTypeMember("WilsonMatrix")
    WilsonMatrixF = _DataTypeMember("WilsonMatrixF")
    NonRelWilsonMatrix = _DataTypeMember("NonRelWilsonMatrix")
    NonRelWilsonMatrixF = _DataTypeMember("NonRelWilsonMatrixF")
    IsospinMatrix = _DataTypeMember("IsospinMatrix")
    IsospinMatrixF = _DataTypeMember("IsospinMatrixF")
    SpinMatrix = _DataTypeMember("SpinMatrix")
    SpinMatrixF = _DataTypeMember("SpinMatrixF")
    WilsonVector = _DataTypeMember("WilsonVector")
    WilsonVectorF = _DataTypeMember("WilsonVectorF")
    Int64t = _DataTypeMember("Int64t")
    Int32t = _DataTypeMember("Int32t")
    Int8t = _DataTypeMember("Int8t")

    def __cinit__(self, token=None):
        if token is not _DTYPE_CTOR_TOKEN:
            raise TypeError(
                "DataType values are singletons; use a DataType class "
                "attribute such as DataType.ComplexD or DataType.Char")
        self.value = cqlat_utils.DataType.RealD

    def __init__(self, token=None):
        pass

    @staticmethod
    cdef DataType from_enum(cqlat_utils.DataType value):
        cdef DataType dt
        cdef object found
        cdef object name
        if _DATA_TYPE_BY_NAME is not None:
            for name in _DATA_TYPE_BY_NAME:
                found = _DATA_TYPE_BY_NAME[name]
                if (<DataType>found).value == value:
                    return <DataType>found
            raise ValueError(
                "DataType.from_enum: invalid C++ enum value")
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
        for name in _DATA_TYPE_BY_NAME:
            if _DATA_TYPE_BY_NAME[name] is self:
                return name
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

    @property
    def name(self):
        return self.to_str()

    @property
    def leaf_numpy_dtype(self):
        return self.to_numpy()

    @property
    def element_shape(self):
        return self.to_shape()

    @property
    def byte_size(self):
        out = int(self.to_itemsize())
        for s in self.to_shape():
            out *= int(s)
        return out

    @property
    def storage_word_size(self):
        if self.value in (cqlat_utils.DataType.ComplexD,
                          cqlat_utils.DataType.RealD,
                          cqlat_utils.DataType.Long,
                          cqlat_utils.DataType.ColorMatrix,
                          cqlat_utils.DataType.WilsonMatrix,
                          cqlat_utils.DataType.NonRelWilsonMatrix,
                          cqlat_utils.DataType.IsospinMatrix,
                          cqlat_utils.DataType.SpinMatrix,
                          cqlat_utils.DataType.WilsonVector,
                          cqlat_utils.DataType.AdjointColorMatrix,
                          cqlat_utils.DataType.CoordinateD):
            return 8
        if self.value == cqlat_utils.DataType.Char:
            return 1
        return 4

    @property
    def is_complex(self):
        return self.value in (cqlat_utils.DataType.ComplexD,
                              cqlat_utils.DataType.ComplexF,
                              cqlat_utils.DataType.ColorMatrix,
                              cqlat_utils.DataType.WilsonMatrix,
                              cqlat_utils.DataType.NonRelWilsonMatrix,
                              cqlat_utils.DataType.IsospinMatrix,
                              cqlat_utils.DataType.SpinMatrix,
                              cqlat_utils.DataType.WilsonVector,
                              cqlat_utils.DataType.ColorMatrixF,
                              cqlat_utils.DataType.WilsonMatrixF,
                              cqlat_utils.DataType.NonRelWilsonMatrixF,
                              cqlat_utils.DataType.IsospinMatrixF,
                              cqlat_utils.DataType.SpinMatrixF,
                              cqlat_utils.DataType.WilsonVectorF)

    @property
    def is_integer(self):
        return self.value in (cqlat_utils.DataType.Long,
                              cqlat_utils.DataType.Int,
                              cqlat_utils.DataType.Char,
                              cqlat_utils.DataType.Coordinate)

    @property
    def supports_precision_io(self):
        return self.value not in (cqlat_utils.DataType.Long,
                                  cqlat_utils.DataType.Int,
                                  cqlat_utils.DataType.Char,
                                  cqlat_utils.DataType.Coordinate)

    @property
    def is_lat_data_scalar(self):
        return self.value in (cqlat_utils.DataType.ComplexD,
                              cqlat_utils.DataType.RealD,
                              cqlat_utils.DataType.ComplexF,
                              cqlat_utils.DataType.RealF,
                              cqlat_utils.DataType.Long,
                              cqlat_utils.DataType.Int,
                              cqlat_utils.DataType.Char)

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
    "RealD": DataType.from_enum(cqlat_utils.DataType.RealD),
    "RealF": DataType.from_enum(cqlat_utils.DataType.RealF),
    "ComplexD": DataType.from_enum(cqlat_utils.DataType.ComplexD),
    "ComplexF": DataType.from_enum(cqlat_utils.DataType.ComplexF),
    "Long": DataType.from_enum(cqlat_utils.DataType.Long),
    "Int": DataType.from_enum(cqlat_utils.DataType.Int),
    "Char": DataType.from_enum(cqlat_utils.DataType.Char),
    "CoordinateD": DataType.from_enum(cqlat_utils.DataType.CoordinateD),
    "Coordinate": DataType.from_enum(cqlat_utils.DataType.Coordinate),
    "ColorMatrix": DataType.from_enum(cqlat_utils.DataType.ColorMatrix),
    "ColorMatrixF": DataType.from_enum(cqlat_utils.DataType.ColorMatrixF),
    "AdjointColorMatrix": DataType.from_enum(cqlat_utils.DataType.AdjointColorMatrix),
    "AdjointColorMatrixF": DataType.from_enum(cqlat_utils.DataType.AdjointColorMatrixF),
    "WilsonMatrix": DataType.from_enum(cqlat_utils.DataType.WilsonMatrix),
    "WilsonMatrixF": DataType.from_enum(cqlat_utils.DataType.WilsonMatrixF),
    "NonRelWilsonMatrix": DataType.from_enum(cqlat_utils.DataType.NonRelWilsonMatrix),
    "NonRelWilsonMatrixF": DataType.from_enum(cqlat_utils.DataType.NonRelWilsonMatrixF),
    "IsospinMatrix": DataType.from_enum(cqlat_utils.DataType.IsospinMatrix),
    "IsospinMatrixF": DataType.from_enum(cqlat_utils.DataType.IsospinMatrixF),
    "SpinMatrix": DataType.from_enum(cqlat_utils.DataType.SpinMatrix),
    "SpinMatrixF": DataType.from_enum(cqlat_utils.DataType.SpinMatrixF),
    "WilsonVector": DataType.from_enum(cqlat_utils.DataType.WilsonVector),
    "WilsonVectorF": DataType.from_enum(cqlat_utils.DataType.WilsonVectorF),
}
for _alias_name, _canonical_name in (
        ("Int64t", "Long"), ("Int32t", "Int"), ("Int8t", "Char")):
    _DATA_TYPE_BY_NAME[_alias_name] = _DATA_TYPE_BY_NAME[_canonical_name]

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
    _DATA_TYPE_BY_NAME["RealD"]: np.dtype("float64"),
    _DATA_TYPE_BY_NAME["RealF"]: np.dtype("float32"),
    _DATA_TYPE_BY_NAME["ComplexD"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["ComplexF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["Long"]: np.dtype("int64"),
    _DATA_TYPE_BY_NAME["Int"]: np.dtype("int32"),
    _DATA_TYPE_BY_NAME["Char"]: np.dtype("int8"),
    _DATA_TYPE_BY_NAME["CoordinateD"]: np.dtype("float64"),
    _DATA_TYPE_BY_NAME["Coordinate"]: np.dtype("int32"),
    _DATA_TYPE_BY_NAME["ColorMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["ColorMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["AdjointColorMatrix"]: np.dtype("float64"),
    _DATA_TYPE_BY_NAME["AdjointColorMatrixF"]: np.dtype("float32"),
    _DATA_TYPE_BY_NAME["WilsonMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["WilsonMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["IsospinMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["IsospinMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["SpinMatrix"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["SpinMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["WilsonVector"]: np.dtype("complex128"),
    _DATA_TYPE_BY_NAME["WilsonVectorF"]: np.dtype("complex64"),
}
