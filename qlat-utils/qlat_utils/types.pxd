from . cimport everything as cqlat_utils

cdef class Buffer:
    cdef object obj
    cdef char* buf # data pointer
    cdef int ndim
    cdef char* format
    cdef object format_holder
    cdef Py_ssize_t itemsize
    cdef cqlat_utils.std_vector[Py_ssize_t] shape_strides # shape.size() == 2 * ndim
    cdef Py_ssize_t get_len(self)
    cdef void set_dim_size(self, int dim, Py_ssize_t size)
    cdef void set_dim_stride(self, int dim, Py_ssize_t stride)
    cdef void update_strides_from_shape(self)
    cdef void set_data_view(self, cqlat_utils.DataView view) except *
    cdef void set_buffer(self, Py_buffer *buffer, int flags)

### -------------------------------------------------------------------

cdef class FieldType:
    pass

cdef class FieldTypeColorMatrix(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeWilsonMatrix(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeNonRelWilsonMatrix(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeIsospinMatrix(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeSpinMatrix(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeWilsonVector(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeComplexD(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeComplexF(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeRealD(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeRealF(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeLong(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeInt(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeInt64t(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeInt32t(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeInt8t(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeChar(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeCoordinate(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

cdef class FieldTypeCoordinateD(FieldType):
    @staticmethod
    cdef char* format()
    @staticmethod
    cdef Py_ssize_t itemsize()
    @staticmethod
    cdef int ndim()
    @staticmethod
    cdef cqlat_utils.std_vector[Py_ssize_t] shape()
    @staticmethod
    cdef Py_ssize_t size()

### -------------------------------------------------------------------

cdef class DataType:
    cdef cqlat_utils.DataType value
    @staticmethod
    cdef DataType from_enum(cqlat_utils.DataType value)
    cdef cqlat_utils.DataType to_enum(self)

cdef inline cqlat_utils.DataType data_type_to_enum(DataType dt):
    return dt.to_enum()

cdef inline DataType data_type_from_enum(cqlat_utils.DataType value):
    return DataType.from_enum(value)

### -------------------------------------------------------------------

# MemType name parsing helpers (cpp-level; also callable from Python for
# tests/utilities).  parse_mem_type_name() accepts the five C++ MemType names
# and the lowercase show() spellings, case-insensitively, ignoring underscores;
# mem_type_to_name() returns the lowercase canonical show() name.

cpdef cqlat_utils.MemType parse_mem_type_name(object mem_type) except *
cpdef str mem_type_to_name(cqlat_utils.MemType mem_type)
