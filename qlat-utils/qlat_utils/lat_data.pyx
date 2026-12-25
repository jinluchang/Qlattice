# cython: binding=True, embedsignature=True

"""
Module ``qlat_utils.lat_data``
==============================\n
Single-class ``LatData`` implementation with the full r5 section 4 data,
``.lat`` I/O, and buffer/pickle API.  ``dtype=`` inputs and
``LatData.dtype`` are ``qlat_utils.DataType`` singleton values; convert with
``DataType.from_str`` (member names) or ``DataType.from_numpy`` (NumPy dtype).
"""

from . cimport everything as cc
from .types cimport *
from cpython cimport Py_buffer
from cpython.buffer cimport PyBUF_FORMAT
from cpython.bytes cimport PyBytes_AS_STRING
from libcpp.string cimport string as std_string
from libcpp.optional cimport optional
from libc.stdint cimport int32_t, int64_t, uint32_t

import operator
import os
import numpy as np

__all__ = [
    "LatData",
    "DEFAULT_DTYPE",
    "SUPPORTED_DTYPES",
    "LAT_DATA_EXTENSIONS",
    "mk_lat_data",
    "load_lat_data",
]

DEFAULT_DTYPE = DataType.ComplexD

SUPPORTED_DTYPES = (
    DataType.RealD,
    DataType.RealF,
    DataType.ComplexD,
    DataType.ComplexF,
    DataType.Long,
    DataType.Int,
    DataType.Char,
)

# Recommended file extensions for the `.lat` family; Char is additive `.latc`.
LAT_DATA_EXTENSIONS = {
    "RealD": ".lat",
    "RealF": ".lat",
    "ComplexD": ".lat",
    "ComplexF": ".lat",
    "Long": ".lat",
    "Int": ".lat",
    "Char": ".latc",
}

_DTYPE_MEMBER_NAMES = tuple(dt.to_str() for dt in SUPPORTED_DTYPES)

_DTYPE_MEMBER_TEXT = ", ".join(_DTYPE_MEMBER_NAMES)

_DTYPE_ARG_TEXT = ", ".join("DataType." + name for name in _DTYPE_MEMBER_NAMES)

_PICKLE_STATE_VERSION = "v1"

_EMPTY_BUFFER_BYTES = b"\x00"

cdef cc.DataType _dtype_enum_from_name(object name) except *:
    return (<DataType>DataType.from_str(name)).to_enum()

cdef cc.DataType _normalize_dtype_enum(object value,
                                          object method_name="dtype") except *:
    if not isinstance(value, DataType):
        raise TypeError(
            f"{method_name}: dtype must be a DataType value; got "
            f"{type(value).__name__}; supported dtypes are {_DTYPE_ARG_TEXT}; "
            f"use DataType.from_str or DataType.from_numpy to construct one")
    return (<DataType>value).to_enum()

cdef str _preflight_tag_for_exception(object exc):
    if isinstance(exc, FileNotFoundError):
        return "FileNotFoundError"
    if isinstance(exc, TypeError):
        return "TypeError"
    if isinstance(exc, ValueError):
        return "ValueError"
    if isinstance(exc, BufferError):
        return "BufferError"
    if isinstance(exc, OSError):
        return "OSError"
    return "RuntimeError"

cdef int _preflight_priority_for_tag(str tag):
    if tag == "BufferError":
        return 3
    return 4

cdef void _preflight_raise_if_error(str local_tag, str local_message,
                                    int priority) except *:
    cdef bytes local_b
    cdef std_string local_std
    cdef std_string agreed_std
    cdef str agreed
    cdef Py_ssize_t sep
    cdef str agreed_tag
    cdef str agreed_message
    if local_tag == "":
        local_b = b""
    else:
        local_b = (local_tag + ": " + local_message).encode("utf-8")
    local_std = local_b
    agreed_std = cc.mpi_auto_error(local_std, priority)
    agreed = cc.as_str_std(agreed_std)
    if agreed == "":
        return
    sep = agreed.find(": ")
    if sep < 0:
        raise RuntimeError(agreed)
    agreed_tag = agreed[:sep]
    agreed_message = agreed[sep + 2:]
    if agreed_tag == "TypeError":
        raise TypeError(agreed_message)
    if agreed_tag == "ValueError":
        raise ValueError(agreed_message)
    if agreed_tag == "BufferError":
        raise BufferError(agreed_message)
    if agreed_tag == "FileNotFoundError":
        raise FileNotFoundError(agreed_message)
    if agreed_tag == "OSError":
        raise OSError(agreed_message)
    raise RuntimeError(agreed_message)

cdef object _dtype_from_enum(cc.DataType dt):
    return DataType.from_enum(dt)

cdef object _numpy_dtype_from_enum(cc.DataType dt):
    return DataType.from_enum(dt).to_numpy()

cdef object _dtype_member_name_from_enum(cc.DataType dt):
    return DataType.from_enum(dt).to_str()

cdef object _info_to_python(cc.LatInfo info):
    cdef list ret = []
    cdef list labels
    cdef Py_ssize_t i
    cdef Py_ssize_t j
    for i in range(<Py_ssize_t>info.size()):
        labels = []
        for j in range(<Py_ssize_t>info[i].indices.size()):
            labels.append(cc.as_str_std(info[i].indices[j]))
        ret.append([
            cc.as_str_std(info[i].name),
            int(info[i].size),
            labels,
        ])
    return ret

cdef list _info_names(cc.LatInfo& info):
    cdef Py_ssize_t i
    cdef list ret = []
    for i in range(<Py_ssize_t>info.size()):
        ret.append(cc.as_str_std(info[i].name))
    return ret

cdef list _info_sizes(cc.LatInfo& info):
    cdef Py_ssize_t i
    cdef list ret = []
    for i in range(<Py_ssize_t>info.size()):
        ret.append(int(info[i].size))
    return ret

cdef list _dim_indices_to_python(cc.LatInfo& info, Py_ssize_t dim,
                                  bint is_filling_default):
    cdef Py_ssize_t j
    cdef Py_ssize_t size
    cdef list ret = []
    for j in range(<Py_ssize_t>info[dim].indices.size()):
        ret.append(cc.as_str_std(info[dim].indices[j]))
    if is_filling_default:
        size = int(info[dim].size)
        for j in range(len(ret), size):
            ret.append(f"{-j - 1}")
    return ret

cdef object _parse_long_strict(object text):
    cdef str s = text.strip()
    cdef str body
    cdef Py_ssize_t i
    if s == "":
        return None
    if s[0] == "+" or s[0] == "-":
        body = s[1:]
    else:
        body = s
    if body == "":
        return None
    for i in range(len(body)):
        if body[i] < "0" or body[i] > "9":
            return None
    try:
        return int(s, 10)
    except ValueError:
        return None

cdef Py_ssize_t _resolve_dim_idx(cc.LatInfo& info, Py_ssize_t dim,
                                  object idx) except -1:
    cdef Py_ssize_t size = int(info[dim].size)
    cdef Py_ssize_t n_labels = info[dim].indices.size()
    cdef Py_ssize_t j
    cdef Py_ssize_t exact_count = 0
    cdef Py_ssize_t exact_i = -1
    cdef Py_ssize_t sub_count = 0
    cdef Py_ssize_t sub_i = -1
    cdef Py_ssize_t default_i
    cdef list labels = []
    cdef object parsed
    for j in range(n_labels):
        labels.append(cc.as_str_std(info[dim].indices[j]))
    for j in range(n_labels):
        if labels[j] == idx:
            exact_count += 1
            exact_i = j
    if exact_count > 1:
        raise ValueError(
            f"dim_idx: duplicate exact label {idx!r} in dimension {dim}")
    if exact_count == 1:
        return exact_i
    if n_labels == 0:
        parsed = _parse_long_strict(idx)
        if parsed is None:
            raise ValueError(f"dim_idx: malformed index {idx!r}")
        if parsed >= 0:
            if parsed >= size:
                raise KeyError(
                    f"dim_idx: index {idx!r} out of range for dimension {dim}")
            return int(parsed)
        if parsed < -size:
            raise KeyError(
                f"dim_idx: index {idx!r} out of range for dimension {dim}")
        default_i = int(-parsed - 1)
        return default_i
    elif n_labels == size:
        for j in range(n_labels):
            if idx in labels[j]:
                sub_count += 1
                sub_i = j
        if sub_count > 1:
            raise ValueError(
                f"dim_idx: ambiguous label {idx!r} in dimension {dim}")
        if sub_count == 1:
            return sub_i
        raise KeyError(
            f"dim_idx: label {idx!r} not found in dimension {dim}")
    else:
        parsed = _parse_long_strict(idx)
        if parsed is None:
            raise ValueError(f"dim_idx: malformed index {idx!r}")
        if parsed >= -(n_labels):
            raise KeyError(
                f"dim_idx: label {idx!r} not found in dimension {dim}")
        if parsed < -size:
            raise KeyError(
                f"dim_idx: index {idx!r} out of range for dimension {dim}")
        default_i = int(-parsed - 1)
        return default_i

cdef cc.LatInfo _build_logical_info(object info_list,
                                    cc.DataType dtype) except *:
    cdef cc.LatInfo info
    cdef object item
    cdef object name
    cdef object size_obj
    cdef object labels_obj
    cdef object label
    cdef long long size_ll
    cdef Py_ssize_t i
    cdef Py_ssize_t j
    cdef std_string error_message
    if not isinstance(info_list, list):
        raise ValueError("info_list must be a list of dimension entries")
    if len(info_list) > 32:
        raise ValueError("logical ndim exceeds 32")
    info.resize(len(info_list))
    for i in range(len(info_list)):
        item = info_list[i]
        if not isinstance(item, (list, tuple)):
            raise ValueError("each info_list entry must be [name, size] or "
                             "[name, size, indices]")
        if len(item) not in (2, 3):
            raise ValueError("each info_list entry must be [name, size] or "
                             "[name, size, indices]")
        name = item[0]
        if not isinstance(name, str):
            raise ValueError("dimension name must be a str")
        size_obj = item[1]
        if isinstance(size_obj, bool) or not isinstance(
                size_obj, (int, np.integer)):
            raise TypeError("dimension size must be an integer")
        size_ll = int(size_obj)
        if size_ll < 0 or size_ll > 2147483647:
            raise ValueError("dimension size is out of range")
        try:
            info[i].name = cc.as_bytes(name)
        except UnicodeEncodeError:
            raise ValueError("dimension name is not valid UTF-8")
        info[i].size = size_ll
        if len(item) == 2 or item[2] is None:
            continue
        labels_obj = item[2]
        if not isinstance(labels_obj, list):
            raise ValueError("indices must be a list or None")
        if len(labels_obj) > size_ll:
            raise ValueError("indices list is longer than the dimension")
        info[i].indices.resize(len(labels_obj))
        for j in range(len(labels_obj)):
            label = labels_obj[j]
            try:
                info[i].indices[j] = cc.as_bytes(str(label))
            except UnicodeEncodeError:
                raise ValueError("dimension label is not valid UTF-8")
    error_message = cc.check_consistency(info, dtype)
    if error_message.size() != 0:
        raise ValueError("invalid metadata: " + cc.as_str_std(error_message))
    return info

cdef cc.DataType _resolve_initializer_dtype(cc.LatData& any,
                                               object dtype,
                                               object method_name="from_numpy/from_list") except *:
    cdef cc.DataType current = any.dtype
    cdef cc.DataType target
    if dtype is None:
        return current
    target = _normalize_dtype_enum(dtype, method_name)
    if not any.is_scalar() and target != current:
        raise ValueError(
            f"{method_name}: dtype= on a non-scalar object is only allowed "
            f"when initializing a shape-() scalar; got dtype "
            f"{DataType.from_enum(target)}, expected "
            f"{DataType.from_enum(current)}; supported dtypes are "
            f"{_DTYPE_ARG_TEXT}")
    return target

cdef Py_ssize_t _dim_index(int ndim, object dim) except -1:
    cdef object value_obj
    if isinstance(dim, bool):
        raise TypeError("dim must be an integer, not bool")
    try:
        value_obj = operator.index(dim)
    except TypeError:
        raise TypeError("dim must be an integer")
    if value_obj < 0 or value_obj >= ndim:
        raise IndexError(
            f"dim={dim!r} out of range for ndim={ndim}")
    return value_obj

cdef object _show_pad(object text, Py_ssize_t width):
    cdef bytes encoded = text.encode("utf-8")
    cdef Py_ssize_t nbytes = len(encoded)
    if nbytes >= width:
        return text
    return " " * (width - nbytes) + text

cdef bytes _path_bytes(object path, object method_name):
    cdef object original = path
    if isinstance(path, os.PathLike):
        try:
            path = os.fspath(path)
        except TypeError:
            raise TypeError(
                f"{method_name}: path must be a str, bytes, or os.PathLike; "
                f"got {type(original).__name__}")
    if isinstance(path, str):
        return (<str>path).encode("utf-8")
    if isinstance(path, bytes):
        return path
    raise TypeError(
        f"{method_name}: path must be a str, bytes, or os.PathLike; got "
        f"{type(original).__name__}")

cdef class LatData:

    __array_ufunc__ = None

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef cc.DataView view = self.xx.view()
        cdef int ndim = int(view.shape.size())
        cdef Buffer buf
        # Pin the C++ Memory slot after view() validated the memory type and
        # before publishing the buffer; release the pin if buffer setup fails.
        self.xx.acquire_view()
        try:
            buf = Buffer(self, ndim)
            buf.set_data_view(view)
            if self.xx.is_empty():
                buf.buf = PyBytes_AS_STRING(_EMPTY_BUFFER_BYTES)
            buf.set_buffer(buffer, flags)
        except:
            self.xx.release_view()
            raise

    def release_buffer(self, Buffer buf):
        self.xx.release_view()

    @property
    def view_count(self):
        return int(self.xx.get_view_count())

    def __cinit__(self, *, dtype=None):
        cdef cc.DataType dt = cc.DataType.ComplexD
        if dtype is not None:
            dt = _normalize_dtype_enum(dtype, "LatData")
        self.xx = cc.LatData(dt)

    def __init__(self, *, dtype=None):
        pass

    @property
    def dtype(self):
        return _dtype_from_enum(self.xx.dtype)

    @property
    def shape(self):
        return tuple(self.dim_sizes())

    def is_scalar(self):
        return bool(self.xx.is_scalar())

    def is_empty(self):
        return bool(self.xx.is_empty())

    def is_complex(self):
        return bool(self.xx.is_complex())

    def ndim(self):
        cdef cc.LatInfo info = self.xx.info()
        return int(info.size())

    def dim_names(self):
        cdef cc.LatInfo info = self.xx.info()
        return _info_names(info)

    def dim_sizes(self):
        cdef cc.LatInfo info = self.xx.info()
        return _info_sizes(info)

    def dim_name(self, dim):
        cdef cc.LatInfo info = self.xx.info()
        cdef Py_ssize_t dim_i = _dim_index(int(info.size()), dim)
        return cc.as_str_std(info[dim_i].name)

    def dim_size(self, dim):
        cdef cc.LatInfo info = self.xx.info()
        cdef Py_ssize_t dim_i = _dim_index(int(info.size()), dim)
        return int(info[dim_i].size)

    def dim_indices(self, dim, is_filling_default=False):
        cdef cc.LatInfo info = self.xx.info()
        cdef Py_ssize_t dim_i = _dim_index(int(info.size()), dim)
        return _dim_indices_to_python(info, dim_i, bool(is_filling_default))

    def info(self, dim=None):
        cdef cc.LatInfo info = self.xx.info()
        cdef Py_ssize_t dim_i
        if dim is None:
            return _info_to_python(info)
        dim_i = _dim_index(int(info.size()), dim)
        return [
            cc.as_str_std(info[dim_i].name),
            int(info[dim_i].size),
            _dim_indices_to_python(info, dim_i, False),
        ]

    def dim_idx(self, dim, idx):
        cdef cc.LatInfo info = self.xx.info()
        cdef Py_ssize_t dim_i = _dim_index(int(info.size()), dim)
        if not isinstance(idx, str):
            raise TypeError("idx must be a str")
        return int(_resolve_dim_idx(info, dim_i, idx))

    def to_numpy(self):
        cdef object view = np.asarray(self)
        cdef object result = view.copy()
        del view
        return result

    def to_list(self):
        return self.to_numpy().ravel().tolist()

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def from_numpy(self, val, dim_names=None, *, dtype=None):
        cdef cc.DataType target_dtype
        cdef cc.LatInfo info
        cdef object value_shape
        cdef object names_list
        cdef object info_list
        cdef object target_np_dtype
        cdef object converted
        cdef object view
        cdef cc.LatData new_any
        cdef LatData holder
        cdef Py_ssize_t ndim = 0
        cdef Py_ssize_t i
        cdef bint is_scalar
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "from_numpy: cannot change shape or data while a buffer view is alive")
        if not isinstance(val, np.ndarray):
            raise TypeError("from_numpy: val must be a numpy.ndarray")
        if dim_names is not None and not isinstance(dim_names, list):
            raise TypeError("from_numpy: dim_names must be a list or None")
        target_dtype = _resolve_initializer_dtype(self.xx, dtype, "from_numpy")
        value_shape = val.shape
        is_scalar = self.xx.is_scalar()
        if is_scalar:
            ndim = len(value_shape)
            if dim_names is None:
                names_list = list("ijklmnopqrstuvwxyzabcdefgh")
                if ndim > len(names_list):
                    raise ValueError(
                        "from_numpy: default dim_names supports at most 26 dimensions; pass dim_names")
            else:
                names_list = dim_names
                if len(names_list) < ndim:
                    raise ValueError(
                        "from_numpy: dim_names has fewer entries than val.ndim")
            info_list = []
            for i in range(ndim):
                info_list.append([names_list[i], value_shape[i]])
            info = _build_logical_info(info_list, target_dtype)
        else:
            info = self.xx.info()
            if list(value_shape) != _info_sizes(info):
                raise ValueError(
                    "from_numpy: val.shape does not match the current shape")
            if dim_names is not None and dim_names != _info_names(info):
                raise ValueError(
                    "from_numpy: dim_names do not match the current dimension names")
        target_np_dtype = _numpy_dtype_from_enum(target_dtype)
        try:
            converted = val.astype(
                target_np_dtype, casting="same_kind", copy=True)
        except TypeError:
            raise TypeError(
                "from_numpy: cannot convert from %s to %s under same_kind "
                "casting; supported dtypes are %s" % (
                    val.dtype, target_np_dtype, _DTYPE_ARG_TEXT))
        # Reuse the existing owned storage only when shape, dtype and metadata
        # already match; otherwise allocate the target through from_info().
        if (not is_scalar) or (
                ndim == 0 and target_dtype == self.xx.dtype):
            if converted.size == 0:
                return self
            view = np.asarray(self)
            np.copyto(view, converted, casting="no")
            del view
            return self
        new_any = cc.LatData.from_info(info, target_dtype)
        if not new_any.is_empty():
            holder = LatData()
            holder.xx = new_any
            view = np.asarray(holder)
            np.copyto(view, converted, casting="no")
            del view
            new_any = holder.xx
        self.xx = new_any
        return self

    def from_list(self, val, *, dtype=None):
        cdef cc.LatInfo info
        cdef object arr
        cdef object target_dtype
        cdef object info_sizes
        cdef object total = 1
        cdef Py_ssize_t i
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "from_list: cannot change shape or data while a buffer view is alive")
        if not isinstance(val, list):
            raise TypeError("from_list: val must be a list")
        if not self.xx.is_scalar():
            info = self.xx.info()
            for i in range(<Py_ssize_t>info.size()):
                total *= int(info[i].size)
            if len(val) != total:
                raise ValueError(
                    "from_list: len(val) does not match the current element count")
        if len(val) == 0:
            target_dtype = _resolve_initializer_dtype(self.xx, dtype, "from_list")
            arr = np.zeros(
                (0,), dtype=_numpy_dtype_from_enum(target_dtype))
        else:
            arr = np.asarray(val)
            if arr.ndim != 1:
                raise ValueError(
                    "from_list: val must be a one-dimensional list of scalars")
        if self.xx.is_scalar():
            try:
                return self.from_numpy(arr, ["i"], dtype=dtype)
            except (TypeError, ValueError) as exc:
                raise type(exc)(f"from_list: {exc}")
        info_sizes = _info_sizes(info)
        arr = arr.reshape(tuple(info_sizes))
        try:
            return self.from_numpy(arr, dtype=dtype)
        except (TypeError, ValueError) as exc:
            raise type(exc)(f"from_list: {exc}")

    def astype(self, dtype, *, casting="same_kind"):
        cdef cc.DataType target_dtype
        cdef cc.LatInfo info
        cdef cc.LatData new_any
        cdef LatData result
        cdef object target_np_dtype
        cdef object source
        cdef object converted
        cdef object view
        target_dtype = _normalize_dtype_enum(dtype, "astype")
        target_np_dtype = _numpy_dtype_from_enum(target_dtype)
        source = np.asarray(self)
        converted = source.astype(
            target_np_dtype, casting=casting, copy=True)
        del source
        info = self.xx.info()
        new_any = cc.LatData.from_info(info, target_dtype)
        result = LatData(dtype=dtype)
        result.xx = new_any
        if not new_any.is_empty():
            view = np.asarray(result)
            np.copyto(view, converted, casting="no")
            del view
        return result

    def copy(self, is_copying_data=True):
        cdef LatData result
        if not is_copying_data:
            return LatData(dtype=self.dtype)
        result = LatData(dtype=self.dtype)
        result.xx = self.xx
        return result

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def is_match(self, other):
        cdef LatData other_ld
        cdef cc.LatInfo self_info
        cdef cc.LatInfo other_info
        if not isinstance(other, LatData):
            raise TypeError("is_match: other must be a LatData")
        other_ld = <LatData>other
        if self.xx.dtype != other_ld.xx.dtype:
            return False
        self_info = self.xx.info()
        other_info = other_ld.xx.info()
        return (_info_sizes(self_info) == _info_sizes(other_info)
                and _info_names(self_info) == _info_names(other_info))

    def __imatmul__(self, other):
        cdef LatData other_ld
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "__imatmul__: cannot change whole object while a buffer view is alive")
        if not isinstance(other, LatData):
            raise TypeError("__imatmul__: other must be a LatData")
        if other is self:
            return self
        other_ld = <LatData>other
        self.xx = other_ld.xx
        return self

    def save(self, path):
        if cc.get_id_node() == 0:
            self.save_node(path)

    def save_node(self, path):
        cdef bytes path_b
        cdef std_string path_std
        path_b = _path_bytes(path, "save_node")
        path_std = path_b
        self.xx.save_node(path_std)

    def save_str(self):
        cdef std_string content
        content = self.xx.save_str()
        return cc.as_bytes_std(content)

    def to_bytes(self):
        return self.save_str()

    def load(self, path, *, dtype=None):
        return _load_collective_impl(self, path, dtype, "load")

    def load_node(self, path, *, dtype=None):
        cdef bytes path_b
        cdef std_string path_std
        cdef optional[cc.DataType] target
        cdef cc.DataType dt
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "load_node: cannot load while a buffer view is alive")
        path_b = _path_bytes(path, "load_node")
        if dtype is None:
            target = optional[cc.DataType]()
        else:
            dt = _normalize_dtype_enum(dtype, "load_node")
            target = optional[cc.DataType](dt)
        path_std = path_b
        try:
            self.xx.load_node(path_std, target)
        except OSError:
            if os.path.isdir(path_b):
                raise ValueError(
                    f"load_node: path is a directory: {path!r}") from None
            raise
        return self

    def load_str(self, content, *, dtype=None):
        cdef bytes content_b
        cdef std_string content_std
        cdef optional[cc.DataType] target
        cdef cc.DataType dt
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "load_str: cannot load while a buffer view is alive")
        if not isinstance(content, bytes):
            raise TypeError(
                "load_str: content must be bytes; got %s" %
                type(content).__name__)
        content_b = content
        if dtype is None:
            target = optional[cc.DataType]()
        else:
            dt = _normalize_dtype_enum(dtype, "load_str")
            target = optional[cc.DataType](dt)
        content_std = content_b
        self.xx.load_str(content_std, target)
        return self

    def bcast(self, root=0):
        cdef object root_obj
        cdef object id_obj
        cdef int32_t root_arg = 0
        cdef str local_tag = ""
        cdef str local_message = ""
        cdef int local_priority = 0
        cdef object exc
        try:
            if isinstance(root, (bool, np.bool_)):
                local_tag = "TypeError"
                local_message = "bcast: root must be an integer, not bool"
                local_priority = 4
            elif isinstance(root, np.ndarray):
                local_tag = "TypeError"
                local_message = "bcast: root must be an integer, not an array"
                local_priority = 4
            else:
                try:
                    root_obj = operator.index(root)
                except TypeError:
                    local_tag = "TypeError"
                    local_message = (
                        "bcast: root must be an integer; got %s" %
                        type(root).__name__)
                    local_priority = 4
                else:
                    if root_obj < -2147483648 or root_obj > 2147483647:
                        local_tag = "ValueError"
                        local_message = (
                            "bcast: root %r is outside [0, num_node)." %
                            (root_obj,))
                        local_priority = 4
                    else:
                        root_arg = <int32_t>root_obj
                        if (root_arg < 0 or
                                root_arg >= cc.get_num_node()):
                            local_tag = "ValueError"
                            local_message = (
                                "bcast: root is outside [0, num_node).")
                            local_priority = 4
                        else:
                            id_obj = cc.get_id_node()
                            if (int(root_arg) != int(id_obj) and
                                    self.xx.get_view_count() > 0):
                                local_tag = "BufferError"
                                local_message = (
                                    "bcast: cannot replace a receiver target "
                                    "while a buffer view is alive")
                                local_priority = 3
        except Exception as exc:
            local_tag = _preflight_tag_for_exception(exc)
            local_message = str(exc)
            local_priority = _preflight_priority_for_tag(local_tag)
        _preflight_raise_if_error(local_tag, local_message, local_priority)
        cc.bcast(self.xx, root_arg)
        return self

    def glb_sum_in_place(self):
        cc.glb_sum_in_place(self.xx)
        return self

    def glb_sum(self):
        cdef cc.LatData result
        result = cc.glb_sum(self.xx)
        return latdata_lat_data_from_any(result)

    def qnorm(self):
        return float(cc.qnorm(self.xx))

    def show(self):
        cdef object info = self.info()
        cdef Py_ssize_t ndim = len(info)
        cdef Py_ssize_t a
        cdef bint is_complex = bool(self.xx.is_complex())
        cdef object dtype_name = _dtype_member_name_from_enum(self.xx.dtype)
        cdef bint is_integer = (
            dtype_name == "Int" or dtype_name == "Long" or
            dtype_name == "Char")
        cdef object header = "# "
        cdef object arr
        cdef object shape
        cdef object out
        cdef object labels
        cdef object value
        cdef object cvalue
        cdef object label
        cdef object row
        cdef object idx
        for a in range(ndim):
            if a == 0:
                header += _show_pad(info[a][0], 10) + " "
            else:
                header += _show_pad(info[a][0], 12) + " "
        if is_complex:
            header += "RE-VALUE".rjust(24) + " "
            header += "IM-VALUE".rjust(24) + "\n"
        else:
            header += "VALUE".rjust(24) + "\n"
        out = header
        if self.is_empty():
            return out
        arr = self.to_numpy()
        shape = self.shape
        for idx in np.ndindex(shape):
            row = ""
            for a in range(ndim):
                labels = info[a][2]
                if len(labels) == 0:
                    label = str(idx[a])
                elif idx[a] < len(labels):
                    label = labels[idx[a]]
                else:
                    label = str(-idx[a] - 1)
                row += _show_pad(label, 12) + " "
            if ndim == 0:
                value = arr[()]
            else:
                value = arr[idx]
            if is_complex:
                cvalue = complex(value)
                row += "%24.17E %24.17E\n" % (cvalue.real, cvalue.imag)
            elif is_integer:
                row += "%24d\n" % int(value)
            else:
                row += "%24.17E\n" % float(value)
            out += row
        return out

    def __str__(self):
        return self.show()

    def __getstate__(self):
        cdef object data
        cdef object view
        cdef object dtype_le
        cdef str dtype_name = _dtype_member_name_from_enum(self.xx.dtype)
        if self.xx.is_empty():
            data = None
        else:
            dtype_le = self.dtype.to_numpy().newbyteorder("<")
            view = np.asarray(self)
            data = np.array(view, dtype=dtype_le, copy=True, order="C")
            del view
        return (_PICKLE_STATE_VERSION, dtype_name, self.info(), data)

    def __setstate__(self, state):
        cdef cc.DataType target_dtype
        cdef cc.LatInfo info
        cdef cc.LatData new_any
        cdef LatData holder
        cdef object version_value
        cdef object dtype_name
        cdef object dims
        cdef object data
        cdef object expected_np_dtype
        cdef object expected_le_dtype
        cdef object expected_shape
        cdef object converted
        cdef object view
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "__setstate__: cannot replace data while a buffer view is alive")
        if not isinstance(state, tuple):
            raise TypeError(
                "__setstate__: state must be a 4-tuple "
                "(version, dtype, dims, data); got %s" %
                type(state).__name__)
        if len(state) != 4:
            raise ValueError(
                "__setstate__: state must be a 4-tuple "
                "(version, dtype, dims, data); got length %d" % len(state))
        version_value = state[0]
        if not isinstance(version_value, str) or version_value != _PICKLE_STATE_VERSION:
            raise ValueError(
                "__setstate__: unsupported pickle state version %r; expected %r" %
                (version_value, _PICKLE_STATE_VERSION))
        dtype_name = state[1]
        if not isinstance(dtype_name, str) or dtype_name not in _DTYPE_MEMBER_NAMES:
            raise ValueError(
                "__setstate__: invalid pickle dtype %r; supported DataType "
                "names are %s" % (dtype_name, _DTYPE_MEMBER_TEXT))
        target_dtype = _dtype_enum_from_name(dtype_name)
        dims = state[2]
        if not isinstance(dims, list):
            raise ValueError(
                "__setstate__: dims must be a list of "
                "[name, size, labels] entries")
        for entry in dims:
            if not isinstance(entry, list) or len(entry) != 3:
                raise ValueError(
                    "__setstate__: each dims entry must be "
                    "[name, size, labels]")
            if not isinstance(entry[0], str):
                raise ValueError(
                    "__setstate__: dimension name must be a str")
            if not isinstance(entry[2], list):
                raise ValueError(
                    "__setstate__: dimension labels must be a list")
        info = _build_logical_info(dims, target_dtype)
        data = state[3]
        new_any = cc.LatData.from_info(info, target_dtype)
        if new_any.is_empty():
            if data is not None:
                raise ValueError(
                    "__setstate__: data must be None for an empty LatData; got %s" %
                    type(data).__name__)
        else:
            if type(data) is not np.ndarray:
                raise TypeError(
                    "__setstate__: data must be a NumPy ndarray for a "
                    "non-empty LatData; got %s" % type(data).__name__)
            expected_np_dtype = _numpy_dtype_from_enum(target_dtype)
            expected_le_dtype = expected_np_dtype.newbyteorder("<")
            if data.dtype != expected_le_dtype:
                raise ValueError(
                    "__setstate__: data dtype %s does not match the canonical "
                    "little-endian dtype %s" % (data.dtype, expected_le_dtype))
            expected_shape = tuple(_info_sizes(info))
            if data.shape != expected_shape:
                raise ValueError(
                    "__setstate__: data shape %s does not match the dims shape %s" %
                    (data.shape, expected_shape))
            if not data.flags.c_contiguous:
                raise ValueError(
                    "__setstate__: data must be C-contiguous")
            holder = LatData()
            holder.xx = new_any
            view = np.asarray(holder)
            converted = np.asarray(data, dtype=expected_np_dtype)
            np.copyto(view, converted, casting="no")
            del view
            new_any = holder.xx
        self.xx = new_any

    def __reduce__(self):
        return (LatData, (), self.__getstate__())

    def set_info(self, info_list, *, dtype=None):
        cdef cc.DataType dt
        cdef cc.LatInfo info
        cdef cc.LatData new_any
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "set_info: cannot change shape while a buffer view is alive")
        dt = _resolve_initializer_dtype(self.xx, dtype, "set_info")
        info = _build_logical_info(info_list, dt)
        new_any = cc.LatData.from_info(info, dt)
        self.xx = new_any

    def set_dim_sizes(self, dim_sizes, *, dtype=None):
        cdef cc.DataType dt
        cdef cc.LatInfo old_info
        cdef cc.LatInfo new_info
        cdef object size_obj
        cdef long long size_ll
        cdef Py_ssize_t old_ndim
        cdef Py_ssize_t new_ndim
        cdef Py_ssize_t i
        cdef Py_ssize_t j
        cdef std_string error_message
        cdef cc.LatData new_any
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "set_dim_sizes: cannot change shape while a buffer view is alive")
        if not isinstance(dim_sizes, list):
            raise TypeError("dim_sizes must be a list of integers")
        if len(dim_sizes) > 32:
            raise ValueError("logical ndim exceeds 32")
        dt = _resolve_initializer_dtype(self.xx, dtype, "set_dim_sizes")
        old_info = self.xx.info()
        old_ndim = old_info.size()
        new_ndim = len(dim_sizes)
        new_info.resize(new_ndim)
        for i in range(new_ndim):
            size_obj = dim_sizes[i]
            if isinstance(size_obj, bool) or not isinstance(
                    size_obj, (int, np.integer)):
                raise TypeError("dimension size must be an integer")
            size_ll = int(size_obj)
            if size_ll < 0 or size_ll > 2147483647:
                raise ValueError("dimension size is out of range")
            new_info[i].size = size_ll
            if i < old_ndim:
                new_info[i].name = old_info[i].name
                if old_info[i].size == size_ll:
                    new_info[i].indices.resize(old_info[i].indices.size())
                    for j in range(<Py_ssize_t>old_info[i].indices.size()):
                        new_info[i].indices[j] = old_info[i].indices[j]
        error_message = cc.check_consistency(new_info, dt)
        if error_message.size() != 0:
            raise ValueError("invalid metadata: " + cc.as_str_std(error_message))
        new_any = cc.LatData.from_info(new_info, dt)
        self.xx = new_any

    def set_dim_name(self, dim, name, indices=None):
        cdef cc.LatInfo info
        cdef cc.DataType dt
        cdef Py_ssize_t dim_i
        cdef Py_ssize_t j
        cdef object label
        cdef std_string error_message
        info = self.xx.info()
        dim_i = _dim_index(int(info.size()), dim)
        if not isinstance(name, str):
            raise ValueError("dimension name must be a str")
        dt = self.xx.dtype
        try:
            info[dim_i].name = cc.as_bytes(name)
        except UnicodeEncodeError:
            raise ValueError("dimension name is not valid UTF-8")
        if indices is None:
            info[dim_i].indices.resize(0)
        else:
            if not isinstance(indices, list):
                raise ValueError("indices must be a list or None")
            if len(indices) > info[dim_i].size:
                raise ValueError("indices list is longer than the dimension")
            info[dim_i].indices.resize(len(indices))
            for j in range(len(indices)):
                label = indices[j]
                try:
                    info[dim_i].indices[j] = cc.as_bytes(str(label))
                except UnicodeEncodeError:
                    raise ValueError("dimension label is not valid UTF-8")
        error_message = cc.check_consistency(info, dt)
        if error_message.size() != 0:
            raise ValueError("invalid metadata: " + cc.as_str_std(error_message))
        self.xx.set_info_in_place(info)

    def __repr__(self):
        return f"LatData(dtype={self.dtype!r}, shape={self.shape!r})"

cdef LatData latdata_lat_data_from_any(cc.LatData any):
    cdef LatData obj = LatData()
    obj.xx = any
    return obj

def _load_collective_impl(LatData target, object path, object dtype,
                          object method_name):
    cdef bytes path_b = b""
    cdef std_string path_std
    cdef optional[cc.DataType] target_opt
    cdef cc.DataType dt
    cdef str local_tag = ""
    cdef str local_message = ""
    cdef int local_priority = 0
    cdef object exc
    target_opt = optional[cc.DataType]()
    try:
        path_b = _path_bytes(path, method_name)
        path_std = path_b
    except Exception as exc:
        local_tag = _preflight_tag_for_exception(exc)
        local_message = str(exc)
        local_priority = _preflight_priority_for_tag(local_tag)
    if local_priority == 0 and dtype is not None:
        try:
            dt = _normalize_dtype_enum(dtype, method_name)
        except (ValueError, TypeError) as exc:
            local_tag = "ValueError"
            local_message = str(exc)
            local_priority = 4
        except Exception as exc:
            local_tag = _preflight_tag_for_exception(exc)
            local_message = str(exc)
            local_priority = _preflight_priority_for_tag(local_tag)
        else:
            target_opt = optional[cc.DataType](dt)
    if local_priority == 0 and target.xx.get_view_count() > 0:
        local_tag = "BufferError"
        local_message = (
            f"{method_name}: cannot load while a buffer view is alive")
        local_priority = 3
    _preflight_raise_if_error(local_tag, local_message, local_priority)
    try:
        target.xx.load(path_std, target_opt)
    except OSError:
        if os.path.isdir(path_b):
            raise ValueError(
                f"{method_name}: path is a directory: {path!r}") from None
        raise
    return target

def mk_lat_data(info_list, *, dtype=None):
    cdef LatData ld
    if dtype is None:
        ld = LatData()
    else:
        _normalize_dtype_enum(dtype, "mk_lat_data")
        ld = LatData(dtype=dtype)
    ld.set_info(info_list)
    return ld

def load_lat_data(path, *, dtype=None):
    cdef LatData target = LatData()
    _load_collective_impl(target, path, dtype, "load_lat_data")
    return target
