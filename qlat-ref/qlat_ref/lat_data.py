"""
Module ``qlat_ref.lat_data``
============================\n
Pure-NumPy implementation of qlat's ``LatData`` container and its ``.lat``
serialization format.  The element kinds are ``ComplexD``, ``RealD``,
``ComplexF``, ``RealF``, ``Long``, ``Int`` and ``Char`` (the new Char support
is additive: existing files use the original four element-kind header
strings).\n
Format (frozen by the old ``lat-data-file.cpp`` codec)::\n
    <element-kind header line>
    data_size
    <payload bytes>
    ndim: <number of logical dimensions + hidden re-im dimension>
    "name"[size]: "label" "label" ...
    ...
    "re-im"[2]: "re" "im"        (complex element kinds only)
    crc32: <uppercase 8-hex crc32 of the payload>
    END_HEADER
    <little-endian payload, C order of the logical array>\n
The payload of a complex element kind is the logical array of ``ComplexD`` or
``ComplexF`` values in C order, each stored as little-endian real then
imaginary component; its ``data_size`` is the logical element count times the
element byte size.\n
Documentation: ``docs/qlat-ref/qlat_ref_overview.md``\\n
.. note:: Update the documentation when updating this source file.
"""

import zlib

import numpy as np

from .data_type import DataType

__all__ = [
    "LatData",
    "LatDim",
    "lat_dim_number",
    "load_lat_data",
    "save_lat_data",
]

# Single runtime metadata table for the seven scalar LatData kinds.  Only the
# frozen header line and recommended extension are table data; the wire byte
# order, item size, NumPy dtype and complex/integer traits are all derived from
# the runtime DataType metadata below, so the codec has one generic I/O path
# rather than per-type implementations.  Char is the additive new kind (same
# line convention, no format-version bump) and uses `.latc`.
_LAT_KIND_INFO = {
    "ComplexD": (b"#!/usr/bin/env lat-io-glimpse\n", ".lat"),
    "RealD": (b"#!/usr/bin/env lat-io-glimpse\n", ".lat"),
    "ComplexF": (b"#!/usr/bin/env lat-io-real-f-glimpse\n", ".lat"),
    "RealF": (b"#!/usr/bin/env lat-io-real-f-glimpse\n", ".lat"),
    "Int": (b"#!/usr/bin/env lat-io-int-glimpse\n", ".lat"),
    "Long": (b"#!/usr/bin/env lat-io-long-glimpse\n", ".lat"),
    "Char": (b"#!/usr/bin/env lat-io-char-glimpse\n", ".latc"),
}
_LAT_HEADERS = {name: info[0] for name, info in _LAT_KIND_INFO.items()}
LAT_DATA_EXTENSIONS = {name: info[1] for name, info in _LAT_KIND_INFO.items()}

def _build_header_to_kinds():
    table = {}
    for name, header in _LAT_HEADERS.items():
        table.setdefault(header, []).append(name)
    return {header: tuple(names) for header, names in table.items()}

_HEADER_TO_KINDS = _build_header_to_kinds()
_LITTLE_DTYPES = {
    name: np.dtype(DataType.from_str(name).to_numpy()).newbyteorder("<")
    for name in _LAT_HEADERS
}

class LatDim:
    """One named dimension of a :class:`LatData` object."""

    __slots__ = ("indices", "name", "size")

    def __init__(self, name, size, indices=None):
        self.name = str(name)
        self.size = int(size)
        self.indices = [str(x) for x in indices] if indices else []

    def __repr__(self):
        return f"LatDim({self.name!r}, {self.size}, {self.indices!r})"

    def __eq__(self, other):
        if not isinstance(other, LatDim):
            return NotImplemented
        return (
            self.name == other.name
            and self.size == other.size
            and self.indices == other.indices
        )

    def __hash__(self):
        return hash((self.name, self.size, tuple(self.indices)))

def lat_dim_number(name, start, end, inc=1):
    """
    Return a :class:`LatDim` with numeric labels, mirroring
    ``qlat::lat_dim_number``.\n
    With ``start == 0`` and ``inc == 1`` the labels are omitted (the size is
    ``end + 1``); otherwise explicit string labels ``str(start), ...`` are
    stored.
    """
    start = int(start)
    end = int(end)
    inc = int(inc)
    if start == 0 and inc == 1:
        return LatDim(name, end + 1, [])
    labels = []
    i = start
    while i <= end:
        labels.append(str(i))
        i += inc
    return LatDim(name, len(labels), labels)

def _get_dtype_checked(dtype, op="LatData"):
    if not isinstance(dtype, DataType):
        raise TypeError(
            f"{op}: dtype must be a DataType member, got {type(dtype).__name__}"
        )
    name = dtype.to_str()
    if name not in _LAT_HEADERS:
        raise ValueError(f"{op}: invalid LatData dtype {name}")
    return name

def _dtype_from_name(name):
    return getattr(DataType, name)

def _canonical_dtype(dtype):
    return np.dtype(dtype.to_numpy())

class LatData:
    """
    Named-dimension numeric array with qlat's ``.lat`` file format.\n
    The logical shape is ``tuple(dim.size for dim in info())`` and the NumPy
    dtype is the element kind's canonical NumPy dtype (``complex128``,
    ``float64``, ``complex64``, ``float32``, ``int64``, ``int32`` or
    ``int8``).  ``np.asarray(ld)`` is a writable zero-copy view.\n
    ``LatData(dtype=...)`` starts empty; use :meth:`from_numpy` or load a file
    with :meth:`load` / :func:`load_lat_data` to fill it.
    """

    def __init__(self, *, dtype=None):
        self._dtype = DataType.ComplexD if dtype is None else dtype
        if not isinstance(self._dtype, DataType):
            raise TypeError(
                f"LatData: dtype must be a DataType member, got {type(self._dtype).__name__}"
            )
        _get_dtype_checked(self._dtype, "LatData")
        self._dims = []
        self._arr = np.zeros((0,), dtype=_canonical_dtype(self._dtype))

    # -- construction / metadata ----------------------------------------

    def _set_dims_array(self, dims, arr):
        dims = [
            d
            if isinstance(d, LatDim)
            else LatDim(d[0], d[1], d[2] if len(d) > 2 else [])
            for d in dims
        ]
        for dim in dims:
            if dim.size < 0:
                raise ValueError("LatData: negative dimension size")
        shape = tuple(dim.size for dim in dims)
        arr = np.asarray(arr, dtype=_canonical_dtype(self._dtype))
        if tuple(arr.shape) != shape:
            raise ValueError(
                f"LatData: data shape {tuple(arr.shape)} != dim shape {shape}"
            )
        self._dims = dims
        self._arr = np.ascontiguousarray(arr)

    @property
    def dtype(self):
        """The element-kind :class:`DataType` singleton."""
        return self._dtype

    @property
    def shape(self):
        """The logical shape tuple."""
        return tuple(dim.size for dim in self._dims)

    def is_scalar(self):
        """Return whether the object has zero logical dimensions."""
        return len(self._dims) == 0

    def is_empty(self):
        """Return whether the logical array has zero elements."""
        return self._arr.size == 0

    def is_complex(self):
        """Return whether the element kind is complex."""
        return self._dtype.is_complex

    def ndim(self):
        """Return the number of logical dimensions."""
        return len(self._dims)

    def dim_names(self):
        """Return the list of logical dimension names."""
        return [dim.name for dim in self._dims]

    def dim_sizes(self):
        """Return the list of logical dimension sizes."""
        return [dim.size for dim in self._dims]

    def dim_name(self, dim):
        """Return the name of dimension ``dim`` (int index or str name)."""
        return self._get_dim(dim).name

    def dim_size(self, dim):
        """Return the size of dimension ``dim`` (int index or str name)."""
        return self._get_dim(dim).size

    def dim_indices(self, dim, is_filling_default=False):
        """Return the string labels of dimension ``dim``."""
        d = self._get_dim(dim)
        out = list(d.indices)
        if is_filling_default:
            for j in range(len(out), d.size):
                out.append(str(-j - 1))
        return out

    def dim_idx(self, dim, idx):
        """Return the index of label ``idx`` within dimension ``dim``."""
        d = self._get_dim(dim)
        if not isinstance(idx, str):
            raise TypeError("idx must be a str")
        if d.indices:
            try:
                return int(d.indices.index(idx))
            except ValueError:
                pass
        try:
            value = int(idx)
        except ValueError:
            raise ValueError(f"LatData.dim_idx: unknown label {idx!r}") from None
        if 0 <= value < d.size:
            return value
        raise ValueError(f"LatData.dim_idx: unknown label {idx!r}")

    def info(self, dim=None):
        """
        Return ``[[name, size, labels], ...]`` for all dimensions, or the
        single ``[name, size, labels]`` entry when ``dim`` is given.
        """
        if dim is None:
            return [[d.name, d.size, list(d.indices)] for d in self._dims]
        d = self._get_dim(dim)
        return [d.name, d.size, list(d.indices)]

    def _get_dim(self, dim):
        if isinstance(dim, str):
            for d in self._dims:
                if d.name == dim:
                    return d
            raise KeyError(f"LatData: unknown dimension {dim!r}")
        idx = int(dim)
        if idx < 0:
            idx += len(self._dims)
        if not (0 <= idx < len(self._dims)):
            raise IndexError(f"LatData: dimension index out of range: {dim}")
        return self._dims[idx]

    # -- array bridge ---------------------------------------------------

    def __array__(self, dtype=None, copy=None):
        if dtype is None:
            arr = self._arr
        else:
            arr = self._arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    def to_numpy(self):
        """Return a writable copy of the logical array."""
        return self._arr.copy()

    def to_list(self):
        """Return the flattened logical data as a Python list."""
        return self._arr.ravel().tolist()

    def __getitem__(self, idx):
        return self._arr[idx]

    def __setitem__(self, idx, val):
        self._arr[idx] = val

    def __len__(self):
        return self._arr.shape[0] if self._arr.ndim > 0 else 0

    def from_numpy(self, val, dim_names=None, *, dtype=None):
        """Fill the object from a NumPy-compatible array and return ``self``."""
        if dtype is not None:
            self._dtype = dtype
            _get_dtype_checked(self._dtype, "LatData.from_numpy")
        arr = np.asarray(val)
        if dim_names is None:
            dim_names = [f"dim{i}" for i in range(arr.ndim)]
        if len(dim_names) != arr.ndim:
            raise ValueError(
                "LatData.from_numpy: dim_names length must match array ndim"
            )
        dims = [LatDim(name, size) for name, size in zip(dim_names, arr.shape)]
        target = _canonical_dtype(self._dtype)
        self._set_dims_array(dims, arr.astype(target, copy=False))
        return self

    def from_list(self, val, *, dtype=None):
        if not isinstance(val, list):
            raise TypeError("from_list: val must be a list")
        if self._arr.ndim > 0 and len(val) != self._arr.size and len(val) != 0:
            raise ValueError(
                "from_list: len(val) does not match the current element count"
            )
        if len(val) == 0:
            arr = np.zeros((0,), dtype=self._arr.dtype)
        else:
            arr = np.asarray(val)
            if arr.ndim != 1:
                raise ValueError(
                    "from_list: val must be a one-dimensional list of scalars"
                )
        if len(self._dims) == 0:
            return self.from_numpy(arr, ["i"], dtype=dtype)
        return self.from_numpy(arr.reshape(self.shape), dtype=dtype)

    def astype(self, dtype, *, casting="same_kind"):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"astype: dtype must be a DataType, got {type(dtype).__name__}"
            )
        source = np.asarray(self)
        converted = source.astype(_canonical_dtype(dtype), casting=casting, copy=True)
        out = LatData(dtype=dtype)
        out._dims = [LatDim(d.name, d.size, list(d.indices)) for d in self._dims]
        out._arr = np.ascontiguousarray(converted)
        return out

    def is_match(self, other):
        if not isinstance(other, LatData):
            raise TypeError("is_match: other must be a LatData")
        if self.dtype != other.dtype:
            return False
        return (
            self.dim_names() == other.dim_names()
            and self.dim_sizes() == other.dim_sizes()
        )

    def __imatmul__(self, other):
        if not isinstance(other, LatData):
            raise TypeError("__imatmul__: other must be a LatData")
        if other is self:
            return self
        self._dtype = other._dtype
        self._dims = [LatDim(d.name, d.size, list(d.indices)) for d in other._dims]
        self._arr = other._arr.copy()
        return self

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def bcast(self, root=0):
        return self

    def glb_sum_in_place(self):
        return self

    def glb_sum(self):
        return self.copy()

    def show(self):
        return str(self)

    def __str__(self):
        return (
            f"LatData(dtype={self._dtype.to_str()}, shape={self.shape!r},"
            f" dims={self.dim_names()!r})"
        )

    # -- .lat serialization ---------------------------------------------

    def _wire_header(self):
        name = _get_dtype_checked(self._dtype, "LatData.save")
        complex_kind = self._dtype.is_complex
        dims = list(self._dims)
        payload = (
            np.ascontiguousarray(self._arr)
            .astype(_LITTLE_DTYPES[name], copy=False)
            .tobytes()
        )
        crc = zlib.crc32(payload) & 0xFFFFFFFF
        wire_dims = [(d.name, d.size, d.indices) for d in dims]
        if complex_kind:
            wire_dims = wire_dims + [("re-im", 2, ["re", "im"])]
        lines = [_LAT_HEADERS[name].decode("ascii")]
        lines.append("data_size\n")
        lines.append(f"{len(payload)}\n")
        lines.append(f"ndim: {len(wire_dims)}\n")
        for dname, dsize, labels in wire_dims:
            line = f'"{dname}"[{dsize}]:'
            for label in labels:
                line += f' "{label}"'
            lines.append(line + "\n")
        lines.append(f"crc32: {crc:08X}\n")
        lines.append("END_HEADER\n")
        return "".join(lines).encode("utf-8"), payload

    def save_str(self):
        """Return the complete ``.lat`` file content as ``bytes``."""
        header, payload = self._wire_header()
        return header + payload

    def to_bytes(self):
        """Alias of :meth:`save_str` (qlat-ref convenience)."""
        return self.save_str()

    def save_node(self, path):
        """Write the ``.lat`` file to ``path``."""
        content = self.save_str()
        with open(path, "wb") as f:
            f.write(content)
        return len(content)

    def save(self, path):
        """Write the ``.lat`` file to ``path`` (single-node alias)."""
        return self.save_node(path)

    def load_str(self, content, *, dtype=None):
        """Load a ``.lat`` byte string and return ``self``."""
        if not isinstance(content, (bytes, bytearray, memoryview)):
            raise TypeError(
                f"LatData.load_str: content must be bytes; got {type(content).__name__}"
            )
        obj = _parse_lat_bytes(bytes(content), dtype=dtype)
        self._dtype = obj._dtype
        self._dims = obj._dims
        self._arr = obj._arr
        return self

    def load_node(self, path, *, dtype=None):
        """Load a ``.lat`` file from ``path`` and return ``self``."""
        with open(path, "rb") as f:
            content = f.read()
        return self.load_str(content, dtype=dtype)

    def load(self, path, *, dtype=None):
        """Load a ``.lat`` file from ``path`` and return ``self``."""
        return self.load_node(path, dtype=dtype)

    # -- convenience ----------------------------------------------------

    def copy(self, is_copying_data=True):
        """Return an independent copy (or an empty same-dtype object)."""
        out = LatData(dtype=self._dtype)
        if not is_copying_data:
            return out
        out._dims = [LatDim(d.name, d.size, list(d.indices)) for d in self._dims]
        out._arr = self._arr.copy()
        return out

    def qnorm(self):
        """Return the sum of squared magnitudes of the logical elements."""
        arr = np.asarray(self._arr)
        if np.iscomplexobj(arr):
            return float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        return float(np.sum(arr.astype(np.float64) ** 2))

    def __repr__(self):
        return (
            f"LatData(dtype={self._dtype.to_str()}, shape={self.shape},"
            f" info={self.info()!r})"
        )

def _parse_dim_line(line):
    text = line.decode("utf-8")
    if not text.startswith('"'):
        raise ValueError("LatData: malformed dim line")
    end_name = text.find('"', 1)
    if end_name < 0:
        raise ValueError("LatData: malformed dim name")
    name = text[1:end_name]
    pos = end_name + 1
    if pos >= len(text) or text[pos] != "[":
        raise ValueError("LatData: malformed dim size")
    end_size = text.find("]", pos)
    if end_size < 0:
        raise ValueError("LatData: malformed dim size")
    try:
        size = int(text[pos + 1 : end_size])
    except ValueError:
        raise ValueError("LatData: malformed dim size") from None
    if size < 0:
        raise ValueError("LatData: negative dim size")
    pos = end_size + 1
    if pos >= len(text) or text[pos] != ":":
        raise ValueError("LatData: malformed dim line")
    pos += 1
    labels = []
    while pos < len(text):
        if text[pos] != " ":
            raise ValueError("LatData: malformed dim labels")
        pos += 1
        if pos >= len(text) or text[pos] != '"':
            raise ValueError("LatData: malformed dim labels")
        pos += 1
        end_label = text.find('"', pos)
        if end_label < 0:
            raise ValueError("LatData: malformed dim labels")
        labels.append(text[pos:end_label])
        pos = end_label + 1
    return LatDim(name, size, labels)

def _parse_lat_bytes(content, *, dtype=None):
    # Header ends at the first END_HEADER\n.  Find the element-kind header.
    first_nl = content.find(b"\n")
    if first_nl < 0:
        raise ValueError("LatData: empty or malformed .lat content")
    first_line = content[: first_nl + 1]
    kinds = _HEADER_TO_KINDS.get(first_line)
    if kinds is None:
        raise ValueError(f"LatData: unknown element-kind header {first_line!r}")
    end_marker = b"END_HEADER\n"
    end = content.find(end_marker)
    if end < 0:
        raise ValueError("LatData: missing END_HEADER")
    header = content[: end + len(end_marker)]
    payload = content[end + len(end_marker) :]
    lines = header.split(b"\n")
    # lines[-1] == b"" after trailing newline
    if lines[-1] != b"":
        raise ValueError("LatData: malformed header ending")
    lines = lines[:-1]
    if not lines or lines[0] + b"\n" != first_line:
        raise ValueError("LatData: malformed element-kind header")
    idx = 1
    if idx >= len(lines) or lines[idx] != b"data_size":
        raise ValueError("LatData: missing data_size header line")
    idx += 1
    if idx >= len(lines):
        raise ValueError("LatData: missing data_size value")
    try:
        data_size = int(lines[idx].decode("ascii"))
    except ValueError:
        raise ValueError("LatData: malformed data_size value") from None
    idx += 1
    if idx >= len(lines) or not lines[idx].startswith(b"ndim: "):
        raise ValueError("LatData: malformed ndim header")
    try:
        ndim = int(lines[idx][6:].decode("ascii"))
    except ValueError:
        raise ValueError("LatData: malformed ndim header") from None
    idx += 1
    if ndim < 0 or ndim > 33:
        raise ValueError("LatData: ndim exceeds the limit of 32 logical dimensions")
    wire_dims = []
    for _ in range(ndim):
        if idx >= len(lines):
            raise ValueError("LatData: missing dim line")
        wire_dims.append(_parse_dim_line(lines[idx]))
        idx += 1
    if idx >= len(lines) or not lines[idx].startswith(b"crc32: "):
        raise ValueError("LatData: malformed crc32 line")
    try:
        crc = int(lines[idx][7:].decode("ascii"), 16)
    except ValueError:
        raise ValueError("LatData: malformed crc32 line") from None
    idx += 1
    if idx >= len(lines) or lines[idx] != b"END_HEADER":
        raise ValueError("LatData: missing END_HEADER")
    idx += 1
    if idx != len(lines):
        raise ValueError("LatData: trailing header lines")
    if len(payload) != data_size:
        raise ValueError(
            f"LatData: data_size {data_size} != payload length {len(payload)}"
        )
    calc_crc = zlib.crc32(payload) & 0xFFFFFFFF
    if calc_crc != crc:
        raise ValueError(
            f"LatData: crc32 mismatch (header {crc:08X}, data {calc_crc:08X})"
        )
    #
    # The frozen header line maps to one or more candidate kinds (the double
    # and float headers each cover a complex/real pair).  Select the candidate
    # generically at runtime from DataType metadata and the hidden re-im dim.
    candidates = [_dtype_from_name(name) for name in kinds]
    has_hidden = False
    if wire_dims:
        last = wire_dims[-1]
        if last.name == "re-im":
            if not (last.size == 2 and last.indices == ["re", "im"]):
                raise ValueError("LatData: ambiguous trailing re-im dimension")
            has_hidden = True
    matches = [dt for dt in candidates if dt.is_complex == has_hidden]
    if not matches:
        if has_hidden:
            raise ValueError("LatData: complex Int/Long/Char element kind is invalid")
        raise ValueError(
            f"LatData: element-kind header {first_line!r} cannot encode "
            f"dtype {kinds[0]}"
        )
    parsed_dtype = matches[0]
    parsed_name = parsed_dtype.to_str()
    logical_dims = list(wire_dims)
    if has_hidden:
        logical_dims = logical_dims[:-1]
    shape = tuple(d.size for d in logical_dims)
    elem_size = int(np.dtype(_LITTLE_DTYPES[parsed_name]).itemsize)
    expected = 1
    for size in shape:
        expected *= size
    if expected * elem_size != data_size:
        raise ValueError(
            f"LatData: payload size {data_size} does not match shape {shape}"
            f" for dtype {parsed_name}"
        )
    arr = np.frombuffer(payload, dtype=_LITTLE_DTYPES[parsed_name])
    arr = arr.astype(_canonical_dtype(parsed_dtype), copy=True).reshape(shape)
    out_dtype = parsed_dtype
    if dtype is not None:
        if not isinstance(dtype, DataType):
            raise TypeError("LatData.load: dtype must be a DataType member")
        _get_dtype_checked(dtype, "LatData.load")
        if dtype != parsed_dtype:
            arr = _cast_lat_array(arr, parsed_dtype, dtype)
            out_dtype = dtype
    obj = LatData(dtype=out_dtype)
    obj._dims = logical_dims
    obj._arr = arr
    return obj

def _cast_lat_array(arr, src_dtype, dst_dtype):
    """Cast a LatData logical array following qlat's scalar cast rules."""
    if dst_dtype.is_complex:
        if src_dtype.is_complex:
            vals = arr.astype(_canonical_dtype(dst_dtype), copy=False)
        else:
            vals = arr.astype(np.float64) + 0j
            vals = vals.astype(_canonical_dtype(dst_dtype), copy=False)
        return vals
    if src_dtype.is_complex:
        vals = np.real(arr)
    else:
        vals = arr
    if dst_dtype.is_integer:
        vals = np.trunc(np.asarray(vals, dtype=np.float64))
    return np.asarray(vals).astype(_canonical_dtype(dst_dtype), copy=False)

def load_lat_data(path, *, dtype=None):
    """Load and return a :class:`LatData` from a ``.lat`` file."""
    with open(path, "rb") as f:
        content = f.read()
    return _parse_lat_bytes(content, dtype=dtype)

def save_lat_data(path, ld):
    """Save a :class:`LatData` to ``path`` and return the byte length."""
    if not isinstance(ld, LatData):
        raise TypeError("save_lat_data: expected a LatData object")
    return ld.save(path)
