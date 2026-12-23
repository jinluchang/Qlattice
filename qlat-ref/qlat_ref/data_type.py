"""
Module ``qlat_ref.data_type``
=============================\n
Pure-NumPy metadata for the twenty-three canonical qlat field element types
(:class:`DataType`).  The object mirrors ``qlat_utils.types.DataType``:
singletons named after the C++ ``DataType`` members, with ``to_str``,
``to_numpy``, ``to_format``, ``to_itemsize`` and ``to_shape`` plus the
``from_str`` / ``from_numpy`` constructors and the ``Int64t`` / ``Int32t`` /
``Int8t`` aliases.\n
Unlike the Cython package, this module also carries the byte-level metadata
used by :mod:`qlat_ref.field_io` and :mod:`qlat_ref.lat_data`:
``leaf_numpy_dtype``, ``element_shape``, ``byte_size`` and
``storage_word_size``.\n
Documentation: ``docs/qlat-ref/qlat_ref_overview.md``\\n
.. note:: Update the documentation when updating this source file.
"""

import numpy as np

__all__ = ["DataType", "get_dtype"]

class _DataTypeMember:
    """Internal singleton token (helper)."""

    __slots__ = ("name",)

    def __init__(self, name):
        self.name = name

_DTYPE_CTOR_TOKEN = object()

class DataType:
    """
    Singleton selector for one of qlat's twenty-three canonical field element
    types.\n
    Values are the class attributes :attr:`RealD`, :attr:`RealF`,
    :attr:`ComplexD`, :attr:`ComplexF`, :attr:`Long`, :attr:`Int`, :attr:`Char`,
    :attr:`CoordinateD`, :attr:`Coordinate`, :attr:`ColorMatrix`,
    :attr:`ColorMatrixF`, :attr:`AdjointColorMatrix`,
    :attr:`AdjointColorMatrixF`, :attr:`WilsonMatrix`, :attr:`WilsonMatrixF`,
    :attr:`NonRelWilsonMatrix`, :attr:`NonRelWilsonMatrixF`,
    :attr:`IsospinMatrix`, :attr:`IsospinMatrixF`, :attr:`SpinMatrix`,
    :attr:`SpinMatrixF`, :attr:`WilsonVector`, :attr:`WilsonVectorF`.
    The members are singletons: ``DataType.ComplexD is DataType.ComplexD`` and
    ``DataType.Int8t is DataType.Char``.  The C++ ``DataType::None`` sentinel
    is internal and has no Python ``DataType`` member here.
    """

    __slots__ = ("_name",)

    def __init__(self, token=None):
        if token is not _DTYPE_CTOR_TOKEN:
            raise TypeError(
                "DataType values are singletons; use a DataType class "
                "attribute such as DataType.ComplexD or DataType.Char"
            )
        self._name = "ComplexD"

    def to_str(self):
        """Return the canonical member name (``"ComplexD"`` etc.)."""
        return self._name

    def __repr__(self):
        return "DataType." + self._name

    def __str__(self):
        return self._name

    def __eq__(self, other):
        if not isinstance(other, DataType):
            return NotImplemented
        return self._name == other._name

    def __ne__(self, other):
        result = self.__eq__(other)
        if result is NotImplemented:
            return NotImplemented
        return not result

    def __hash__(self):
        return hash(self._name)

    def __reduce__(self):
        return (_unpickle_data_type, (self._name,))

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self

    @classmethod
    def from_str(cls, value):
        """Return the singleton named ``value`` (aliases are accepted)."""
        if not isinstance(value, str):
            raise TypeError(
                f"DataType.from_str: expected str; got {type(value).__name__}"
            )
        try:
            return _DATA_TYPE_BY_NAME[value]
        except KeyError:
            raise ValueError(
                f"DataType.from_str: unsupported DataType name {value!r}; expected a "
                "DataType member name such as ComplexD, Char, or Coordinate"
            ) from None

    @classmethod
    def from_numpy(cls, value):
        """Return the singleton for a canonical leaf NumPy dtype."""
        if value is None:
            raise TypeError("DataType.from_numpy: None is not a NumPy dtype")
        try:
            dt = np.dtype(value)
        except TypeError:
            raise TypeError(
                f"DataType.from_numpy: invalid NumPy dtype {value!r}"
            ) from None
        except ValueError:
            raise ValueError(
                f"DataType.from_numpy: invalid NumPy dtype {value!r}"
            ) from None
        try:
            return _DATA_TYPE_BY_NUMPY_NAME[dt.name]
        except KeyError:
            raise ValueError(
                f"DataType.from_numpy: unsupported NumPy dtype {value!r}; supported "
                "leaf NumPy dtypes map to ComplexD, RealD, ComplexF, RealF, "
                "Long, Int, or Char"
            ) from None

    def to_numpy(self):
        """Return the canonical leaf NumPy dtype of the element."""
        try:
            return _DATA_TYPE_TO_NUMPY[self]
        except KeyError:
            raise RuntimeError(
                "DataType.to_numpy: invalid internal DataType value"
            ) from None

    def to_format(self):
        """Return the qlat struct/NumPy format character string."""
        try:
            return _DATA_TYPE_TO_FORMAT[self]
        except KeyError:
            raise RuntimeError(
                "DataType.to_format: invalid internal DataType value"
            ) from None

    def to_itemsize(self):
        """Return the byte size of one leaf numeric word/component."""
        try:
            return _DATA_TYPE_TO_ITEMSIZE[self]
        except KeyError:
            raise RuntimeError(
                "DataType.to_itemsize: invalid internal DataType value"
            ) from None

    def to_shape(self):
        """Return the inner element shape tuple (empty for scalar types)."""
        try:
            return _DATA_TYPE_TO_SHAPE[self]
        except KeyError:
            raise RuntimeError(
                "DataType.to_shape: invalid internal DataType value"
            ) from None

    # -- qlat-ref metadata (helpers used by the I/O modules) -------------

    @property
    def name(self):
        """The canonical member name (alias of :meth:`to_str`)."""
        return self._name

    @property
    def leaf_numpy_dtype(self):
        """The NumPy dtype of one leaf component (e.g. complex128)."""
        return self.to_numpy()

    @property
    def element_shape(self):
        """The C-order inner element shape (alias of :meth:`to_shape`)."""
        return self.to_shape()

    @property
    def byte_size(self):
        """The full byte size of one field element ``M``."""
        return self.to_itemsize() * _product(self.to_shape())

    @property
    def storage_word_size(self):
        """Word width swapped by the old field endianness helpers."""
        return _DATA_TYPE_TO_STORAGE_WORD_SIZE[self]

    @property
    def is_complex(self):
        """Whether the element is composed of complex numbers."""
        return self._name in _COMPLEX_DTYPES

    @property
    def is_integer(self):
        """Whether the element is an integer scalar/vector type."""
        return self._name in ("Long", "Int", "Char", "Coordinate")

    @property
    def supports_precision_io(self):
        """Whether ``precision="float"/"double"`` raw-word I/O is supported."""
        return self._name not in ("Long", "Int", "Char", "Coordinate")

    @property
    def is_lat_data_scalar(self):
        """Whether this is one of the LatData element kinds."""
        return self._name in _LAT_DATA_SCALAR_DTYPES

def _product(values):
    out = 1
    for value in values:
        out *= int(value)
    return out

def _make_data_type(name):
    dt = DataType(_DTYPE_CTOR_TOKEN)
    dt._name = name
    return dt

# Canonical registration order.  This is a name-based ordering only: it gives
# deterministic attribute/registration order and is not a numeric enum value
# or a wire code.  The C++ ``DataType::None`` sentinel is not a selectable
# qlat_ref element type and is not part of the Python registry.
_DATA_TYPE_CANONICAL_NAMES = (
    "RealD",
    "RealF",
    "ComplexD",
    "ComplexF",
    "Long",
    "Int",
    "Char",
    "CoordinateD",
    "Coordinate",
    "ColorMatrix",
    "ColorMatrixF",
    "AdjointColorMatrix",
    "AdjointColorMatrixF",
    "WilsonMatrix",
    "WilsonMatrixF",
    "NonRelWilsonMatrix",
    "NonRelWilsonMatrixF",
    "IsospinMatrix",
    "IsospinMatrixF",
    "SpinMatrix",
    "SpinMatrixF",
    "WilsonVector",
    "WilsonVectorF",
)

_DATA_TYPE_BY_NAME = {
    name: _make_data_type(name) for name in _DATA_TYPE_CANONICAL_NAMES
}
for _alias, _canonical in (
    ("Int64t", "Long"),
    ("Int32t", "Int"),
    ("Int8t", "Char"),
):
    _DATA_TYPE_BY_NAME[_alias] = _DATA_TYPE_BY_NAME[_canonical]

for _name, _dt in list(_DATA_TYPE_BY_NAME.items()):
    if _name in ("Int64t", "Int32t", "Int8t"):
        continue
    setattr(DataType, _name, _dt)
for _alias, _canonical in (
    ("Int64t", "Long"),
    ("Int32t", "Int"),
    ("Int8t", "Char"),
):
    setattr(DataType, _alias, _DATA_TYPE_BY_NAME[_canonical])

_COMPLEX_DTYPES = {
    "ComplexD",
    "ComplexF",
    "ColorMatrix",
    "WilsonMatrix",
    "NonRelWilsonMatrix",
    "IsospinMatrix",
    "SpinMatrix",
    "WilsonVector",
    "ColorMatrixF",
    "WilsonMatrixF",
    "NonRelWilsonMatrixF",
    "IsospinMatrixF",
    "SpinMatrixF",
    "WilsonVectorF",
}
_LAT_DATA_SCALAR_DTYPES = {
    "ComplexD",
    "RealD",
    "ComplexF",
    "RealF",
    "Long",
    "Int",
    "Char",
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
    _DATA_TYPE_BY_NAME["AdjointColorMatrix"]: np.dtype("float64"),
    _DATA_TYPE_BY_NAME["ColorMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["WilsonMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["IsospinMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["SpinMatrixF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["WilsonVectorF"]: np.dtype("complex64"),
    _DATA_TYPE_BY_NAME["AdjointColorMatrixF"]: np.dtype("float32"),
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

_DATA_TYPE_TO_FORMAT = {
    _DATA_TYPE_BY_NAME["ComplexD"]: "Zd",
    _DATA_TYPE_BY_NAME["RealD"]: "d",
    _DATA_TYPE_BY_NAME["ComplexF"]: "Zf",
    _DATA_TYPE_BY_NAME["RealF"]: "f",
    _DATA_TYPE_BY_NAME["Long"]: "q",
    _DATA_TYPE_BY_NAME["Int"]: "i",
    _DATA_TYPE_BY_NAME["ColorMatrix"]: "Zd",
    _DATA_TYPE_BY_NAME["WilsonMatrix"]: "Zd",
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"]: "Zd",
    _DATA_TYPE_BY_NAME["IsospinMatrix"]: "Zd",
    _DATA_TYPE_BY_NAME["SpinMatrix"]: "Zd",
    _DATA_TYPE_BY_NAME["WilsonVector"]: "Zd",
    _DATA_TYPE_BY_NAME["Char"]: "b",
    _DATA_TYPE_BY_NAME["Coordinate"]: "i",
    _DATA_TYPE_BY_NAME["CoordinateD"]: "d",
    _DATA_TYPE_BY_NAME["AdjointColorMatrix"]: "d",
    _DATA_TYPE_BY_NAME["ColorMatrixF"]: "Zf",
    _DATA_TYPE_BY_NAME["WilsonMatrixF"]: "Zf",
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrixF"]: "Zf",
    _DATA_TYPE_BY_NAME["IsospinMatrixF"]: "Zf",
    _DATA_TYPE_BY_NAME["SpinMatrixF"]: "Zf",
    _DATA_TYPE_BY_NAME["WilsonVectorF"]: "Zf",
    _DATA_TYPE_BY_NAME["AdjointColorMatrixF"]: "f",
}

_DATA_TYPE_TO_ITEMSIZE = {dt: dt.to_numpy().itemsize for dt in _DATA_TYPE_TO_NUMPY}

_DATA_TYPE_TO_SHAPE = {
    _DATA_TYPE_BY_NAME["ComplexD"]: (),
    _DATA_TYPE_BY_NAME["RealD"]: (),
    _DATA_TYPE_BY_NAME["ComplexF"]: (),
    _DATA_TYPE_BY_NAME["RealF"]: (),
    _DATA_TYPE_BY_NAME["Long"]: (),
    _DATA_TYPE_BY_NAME["Int"]: (),
    _DATA_TYPE_BY_NAME["ColorMatrix"]: (3, 3),
    _DATA_TYPE_BY_NAME["WilsonMatrix"]: (12, 12),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"]: (6, 6),
    _DATA_TYPE_BY_NAME["IsospinMatrix"]: (2, 2),
    _DATA_TYPE_BY_NAME["SpinMatrix"]: (4, 4),
    _DATA_TYPE_BY_NAME["WilsonVector"]: (12,),
    _DATA_TYPE_BY_NAME["Char"]: (),
    _DATA_TYPE_BY_NAME["Coordinate"]: (4,),
    _DATA_TYPE_BY_NAME["CoordinateD"]: (4,),
    _DATA_TYPE_BY_NAME["AdjointColorMatrix"]: (8, 8),
    _DATA_TYPE_BY_NAME["ColorMatrixF"]: (3, 3),
    _DATA_TYPE_BY_NAME["WilsonMatrixF"]: (12, 12),
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrixF"]: (6, 6),
    _DATA_TYPE_BY_NAME["IsospinMatrixF"]: (2, 2),
    _DATA_TYPE_BY_NAME["SpinMatrixF"]: (4, 4),
    _DATA_TYPE_BY_NAME["WilsonVectorF"]: (12,),
    _DATA_TYPE_BY_NAME["AdjointColorMatrixF"]: (8, 8),
}

_DATA_TYPE_TO_STORAGE_WORD_SIZE = {
    _DATA_TYPE_BY_NAME["ComplexD"]: 8,
    _DATA_TYPE_BY_NAME["RealD"]: 8,
    _DATA_TYPE_BY_NAME["ComplexF"]: 4,
    _DATA_TYPE_BY_NAME["RealF"]: 4,
    _DATA_TYPE_BY_NAME["Long"]: 8,
    _DATA_TYPE_BY_NAME["Int"]: 4,
    _DATA_TYPE_BY_NAME["ColorMatrix"]: 8,
    _DATA_TYPE_BY_NAME["WilsonMatrix"]: 8,
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrix"]: 8,
    _DATA_TYPE_BY_NAME["IsospinMatrix"]: 8,
    _DATA_TYPE_BY_NAME["SpinMatrix"]: 8,
    _DATA_TYPE_BY_NAME["WilsonVector"]: 8,
    _DATA_TYPE_BY_NAME["Char"]: 1,
    _DATA_TYPE_BY_NAME["Coordinate"]: 4,
    _DATA_TYPE_BY_NAME["CoordinateD"]: 8,
    _DATA_TYPE_BY_NAME["AdjointColorMatrix"]: 8,
    _DATA_TYPE_BY_NAME["ColorMatrixF"]: 4,
    _DATA_TYPE_BY_NAME["WilsonMatrixF"]: 4,
    _DATA_TYPE_BY_NAME["NonRelWilsonMatrixF"]: 4,
    _DATA_TYPE_BY_NAME["IsospinMatrixF"]: 4,
    _DATA_TYPE_BY_NAME["SpinMatrixF"]: 4,
    _DATA_TYPE_BY_NAME["WilsonVectorF"]: 4,
    _DATA_TYPE_BY_NAME["AdjointColorMatrixF"]: 4,
}

def _unpickle_data_type(name):
    return _DATA_TYPE_BY_NAME[name]

def get_dtype(value):
    """
    Resolve ``value`` to a :class:`DataType` singleton.\n
    Accepts a :class:`DataType`, one of its canonical names, one of the
    ``Int64t``/``Int32t``/``Int8t`` aliases, or a leaf NumPy dtype accepted by
    :meth:`DataType.from_numpy`.  This is a qlat-ref convenience helper.
    """
    if isinstance(value, DataType):
        return value
    if isinstance(value, str):
        return DataType.from_str(value)
    return DataType.from_numpy(value)
