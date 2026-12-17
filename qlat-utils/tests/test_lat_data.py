"""
Single-class :class:`qlat_utils.LatData` core behaviour.\n
This module is the dtype x shape matrix of the r5 single-class contract: the
six DataType storage values (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`,
`Int`) are run through the three shape categories (scalar `()`,
empty with a zero-size dim, and regular) wherever that is meaningful, with
explicit negative tests for unsupported dtypes/conversions.\n
The old four-class matrix (separate typed LatData classes) is deliberately
gone: only the single dtype-based ``LatData`` class remains, with no source
shim classes.  Legacy `.lat` bytes, the frozen fixture
corpus, pickle golden vectors and explicit dtype conversion live in
``tests/test_lat_data_serialization.py``.\n
There is no ``is_shaped``/``state``/unshaped parameter anywhere: every object
is exactly one of scalar, empty, or regular, and assertions below pin the
absence of the removed API so a regression is caught instead of silently
re-introducing a state field.\n
Buffer/view notes
-----------------
The view guards are a real contract, not an optimisation: every mutator that
replaces the shape or storage raises ``BufferError`` while a live view exists.
Two documented NumPy interactions have their own tests here:
- ``np.frombuffer(ld)`` (BUG-2, known limitation of NumPy's frombuffer path):
  the transitional ``Py_buffer`` is released, so ``view_count`` returns to 0
  and the guard is bypassed.  The pinned zero-copy idioms are
  ``np.asarray(ld)`` and ``memoryview(ld)`` (see
  ``test_frombuffer_is_a_documented_known_limitation``);
- the huge-empty shape (BUG-1, fixed in ``types.pyx``) must expose non-negative
  strides and ``nbytes == 0`` for both ``(0, M, M)`` and ``(M, M, 0)``; see
  ``test_huge_empty_memoryview_strides_are_non_negative``.  That regression may
  fail until the lockstep build includes the ``types.pyx`` fix.
"""

import copy
import gc
import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np
import qlat_utils as qu
from tests.helpers import EPS, QlatUtilsTestCase

### -------------------------------------------------------------------

CANONICAL_DTYPES = (
    qu.DataType.ComplexD,
    qu.DataType.RealD,
    qu.DataType.ComplexF,
    qu.DataType.RealF,
    qu.DataType.Long,
    qu.DataType.Int,
)

#: Buffer ``format`` and ``itemsize`` per canonical dtype (r5 buffer table).
BUFFER_INFO = {
    qu.DataType.ComplexD: ("Zd", 16),
    qu.DataType.RealD: ("d", 8),
    qu.DataType.ComplexF: ("Zf", 8),
    qu.DataType.RealF: ("f", 4),
    qu.DataType.Int: ("i", 4),
    qu.DataType.Long: ("q", 8),
}

#: The two legal huge-empty shapes of the BUG-1 regression (zero-size leading
#: dim and zero-size trailing dim; trailing products overflow ``Py_ssize_t``).
HUGE_EMPTY_INFO = (
    [["z", 0], ["a", 2147483647], ["b", 2147483647]],
    [["a", 2147483647], ["b", 2147483647], ["z", 0]],
)

### -------------------------------------------------------------------

def npdtype(dtype):
    """Return the NumPy dtype for a DataType or NumPy dtype-like value."""
    if isinstance(dtype, qu.DataType):
        return dtype.to_numpy()
    return np.dtype(dtype)

def as_datatype(dtype):
    """Return a DataType from a DataType or NumPy dtype-like test input."""
    if isinstance(dtype, qu.DataType):
        return dtype
    return qu.DataType.from_numpy(npdtype(dtype))

def is_complex_dtype(dtype):
    return npdtype(dtype).kind == "c"

def is_integer_dtype(dtype):
    return npdtype(dtype).kind in ("i", "u")

def sample_scalar(dtype):
    """Return one deterministic nonzero scalar of ``dtype``."""
    npdt = npdtype(dtype)
    if npdt.kind == "c":
        return npdt.type(1.25 - 2.5j)
    if npdt.kind == "f":
        return npdt.type(1.25)
    return npdt.type(7)

def sample_array(dtype, shape):
    """Return a deterministic array of ``dtype`` and ``shape``."""
    npdt = npdtype(dtype)
    size = int(np.prod(shape))
    base = np.arange(1, size + 1, dtype=np.float64).reshape(shape)
    if npdt.kind == "c":
        return (base + 1j * (base + 0.5)).astype(npdt)
    return base.astype(npdt)

def make_case(dtype, shape_name):
    """Return a ``LatData`` of ``dtype`` in the scalar/empty/regular case."""
    dt = as_datatype(dtype)
    if shape_name == "scalar":
        ld = qu.LatData(dtype=dt)
        ld.from_numpy(np.asarray(sample_scalar(dt), dtype=dt.to_numpy()))
        return ld
    if shape_name == "empty":
        return qu.mk_lat_data([["t", 0]], dtype=dt)
    if shape_name == "regular":
        ld = qu.mk_lat_data([["t", 2, ["t0", "t1"]], ["p", 3]], dtype=dt)
        ld.from_numpy(sample_array(dt, (2, 3)))
        return ld
    raise AssertionError(f"unknown shape case {shape_name}")

def make_zero_case(dtype, shape_name):
    """Return the same case as :func:`make_case` with all-zero values."""
    dt = as_datatype(dtype)
    if shape_name == "scalar":
        return qu.LatData(dtype=dt)
    if shape_name == "empty":
        return qu.mk_lat_data([["t", 0]], dtype=dt)
    return qu.mk_lat_data([["t", 2, ["t0", "t1"]], ["p", 3]], dtype=dt)

def expected_scalar_mul(arr, factor, dtype):
    """Expected scalar product for in-range test values."""
    npdt = npdtype(dtype)
    if npdt.kind == "i":
        iv = int(factor)
        values = [int(x) * iv for x in np.asarray(arr).ravel()]
        return np.asarray(values, dtype=npdt).reshape(np.asarray(arr).shape)
    if npdt.kind == "f":
        if npdt == np.dtype("float32"):
            return (
                np.asarray(arr, dtype=np.float32) * np.float32(float(factor))
            ).astype(np.float32)
        return (np.asarray(arr, dtype=np.float64) * float(factor)).astype(np.float64)
    if npdt.kind == "c":
        c = complex(factor)
        real = np.asarray(arr).real.astype(np.float64)
        imag = np.asarray(arr).imag.astype(np.float64)
        if npdt == np.dtype("complex64"):
            real = real.astype(np.float32)
            imag = imag.astype(np.float32)
            fr = np.float32(c.real)
            fi = np.float32(c.imag)
            rr = (real * fr - imag * fi).astype(np.float32)
            ri = (real * fi + imag * fr).astype(np.float32)
            out = np.empty(np.asarray(arr).shape, dtype=np.complex64)
            out.real = rr
            out.imag = ri
            return out
        rr = real * c.real - imag * c.imag
        ri = real * c.imag + imag * c.real
        out = np.empty(np.asarray(arr).shape, dtype=np.complex128)
        out.real = rr
        out.imag = ri
        return out
    raise AssertionError(f"unsupported dtype {npdt}")

def case_shape(shape_name):
    return {
        "scalar": (),
        "empty": (0,),
        "regular": (2, 3),
    }[shape_name]

### -------------------------------------------------------------------

class TestDataTypeClass(QlatUtilsTestCase):
    """Python/Cython DataType singleton wrapper around qlat::DataType."""

    MEMBER_NUMPY = (
        ("ComplexD", "complex128"),
        ("RealD", "float64"),
        ("ComplexF", "complex64"),
        ("RealF", "float32"),
        ("Long", "int64"),
        ("Int", "int32"),
    )

    def test_six_singletons_and_public_constants(self):
        self.assertIs(qu.types.DataType, qu.DataType)
        for old_name in (
            "Complex128",
            "Float64",
            "Complex64",
            "Float32",
            "Int32",
            "Int64",
        ):
            with self.subTest(old_name=old_name):
                self.assertFalse(hasattr(qu.DataType, old_name))
        self.assertIs(qu.c.DataType, qu.DataType)
        values = tuple(getattr(qu.DataType, name) for name, _ in self.MEMBER_NUMPY)
        self.assertEqual(len(values), 6)
        self.assertEqual(len(set(values)), 6)
        self.assertEqual(qu.SUPPORTED_DTYPES, values)
        self.assertIs(qu.DEFAULT_DTYPE, qu.DataType.ComplexD)
        for name, numpy_name in self.MEMBER_NUMPY:
            dt = getattr(qu.DataType, name)
            with self.subTest(name=name):
                self.assertIsInstance(dt, qu.DataType)
                self.assertIs(dt, qu.DataType.from_str(name))
                self.assertIs(dt, qu.DataType.from_numpy(np.dtype(numpy_name)))
                self.assertEqual(dt.to_str(), name)
                self.assertEqual(str(dt), name)
                self.assertEqual(repr(dt), "DataType." + name)
                self.assertEqual(dt.to_numpy(), np.dtype(numpy_name))
                self.assertTrue(dt.to_numpy().isnative)
                self.assertNotIsInstance(dt, int)
        self.assertIsNot(qu.DataType.ComplexD, qu.DataType.RealD)

    def test_class_is_not_a_raw_int_and_rejects_direct_construction(self):
        for dt in CANONICAL_DTYPES:
            with self.subTest(dtype=dt):
                self.assertNotIsInstance(dt, int)
                with self.assertRaises(TypeError):
                    int(dt)
        for args in ((), (1,), (qu.DataType.ComplexD,), ("ComplexD",)):
            with self.subTest(args=args), self.assertRaises(TypeError):
                qu.DataType(*args)

    def test_equality_hash_and_dict_membership(self):
        for dt in CANONICAL_DTYPES:
            with self.subTest(dtype=dt):
                self.assertEqual(dt, dt)
                self.assertFalse(dt != dt)
                self.assertEqual(hash(dt), hash(dt))
                self.assertIs({dt: "ok"}[dt], "ok")
                self.assertEqual(dt, qu.DataType.from_str(str(dt)))
                self.assertEqual(dt, qu.DataType.from_numpy(dt.to_numpy()))
                for other in (
                    "ComplexD",
                    "complex128",
                    1,
                    None,
                    np.dtype("complex128"),
                ):
                    self.assertFalse(dt == other)
                    self.assertTrue(dt != other)
        hashes = {hash(dt) for dt in CANONICAL_DTYPES}
        self.assertEqual(len(hashes), 6)

    def test_from_str_accepts_member_names_only(self):
        for name, _ in self.MEMBER_NUMPY:
            self.assertIs(qu.DataType.from_str(name), getattr(qu.DataType, name))
        for bad in (
            "complex128",
            "float64",
            "complex64",
            "float32",
            "int32",
            "int64",
            "Complex128",
            "f4",
            "<f8",
            ">f8",
            "RealD ",
            " RealD",
            "realD",
            "",
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                qu.DataType.from_str(bad)
        for bad in (None, 1, np.dtype("complex128"), qu.DataType.ComplexD):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                qu.DataType.from_str(bad)

    def test_from_numpy_accepts_dtype_like_and_maps_canonical_dtypes(self):
        for name, numpy_name in self.MEMBER_NUMPY:
            dt = getattr(qu.DataType, name)
            npdt = np.dtype(numpy_name)
            spellings = (
                npdt,
                numpy_name,
                dt.to_numpy(),
                "<" + npdt.str[1:],
                ">" + npdt.str[1:],
            )
            for spelling in spellings:
                with self.subTest(name=name, spelling=spelling):
                    self.assertIs(qu.DataType.from_numpy(spelling), dt)
        self.assertIs(qu.DataType.from_numpy(np.float32), qu.DataType.RealF)
        self.assertIs(qu.DataType.from_numpy(np.int64), qu.DataType.Long)
        self.assertIs(qu.DataType.from_numpy("f4"), qu.DataType.RealF)
        self.assertIs(qu.DataType.from_numpy("<f8"), qu.DataType.RealD)
        self.assertIs(qu.DataType.from_numpy(">f8"), qu.DataType.RealD)
        for bad in (
            np.dtype("float16"),
            np.float16,
            np.dtype("bool"),
            np.dtype("object"),
            "float16",
            "bool",
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                qu.DataType.from_numpy(bad)
        for bad in (None, 5, object(), "not-a-dtype", "ComplexD"):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                qu.DataType.from_numpy(bad)

    def test_to_numpy_is_canonical_native_numpy_dtype(self):
        for name, numpy_name in self.MEMBER_NUMPY:
            dt = getattr(qu.DataType, name)
            npdt = dt.to_numpy()
            with self.subTest(name=name):
                self.assertIsInstance(npdt, np.dtype)
                self.assertEqual(npdt, np.dtype(numpy_name))
                self.assertEqual(npdt.name, numpy_name)
                self.assertEqual(npdt.byteorder, "=")
                self.assertIs(npdt, dt.to_numpy())

    def test_pickle_copy_and_repr_round_trip_preserve_identity(self):
        for dt in CANONICAL_DTYPES:
            for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
                with self.subTest(dtype=dt, protocol=protocol):
                    self.assertIs(pickle.loads(pickle.dumps(dt, protocol)), dt)
            self.assertIs(copy.copy(dt), dt)
            self.assertIs(copy.deepcopy(dt), dt)
            self.assertIs(qu.DataType.from_str(dt.to_str()), dt)
            self.assertEqual(repr(dt), "DataType." + dt.to_str())

class TestLatDataDtypeModel(QlatUtilsTestCase):
    """DataType-only dtype API, constants, normalization and rejection."""

    def test_supported_dtypes_and_default(self):
        self.assertIs(qu.DEFAULT_DTYPE, qu.DataType.ComplexD)
        self.assertEqual(qu.SUPPORTED_DTYPES, CANONICAL_DTYPES)
        self.assertIsInstance(qu.DEFAULT_DTYPE, qu.DataType)
        for dt in qu.SUPPORTED_DTYPES:
            self.assertIsInstance(dt, qu.DataType)

    def test_lat_data_default_is_complex128_scalar(self):
        ld = qu.LatData()
        self.assertIsInstance(ld.dtype, qu.DataType)
        self.assertIs(ld.dtype, qu.DataType.ComplexD)
        self.assertEqual(ld.dtype, qu.DEFAULT_DTYPE)
        self.assertEqual(ld.shape, ())
        self.assertTrue(ld.is_scalar())
        self.assertFalse(ld.is_empty())
        self.assertTrue(ld.is_complex())
        self.assertEqual(ld.ndim(), 0)
        self.assertEqual(ld.info(), [])
        self.assertEqual(ld.to_list(), [0j])
        arr = np.asarray(ld)
        self.assertEqual(arr.shape, ())
        self.assertIsInstance(arr.dtype, np.dtype)
        self.assertEqual(arr.dtype, np.dtype("complex128"))
        self.assertEqual(arr.size, 1)
        self.assertIsInstance(ld.to_numpy().dtype, np.dtype)
        self.assertEqual(ld.to_numpy().dtype, np.dtype("complex128"))

    def test_constructor_scalar_for_every_dtype(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.LatData(dtype=dtype)
                self.assertIs(ld.dtype, dtype)
                self.assertEqual(ld.shape, ())
                self.assertTrue(ld.is_scalar())
                self.assertFalse(ld.is_empty())
                self.assertEqual(ld.is_complex(), is_complex_dtype(dtype))
                self.assertEqual(ld.to_list(), [0])
                arr = np.asarray(ld)
                self.assertEqual(arr.shape, ())
                self.assertEqual(arr.dtype, npdtype(dtype))
                self.assertIsInstance(ld.to_numpy().dtype, np.dtype)
                self.assertEqual(ld.to_numpy().dtype, npdtype(dtype))

    def test_dtype_argument_rejects_all_non_datatype_values(self):
        canonical = ("complex128", "float64", "complex64", "float32", "int64", "int32")
        member_names = ("ComplexD", "RealD", "ComplexF", "RealF", "Long", "Int")
        bad_values = (
            list(canonical)
            + list(member_names)
            + [
                "f4",
                "<f8",
                ">f8",
                "not-a-dtype",
                "float16",
                "Complex128",
                np.dtype("complex128"),
                np.dtype("float32"),
                np.dtype("float16"),
                np.complex128,
                np.float32,
                np.int32,
                complex,
                float,
                int,
                5,
                1.5,
                True,
                object(),
                ["complex128"],
                qu.ElemTypeRealD,
            ]
        )
        for bad in bad_values:
            with self.subTest(bad=bad):
                with self.assertRaises(TypeError):
                    qu.LatData(dtype=bad)
                with self.assertRaises(TypeError):
                    qu.mk_lat_data([["t", 1]], dtype=bad)

    def test_dtype_argument_is_datatype_only_for_all_apis(self):
        bad = "complex128"
        arr = np.array([1, 2])
        content = qu.LatData(dtype=qu.DataType.RealD).save_str()
        with tempfile.TemporaryDirectory() as td:
            path = os.path.join(td, "dtype-argument.lat")
            with open(path, "wb") as f:
                f.write(content)
            with self.assertRaises(ValueError):
                qu.load_lat_data(path, dtype=bad)
            ld = qu.LatData()
            with self.assertRaises(ValueError):
                ld.load(path, dtype=bad)
            with self.assertRaises(TypeError):
                ld.load_node(path, dtype=bad)
            with self.assertRaises(TypeError):
                ld.load_str(content, dtype=bad)
        with self.assertRaises(TypeError):
            ld.set_info([], dtype=bad)
        with self.assertRaises(TypeError):
            ld.set_dim_sizes([], dtype=bad)
        with self.assertRaises(TypeError):
            ld.from_numpy(arr, dtype=bad)
        with self.assertRaises(TypeError):
            ld.from_list([1, 2], dtype=bad)
        with self.assertRaises(TypeError):
            ld.astype(bad)
        with self.assertRaises(TypeError):
            ld.astype(None)
        for bad_value in (
            np.dtype("complex128"),
            np.complex128,
            "RealD",
            5,
            True,
        ):
            with self.subTest(bad=bad_value), self.assertRaises(TypeError):
                qu.LatData(dtype=bad_value)

    def test_legacy_alias_table_is_removed(self):
        self.assertFalse(hasattr(qu.lat_data, "_DTYPE_ALIASES"))
        self.assertFalse(hasattr(qu, "_DTYPE_ALIASES"))
        for alias in ("ComplexD", "RealD", "ComplexF", "RealF", "Long", "Int"):
            with self.subTest(alias=alias):
                with self.assertRaises(TypeError):
                    qu.LatData(dtype=alias)
                with self.assertRaises(TypeError):
                    qu.mk_lat_data([["t", 1]], dtype=alias)
                # The member name is only a DataType token, not a dtype= input.
                self.assertIs(
                    qu.DataType.from_str(alias),
                    getattr(qu.DataType, alias),
                )

    def test_elemtype_classes_are_not_dtype_inputs(self):
        for name in (
            "ElemTypeRealD",
            "ElemTypeRealF",
            "ElemTypeComplexD",
            "ElemTypeComplexF",
            "ElemTypeInt",
            "ElemTypeLong",
            "ElemTypeChar",
        ):
            with self.subTest(name=name):
                elem_type = getattr(qu, name)
                with self.assertRaises(TypeError):
                    qu.LatData(dtype=elem_type)
                with self.assertRaises(TypeError):
                    qu.mk_lat_data([["t", 1]], dtype=elem_type)

    def test_mk_lat_data_default_and_explicit_dtypes(self):
        default = qu.mk_lat_data([["t", 2]])
        self.assertIs(default.dtype, qu.DataType.ComplexD)
        self.assertEqual(default.shape, (2,))
        self.assertFalse(default.is_scalar())
        self.assertFalse(default.is_empty())
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.mk_lat_data([["t", 2]], dtype=dtype)
                self.assertIs(ld.dtype, dtype)
                self.assertEqual(ld.shape, (2,))
                self.assertEqual(ld.to_list(), [0, 0])

    def test_mk_lat_data_empty_info_is_the_default_scalar(self):
        ld = qu.mk_lat_data([])
        self.assertIs(ld.dtype, qu.DEFAULT_DTYPE)
        self.assertEqual(ld.shape, ())
        self.assertTrue(ld.is_scalar())
        self.assertEqual(ld.to_list(), [0j])
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.mk_lat_data([], dtype=dtype)
                self.assertEqual(ld.shape, ())
                self.assertIs(ld.dtype, dtype)
                self.assertEqual(ld.to_list(), [0])

    def test_repr_uses_datatype_repr(self):
        self.assertEqual(
            repr(qu.LatData(dtype=qu.DataType.RealF)),
            "LatData(dtype=DataType.RealF, shape=())",
        )
        ld = qu.mk_lat_data([["t", 2]])
        self.assertEqual(repr(ld), "LatData(dtype=DataType.ComplexD, shape=(2,))")

    def test_no_state_or_is_shaped_api(self):
        ld = qu.LatData()
        for name in ("state", "is_shaped", "unshaped"):
            with self.subTest(name=name):
                self.assertFalse(hasattr(ld, name))
                self.assertFalse(hasattr(qu.LatData, name))
        self.assertFalse(hasattr(qu, "LatDataState"))
        for kwargs in (
            {"is_shaped": True},
            {"state": "scalar"},
            {"is_complex": True},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(TypeError):
                qu.LatData(**kwargs)
        with self.assertRaises(TypeError):
            qu.LatData(True)
        with self.assertRaises(TypeError):
            qu.mk_lat_data([["t", 1]], is_complex=True)

### -------------------------------------------------------------------

class TestLatDataShapeModel(QlatUtilsTestCase):
    """Scalar, empty and regular shapes are mutually exclusive and complete."""

    def test_shape_predicates_and_accessors_for_the_three_categories(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    shape = case_shape(shape_name)
                    self.assertEqual(ld.shape, shape)
                    self.assertEqual(ld.dim_sizes(), list(shape))
                    self.assertEqual(ld.ndim(), len(shape))
                    self.assertTrue(ld.is_match(ld))
                    if shape_name == "scalar":
                        self.assertTrue(ld.is_scalar())
                        self.assertFalse(ld.is_empty())
                    elif shape_name == "empty":
                        self.assertFalse(ld.is_scalar())
                        self.assertTrue(ld.is_empty())
                    else:
                        self.assertFalse(ld.is_scalar())
                        self.assertFalse(ld.is_empty())
                    # Every object is exactly one of the three categories.
                    self.assertEqual(
                        int(ld.is_scalar()) + int(ld.is_empty()),
                        1 if shape_name != "regular" else 0,
                    )

    def test_scalar_construction_paths(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                paths = []
                paths.append(qu.LatData(dtype=dtype))
                paths.append(qu.mk_lat_data([], dtype=dtype))
                ld = qu.LatData(dtype=dtype)
                ld.set_info([])
                paths.append(ld)
                ld = qu.LatData(dtype=dtype)
                ld.set_dim_sizes([])
                paths.append(ld)
                ld = qu.LatData(dtype=dtype)
                ld.from_numpy(np.asarray(sample_scalar(dtype), dtype=npdtype(dtype)))
                paths.append(ld)
                for path in paths:
                    self.assertEqual(path.dtype, as_datatype(dtype))
                    self.assertEqual(path.shape, ())
                    self.assertTrue(path.is_scalar())
                    self.assertFalse(path.is_empty())
                    self.assertEqual(path.ndim(), 0)
                    self.assertEqual(path.info(), [])

    def test_empty_construction_paths(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.mk_lat_data([["t", 0]], dtype=dtype)
                self.assertTrue(ld.is_empty())
                self.assertFalse(ld.is_scalar())
                self.assertEqual(ld.shape, (0,))
                self.assertEqual(ld.to_list(), [])
                self.assertEqual(ld.info(), [["t", 0, []]])
                ld2 = qu.LatData(dtype=dtype)
                ld2.set_info([["t", 0]])
                self.assertTrue(ld2.is_empty())
                ld3 = qu.LatData(dtype=dtype)
                ld3.set_dim_sizes([0])
                self.assertTrue(ld3.is_empty())
                self.assertEqual(ld3.shape, (0,))
                ld4 = qu.LatData(dtype=dtype)
                ld4.from_numpy(np.zeros((0,), dtype=npdtype(dtype)))
                self.assertTrue(ld4.is_empty())
                self.assertEqual(ld4.shape, (0,))
                ld5 = qu.LatData(dtype=dtype)
                ld5.from_list([])
                self.assertTrue(ld5.is_empty())
                self.assertEqual(ld5.info(), [["i", 0, []]])

    def test_empty_shapes_with_zero_in_either_position(self):
        for info, shape in (
            ([["t", 0], ["p", 2]], (0, 2)),
            ([["t", 2], ["p", 0]], (2, 0)),
            ([["a", 0], ["b", 0]], (0, 0)),
        ):
            with self.subTest(shape=shape):
                ld = qu.mk_lat_data(info, dtype=qu.DataType.Int)
                self.assertTrue(ld.is_empty())
                self.assertFalse(ld.is_scalar())
                self.assertEqual(ld.shape, shape)
                self.assertEqual(ld.to_list(), [])
                arr = np.asarray(ld)
                self.assertEqual(arr.shape, shape)
                self.assertEqual(arr.size, 0)

    def test_set_info_replaces_shape_and_zeroes_the_data(self):
        ld = make_case("float64", "regular")
        self.assertNotEqual(ld.to_list(), [0.0] * 6)
        ld.set_info([["u", 3], ["v", 2]])
        feedback = ld.to_list()
        self.assertEqual(feedback, [0.0] * 6)
        self.assertEqual(ld.info(), [["u", 3, []], ["v", 2, []]])
        self.assertEqual(ld.shape, (3, 2))
        # Two-entry rows clear old labels; scalar/empty replacements work too.
        ld.set_info([["t", 2], ["p", 3, ["p0", "p1"]]])
        self.assertEqual(ld.info(), [["t", 2, []], ["p", 3, ["p0", "p1"]]])
        ld.set_info([])
        self.assertEqual(ld.shape, ())
        self.assertTrue(ld.is_scalar())
        self.assertEqual(ld.to_list(), [0.0])
        ld.set_info([["t", 0]])
        self.assertTrue(ld.is_empty())
        self.assertEqual(ld.to_list(), [])

    def test_set_dim_sizes_replaces_shape_preserving_unchanged_names_and_labels(self):
        ld = qu.mk_lat_data(
            [["t", 2, ["t0", "t1"]], ["p", 3, ["a"]]], dtype=qu.DataType.Int
        )
        ld.set_dim_sizes([2, 4])
        self.assertEqual(ld.shape, (2, 4))
        # t kept its name/size/labels; p kept its name but grew, so its partial
        # labels are dropped (they no longer describe the dimension).
        self.assertEqual(ld.info(), [["t", 2, ["t0", "t1"]], ["p", 4, []]])
        self.assertEqual(ld.to_list(), [0] * 8)
        ld.set_dim_sizes([0])
        self.assertEqual(ld.shape, (0,))
        self.assertTrue(ld.is_empty())
        ld.set_dim_sizes([])
        self.assertEqual(ld.shape, ())
        self.assertTrue(ld.is_scalar())
        ld.set_dim_sizes([3], dtype=qu.DataType.RealD)
        self.assertEqual(ld.dtype, as_datatype("float64"))
        # On a non-scalar object a conflicting dtype is rejected.
        with self.assertRaises(ValueError):
            ld.set_dim_sizes([2], dtype=qu.DataType.Int)
        # Non-list / bad element types.
        with self.assertRaises(TypeError):
            ld.set_dim_sizes((2,))
        with self.assertRaises(TypeError):
            ld.set_dim_sizes([True])
        with self.assertRaises(TypeError):
            ld.set_dim_sizes(["2"])
        with self.assertRaises(ValueError):
            ld.set_dim_sizes([-1])
        with self.assertRaises(ValueError):
            ld.set_dim_sizes([2147483648])
        with self.assertRaises(ValueError):
            ld.set_dim_sizes([0] * 33)

    def test_initializer_dtype_rule(self):
        # Shape-() scalar: dtype= may set/change the dtype while establishing
        # the shape.  Non-scalar: dtype= must equal the current dtype.
        for target in CANONICAL_DTYPES:
            with self.subTest(target=target):
                ld = qu.mk_lat_data([], dtype=qu.DataType.RealD)
                ld.from_list([1, 2], dtype=target)
                self.assertEqual(ld.dtype, as_datatype(target))
                self.assertEqual(ld.shape, (2,))
                # Same-dtype explicit argument on the now non-scalar object.
                ld.from_list([sample_scalar(target)] * 2, dtype=target)
                self.assertEqual(ld.dtype, as_datatype(target))
        ld = qu.LatData(dtype=qu.DataType.RealD)
        ld.set_info([["t", 2]], dtype=qu.DataType.Int)
        self.assertEqual(ld.dtype, as_datatype("int32"))
        self.assertEqual(ld.shape, (2,))
        with self.assertRaises(ValueError):
            ld.set_info([["t", 2]], dtype=qu.DataType.RealD)
        with self.assertRaises(ValueError):
            ld.from_list([1, 2], dtype=qu.DataType.RealD)
        with self.assertRaises(ValueError):
            ld.from_numpy(np.zeros((2,), dtype=np.float32), dtype=qu.DataType.RealD)
        # An omitted dtype keeps the current storage dtype.
        ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
        ld.from_list([3, 4])
        self.assertEqual(ld.dtype, as_datatype("int32"))
        self.assertEqual(ld.to_list(), [3, 4])

    def test_from_numpy_scalar_target_establishes_shape_and_default_names(self):
        ld = qu.LatData()
        arr = np.arange(6, dtype=np.float64).reshape(2, 3)
        ld.from_numpy(arr)
        self.assertEqual(ld.dtype, as_datatype("complex128"))
        self.assertEqual(ld.shape, (2, 3))
        self.assertEqual(ld.dim_names(), ["i", "j"])
        np.testing.assert_array_equal(ld.to_numpy(), arr.astype("complex128"))
        # 0-d array into a shape-() scalar stays scalar.
        ld = qu.LatData()
        ld.from_numpy(np.asarray(2.5))
        self.assertTrue(ld.is_scalar())
        self.assertEqual(ld.shape, ())
        self.assertEqual(ld.to_list(), [2.5])
        # Explicit names are used for leading dims; extras are ignored.
        ld = qu.LatData()
        ld.from_numpy(np.zeros((2, 3)), ["x", "y", "z"])
        self.assertEqual(ld.dim_names(), ["x", "y"])
        with self.assertRaises(ValueError):
            qu.LatData().from_numpy(np.zeros((2, 3)), ["x"])
        with self.assertRaises(ValueError):
            qu.LatData().from_numpy(np.zeros((1,) * 27))
        with self.assertRaises(TypeError):
            qu.LatData().from_numpy([1, 2])
        with self.assertRaises(TypeError):
            qu.LatData().from_numpy(np.zeros((2,)), ("x",))

    def test_from_numpy_non_scalar_requires_matching_shape_and_names(self):
        ld = qu.mk_lat_data([["t", 2], ["p", 3]], dtype=qu.DataType.RealD)
        with self.assertRaises(ValueError):
            ld.from_numpy(np.zeros((3, 2)))
        with self.assertRaises(ValueError):
            ld.from_numpy(np.zeros((2, 3)), ["x", "p"])
        with self.assertRaises(ValueError):
            ld.from_numpy(np.zeros((2, 3)), ["t"])
        # Unchanged on failure.
        self.assertEqual(ld.shape, (2, 3))
        self.assertEqual(ld.to_list(), [0.0] * 6)
        # The documented names match and are accepted.
        ld.from_numpy(np.ones((2, 3)), ["t", "p"])
        self.assertEqual(ld.to_list(), [1.0] * 6)

    def test_from_numpy_conversion_rules(self):
        # dtype is never inferred from the input array; target dtype conversion
        # follows NumPy same_kind and leaves the object unchanged on error.
        for target in CANONICAL_DTYPES:
            for src in CANONICAL_DTYPES:
                with self.subTest(target=target, src=src):
                    ld = qu.LatData(dtype=target)
                    arr = sample_array(src, (2, 2))
                    allowed = np.can_cast(
                        npdtype(src), npdtype(target), casting="same_kind"
                    )
                    if allowed:
                        ld.from_numpy(arr)
                        self.assertEqual(ld.dtype, as_datatype(target))
                        self.assertEqual(ld.shape, (2, 2))
                        np.testing.assert_array_equal(
                            ld.to_numpy(), arr.astype(npdtype(target))
                        )
                    else:
                        with self.assertRaises(TypeError):
                            ld.from_numpy(arr)
                        self.assertTrue(ld.is_scalar())
                        self.assertEqual(ld.dtype, as_datatype(target))
                        self.assertEqual(ld.to_list(), [0])
        # Explicit dtype= on a scalar target is validated by the same rule.
        ld = qu.LatData(dtype=qu.DataType.RealD)
        with self.assertRaises(TypeError):
            ld.from_numpy(sample_array("complex128", (2,)))
        self.assertTrue(ld.is_scalar())

    def test_from_list_rules(self):
        # One-dimensional list of scalars; no tuples/ndarrays; no reshape abuse.
        with self.assertRaises(TypeError):
            qu.LatData().from_list((1, 2))
        with self.assertRaises(TypeError):
            qu.LatData().from_list(np.array([1, 2]))
        ld = qu.LatData()
        returned = ld.from_list([1, 2])
        self.assertIs(returned, ld)
        self.assertEqual(ld.shape, (2,))
        self.assertEqual(ld.info(), [["i", 2, []]])
        self.assertEqual(ld.to_list(), [1 + 0j, 2 + 0j])
        # Empty list on scalar creates an empty (0,) object.
        ld = qu.LatData()
        ld.from_list([])
        self.assertTrue(ld.is_empty())
        self.assertEqual(ld.shape, (0,))
        self.assertEqual(ld.info(), [["i", 0, []]])
        # Explicit dtype on scalar establishes dtype; on non-scalar conflict.
        ld = qu.LatData(dtype=qu.DataType.RealD)
        ld.from_list([1, 2], dtype=qu.DataType.Int)
        self.assertEqual(ld.dtype, as_datatype("int32"))
        self.assertEqual(ld.to_list(), [1, 2])
        with self.assertRaises(ValueError):
            ld.from_list([1, 2], dtype=qu.DataType.RealD)
        # Non-scalar target keeps its shape/names and reshapes the flat list.
        ld = qu.mk_lat_data([["t", 2], ["p", 2]], dtype=qu.DataType.Int)
        ld.from_list([5, 6, 7, 8])
        self.assertEqual(ld.shape, (2, 2))
        self.assertEqual(ld.info(), [["t", 2, []], ["p", 2, []]])
        self.assertEqual(ld.to_list(), [5, 6, 7, 8])
        with self.assertRaises(ValueError):
            ld.from_list([1, 2, 3])
        # An empty non-scalar target accepts only an empty list.
        empty = qu.mk_lat_data([["t", 0]], dtype=qu.DataType.Int)
        empty.from_list([])
        self.assertTrue(empty.is_empty())
        with self.assertRaises(ValueError):
            empty.from_list([1])
        # A non-empty target rejects an empty list (no implicit reshape).
        regular = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
        with self.assertRaises(ValueError):
            regular.from_list([])
        self.assertEqual(regular.shape, (2,))

    def test_to_list_and_to_numpy_are_copies(self):
        ld = make_case("int32", "regular")
        arr = ld.to_numpy()
        self.assertEqual(arr.dtype, npdtype("int32"))
        self.assertEqual(arr.shape, (2, 3))
        before = arr.copy()
        arr[0, 0] = 12345
        np.testing.assert_array_equal(ld.to_numpy(), before)
        as_list = ld.to_list()
        self.assertEqual(as_list, before.ravel().tolist())
        as_list[0] = -1
        self.assertEqual(ld.to_list()[0], int(before.ravel()[0]))

    def test_set_zero_zeroes_values_and_keeps_metadata(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    info = ld.info()
                    ld.set_zero()
                    self.assertEqual(ld.info(), info)
                    self.assertEqual(ld.dtype, as_datatype(dtype))
                    self.assertEqual(ld.shape, case_shape(shape_name))
                    if shape_name == "empty":
                        self.assertEqual(ld.to_list(), [])
                    else:
                        self.assertEqual(
                            ld.to_list(), [0] * int(np.prod(case_shape(shape_name)))
                        )

### -------------------------------------------------------------------

class TestLatDataMetadata(QlatUtilsTestCase):
    """Metadata, labels, dim accessors, dim_idx and metadata limits."""

    def test_info_round_trip_and_fresh_lists(self):
        ld = qu.mk_lat_data(
            [["t", 2, ["t0", "t1"]], ["p", 3, ["a"]]], dtype=qu.DataType.RealD
        )
        info = ld.info()
        self.assertEqual(
            info,
            [["t", 2, ["t0", "t1"]], ["p", 3, ["a"]]],
        )
        info[0][2].append("mutated")
        info[0][0] = "changed"
        self.assertEqual(ld.dim_name(0), "t")
        self.assertEqual(ld.dim_indices(0), ["t0", "t1"])
        self.assertEqual(ld.info(0), ["t", 2, ["t0", "t1"]])
        self.assertEqual(ld.info(1), ["p", 3, ["a"]])
        ld2 = qu.LatData(dtype=qu.DataType.RealD)
        ld2.set_info(ld.info())
        self.assertEqual(ld2.info(), ld.info())

    def test_dimension_accessors_and_index_errors(self):
        ld = qu.mk_lat_data(
            [["t", 2, ["t0", "t1"]], ["p", 3, ["a"]]], dtype=qu.DataType.RealD
        )
        self.assertEqual(ld.dim_names(), ["t", "p"])
        self.assertEqual(ld.dim_sizes(), [2, 3])
        self.assertEqual(ld.dim_name(0), "t")
        self.assertEqual(ld.dim_size(1), 3)
        self.assertEqual(ld.dim_indices(1), ["a"])
        self.assertEqual(ld.dim_indices(1, True), ["a", "-2", "-3"])
        for bad in (2, 3, -1, -2):
            with self.subTest(bad=bad):
                with self.assertRaises(IndexError):
                    ld.dim_name(bad)
                with self.assertRaises(IndexError):
                    ld.info(bad)
        for bad in (True, "0", 1.0, None):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                ld.dim_name(bad)

    def test_set_dim_name_labels_and_clearing(self):
        ld = qu.mk_lat_data([["t", 3], ["p", 2]], dtype=qu.DataType.RealD)
        ld.set_dim_name(0, "time", ["t0", "t1"])
        self.assertEqual(ld.info(0), ["time", 3, ["t0", "t1"]])
        self.assertEqual(ld.dim_name(0), "time")
        self.assertEqual(ld.dim_indices(0), ["t0", "t1"])
        # Partial labels (shorter than size) are preserved; non-str labels are
        # converted with str().
        ld.set_dim_name(0, "time", [0, 1])
        self.assertEqual(ld.dim_indices(0), ["0", "1"])
        # indices=None clears the labels but keeps the name.
        ld.set_dim_name(0, "time")
        self.assertEqual(ld.info(0), ["time", 3, []])
        with self.assertRaises(ValueError):
            ld.set_dim_name(0, "time", ["a", "b", "c", "d"])
        with self.assertRaises(ValueError):
            ld.set_dim_name(0, 5)
        with self.assertRaises(ValueError):
            ld.set_dim_name(0, "time", "abc")
        with self.assertRaises(IndexError):
            ld.set_dim_name(2, "x")
        # Arbitrary public names/labels survive set_dim_name/info, including
        # re-im and ~-prefixed names.
        ld2 = qu.mk_lat_data(
            [["re-im", 2, ["re", "im"]], ["~foo", 2, ["~a", "~b"]]],
            dtype=qu.DataType.RealD,
        )
        self.assertEqual(
            ld2.info(),
            [["re-im", 2, ["re", "im"]], ["~foo", 2, ["~a", "~b"]]],
        )
        ld2.set_dim_name(1, "~bar", ["~x"])
        self.assertEqual(ld2.info(1), ["~bar", 2, ["~x"]])

    def test_unicode_names_and_labels(self):
        ld = qu.mk_lat_data(
            [["时间", 2, ["零", "一"]], ["t", 1, ["é"]]], dtype=qu.DataType.RealD
        )
        self.assertEqual(ld.dim_name(0), "时间")
        self.assertEqual(ld.dim_indices(0), ["零", "一"])
        self.assertEqual(ld.dim_indices(1), ["é"])
        self.assertEqual(ld.dim_idx(0, "零"), 0)
        self.assertEqual(ld.dim_idx(1, "é"), 0)

    def test_dim_idx_unlabelled_dimension(self):
        ld = qu.mk_lat_data([["t", 4]], dtype=qu.DataType.Int)
        self.assertEqual(ld.dim_idx(0, "0"), 0)
        self.assertEqual(ld.dim_idx(0, "3"), 3)
        self.assertEqual(ld.dim_idx(0, "-1"), 0)
        self.assertEqual(ld.dim_idx(0, "-4"), 3)
        with self.assertRaises(KeyError):
            ld.dim_idx(0, "4")
        with self.assertRaises(KeyError):
            ld.dim_idx(0, "-5")
        with self.assertRaises(ValueError):
            ld.dim_idx(0, "abc")
        with self.assertRaises(ValueError):
            ld.dim_idx(0, "")
        with self.assertRaises(TypeError):
            ld.dim_idx(0, 0)

    def test_dim_idx_full_and_partial_labels(self):
        full = qu.mk_lat_data([["t", 3, ["a", "b", "c"]]], dtype=qu.DataType.Int)
        self.assertEqual(full.dim_idx(0, "a"), 0)
        self.assertEqual(full.dim_idx(0, "c"), 2)
        with self.assertRaises(KeyError):
            full.dim_idx(0, "x")
        with self.assertRaises(KeyError):
            full.dim_idx(0, "-1")
        partial = qu.mk_lat_data([["t", 3, ["a"]]], dtype=qu.DataType.Int)
        self.assertEqual(partial.dim_idx(0, "a"), 0)
        # Positions covered by partial labels cannot be addressed numerically.
        with self.assertRaises(KeyError):
            partial.dim_idx(0, "-1")
        with self.assertRaises(KeyError):
            partial.dim_idx(0, "0")
        self.assertEqual(partial.dim_idx(0, "-2"), 1)
        self.assertEqual(partial.dim_idx(0, "-3"), 2)
        with self.assertRaises(KeyError):
            partial.dim_idx(0, "-4")
        with self.assertRaises(ValueError):
            partial.dim_idx(0, "b")

    def test_dim_idx_duplicate_and_ambiguous_labels(self):
        dup = qu.mk_lat_data([["t", 2, ["a", "a"]]], dtype=qu.DataType.Int)
        self.assertEqual(dup.dim_indices(0), ["a", "a"])
        with self.assertRaises(ValueError):
            dup.dim_idx(0, "a")
        # With a full label list a unique substring is accepted (that is the
        # documented old dim_idx rule), while an ambiguous substring raises.
        full = qu.mk_lat_data([["t", 2, ["aa", "bb"]]], dtype=qu.DataType.Int)
        self.assertEqual(full.dim_idx(0, "aa"), 0)
        self.assertEqual(full.dim_idx(0, "a"), 0)
        ambiguous = qu.mk_lat_data([["t", 2, ["ab", "ac"]]], dtype=qu.DataType.Int)
        with self.assertRaises(ValueError):
            ambiguous.dim_idx(0, "a")

    def test_invalid_info_list_forms(self):
        bad_infos = [
            "not a list",
            (["t", 1],),
            [["t"]],
            [["t", 1, [], "extra"]],
            [["t", 1, "labels"]],
            [[5, 1]],
            [["t", -1]],
            [["t", 2147483648]],
            [["d%d" % i, 1] for i in range(33)],
        ]
        for info in bad_infos:
            with self.subTest(info=repr(info)[:60]):
                with self.assertRaises(ValueError):
                    qu.mk_lat_data(info)
        for size in (True, "2", 2.0, None):
            with self.subTest(size=size), self.assertRaises(TypeError):
                qu.mk_lat_data([["t", size]])
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["t", 1, ["a", "b"]]])
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["\ud800", 1]])
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["t", 1, ["\ud800"]]])

    def test_metadata_bounds_that_are_cheap_to_construct(self):
        # ndim 32 is the maximum; 33 is rejected (cheap: all dims size 0).
        info32 = [["d%d" % i, 0] for i in range(32)]
        ld = qu.mk_lat_data(info32, dtype=qu.DataType.RealD)
        self.assertEqual(len(ld.info()), 32)
        self.assertTrue(ld.is_empty())
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["d%d" % i, 0] for i in range(33)])
        # 1024-byte names and labels are allowed; 1025 is rejected.
        name1024 = "a" * 1024
        ld = qu.mk_lat_data([[name1024, 1], ["z", 0]], dtype=qu.DataType.RealD)
        self.assertEqual(ld.dim_name(0), name1024)
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["a" * 1025, 1], ["z", 0]], dtype=qu.DataType.RealD)
        label1024 = "b" * 1024
        ld = qu.mk_lat_data([["a", 1, [label1024]]], dtype=qu.DataType.RealD)
        self.assertEqual(ld.dim_indices(0), [label1024])
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["a", 1, ["b" * 1025]]], dtype=qu.DataType.RealD)
        ld2 = qu.mk_lat_data([["a", 1]], dtype=qu.DataType.RealD)
        with self.assertRaises(ValueError):
            ld2.set_dim_name(0, "a", ["b" * 1025])
        # The failed set_dim_name leaves the object unchanged.
        self.assertEqual(ld2.info(), [["a", 1, []]])
        # A trailing zero dim keeps huge sizes cheap: 2^31-1 is the max dim
        # size and is accepted on an empty shape; 2^31 is rejected.
        huge = qu.mk_lat_data([["a", 2147483647], ["z", 0]], dtype=qu.DataType.RealD)
        self.assertEqual(huge.dim_size(0), 2147483647)
        self.assertTrue(huge.is_empty())
        with self.assertRaises(ValueError):
            qu.mk_lat_data([["a", 2147483648], ["z", 0]], dtype=qu.DataType.RealD)

    def test_is_match(self):
        base = qu.mk_lat_data([["t", 2, ["a", "b"]], ["p", 3]], dtype=qu.DataType.Int)
        self.assertTrue(
            base.is_match(qu.mk_lat_data([["t", 2], ["p", 3]], dtype=qu.DataType.Int))
        )
        self.assertFalse(
            base.is_match(qu.mk_lat_data([["t", 2], ["p", 3]], dtype=qu.DataType.Long))
        )
        self.assertFalse(
            base.is_match(qu.mk_lat_data([["t", 2], ["q", 3]], dtype=qu.DataType.Int))
        )
        self.assertFalse(
            base.is_match(qu.mk_lat_data([["t", 2], ["p", 4]], dtype=qu.DataType.Int))
        )
        for shape_name in ("scalar", "empty", "regular"):
            with self.subTest(shape=shape_name):
                ld = make_case("complex128", shape_name)
                self.assertTrue(ld.is_match(ld.copy()))
        with self.assertRaises(TypeError):
            base.is_match([["t", 2]])
        with self.assertRaises(TypeError):
            base.is_match(3)

### -------------------------------------------------------------------

class TestLatDataConversionAndCopy(QlatUtilsTestCase):
    """``astype``, ``copy``, ``@=``, pickling shape and whole-object rules."""

    def test_astype_all_dtype_pairs(self):
        for src in CANONICAL_DTYPES:
            for dst in CANONICAL_DTYPES:
                with self.subTest(src=src, dst=dst):
                    ld = make_case(src, "regular")
                    before = src
                    if np.can_cast(npdtype(src), npdtype(dst), casting="same_kind"):
                        result = ld.astype(dst)
                        self.assertIsInstance(result, qu.LatData)
                        self.assertIsNot(result, ld)
                        self.assertEqual(result.dtype, as_datatype(dst))
                        self.assertEqual(result.info(), ld.info())
                        self.assertEqual(result.shape, ld.shape)
                        expected = ld.to_numpy().astype(npdtype(dst))
                        np.testing.assert_array_equal(result.to_numpy(), expected)
                        # Source unchanged (dtype and values).
                        self.assertEqual(ld.dtype, as_datatype(before))
                        self.assertEqual(ld.info(), result.info())
                    else:
                        with self.assertRaises(TypeError):
                            ld.astype(dst)
                        self.assertEqual(ld.dtype, as_datatype(src))
                        self.assertEqual(
                            ld.to_list(), make_case(src, "regular").to_list()
                        )

    def test_astype_unsafe_converts_every_pair(self):
        for src in CANONICAL_DTYPES:
            for dst in CANONICAL_DTYPES:
                with self.subTest(src=src, dst=dst):
                    ld = qu.LatData(dtype=src)
                    ld.from_numpy(np.asarray(sample_scalar(src), dtype=npdtype(src)))
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        result = ld.astype(dst, casting="unsafe")
                    self.assertEqual(result.dtype, as_datatype(dst))
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        expected = np.asarray(
                            sample_scalar(src), dtype=npdtype(src)
                        ).astype(npdtype(dst))
                    np.testing.assert_array_equal(result.to_numpy(), expected)

    def test_astype_same_dtype_is_a_fresh_copy_and_preserves_metadata(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = make_case(dtype, "regular")
                result = ld.astype(dtype)
                self.assertIsNot(result, ld)
                self.assertEqual(result.info(), ld.info())
                self.assertEqual(result.dtype, ld.dtype)
                self.assertTrue(np.array_equal(result.to_numpy(), ld.to_numpy()))
                np.asarray(result)[0, 0] = 99
                self.assertNotEqual(ld.to_numpy()[0, 0], 99)

    def test_astype_rejects_invalid_dtype_arguments(self):
        ld = make_case("float64", "regular")
        for bad in (
            "float16",
            "float64",
            "RealD",
            np.dtype("float64"),
            np.float64,
            5,
            None,
        ):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                ld.astype(bad)
        with self.assertRaises(ValueError):
            ld.astype(qu.DataType.RealD, casting="not-a-casting-rule")

    def test_copy_and_copy_without_data(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    dup = ld.copy()
                    self.assertIsNot(dup, ld)
                    self.assertEqual(dup.dtype, ld.dtype)
                    self.assertEqual(dup.info(), ld.info())
                    self.assertTrue(dup.is_match(ld))
                    self.assertEqual(dup.to_list(), ld.to_list())
                    self.assertEqual(ld.copy(False).dtype, as_datatype(dtype))
                    self.assertTrue(ld.copy(False).is_scalar())
                    self.assertEqual(ld.copy(False).shape, ())
                    self.assertEqual(ld.copy(False).info(), [])
                    self.assertEqual(ld.copy(False).to_list(), [0])
        # Data independence.
        ld = make_case("complex128", "regular")
        dup = ld.copy()
        np.asarray(dup)[0, 0] = 42 + 42j
        self.assertNotEqual(ld.to_numpy()[0, 0], 42 + 42j)
        # Labels are copied too and an edit of the copy does not mutate source.
        dup.set_dim_name(0, "x")
        self.assertEqual(ld.dim_name(0), "t")

    def test_copy_copy_deepcopy_and_return_types(self):
        ld = make_case("int32", "regular")
        a = copy.copy(ld)
        b = copy.deepcopy(ld)
        for other in (a, b):
            self.assertIsInstance(other, qu.LatData)
            self.assertIsNot(other, ld)
            self.assertEqual(other.to_list(), ld.to_list())
            self.assertEqual(other.info(), ld.info())
        self.assertIsInstance(ld.__copy__(), qu.LatData)
        self.assertIsInstance(ld.__deepcopy__({}), qu.LatData)

    def test_imatmul_adopts_dtype_metadata_and_values(self):
        for src in CANONICAL_DTYPES:
            for dst in CANONICAL_DTYPES:
                with self.subTest(src=src, dst=dst):
                    target = make_case(src, "regular")
                    rhs = make_case(dst, "regular")
                    rhs.set_dim_name(0, "u")
                    returned = target.__imatmul__(rhs)
                    self.assertIs(returned, target)
                    self.assertEqual(target.dtype, as_datatype(dst))
                    self.assertEqual(target.info(), rhs.info())
                    self.assertEqual(target.to_list(), rhs.to_list())
                    # Failure leaves target untouched.
                    snapshot = target.copy()
                    with self.assertRaises(TypeError):
                        target @= [1, 2, 3]
                    self.assertEqual(target.to_list(), snapshot.to_list())
                    self.assertEqual(target.info(), snapshot.info())

    def test_imatmul_self_assignment_and_type_errors(self):
        ld = make_case("complex64", "regular")
        before = ld.copy()
        self.assertIs(ld.__imatmul__(ld), ld)
        self.assertEqual(ld.to_list(), before.to_list())
        self.assertEqual(ld.info(), before.info())
        with self.assertRaises(TypeError):
            ld @= None
        with self.assertRaises(TypeError):
            ld @= np.zeros((2, 3), dtype="complex64")
        self.assertEqual(ld.info(), before.info())

    def test_imatmul_adopts_scalar_and_empty_shapes(self):
        target = make_case("int32", "regular")
        scalar = make_case("float64", "scalar")
        target @= scalar
        self.assertEqual(target.dtype, as_datatype("float64"))
        self.assertTrue(target.is_scalar())
        self.assertEqual(target.shape, ())
        self.assertEqual(target.to_list(), scalar.to_list())
        empty = make_case("complex128", "empty")
        target @= empty
        self.assertEqual(target.dtype, as_datatype("complex128"))
        self.assertTrue(target.is_empty())
        self.assertEqual(target.shape, (0,))
        self.assertEqual(target.info(), empty.info())

    def test_pickle_round_trip_of_all_shapes_and_dtypes(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                for protocol in range(6):
                    with self.subTest(dtype=dtype, shape=shape_name, protocol=protocol):
                        ld = make_case(dtype, shape_name)
                        data = pickle.dumps(ld, protocol=protocol)
                        loaded = pickle.loads(data)
                        self.assertIs(type(loaded), qu.LatData)
                        self.assertEqual(loaded.dtype, ld.dtype)
                        self.assertEqual(loaded.info(), ld.info())
                        self.assertEqual(loaded.to_list(), ld.to_list())
                        self.assertEqual(loaded.shape, ld.shape)

    def test_reduce_returns_base_class_and_new_state(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = make_case(dtype, "regular")
                reduced = ld.__reduce__()
                self.assertEqual(len(reduced), 3)
                self.assertIs(reduced[0], qu.LatData)
                self.assertEqual(reduced[1], ())
                self.assertEqual(reduced[2], ld.__getstate__())
                self.assertNotIn("state", reduced[2])

### -------------------------------------------------------------------

class TestLatDataArithmetic(QlatUtilsTestCase):
    """Addition/subtraction/multiplication, unary ops and qnorm."""

    def test_add_sub_all_dtypes_and_shapes(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    a = make_case(dtype, shape_name)
                    b = make_case(dtype, shape_name)
                    a_arr = a.to_numpy()
                    b_arr = b.to_numpy()
                    for op, expected in (
                        ("add", a_arr + b_arr),
                        ("sub", a_arr - b_arr),
                    ):
                        if op == "add":
                            result = a + b
                            inplace = a.copy()
                            returned = inplace.__iadd__(b)
                        else:
                            result = a - b
                            inplace = a.copy()
                            returned = inplace.__isub__(b)
                        self.assertIsInstance(result, qu.LatData)
                        self.assertEqual(result.dtype, as_datatype(dtype))
                        self.assertEqual(result.info(), a.info())
                        self.assertIs(returned, inplace)
                        self.assertEqual(inplace.info(), a.info())
                        self.assertEqual(inplace.dtype, as_datatype(dtype))
                        if shape_name == "empty":
                            self.assertEqual(result.to_list(), [])
                            self.assertEqual(inplace.to_list(), [])
                        else:
                            np.testing.assert_array_equal(
                                result.to_numpy(),
                                expected.astype(npdtype(dtype)).reshape(a_arr.shape),
                            )
                            np.testing.assert_array_equal(
                                inplace.to_numpy(),
                                expected.astype(npdtype(dtype)).reshape(a_arr.shape),
                            )
                        # Original operands unchanged.
                        np.testing.assert_array_equal(a.to_numpy(), a_arr)
                        np.testing.assert_array_equal(b.to_numpy(), b_arr)

    def test_add_sub_errors(self):
        a = make_case("int32", "regular")
        with self.assertRaises(TypeError):
            a + make_case("int64", "regular")
        with self.assertRaises(TypeError):
            a - make_case("int64", "regular")
        with self.assertRaises(ValueError):
            a + qu.mk_lat_data([["u", 2], ["p", 3]], dtype=qu.DataType.Int)
        with self.assertRaises(ValueError):
            a + qu.mk_lat_data([["t", 2], ["p", 4]], dtype=qu.DataType.Int)
        with self.assertRaises(TypeError):
            a + 1
        with self.assertRaises(TypeError):
            a - [1, 2]
        with self.assertRaises(TypeError):
            a.__iadd__(1)
        self.assertEqual(a.shape, (2, 3))

    def test_multiply_scalar_kind_matrix(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    if is_integer_dtype(dtype):
                        allowed = [2, np.int64(-3)]
                        rejected = [1.5, 2.0 + 0j, True]
                    elif is_complex_dtype(dtype):
                        allowed = [2, -1.5, 2 - 3j, 2.5 - 7.25j, np.float32(2.0)]
                        rejected = [True]
                    else:
                        allowed = [2, -1.5, 1 / 3, np.float64(0.5)]
                        rejected = [2 + 1j, True]
                    original = ld.to_numpy()
                    for factor in allowed:
                        with self.subTest(factor=factor):
                            expected = expected_scalar_mul(original, factor, dtype)
                            result = ld * factor
                            rresult = factor * ld
                            self.assertEqual(result.dtype, as_datatype(dtype))
                            self.assertEqual(result.info(), ld.info())
                            self.assertEqual(rresult.to_list(), result.to_list())
                            np.testing.assert_array_equal(result.to_numpy(), expected)
                            np.testing.assert_array_equal(rresult.to_numpy(), expected)
                            if shape_name != "empty":
                                local = ld.copy()
                                returned = local.__imul__(factor)
                                self.assertIs(returned, local)
                                self.assertEqual(local.to_list(), result.to_list())
                                np.testing.assert_array_equal(
                                    local.to_numpy(), expected
                                )
                            np.testing.assert_array_equal(ld.to_numpy(), original)
                    for factor in rejected:
                        with self.subTest(rejected=factor):
                            with self.assertRaises(TypeError):
                                ld * factor
                            with self.assertRaises(TypeError):
                                factor * ld
                    # Non-scalar objects are rejected for every dtype.
                    for factor in (np.array(2), "2", None, [2]):
                        with self.subTest(factor_type=type(factor).__name__):
                            with self.assertRaises(TypeError):
                                ld * factor
                    self.assertEqual(
                        ld.to_list(), make_case(dtype, shape_name).to_list()
                    )

    def test_complex128_scalar_mul_old_manual_formula(self):
        # For this value and factor the old double-precision manual formula
        # differs by 1 ULP from NumPy's complex multiply; the expected value
        # below is the old formula, which the DataView kernel must preserve.
        dtype = qu.DataType.ComplexD
        values = np.array(
            [-0.9891213503478509 - 0.6364636463709805j], dtype=np.complex128
        )
        factor = 2.5 - 7.25j
        ld = qu.LatData(dtype=dtype)
        ld.from_numpy(values)
        expected = expected_scalar_mul(values, factor, dtype)
        z = complex(values[0])
        manual = complex(
            z.real * factor.real - z.imag * factor.imag,
            z.real * factor.imag + z.imag * factor.real,
        )
        self.assertEqual(expected.tolist(), [manual])
        result = ld * factor
        self.assertEqual(result.dtype, dtype)
        self.assertEqual(result.to_list(), [manual])
        np.testing.assert_array_equal(result.to_numpy(), expected)
        local = ld.copy()
        local *= factor
        self.assertEqual(local.to_list(), [manual])

    def test_neg_and_pos(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = make_case(dtype, "regular")
                neg = -ld
                self.assertIsInstance(neg, qu.LatData)
                self.assertEqual(neg.dtype, ld.dtype)
                self.assertEqual(neg.info(), ld.info())
                if is_integer_dtype(dtype):
                    expected = [-int(x) for x in ld.to_list()]
                    self.assertEqual(neg.to_list(), expected)
                else:
                    np.testing.assert_array_equal(neg.to_numpy(), -ld.to_numpy())
                self.assertIs(ld.__pos__(), ld)

    def test_qnorm_real_complex_and_empty(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    value = ld.qnorm()
                    if is_integer_dtype(dtype):
                        self.assertIsInstance(value, int)
                    else:
                        self.assertIsInstance(value, float)
                    if shape_name == "empty":
                        self.assertEqual(value, 0)
                    else:
                        arr = ld.to_numpy().astype(np.complex128)
                        expected = float(np.sum(np.abs(arr) ** 2))
                        if is_integer_dtype(dtype):
                            expected = sum(int(x) ** 2 for x in ld.to_list())
                        self.assertLessEqual(
                            abs(float(value) - float(expected)),
                            max(EPS, EPS * abs(expected)),
                        )

    def test_qnorm_exact_integer_boundaries(self):
        for dtype, bits in ((qu.DataType.Int, 32), (qu.DataType.Long, 64)):
            min_v = -(1 << (bits - 1))
            max_v = (1 << (bits - 1)) - 1
            values = [min_v, max_v]
            ld = qu.LatData(dtype=dtype)
            ld.from_numpy(np.array(values, dtype=npdtype(dtype)))
            expected = sum(int(v) ** 2 for v in values)
            self.assertEqual(ld.qnorm(), expected)
            self.assertGreater(ld.qnorm(), (1 << 53))
        # Many large elements: the multiword integer accumulator stays exact.
        n = 1000
        vals = [2147483647] * n
        ld = qu.LatData(dtype=qu.DataType.Int)
        ld.from_numpy(np.array(vals, dtype=npdtype(qu.DataType.Int)))
        self.assertEqual(ld.qnorm(), n * 2147483647**2)

    def test_show_and_str_for_all_dtypes_and_shapes(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    text = ld.show()
                    self.assertIsInstance(text, str)
                    self.assertEqual(str(ld), text)
                    self.assertTrue(text.startswith("# "))
                    if is_complex_dtype(dtype):
                        self.assertIn("RE-VALUE", text)
                        self.assertIn("IM-VALUE", text)
                    else:
                        self.assertIn("VALUE", text)
                    if shape_name == "empty":
                        self.assertEqual(text.count("\n"), 1)
                    else:
                        self.assertGreater(text.count("\n"), 1)
                        if shape_name == "regular":
                            self.assertIn("t0", text)
        # Integer values are printed as integers, not floats.
        ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
        ld.from_numpy(np.array([7, -9], dtype=npdtype(qu.DataType.Int)))
        text = ld.show()
        self.assertIn("7", text)
        self.assertIn("-9", text)
        self.assertNotIn("E+00", text)

### -------------------------------------------------------------------

class TestLatDataBufferAndViews(QlatUtilsTestCase):
    """Buffer protocol, NumPy bridge, view guards and the huge-empty cases."""

    def test_numpy_view_for_all_dtypes_and_shapes(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    self.assertEqual(ld.view_count, 0)
                    arr = np.asarray(ld)
                    self.assertEqual(ld.view_count, 1)
                    self.assertEqual(arr.shape, case_shape(shape_name))
                    self.assertEqual(arr.dtype, npdtype(dtype))
                    self.assertTrue(arr.flags.writeable)
                    self.assertTrue(arr.flags.c_contiguous)
                    if shape_name == "regular":
                        arr[0, 0] = sample_scalar(dtype)
                        self.assertEqual(
                            ld.to_numpy()[0, 0],
                            np.asarray(sample_scalar(dtype), dtype=npdtype(dtype)),
                        )
                    del arr
                    gc.collect()
                    self.assertEqual(ld.view_count, 0)

    def test_np_asarray_is_zero_copy_and_writable(self):
        ld = make_case("complex128", "regular")
        arr = np.asarray(ld)
        self.assertFalse(arr.flags.owndata)
        self.assertTrue(arr.flags.writeable)
        # Mutating through the NumPy view is visible in a second view and in
        # to_numpy (the copy).
        arr[0, 1] = 123 - 45j
        self.assertEqual(ld.to_numpy()[0, 1], 123 - 45j)
        arr2 = np.asarray(ld)
        self.assertEqual(arr2[0, 1], 123 - 45j)
        del arr2, arr

    def test_memoryview_format_itemsize_and_shape(self):
        for dtype in CANONICAL_DTYPES:
            fmt, itemsize = BUFFER_INFO[dtype]
            for shape_name in ("scalar", "empty", "regular"):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = make_case(dtype, shape_name)
                    mv = memoryview(ld)
                    self.assertEqual(ld.view_count, 1)
                    self.assertEqual(mv.format, fmt)
                    self.assertEqual(mv.itemsize, itemsize)
                    self.assertEqual(mv.shape, case_shape(shape_name))
                    self.assertEqual(
                        mv.strides,
                        tuple(
                            int(np.prod(case_shape(shape_name)[i + 1 :])) * itemsize
                            for i in range(len(case_shape(shape_name)))
                        )
                        if shape_name != "scalar"
                        else (),
                    )
                    mv.release()
                    self.assertEqual(ld.view_count, 0)

    def test_getitem_setitem_slices_are_numpy_views(self):
        ld = make_case("float64", "regular")
        sliced = ld[0]
        self.assertEqual(sliced.shape, (3,))
        sliced[1] = 77.0
        self.assertEqual(ld.to_numpy()[0, 1], 77.0)
        ld[1, 2] = 88.0
        self.assertEqual(ld.to_numpy()[1, 2], 88.0)
        # Views index via NumPy rules: scalar supports [...] but not [0].
        scalar = make_case("int32", "scalar")
        self.assertEqual(scalar[()], np.int32(7))
        scalar[...] = 9
        self.assertEqual(scalar.to_list(), [9])
        with self.assertRaises(IndexError):
            scalar[0]
        empty = make_case("float64", "empty")
        self.assertEqual(empty[0:0].shape, (0,))

    def test_view_count_and_blocked_mutators(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = make_case(dtype, "regular")
                live = np.asarray(ld)
                self.assertEqual(ld.view_count, 1)
                blocked = [
                    ("set_info", lambda: ld.set_info([["t", 1]])),
                    ("set_dim_sizes", lambda: ld.set_dim_sizes([1])),
                    (
                        "from_numpy",
                        lambda: ld.from_numpy(np.zeros((2, 3), dtype=npdtype(dtype))),
                    ),
                    ("from_list", lambda: ld.from_list([0] * 6)),
                    ("__imatmul__", lambda: ld.__imatmul__(ld.copy())),
                    ("__setstate__", lambda: ld.__setstate__(ld.__getstate__())),
                ]
                for name, action in blocked:
                    with self.subTest(method=name):
                        with self.assertRaises(BufferError):
                            action()
                # Reads and metadata-only edits remain allowed while viewed.
                self.assertEqual(ld.info(), make_case(dtype, "regular").info())
                self.assertEqual(ld.to_list(), make_case(dtype, "regular").to_list())
                self.assertEqual(len(ld.save_str()), len(ld.save_str()))
                self.assertEqual(ld.__getstate__()["format"], "qlat.latdata")
                self.assertEqual(ld.info(), ld.info())
                ld.set_dim_name(0, "time", ["first", "second"])
                self.assertEqual(
                    ld.info(),
                    [["time", 2, ["first", "second"]], ["p", 3, []]],
                )
                self.assertEqual(ld.view_count, 1)
                # In-place data writes are allowed and reflected in the view.
                live[0, 0] = np.asarray(sample_scalar(dtype), dtype=npdtype(dtype))
                self.assertEqual(ld.to_numpy()[0, 0], live[0, 0])
                self.assertEqual(ld.view_count, 1)
                # The object is still valid after the guarded failures.
                del live
                gc.collect()
                self.assertEqual(ld.view_count, 0)
                ld.set_info([["u", 1]])
                self.assertEqual(ld.shape, (1,))

    def test_view_guards_on_load_and_collective_methods(self):
        import os
        import tempfile
        #
        with tempfile.TemporaryDirectory() as tmpdir:
            src = make_case("int32", "regular")
            path = os.path.join(tmpdir, "data.lat")
            src.save_node(path)
            ld = qu.LatData(dtype=qu.DataType.RealD)
            live = np.asarray(ld)
            for name, action in (
                ("load_node", lambda: ld.load_node(path)),
                ("load_str", lambda: ld.load_str(src.save_str())),
                ("load", lambda: ld.load(path)),
                ("__imatmul__", lambda: ld.__imatmul__(src)),
            ):
                with self.subTest(method=name):
                    with self.assertRaises(BufferError):
                        action()
            self.assertEqual(ld.shape, ())
            self.assertEqual(ld.to_list(), [0.0])
            del live
            gc.collect()
            self.assertEqual(ld.view_count, 0)

    def test_glb_sum_and_save_while_viewed_are_allowed(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = make_case(dtype, "regular")
                live = np.asarray(ld)
                self.assertEqual(ld.view_count, 1)
                summed = ld.glb_sum()
                self.assertEqual(summed.dtype, ld.dtype)
                self.assertEqual(summed.info(), ld.info())
                self.assertEqual(summed.to_list(), ld.to_list())
                returned = ld.glb_sum_in_place()
                self.assertIs(returned, ld)
                self.assertEqual(ld.to_list(), make_case(dtype, "regular").to_list())
                self.assertIsNotNone(ld.save_str())
                del live
                gc.collect()
                self.assertEqual(ld.view_count, 0)

    def test_scalar_and_empty_virtual_buffers(self):
        # Scalar (shape ()) and empty (zero-size) objects still expose a
        # non-null buffer pointer and correct metadata.
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                scalar = make_case(dtype, "scalar")
                arr = np.asarray(scalar)
                self.assertEqual(arr.shape, ())
                arr[...] = sample_scalar(dtype)
                self.assertEqual(scalar.to_list(), [sample_scalar(dtype)])
                del arr
                empty = make_case(dtype, "empty")
                arr = np.asarray(empty)
                self.assertEqual(arr.shape, (0,))
                self.assertEqual(arr.size, 0)
                del arr
                self.assertEqual(empty.view_count, 0)

    def test_frombuffer_is_a_documented_known_limitation(self):
        # BUG-2 (NumPy 2.5.4): np.frombuffer(ld) releases the transitional
        # Py_buffer, so view_count returns to 0 even though the returned
        # writable ndarray aliases LatData storage.  This is a known limitation
        # of the frombuffer path; the pinned zero-copy idioms are
        # np.asarray(ld) and memoryview(ld) (or np.frombuffer(memoryview(ld))).
        ld = qu.LatData(dtype=qu.DataType.RealD)
        ld.set_info([["t", 2]])
        ld.from_numpy(np.array([1.0, 2.0], dtype=np.float64))
        fb = np.frombuffer(ld, dtype=np.float64)
        self.assertIs(fb.base, ld)
        self.assertFalse(fb.flags.owndata)
        self.assertTrue(fb.flags.writeable)
        # Known limitation: the guard is bypassed (view_count == 0).
        self.assertEqual(ld.view_count, 0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ld.set_info([["t", 2]])
        self.assertEqual(ld.view_count, 0)
        # Do not read fb after the mutation: it points at replaced storage.
        del fb
        # Safe idioms pin the view and make guarded operations raise BufferError.
        ld.from_numpy(np.array([3.0, 4.0], dtype=np.float64))
        arr = np.asarray(ld)
        self.assertEqual(ld.view_count, 1)
        with self.assertRaises(BufferError):
            ld.set_info([["t", 3]])
        del arr
        gc.collect()
        self.assertEqual(ld.view_count, 0)
        mv = memoryview(ld)
        self.assertEqual(ld.view_count, 1)
        with self.assertRaises(BufferError):
            ld.set_info([["t", 3]])
        pinned = np.frombuffer(mv, dtype=np.float64)
        self.assertIsInstance(pinned.base, memoryview)
        del pinned
        mv.release()
        self.assertEqual(ld.view_count, 0)

    def test_huge_empty_memoryview_strides_are_non_negative(self):
        # BUG-1 regression (fixed in types.pyx): legal huge-empty metadata whose
        # trailing dimension product overflows Py_ssize_t must expose
        # non-negative strides with nbytes == 0 for every dtype and for both a
        # zero-size leading dim and a zero-size trailing dim.  This test may
        # fail until the rebuilt package includes the types.pyx fix.  Only the
        # basic invariants are asserted (no exact saturation constant).
        for dtype in CANONICAL_DTYPES:
            for info in HUGE_EMPTY_INFO:
                with self.subTest(dtype=dtype, info=info):
                    ld = qu.LatData(dtype=dtype)
                    ld.set_info(info)
                    self.assertTrue(ld.is_empty())
                    mv = memoryview(ld)
                    try:
                        self.assertEqual(mv.shape, tuple(dim[1] for dim in info))
                        self.assertEqual(mv.nbytes, 0)
                        for stride in mv.strides:
                            self.assertGreaterEqual(
                                stride,
                                0,
                                f"negative/wrapped stride {mv.strides} for {info}",
                            )
                        # The live memoryview is accounted for by the guard.
                        self.assertEqual(ld.view_count, 1)
                    finally:
                        mv.release()
                    self.assertEqual(ld.view_count, 0)

    def test_huge_empty_show_and_pickle_protocols(self):
        # show()/__str__ must not materialise the huge-empty array, and the
        # versioned pickle round-trips the (0, M, M) shape for protocols 0-5.
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.LatData(dtype=dtype)
                ld.set_info(HUGE_EMPTY_INFO[0])
                text = str(ld)
                self.assertTrue(text.startswith("# "))
                self.assertEqual(text.count("\n"), 1)
                for protocol in range(6):
                    with self.subTest(protocol=protocol):
                        restored = pickle.loads(pickle.dumps(ld, protocol=protocol))
                        self.assertIs(type(restored), qu.LatData)
                        self.assertEqual(restored.dtype, ld.dtype)
                        self.assertEqual(restored.shape, (0, 2147483647, 2147483647))
                        self.assertEqual(restored.info(), ld.info())
                        self.assertTrue(restored.is_empty())
                        self.assertEqual(restored.view_count, 0)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
