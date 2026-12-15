"""
Tests of the generated ``LatData*`` classes, parameterised across all four variants.\n
``qlat_utils.lat_data`` emits four *independent* Cython extension classes from one
template (``LatData`` = double, ``LatDataRealF`` = float32,
``LatDataInt`` = int32, ``LatDataLong`` = int64), each with the same shared API
but per-class defaults (``is_complex``), buffer formats, dtype and
``@=`` type rules.  The RealD class also has 12 arithmetic/display methods the
typed variants do not have.  A test of ``LatData.set_zero`` therefore says
nothing about ``LatDataInt.set_zero``: this module runs the shared API through
every variant with :meth:`subTest`, and pins the type-specific branches.\n
What is intentionally *not* covered here (single-process unit suite):\n
- multi-node MPI behaviour of ``bcast``/``glb_sum``/``save``/``load``; the
  collectives live in ``examples-py`` and only the single-node ``save``/``load``
  round trips are checked here.\n
The ``is_complex=True`` rejection for the integer variants is enforced by every
metadata entry point and covered in :class:`TestVariantTypeSpecific`.\n
All tests are tiny (3x2 arrays), fully self-contained, write only under
``tempfile.TemporaryDirectory()`` and use no MPI.
"""

import copy
import os
import pickle
import tempfile
import unittest
import zlib
from collections import namedtuple

import numpy as np
import qlat_utils as qu
from tests.helpers import (
    DEBUG_ASSERTS,
    NO_DEBUG_REASON,
    QlatUtilsTestCase,
)

### -------------------------------------------------------------------

LABELLED_INFO = [["t", 3, ["t0", "t1", "t2"]], ["p", 2, ["p0", "p1"]]]

SMALL_INFO = [["t", 3], ["p", 2]]

VALUES = np.arange(6).reshape(3, 2)

REAL_D_ONLY_METHODS = (
    "show",
    "qnorm",
    "__iadd__",
    "__isub__",
    "__imul__",
    "__add__",
    "__sub__",
    "__mul__",
    "__rmul__",
    "__neg__",
    "__pos__",
)

### -------------------------------------------------------------------

class Variant(
    namedtuple(
        "Variant",
        "name cls factory loader complex_dtype real_dtype default_complex"
        " complex_format real_format",
    )
):
    """One generated class and the metadata its tests need.\n
    ``complex_dtype`` is ``None`` for ``LatDataInt``/``LatDataLong``: those
    classes reject ``is_complex=True`` with :class:`ValueError` because integer
    storage has no complex NumPy dtype, so ``storage_dtype(True)`` is an error
    rather than a silent ``float64`` fallback.
    """

    __slots__ = ()

    def storage_dtype(self, is_complex=None):
        """Return the NumPy dtype of the buffer, honouring the class default."""
        if is_complex is None:
            is_complex = self.default_complex
        if is_complex and self.complex_dtype is None:
            raise AssertionError(f"{self.name} does not support complex storage")
        return self.complex_dtype if is_complex else self.real_dtype

### -------------------------------------------------------------------

VARIANTS = (
    Variant(
        "LatData",
        qu.LatData,
        qu.mk_lat_data,
        qu.load_lat_data,
        np.complex128,
        np.float64,
        True,
        "Zd",
        "d",
    ),
    Variant(
        "LatDataRealF",
        qu.LatDataRealF,
        qu.mk_lat_data_real_f,
        qu.load_lat_data_real_f,
        np.complex64,
        np.float32,
        True,
        "Zf",
        "f",
    ),
    Variant(
        "LatDataInt",
        qu.LatDataInt,
        qu.mk_lat_data_int,
        qu.load_lat_data_int,
        None,
        np.int32,
        False,
        "Zi",
        "i",
    ),
    Variant(
        "LatDataLong",
        qu.LatDataLong,
        qu.mk_lat_data_long,
        qu.load_lat_data_long,
        None,
        np.int64,
        False,
        "Zq",
        "q",
    ),
)

BY_NAME = {variant.name: variant for variant in VARIANTS}

### -------------------------------------------------------------------

def make_variant(variant, info=None, values=None, is_complex=None):
    """Return a ``variant`` instance built by its module factory.\n
    The class default ``is_complex`` is used unless ``is_complex`` is given;
    ``values`` is installed with ``from_numpy`` (so the already-shaped object
    keeps the metadata of ``info``).
    """
    if info is None:
        info = LABELLED_INFO
    kwargs = {}
    if is_complex is not None:
        kwargs["is_complex"] = is_complex
    ld = variant.factory(info, **kwargs)
    if values is not None:
        ld.from_numpy(np.asarray(values))
    return ld

def expected_array(variant, values, is_complex=None):
    """Return ``values`` cast to the storage dtype of ``variant``."""
    return np.asarray(values).astype(variant.storage_dtype(is_complex))

def is_accepted_imatmul(target, source_name):
    """Return whether ``target @= source`` is one of the supported type pairs."""
    if target.name == source_name:
        return True
    return {target.name, source_name} == {"LatData", "LatDataRealF"}

def legacy_complex_integer_content(variant):
    """Return saved bytes describing a legacy complex integer ``LatData``.\n
    Before ``is_complex=True`` was rejected for the integer variants, their
    serializer wrote the usual header plus a trailing ``re-im`` dimension (the
    integer buffer then held ``re``/``im`` pairs).  This turns a valid real
    save into such a legacy payload, with each value followed by a zero
    imaginary part, so the loaders' rejection of pre-existing complex-integer
    files can be tested.
    """
    real = variant.factory([["t", 2], ["p", 2]])
    header, data = real.save_str().split(b"END_HEADER\n", 1)
    lines = header.decode("ascii").splitlines()
    itemsize = np.dtype(variant.real_dtype).itemsize
    data = b"".join(
        data[i : i + itemsize] + b"\0" * itemsize for i in range(0, len(data), itemsize)
    )
    # Lines: magic, ``data_size``, size, ``ndim: n``, info lines, ``crc32: ...``.
    lines[2] = str(len(data))
    lines[3] = f"ndim: {int(lines[3].split(': ')[1]) + 1}"
    crc_index = next(
        index for index, line in enumerate(lines) if line.startswith("crc32: ")
    )
    lines.insert(crc_index, '"re-im"[2]: "re" "im"')
    lines[crc_index + 1] = f"crc32: {zlib.crc32(data) & 0xFFFFFFFF:08X}"
    return "\n".join(lines).encode("ascii") + b"\nEND_HEADER\n" + data

### -------------------------------------------------------------------

class VariantTestCase(QlatUtilsTestCase):
    """Assertions shared by the variant-parameterised tests."""

    def assert_lat_data_equal(self, got, want):
        """Assert two LatData objects have identical class, metadata and data."""
        self.assertIs(type(got), type(want))
        self.assertEqual(got.info(), want.info())
        self.assertEqual(got.is_complex(), want.is_complex())
        self.assertEqual(got.dim_sizes(), want.dim_sizes())
        self.assertEqual(got.dim_names(), want.dim_names())
        np.testing.assert_array_equal(np.asarray(got), np.asarray(want))

    def assert_storage_values(self, ld, variant, values, is_complex=None):
        """Assert ``ld`` holds ``values`` in the variant's storage dtype."""
        expected = expected_array(variant, values, is_complex)
        self.assertEqual(ld.dim_sizes(), list(expected.shape))
        self.assertEqual(np.asarray(ld).dtype, variant.storage_dtype(is_complex))
        np.testing.assert_array_equal(np.asarray(ld), expected)
        self.assertEqual(ld.to_list(), expected.ravel().tolist())

### -------------------------------------------------------------------

class TestVariantConstruction(VariantTestCase):
    """Constructors, the module factories and the NumPy/list bridge."""

    def test_default_constructed_object_is_empty(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                self.assertIs(type(ld), variant.cls)
                self.assertEqual(ld.ndim(), 0)
                self.assertEqual(ld.dim_sizes(), [])
                self.assertEqual(ld.dim_names(), [])
                self.assertEqual(ld.info(), [])
                self.assertFalse(ld.is_complex())
                self.assertEqual(ld.view_count, 0)
                self.assertEqual(np.asarray(ld).shape, ())
                self.assertEqual(np.asarray(ld).dtype, variant.real_dtype)
                self.assertEqual(ld.to_list(), [0])

    def test_module_factory_builds_each_variant(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(LABELLED_INFO)
                self.assertIs(type(ld), variant.cls)
                self.assertEqual(ld.ndim(), 2)
                self.assertEqual(ld.dim_sizes(), [3, 2])
                self.assertEqual(ld.dim_names(), ["t", "p"])
                self.assertEqual(ld.info(), LABELLED_INFO)
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assertEqual(np.asarray(ld).dtype, variant.storage_dtype())
                self.assertEqual(ld.to_list(), [0] * 6)

    def test_factory_is_complex_override(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                if variant.default_complex:
                    # RealD/RealF with is_complex=False get a real buffer.
                    ld = variant.factory(SMALL_INFO, is_complex=False)
                    self.assertFalse(ld.is_complex())
                    self.assertEqual(ld.dim_sizes(), [3, 2])
                    self.assertEqual(ld.info(), [["t", 3, []], ["p", 2, []]])
                    self.assertEqual(np.asarray(ld).dtype, variant.real_dtype)
                    ld.from_numpy(VALUES)
                    self.assert_storage_values(ld, variant, VALUES, is_complex=False)
                    self.assertEqual(ld.dim_names(), ["t", "p"])
                    explicit = variant.factory(SMALL_INFO, is_complex=True)
                    self.assertTrue(explicit.is_complex())
                    self.assertEqual(explicit.info(), [["t", 3, []], ["p", 2, []]])
                else:
                    # The integer variants reject is_complex=True.
                    with self.assertRaises(ValueError):
                        variant.factory(SMALL_INFO, is_complex=True)
                    explicit_real = variant.factory(SMALL_INFO, is_complex=False)
                    self.assertFalse(explicit_real.is_complex())
                    self.assertEqual(explicit_real.info(), [["t", 3, []], ["p", 2, []]])

    def test_set_info_uses_default_and_explicit_is_complex(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                self.assertIsNone(ld.set_info(SMALL_INFO))
                self.assertEqual(ld.info(), [["t", 3, []], ["p", 2, []]])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assertEqual(ld.to_list(), [0] * 6)
                other = variant.cls()
                if variant.default_complex:
                    other.set_info(SMALL_INFO, is_complex=False)
                    self.assertFalse(other.is_complex())
                    self.assertEqual(other.dim_sizes(), [3, 2])
                    self.assertEqual(other.info(), [["t", 3, []], ["p", 2, []]])
                    explicit = variant.cls()
                    explicit.set_info(SMALL_INFO, is_complex=True)
                    self.assertTrue(explicit.is_complex())
                    self.assertEqual(explicit.info(), [["t", 3, []], ["p", 2, []]])
                else:
                    with self.assertRaises(ValueError):
                        other.set_info(SMALL_INFO, is_complex=True)
                    self.assertEqual(other.info(), [])
                    self.assertFalse(other.is_complex())

    def test_set_info_accepts_two_and_three_entry_rows(self):
        mixed = [["t", 2], ["p", 3, ["p0", "p1", "p2"]]]
        expected = [["t", 2, []], ["p", 3, ["p0", "p1", "p2"]]]
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                self.assertIsNone(ld.set_info(mixed))
                self.assertEqual(ld.info(), expected)
                self.assertEqual(ld.ndim(), 2)
                self.assertEqual(ld.dim_sizes(), [2, 3])
                self.assertEqual(ld.to_list(), [0] * 6)
                self.assertEqual(variant.factory(mixed).info(), expected)

    def test_set_info_replaces_metadata_and_zeroes_data(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                new_info = [["a", 2], ["b", 2, ["b0"]]]
                self.assertIsNone(ld.set_info(new_info))
                self.assertEqual(ld.info(), [["a", 2, []], ["b", 2, ["b0"]]])
                self.assertEqual(ld.dim_sizes(), [2, 2])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assertEqual(ld.to_list(), [0] * 4)

    def test_set_info_rejects_too_long_rows_with_class_specific_error(self):
        bad = [["t", 2, ["a"], "extra"]]
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                with self.assertRaises(Exception) as ctx:
                    ld.set_info(bad)
                self.assertIn(f"{variant.name} setinfo info_list", str(ctx.exception))

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_set_info_rejects_too_short_rows(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                with self.assertRaises(AssertionError):
                    variant.cls().set_info([["t"]])

    def test_from_numpy_sets_shape_names_and_values(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                returned = ld.from_numpy(VALUES, ["a", "b"])
                self.assertIs(returned, ld)
                self.assertEqual(ld.dim_names(), ["a", "b"])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assert_storage_values(ld, variant, VALUES)

    def test_from_numpy_default_dim_names(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                two_d = variant.cls()
                two_d.from_numpy(VALUES)
                self.assertEqual(two_d.dim_names(), ["i", "j"])
                three_d = variant.cls()
                three_d.from_numpy(np.zeros((2, 2, 2)))
                self.assertEqual(three_d.dim_names(), ["i", "j", "k"])

    def test_from_numpy_keeps_existing_shape_and_complexness(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                other = np.arange(6).reshape(2, 3)
                if variant.default_complex:
                    returned = ld.from_numpy(other, ["x", "y"], is_complex=False)
                else:
                    # An explicit is_complex=True is rejected even when the
                    # object is already shaped and the flag would be ignored.
                    with self.assertRaises(ValueError):
                        ld.from_numpy(other, ["x", "y"], is_complex=True)
                    self.assertEqual(ld.info(), LABELLED_INFO)
                    self.assertFalse(ld.is_complex())
                    self.assertEqual(ld.to_list(), [0] * 6)
                    returned = ld.from_numpy(other, ["x", "y"])
                self.assertIs(returned, ld)
                self.assertEqual(ld.dim_sizes(), [3, 2])
                self.assertEqual(ld.dim_names(), ["t", "p"])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assert_storage_values(ld, variant, VALUES)

    def test_from_numpy_casts_values_to_storage_dtype(self):
        values = np.array([1.9, -2.2, 3.0])
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                ld.from_numpy(values)
                self.assert_storage_values(ld, variant, values)

    def test_from_numpy_scalar_and_non_contiguous(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name, case="scalar"):
                scalar = variant.cls()
                scalar.from_numpy(np.array(5))
                self.assertEqual(scalar.ndim(), 0)
                self.assertEqual(scalar.dim_sizes(), [])
                self.assertEqual(scalar.to_list(), [5])
                self.assertEqual(np.asarray(scalar).shape, ())
                self.assertEqual(np.asarray(scalar).dtype, variant.storage_dtype())
            with self.subTest(variant=variant.name, case="non-contiguous"):
                values = np.arange(12).reshape(3, 4).T
                transposed = variant.cls()
                transposed.from_numpy(values)
                self.assertEqual(transposed.dim_sizes(), [4, 3])
                self.assertEqual(transposed.dim_names(), ["i", "j"])
                self.assert_storage_values(transposed, variant, values)

    def test_from_numpy_short_dim_names_raises(self):
        # ``from_numpy`` asserts ``ndim <= len(dim_names)`` with a bare assert.
        if not DEBUG_ASSERTS:
            self.skipTest(NO_DEBUG_REASON)
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                with self.assertRaises(AssertionError):
                    variant.cls().from_numpy(np.zeros((2, 2)), ["only_one"])

    def test_from_list_sets_one_named_dimension(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                returned = ld.from_list([1, 2, 3])
                self.assertIs(returned, ld)
                self.assertEqual(ld.dim_sizes(), [3])
                self.assertEqual(ld.dim_names(), ["i"])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assert_storage_values(ld, variant, np.array([1, 2, 3]))

    def test_from_list_on_a_shaped_object_keeps_the_metadata(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(LABELLED_INFO)
                returned = ld.from_list([9, 9, 9, 9, 9, 9])
                self.assertIs(returned, ld)
                self.assertEqual(ld.dim_sizes(), [3, 2])
                self.assertEqual(ld.dim_names(), ["t", "p"])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                self.assertEqual(ld.to_list(), [9] * 6)

    def test_from_list_empty(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.cls()
                ld.from_list([])
                self.assertEqual(ld.dim_sizes(), [0])
                self.assertEqual(ld.dim_names(), ["i"])
                self.assertEqual(np.asarray(ld).shape, (0,))
                self.assertEqual(np.asarray(ld).dtype, variant.storage_dtype())
                self.assertEqual(ld.to_list(), [])

    def test_getitem_and_setitem(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                expected = expected_array(variant, VALUES)
                self.assertEqual(ld[0, 0], expected[0, 0])
                self.assertEqual(ld[2, 1], expected[2, 1])
                self.assertEqual(ld[-1, -1], expected[-1, -1])
                np.testing.assert_array_equal(ld[0, :], expected[0, :])
                np.testing.assert_array_equal(ld[:, 1], expected[:, 1])
                with self.assertRaises(IndexError):
                    _ = ld[3, 0]
                ld[0, 1] = 7
                ld[:, 0] = [8, 9, 10]
                ld[2, 1] = -4
                expected[0, 1] = 7
                expected[:, 0] = [8, 9, 10]
                expected[2, 1] = -4
                np.testing.assert_array_equal(np.asarray(ld), expected)

    def test_to_numpy_is_an_owning_copy(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                arr = ld.to_numpy()
                self.assertTrue(arr.flags.owndata)
                self.assertEqual(arr.dtype, variant.storage_dtype())
                self.assertEqual(arr.shape, (3, 2))
                arr[0, 0] = 99
                self.assertNotEqual(ld[0, 0], 99)

    def test_np_asarray_is_a_writable_view(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                self.assertEqual(ld.view_count, 0)
                view = np.asarray(ld)
                self.assertFalse(view.flags.owndata)
                self.assertEqual(view.dtype, variant.storage_dtype())
                self.assertEqual(ld.view_count, 1)
                view[0, 1] = 42
                self.assertEqual(ld[0, 1], 42)
                del view
                self.assertEqual(ld.view_count, 0)

### -------------------------------------------------------------------

class TestVariantMetadata(VariantTestCase):
    """Metadata accessors, ``is_match``, copies, pickle and ``@=``."""

    def test_dimension_accessors(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(LABELLED_INFO)
                self.assertEqual(ld.ndim(), 2)
                self.assertEqual(ld.dim_sizes(), [3, 2])
                self.assertEqual(ld.dim_names(), ["t", "p"])
                for dim, (name, size, indices) in enumerate(LABELLED_INFO):
                    self.assertEqual(ld.dim_name(dim), name)
                    self.assertEqual(ld.dim_size(dim), size)
                    self.assertEqual(ld.dim_indices(dim), indices)
                    self.assertEqual(ld.info(dim), [name, size, indices])
                self.assertEqual(ld.info(), LABELLED_INFO)

    def test_dim_indices_fills_default_labels(self):
        info = [["t", 3], ["p", 4, ["p0"]]]
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(info)
                self.assertEqual(ld.dim_indices(0), [])
                self.assertEqual(
                    ld.dim_indices(0, is_filling_default=True),
                    ["-1", "-2", "-3"],
                )
                self.assertEqual(ld.dim_indices(1), ["p0"])
                self.assertEqual(
                    ld.dim_indices(1, is_filling_default=True),
                    ["p0", "-2", "-3", "-4"],
                )
                self.assertEqual(ld.info(), [["t", 3, []], ["p", 4, ["p0"]]])

    def test_set_dim_name_labels_sanitising_and_clearing(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(SMALL_INFO)
                self.assertIsNone(ld.set_dim_name(0, "time", ["a\nb", 5]))
                self.assertEqual(ld.dim_name(0), "time")
                self.assertEqual(ld.dim_indices(0), ["a  b", "5"])
                self.assertEqual(
                    ld.dim_indices(0, is_filling_default=True),
                    ["a  b", "5", "-3"],
                )
                self.assertIsNone(ld.set_dim_name(0, "time"))
                self.assertEqual(ld.dim_name(0), "time")
                self.assertEqual(ld.dim_indices(0), [])
                self.assertEqual(
                    ld.dim_indices(0, is_filling_default=True),
                    ["-1", "-2", "-3"],
                )
                self.assertEqual(ld.dim_names(), ["time", "p"])

    def test_dim_idx_resolves_labels_and_numeric_indices(self):
        info = [["t", 3, ["t0", "t1", "t2"]], ["p", 4]]
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(info)
                self.assertEqual(ld.dim_idx(0, "t0"), 0)
                self.assertEqual(ld.dim_idx(0, "t1"), 1)
                self.assertEqual(ld.dim_idx(0, "t2"), 2)
                # A unique substring of a label also resolves (C++ rule).
                self.assertEqual(ld.dim_idx(0, "2"), 2)
                with self.assertRaises(RuntimeError):
                    ld.dim_idx(0, "t")
                with self.assertRaises(RuntimeError):
                    ld.dim_idx(0, "zzz")
                # An unlabelled dim accepts the numeric index and the default
                # negative spelling (index = -i - 1).
                self.assertEqual(ld.dim_idx(1, "0"), 0)
                self.assertEqual(ld.dim_idx(1, "3"), 3)
                self.assertEqual(ld.dim_idx(1, "-1"), 0)
                self.assertEqual(ld.dim_idx(1, "-4"), 3)
                with self.assertRaises(RuntimeError):
                    ld.dim_idx(1, "4")
                for bad in ("zzz", "x1", "1x", "1.5"):
                    with self.subTest(variant=variant.name, idx=bad):
                        with self.assertRaises(RuntimeError):
                            ld.dim_idx(1, bad)

    def test_dim_idx_partial_labels_and_default_indices(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory([["t", 4, ["a", "b"]]])
                self.assertEqual(ld.dim_idx(0, "a"), 0)
                self.assertEqual(ld.dim_idx(0, "b"), 1)
                self.assertEqual(ld.dim_idx(0, "-3"), 2)
                self.assertEqual(ld.dim_idx(0, "-4"), 3)
                for bad in ("-1", "-2", "-5", "zzz"):
                    with self.subTest(variant=variant.name, idx=bad):
                        with self.assertRaises(RuntimeError):
                            ld.dim_idx(0, bad)
                ambiguous = variant.factory([["t", 2, ["xa", "xb"]]])
                with self.assertRaises(RuntimeError):
                    ambiguous.dim_idx(0, "x")
                for info in (
                    [["t", 3, ["x", "x", "y"]]],
                    [["t", 4, ["x", "x"]]],
                ):
                    duplicated = variant.factory(info)
                    with self.subTest(variant=variant.name, info=info):
                        with self.assertRaises(RuntimeError):
                            duplicated.dim_idx(0, "x")

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_out_of_range_dim_asserts(self):
        # ``dim_name``/``dim_size``/``dim_indices``/``set_dim_name`` validate
        # the dim with Python asserts against ``ndim()``, which hides the
        # implicit re-im dimension (stripped under ``-O``; never call these out
        # of range under ``-O``).  ``dim_idx`` raises explicitly instead.
        for variant in VARIANTS:
            ld = variant.factory(LABELLED_INFO)
            ndim = ld.ndim()
            calls = (
                ("dim_name", lambda: ld.dim_name(-1)),
                ("dim_name_hi", lambda: ld.dim_name(ndim)),
                ("dim_size_hi", lambda: ld.dim_size(ndim)),
                ("dim_indices_hi", lambda: ld.dim_indices(ndim)),
                (
                    "set_dim_name_hi",
                    lambda: ld.set_dim_name(ndim, "x"),
                ),
            )
            for label, call in calls:
                with self.subTest(variant=variant.name, call=label):
                    with self.assertRaises(AssertionError):
                        call()

    def test_dim_idx_rejects_out_of_range_dim(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                for dim in (-1, ld.ndim(), 5):
                    with self.subTest(variant=variant.name, dim=dim):
                        with self.assertRaises(RuntimeError):
                            ld.dim_idx(dim, "0")

    def test_is_match_compares_names_and_sizes_not_values_or_labels(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                base = make_variant(variant, LABELLED_INFO, VALUES)
                same = make_variant(variant, LABELLED_INFO, np.full((3, 2), 7))
                other_shape = make_variant(
                    variant, [["t", 2], ["p", 3]], np.zeros((2, 3))
                )
                other_name = make_variant(
                    variant,
                    [["T", 3, ["t0", "t1", "t2"]], ["p", 2, ["p0", "p1"]]],
                    np.zeros((3, 2)),
                )
                other_labels = make_variant(
                    variant,
                    [["t", 3, ["t0", "t1", "tX"]], ["p", 2, ["p0", "p1"]]],
                    np.zeros((3, 2)),
                )
                self.assertTrue(base.is_match(same))
                self.assertFalse(base.is_match(other_shape))
                self.assertFalse(base.is_match(other_name))
                # ``LatDim::operator==`` in the C++ header compares only the
                # name and size (the indices comparison is deliberately
                # commented out there), so labels do not affect is_match even
                # though the Python docstring says "info needs to be exactly
                # equal".
                self.assertTrue(base.is_match(other_labels))

    def test_is_match_rejects_other_variants(self):
        for variant in VARIANTS:
            ld = variant.factory(SMALL_INFO)
            for other in VARIANTS:
                if other.name == variant.name:
                    continue
                with self.subTest(variant=variant.name, other=other.name):
                    with self.assertRaises(TypeError):
                        ld.is_match(other.cls())

    def test_copy_and_deepcopy_are_independent(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                clones = (
                    ("copy", ld.copy()),
                    ("__copy__", copy.copy(ld)),
                    ("__deepcopy__", copy.deepcopy(ld)),
                )
                for label, clone in clones:
                    with self.subTest(variant=variant.name, clone=label):
                        self.assertIs(type(clone), variant.cls)
                        self.assert_lat_data_equal(clone, ld)
                        np.asarray(clone)[0, 0] = 77
                        self.assertNotEqual(ld[0, 0], 77)

    def test_copy_without_data_returns_a_default_object(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                empty = ld.copy(is_copying_data=False)
                self.assertIs(type(empty), variant.cls)
                self.assertEqual(empty.ndim(), 0)
                self.assertEqual(empty.dim_sizes(), [])
                self.assertEqual(empty.info(), [])
                self.assertFalse(empty.is_complex())
                self.assertEqual(np.asarray(empty).dtype, variant.real_dtype)
                self.assertEqual(empty.to_list(), [0])

    def test_info_returns_fresh_lists(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(LABELLED_INFO)
                info = ld.info()
                info[0][0] = "changed"
                info[0][2].append("extra")
                self.assertEqual(ld.info(), LABELLED_INFO)
                names = ld.dim_names()
                names[0] = "changed"
                self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_getstate_structure_and_setstate_roundtrip(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                state = ld.__getstate__()
                self.assertIsInstance(state, list)
                self.assertEqual(len(state), 5)
                is_complex, dim_sizes, dim_names, dim_indices, data = state
                self.assertEqual(is_complex, variant.default_complex)
                self.assertEqual(dim_sizes, [3, 2])
                self.assertEqual(dim_names, ["t", "p"])
                self.assertEqual(dim_indices, [["t0", "t1", "t2"], ["p0", "p1"]])
                self.assertEqual(data.dtype, variant.storage_dtype())
                self.assertEqual(data.shape, (3, 2))
                np.testing.assert_array_equal(data, expected_array(variant, VALUES))
                clone = variant.cls()
                self.assertIsNone(clone.__setstate__(state))
                self.assert_lat_data_equal(clone, ld)

    def test_getstate_is_allowed_while_viewed(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                view = np.asarray(ld)
                state = ld.__getstate__()
                self.assertEqual(state[1], [3, 2])
                np.testing.assert_array_equal(state[4], expected_array(variant, VALUES))
                del view
                self.assertEqual(ld.view_count, 0)

    def test_pickle_roundtrip(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                protocols = (2, pickle.HIGHEST_PROTOCOL)
                for protocol in protocols:
                    with self.subTest(variant=variant.name, protocol=protocol):
                        clone = pickle.loads(pickle.dumps(ld, protocol=protocol))
                        self.assert_lat_data_equal(clone, ld)
                        np.asarray(clone)[0, 0] = 123
                        self.assertNotEqual(ld[0, 0], 123)
                if variant.default_complex:
                    real = make_variant(
                        variant, LABELLED_INFO, VALUES, is_complex=False
                    )
                    real_clone = pickle.loads(pickle.dumps(real))
                    self.assertFalse(real_clone.is_complex())
                    self.assertEqual(np.asarray(real_clone).dtype, variant.real_dtype)
                    self.assert_lat_data_equal(real_clone, real)

    def test_pickle_roundtrip_of_empty_int_and_long(self):
        for variant in (BY_NAME["LatDataInt"], BY_NAME["LatDataLong"]):
            with self.subTest(variant=variant.name):
                empty = variant.cls()
                restored = pickle.loads(pickle.dumps(empty))
                self.assertIs(type(restored), variant.cls)
                self.assertEqual(restored.ndim(), 0)
                self.assertFalse(restored.is_complex())
                self.assertEqual(restored.dim_sizes(), [])
                self.assertEqual(restored.info(), [])
                self.assertEqual(restored.to_list(), [0])

    def test_pickle_roundtrip_of_empty_real_d(self):
        # ``__setstate__`` restores the saved ``is_complex``, so pickling a
        # default object (ndim == 0) preserves the real scalar buffer instead
        # of re-creating it with the RealD class default is_complex=True.
        empty = qu.LatData()
        restored = pickle.loads(pickle.dumps(empty))
        self.assertFalse(restored.is_complex())
        self.assertEqual(np.asarray(restored).dtype, np.float64)

    def test_pickle_roundtrip_of_empty_real_f(self):
        # Same contract as the RealD empty-object pickle round trip.
        empty = qu.LatDataRealF()
        restored = pickle.loads(pickle.dumps(empty))
        self.assertFalse(restored.is_complex())
        self.assertEqual(np.asarray(restored).dtype, np.float32)

    def test_pickle_protocol_0_and_1_round_trip(self):
        # ``__reduce__`` makes the text-based protocols 0 and 1 use the same
        # ``__getstate__``/``__setstate__`` path as protocol >= 2.
        for variant in VARIANTS:
            for protocol in (0, 1):
                with self.subTest(variant=variant.name, protocol=protocol):
                    ld = make_variant(variant, LABELLED_INFO, VALUES)
                    clone = pickle.loads(pickle.dumps(ld, protocol=protocol))
                    self.assert_lat_data_equal(clone, ld)
                    np.asarray(clone)[0, 0] = 123
                    self.assertNotEqual(ld[0, 0], 123)

    def test_imatmul_same_type_replaces_metadata_and_data(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                a = make_variant(variant, LABELLED_INFO, VALUES)
                b = make_variant(
                    variant,
                    [["u", 2], ["v", 2]],
                    np.array([[5, 6], [7, 8]]),
                )
                self.assertIs(a.__imatmul__(b), a)
                self.assert_lat_data_equal(a, b)
                np.asarray(b)[0, 0] = 55
                self.assertEqual(a[0, 0], 5)
                c = make_variant(variant, LABELLED_INFO, VALUES)
                d = make_variant(variant, [["w", 3]], np.array([1, 2, 3]))
                before_id = id(c)
                c @= d
                self.assertEqual(id(c), before_id)
                self.assertEqual(c.info(), [["w", 3, []]])
                self.assertEqual(
                    c.to_list(), expected_array(variant, [1, 2, 3]).tolist()
                )

    def test_imatmul_cross_type_for_real_variants(self):
        real_d = BY_NAME["LatData"]
        real_f = BY_NAME["LatDataRealF"]
        source_values = np.array([[0.5, -1.25], [2.0, 3.5], [-4.0, 5.25]])
        for target, source in ((real_d, real_f), (real_f, real_d)):
            with self.subTest(target=target.name, source=source.name):
                dst = make_variant(target, LABELLED_INFO, VALUES)
                src = make_variant(source, [["a", 3], ["b", 2]], source_values)
                self.assertIs(dst.__imatmul__(src), dst)
                self.assertEqual(dst.info(), src.info())
                self.assertEqual(dst.is_complex(), src.is_complex())
                self.assertEqual(dst.dim_sizes(), [3, 2])
                self.assert_storage_values(dst, target, source_values)
                np.asarray(src)[0, 0] = 99
                self.assertNotEqual(dst[0, 0], 99)

    def test_imatmul_rejects_incompatible_types(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                dst = make_variant(variant, LABELLED_INFO, VALUES)
                before_info = dst.info()
                before_values = dst.to_list()
                for other in VARIANTS:
                    if is_accepted_imatmul(variant, other.name):
                        continue
                    with self.subTest(variant=variant.name, other=other.name):
                        with self.assertRaises(Exception):
                            dst.__imatmul__(other.cls())
                        self.assertEqual(dst.info(), before_info)
                        self.assertEqual(dst.to_list(), before_values)
                with self.subTest(variant=variant.name, other="int"):
                    with self.assertRaises(Exception):
                        dst.__imatmul__(3)
                    self.assertEqual(dst.info(), before_info)
                    self.assertEqual(dst.to_list(), before_values)

    def test_view_guards_reject_mutation_while_viewed(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for variant in VARIANTS:
                with self.subTest(variant=variant.name):
                    ld = make_variant(variant, LABELLED_INFO, VALUES)
                    other = make_variant(variant, [["x", 2]], np.array([1, 2]))
                    path = os.path.join(tmpdir, variant.name + "-guard")
                    other.save_node(path)
                    view = np.asarray(ld)
                    try:
                        self.assertEqual(ld.view_count, 1)
                        with self.assertRaises(ValueError):
                            ld.set_dim_sizes([4])
                        with self.assertRaises(ValueError):
                            ld.set_info([["u", 3]])
                        with self.assertRaises(ValueError):
                            ld.from_numpy(np.arange(4))
                        with self.assertRaises(ValueError):
                            ld.from_list([1, 2])
                        with self.assertRaises(ValueError):
                            ld.__setstate__(ld.__getstate__())
                        with self.assertRaises(ValueError):
                            ld.__imatmul__(other)
                        with self.assertRaises(ValueError):
                            ld.load_node(path)
                    finally:
                        del view
                    self.assertEqual(ld.view_count, 0)
                    self.assertEqual(ld.info(), LABELLED_INFO)
                    self.assert_storage_values(ld, variant, VALUES)

### -------------------------------------------------------------------

class TestVariantTypeSpecific(VariantTestCase):
    """The per-class defaults, buffer formats and type rules."""

    def test_default_storage_dtype_and_is_complex(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(SMALL_INFO)
                self.assertEqual(ld.is_complex(), variant.default_complex)
                arr = np.asarray(ld)
                self.assertEqual(arr.dtype, variant.storage_dtype())
                self.assertEqual(arr.shape, (3, 2))
                self.assertEqual(
                    arr.itemsize, np.dtype(variant.storage_dtype()).itemsize
                )

    def test_buffer_format_itemsize_and_view_count(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = variant.factory(SMALL_INFO)
                expected_format = (
                    variant.complex_format
                    if variant.default_complex
                    else variant.real_format
                )
                view = memoryview(ld)
                try:
                    self.assertEqual(view.format, expected_format)
                    self.assertEqual(
                        view.itemsize,
                        np.dtype(variant.storage_dtype()).itemsize,
                    )
                    self.assertEqual(view.shape, (3, 2))
                    self.assertEqual(view.ndim, 2)
                    self.assertFalse(view.readonly)
                    self.assertEqual(ld.view_count, 1)
                    second = memoryview(ld)
                    self.assertEqual(ld.view_count, 2)
                    second.release()
                    self.assertEqual(ld.view_count, 1)
                finally:
                    view.release()
                self.assertEqual(ld.view_count, 0)

    def test_real_buffer_format_for_real_data(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                if variant.default_complex:
                    ld = variant.factory(SMALL_INFO, is_complex=False)
                else:
                    ld = variant.factory(SMALL_INFO)
                self.assertFalse(ld.is_complex())
                view = memoryview(ld)
                try:
                    self.assertEqual(view.format, variant.real_format)
                    self.assertEqual(
                        view.itemsize,
                        np.dtype(variant.real_dtype).itemsize,
                    )
                finally:
                    view.release()
                self.assertEqual(ld.view_count, 0)

    def test_complex_int_and_long_are_rejected_at_every_entry_point(self):
        # The integer variants store plain int32/int64; there is no complex
        # integer NumPy dtype, so ``is_complex=True`` is rejected with
        # ``ValueError`` at every metadata entry point instead of exposing a
        # buffer NumPy cannot read.
        for name in ("LatDataInt", "LatDataLong"):
            variant = BY_NAME[name]
            ld = make_variant(variant)
            state = ld.__getstate__()
            self.assertFalse(state[0])
            complex_state = [True] + state[1:]
            entry_points = (
                ("factory", lambda: variant.factory(SMALL_INFO, is_complex=True)),
                (
                    "set_info",
                    lambda: variant.cls().set_info(SMALL_INFO, is_complex=True),
                ),
                (
                    "set_dim_sizes",
                    lambda: variant.cls().set_dim_sizes([3, 2], is_complex=True),
                ),
                (
                    "from_numpy_unshaped",
                    lambda: variant.cls().from_numpy(np.zeros((3, 2)), is_complex=True),
                ),
                (
                    "from_numpy_shaped",
                    lambda: make_variant(variant).from_numpy(
                        np.zeros((3, 2)), is_complex=True
                    ),
                ),
                (
                    "from_list_unshaped",
                    lambda: variant.cls().from_list([1, 2, 3], is_complex=True),
                ),
                (
                    "from_list_shaped",
                    lambda: make_variant(variant).from_list([1, 2, 3], is_complex=True),
                ),
                ("setstate", lambda: variant.cls().__setstate__(complex_state)),
            )
            for label, call in entry_points:
                with self.subTest(variant=name, entry_point=label):
                    with self.assertRaises(ValueError) as ctx:
                        call()
                    self.assertEqual(
                        str(ctx.exception), f"{name} does not support is_complex=True"
                    )

    def test_trailing_re_im_dimension_is_rejected_for_int_and_long(self):
        # A trailing dimension named ``re-im`` is the reserved complex encoding:
        # constructing it through metadata would make ``is_complex()`` true (or
        # trip its Qassert) without ever passing ``is_complex=True``.
        for name in ("LatDataInt", "LatDataLong"):
            variant = BY_NAME[name]
            with self.subTest(variant=name, entry_point="set_info"):
                ld = variant.cls()
                with self.assertRaises(ValueError) as ctx:
                    ld.set_info([["t", 3], ["re-im", 2, ["re", "im"]]])
                self.assertEqual(
                    str(ctx.exception), f"{name} does not support is_complex=True"
                )
                self.assertEqual(ld.info(), [])
                self.assertFalse(ld.is_complex())
            with self.subTest(variant=name, entry_point="set_dim_name"):
                ld = variant.factory([["t", 3], ["p", 2]])
                with self.assertRaises(ValueError) as ctx:
                    ld.set_dim_name(1, "re-im", ["re", "im"])
                self.assertEqual(
                    str(ctx.exception), f"{name} does not support is_complex=True"
                )
                self.assertEqual(ld.info(), [["t", 3, []], ["p", 2, []]])
            with self.subTest(variant=name, entry_point="from_numpy"):
                ld = variant.cls()
                with self.assertRaises(ValueError) as ctx:
                    ld.from_numpy(np.zeros((2, 1)), ["t", "re-im"])
                self.assertEqual(
                    str(ctx.exception), f"{name} does not support is_complex=True"
                )
                self.assertEqual(ld.info(), [])
                self.assertFalse(ld.is_complex())
            with self.subTest(variant=name, entry_point="setstate"):
                ld = make_variant(variant)
                state = ld.__getstate__()
                state[2] = ["t", "re-im"]
                target = variant.cls()
                with self.assertRaises(ValueError) as ctx:
                    target.__setstate__(state)
                self.assertEqual(
                    str(ctx.exception), f"{name} does not support is_complex=True"
                )
                self.assertEqual(target.info(), [])

    def test_is_complex_defaults_with_every_entry_point(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                by_sizes = variant.cls()
                by_sizes.set_dim_sizes([2, 3])
                self.assertEqual(by_sizes.is_complex(), variant.default_complex)
                by_info = variant.cls()
                by_info.set_info(SMALL_INFO)
                self.assertEqual(by_info.is_complex(), variant.default_complex)
                by_numpy = variant.cls()
                by_numpy.from_numpy(np.zeros((3, 2)))
                self.assertEqual(by_numpy.is_complex(), variant.default_complex)
                by_list = variant.cls()
                by_list.from_list([1, 2, 3])
                self.assertEqual(by_list.is_complex(), variant.default_complex)
                by_factory = variant.factory(SMALL_INFO)
                self.assertEqual(by_factory.is_complex(), variant.default_complex)

    def test_set_dim_sizes_default_and_explicit_is_complex(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                self.assertIsNone(ld.set_dim_sizes([4, 5]))
                self.assertEqual(ld.dim_sizes(), [4, 5])
                self.assertEqual(ld.is_complex(), variant.default_complex)
                # C++ ``lat_data_alloc`` is ``res.resize``: it reallocates the
                # flat buffer to the new size but does not zero it (``set_info``
                # is the entry point that calls ``set_zero`` explicitly).  Only
                # the shape/dtype contract is asserted here.
                self.assertEqual(len(ld.to_list()), 20)
                self.assertEqual(np.asarray(ld).dtype, variant.storage_dtype())
                self.assertEqual(np.asarray(ld).shape, (4, 5))
                other = variant.cls()
                if variant.default_complex:
                    other.set_dim_sizes([2], is_complex=False)
                    self.assertFalse(other.is_complex())
                    self.assertEqual(other.dim_sizes(), [2])
                    self.assertEqual(np.asarray(other).dtype, variant.real_dtype)
                    explicit = variant.cls()
                    explicit.set_dim_sizes([2], is_complex=True)
                    self.assertTrue(explicit.is_complex())
                    self.assertEqual(explicit.dim_sizes(), [2])
                else:
                    with self.assertRaises(ValueError):
                        other.set_dim_sizes([2], is_complex=True)
                    self.assertEqual(other.info(), [])
                    self.assertFalse(other.is_complex())

    def test_set_zero_zeroes_every_variant(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant, LABELLED_INFO, VALUES)
                self.assertIsNone(ld.set_zero())
                self.assertEqual(ld.info(), LABELLED_INFO)
                self.assertEqual(ld.dim_sizes(), [3, 2])
                self.assertEqual(ld.to_list(), [0] * 6)
                empty = variant.cls()
                self.assertIsNone(empty.set_zero())
                self.assertEqual(empty.to_list(), [0])

    def test_real_d_only_methods_are_absent_on_typed_variants(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                if variant.name == "LatData":
                    for name in REAL_D_ONLY_METHODS:
                        self.assertTrue(hasattr(ld, name), name)
                    self.assertIsNot(type(ld).__str__, object.__str__)
                else:
                    for name in REAL_D_ONLY_METHODS:
                        self.assertFalse(hasattr(ld, name), name)
                    self.assertIs(type(ld).__str__, object.__str__)
                    with self.assertRaises(TypeError):
                        _ = ld + ld
                    with self.assertRaises(TypeError):
                        _ = ld - ld
                    with self.assertRaises(TypeError):
                        _ = ld * 2.0
                    with self.assertRaises(TypeError):
                        ld += ld

    def test_real_d_only_operators_bridge_existing_gaps(self):
        # ``__pos__``, ``__rmul__`` and the complex ``*=`` branch were not
        # covered by the existing unit tests; keep them pinned here.
        a = qu.mk_lat_data([["t", 2]])
        a.from_numpy(np.array([1.0, 2.0]))
        self.assertIs(+a, a)
        np.testing.assert_allclose(np.asarray(-a), [-1.0, -2.0])
        np.testing.assert_allclose(np.asarray(3.0 * a), [3.0, 6.0])
        np.testing.assert_allclose(np.asarray((1 + 1j) * a), [1 + 1j, 2 + 2j])
        scaled = a.copy()
        scaled *= 1 + 1j
        np.testing.assert_allclose(np.asarray(scaled), [1 + 1j, 2 + 2j])
        self.assert_close_arrays(a.qnorm(), 5.0)
        self.assertIn("t", str(a))

### -------------------------------------------------------------------

class TestVariantSerialization(VariantTestCase):
    """``save_str``/``load_str``, node/MPI files and the module loaders."""

    def test_save_str_and_load_str_roundtrip(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                source = make_variant(variant, LABELLED_INFO, VALUES)
                content = source.save_str()
                self.assertIsInstance(content, bytes)
                self.assertGreater(len(content), 0)
                target = variant.factory([["x", 1]])
                self.assertIsNone(target.load_str(content))
                self.assert_lat_data_equal(target, source)
                self.assertEqual(target.info(), LABELLED_INFO)
                other = make_variant(variant, LABELLED_INFO, VALUES * 2)
                self.assertNotEqual(content, other.save_str())

    def test_load_str_empty_resets_to_default(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                self.assertIsNone(ld.load_str(b""))
                self.assertEqual(ld.ndim(), 0)
                self.assertEqual(ld.dim_sizes(), [])
                self.assertEqual(ld.info(), [])
                self.assertFalse(ld.is_complex())
                self.assertEqual(ld.to_list(), [0])

    def test_load_str_rejects_garbage_and_truncated_content(self):
        for variant in VARIANTS:
            source = make_variant(variant, LABELLED_INFO, VALUES)
            content = source.save_str()
            cases = (
                ("garbage", b"not a lat data"),
                ("truncated-header", content[:16]),
                ("truncated-data", content[:-4]),
            )
            for label, bad in cases:
                with self.subTest(variant=variant.name, case=label):
                    target = make_variant(variant, LABELLED_INFO, VALUES)
                    with self.assertRaises(RuntimeError):
                        target.load_str(bad)

    def test_load_str_rejects_content_from_another_variant(self):
        count = len(VARIANTS)
        for index, variant in enumerate(VARIANTS):
            source_variant = VARIANTS[(index + 1) % count]
            with self.subTest(variant=variant.name, source=source_variant.name):
                source = make_variant(source_variant, LABELLED_INFO, VALUES)
                content = source.save_str()
                target = make_variant(variant, LABELLED_INFO, VALUES)
                before_info = target.info()
                before_values = target.to_list()
                with self.assertRaises(RuntimeError):
                    target.load_str(content)
                self.assertEqual(target.info(), before_info)
                self.assertEqual(target.to_list(), before_values)

    def test_load_rejects_legacy_complex_int_and_long_content(self):
        # Legacy files may still carry complex integer metadata; loading one
        # must be refused with ValueError rather than exposing a broken buffer.
        for name in ("LatDataInt", "LatDataLong"):
            variant = BY_NAME[name]
            content = legacy_complex_integer_content(variant)
            before_info = make_variant(variant).info()
            before_values = make_variant(variant).to_list()
            with self.subTest(variant=name, entry_point="load_str"):
                target = make_variant(variant)
                with self.assertRaises(ValueError) as ctx:
                    target.load_str(content)
                self.assertEqual(
                    str(ctx.exception), f"{name} does not support is_complex=True"
                )
                self.assertEqual(target.info(), before_info)
                self.assertEqual(target.to_list(), before_values)
                self.assertFalse(target.is_complex())
            with tempfile.TemporaryDirectory() as tmpdir:
                path = os.path.join(tmpdir, name + "-legacy-complex")
                with open(path, "wb") as fp:
                    fp.write(content)
                for entry_point, call in (
                    ("load_node", lambda target: target.load_node(path)),
                    ("load", lambda target: target.load(path)),
                    ("module_loader", lambda target: variant.loader(path)),
                ):
                    with self.subTest(variant=name, entry_point=entry_point):
                        target = make_variant(variant)
                        with self.assertRaises(ValueError) as ctx:
                            call(target)
                        self.assertEqual(
                            str(ctx.exception),
                            f"{name} does not support is_complex=True",
                        )
                        self.assertEqual(target.info(), before_info)
                        self.assertEqual(target.to_list(), before_values)
                        self.assertFalse(target.is_complex())

    def test_load_str_rejects_loading_while_viewed(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                ld = make_variant(variant)
                content = make_variant(variant, [["x", 1]], np.array([7])).save_str()
                before_info = ld.info()
                before_values = ld.to_numpy()
                view = np.asarray(ld)
                try:
                    with self.assertRaises(ValueError) as ctx:
                        ld.load_str(content)
                    self.assertEqual(
                        str(ctx.exception), "can't load while being viewed"
                    )
                    self.assertEqual(ld.info(), before_info)
                    np.testing.assert_array_equal(ld.to_numpy(), before_values)
                finally:
                    del view
                self.assertEqual(ld.view_count, 0)

    def test_save_node_and_load_node_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for variant in VARIANTS:
                with self.subTest(variant=variant.name):
                    path = os.path.join(tmpdir, variant.name + "-node")
                    source = make_variant(variant, LABELLED_INFO, VALUES)
                    self.assertIsNone(source.save_node(path))
                    self.assertTrue(os.path.isfile(path))
                    target = variant.factory([["x", 1]])
                    self.assertIsNone(target.load_node(path))
                    self.assert_lat_data_equal(target, source)
                    self.assertEqual(target.info(), LABELLED_INFO)
                    with self.assertRaises(RuntimeError):
                        variant.cls().load_node(path + "-missing")

    def test_save_and_load_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for variant in VARIANTS:
                with self.subTest(variant=variant.name):
                    path = os.path.join(tmpdir, variant.name, "sub", "ld")
                    source = make_variant(variant, LABELLED_INFO, VALUES)
                    self.assertIsNone(source.save(path))
                    self.assertTrue(os.path.isfile(path))
                    target = variant.factory([["x", 1]])
                    self.assertIsNone(target.load(path))
                    self.assert_lat_data_equal(target, source)
                    self.assertEqual(target.info(), LABELLED_INFO)
                    with self.assertRaises(RuntimeError):
                        variant.cls().load(path + "-missing")

    def test_module_loaders_roundtrip_each_variant(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for variant in VARIANTS:
                with self.subTest(variant=variant.name):
                    path = os.path.join(tmpdir, variant.name + "-loader")
                    source = make_variant(variant, LABELLED_INFO, VALUES)
                    source.save(path)
                    loaded = variant.loader(path)
                    self.assertIs(type(loaded), variant.cls)
                    self.assert_lat_data_equal(loaded, source)
                    self.assertEqual(loaded.info(), LABELLED_INFO)

    def test_module_factories_and_loaders_are_exported(self):
        for variant in VARIANTS:
            with self.subTest(variant=variant.name):
                self.assertIs(getattr(qu, variant.factory.__name__), variant.factory)
                self.assertIs(getattr(qu, variant.loader.__name__), variant.loader)
                self.assertTrue(callable(variant.factory))
                self.assertTrue(callable(variant.loader))

    def test_module_loaders_raise_on_missing_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing = os.path.join(tmpdir, "does-not-exist")
            for variant in VARIANTS:
                with self.subTest(variant=variant.name):
                    with self.assertRaises(RuntimeError):
                        variant.loader(missing)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
