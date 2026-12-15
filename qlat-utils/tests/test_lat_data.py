"""
Tests of :mod:`qlat_utils.lat_data`: ``LatData`` and its typed variants.\n
``LatData`` is qlat's labelled multi-dimensional array: a dense value buffer
(complex128 by default) plus an ``info`` list of ``[dim_name, dim_size,
dim_indices]`` entries.  ``LatDataRealF``/``LatDataInt``/``LatDataLong`` are the
same container with ``complex64``/``int32``/``int64`` storage.  The type is the
unit of lattice I/O in qlat, so the tests cover the buffer bridge (``np.asarray``
is a *view*, ``to_numpy`` a copy), the info metadata, the arithmetic that the
analysis code relies on, and the ``save``/``load`` round trip.\n
API note that is easy to get wrong and is pinned here: the constructors take an
``info_list`` (``mk_lat_data([["t", 4], ["p", 3]])``), not a ``Coordinate`` and a
list of names.  Files are written under a ``tempfile.TemporaryDirectory()`` so
nothing lands in the source tree.
"""

import os
import tempfile
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import (
    DEBUG_ASSERTS,
    EPS,
    NO_DEBUG_REASON,
    QlatUtilsTestCase,
    get_test_lat_data,
)

### -------------------------------------------------------------------

#: Small info list used by most tests: 2 x 3 entries, no per-index labels.
SMALL_INFO = [["t", 2], ["p", 3]]

#: Info list with named indices, to exercise the index metadata.
LABELLED_INFO = [["t", 3, ["t0", "t1", "t2"]], ["p", 2, ["p0", "p1"]]]

### -------------------------------------------------------------------

class TestLatDataConstruction(QlatUtilsTestCase):
    """Construction, the info metadata and the buffer bridge."""

    def test_mk_lat_data_stores_the_info(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        self.assertEqual(ld.ndim(), 2)
        self.assertEqual(ld.dim_sizes(), [2, 3])
        self.assertEqual(ld.dim_names(), ["t", "p"])
        self.assertEqual(ld.dim_size(0), 2)
        self.assertEqual(ld.dim_size(1), 3)
        self.assertEqual(ld.dim_name(0), "t")
        self.assertEqual(ld.dim_name(1), "p")

    def test_the_documented_constructor_spelling(self):
        # The docstring example, used verbatim: this is the spelling every
        # analysis script in the repository uses.
        ld = qu.mk_lat_data([["t", 8], ["p", 3]])
        self.assertEqual(ld.dim_sizes(), [8, 3])
        self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_info_round_trips_through_the_constructor(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        self.assertEqual(ld.dim_indices(0), ["t0", "t1", "t2"])
        self.assertEqual(ld.dim_indices(1), ["p0", "p1"])
        self.assertEqual(ld.info(), LABELLED_INFO)

    def test_info_without_labels_has_empty_indices(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        self.assertEqual(ld.dim_indices(0), [])
        self.assertEqual(ld.info(), [["t", 2, []], ["p", 3, []]])

    def test_a_default_constructed_lat_data_is_empty(self):
        # No dimensions, no metadata -- but the buffer is a single 0-d element
        # (a C++ default-constructed LatData), so it is "empty" in the labelled
        # sense rather than a zero-length array.
        ld = qu.LatData()
        self.assertEqual(ld.ndim(), 0)
        self.assertEqual(ld.dim_sizes(), [])
        self.assertEqual(ld.info(), [])
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).shape, ())
        self.assertEqual(ld.to_list(), [0.0])

    def test_the_constructor_rejects_extra_positional_arguments(self):
        # The generated classes take no constructor arguments; extra positional
        # or keyword arguments are rejected instead of being silently ignored.
        for cls in (qu.LatData, qu.LatDataRealF, qu.LatDataInt, qu.LatDataLong):
            with self.subTest(cls=cls.__name__):
                with self.assertRaises(TypeError):
                    cls(1, 2, 3)
                with self.assertRaises(TypeError):
                    cls(unexpected=1)

    def test_to_xarray_is_not_exposed(self):
        # xarray support was removed from the LatData API.
        for cls in (qu.LatData, qu.LatDataRealF, qu.LatDataInt, qu.LatDataLong):
            with self.subTest(cls=cls.__name__):
                self.assertFalse(hasattr(cls, "to_xarray"))

    def test_dim_idx_resolves_a_label_to_its_position(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        self.assertEqual(ld.dim_idx(0, "t0"), 0)
        self.assertEqual(ld.dim_idx(0, "t2"), 2)
        self.assertEqual(ld.dim_idx(1, "p1"), 1)

    def test_set_dim_name_replaces_the_labels(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        ld.set_dim_name(0, "time", ["a", "b"])
        self.assertEqual(ld.dim_names(), ["time", "p"])
        self.assertEqual(ld.dim_indices(0), ["a", "b"])

    def test_set_dim_sizes_reshapes(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        ld.set_dim_sizes([4, 5])
        self.assertEqual(ld.dim_sizes(), [4, 5])

    def test_from_numpy_sets_the_buffer_and_default_names(self):
        ld = qu.LatData()
        ld.from_numpy(np.zeros((2, 3)))
        self.assertEqual(ld.dim_sizes(), [2, 3])
        # An unnamed array gets the documented default index names.
        self.assertEqual(ld.dim_names(), ["i", "j"])

    def test_from_numpy_accepts_explicit_names(self):
        ld = qu.LatData()
        ld.from_numpy(np.zeros((2, 3)), ["t", "p"])
        self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_numpy_buffer_is_a_view(self):
        # np.asarray goes through the buffer protocol, so writing the array
        # changes the LatData -- the contract the analysis code depends on.
        ld = get_test_lat_data()
        arr = np.asarray(ld)
        self.assertFalse(arr.flags.owndata, "np.asarray(LatData) must be a view")
        self.assertEqual(ld.view_count, 1)
        arr[0, 0] = 99.0
        self.assertEqual(complex(ld.to_numpy()[0, 0]), 99.0)

    def test_to_numpy_is_a_copy(self):
        ld = get_test_lat_data()
        arr = ld.to_numpy()
        self.assertTrue(arr.flags.owndata)
        arr[0, 0] = 99.0
        self.assertNotEqual(complex(ld.to_numpy()[0, 0]), 99.0)

    def test_the_view_count_returns_to_zero(self):
        ld = get_test_lat_data()
        self.assertEqual(ld.view_count, 0)
        arr = np.asarray(ld)
        self.assertEqual(ld.view_count, 1)
        del arr
        self.assertEqual(ld.view_count, 0)

    def test_to_list_is_row_major(self):
        ld = get_test_lat_data(dim_sizes=(2, 3))
        values = [complex(v) for v in ld.to_list()]
        self.assertEqual(values, [complex(v) for v in np.arange(6.0)])

    def test_show_mentions_the_dimensions(self):
        text = get_test_lat_data(dim_sizes=(2, 3)).show()
        self.assertIn("t", text)
        self.assertIn("p", text)
        self.assertIn("RE-VALUE", text)

    def test_getitem_and_setitem(self):
        ld = get_test_lat_data(dim_sizes=(2, 3))
        self.assertEqual(complex(ld[0, 0]), 0.0)
        self.assertEqual(complex(ld[1, 2]), 5.0)
        ld[1, 2] = 42.0
        self.assertEqual(complex(ld[1, 2]), 42.0)

### -------------------------------------------------------------------

class TestLatDataTypeVariants(QlatUtilsTestCase):
    """The typed subclasses and their storage dtype."""

    def test_default_lat_data_is_complex128(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        self.assertTrue(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.complex128)

    def test_real_f_is_complex64_by_default(self):
        ld = qu.mk_lat_data_real_f(SMALL_INFO)
        self.assertTrue(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.complex64)

    def test_real_f_can_be_real(self):
        ld = qu.mk_lat_data_real_f(SMALL_INFO, is_complex=False)
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.float32)

    def test_int_is_int32_and_not_complex(self):
        ld = qu.mk_lat_data_int(SMALL_INFO)
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.int32)

    def test_long_is_int64_and_not_complex(self):
        ld = qu.mk_lat_data_long(SMALL_INFO)
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.int64)

    def test_from_numpy_respects_the_is_complex_flag(self):
        # ``is_complex`` is fixed when the shape is first set (the docstring:
        # "only set shape if it is initially empty"), so each case needs a fresh
        # object -- a second from_numpy on a shaped object only copies data.
        real = qu.LatData()
        real.from_numpy(np.arange(3.0), is_complex=False)
        self.assertFalse(real.is_complex())
        self.assertEqual(np.asarray(real).dtype, np.float64)
        cplx = qu.LatData()
        cplx.from_numpy(np.arange(3.0), is_complex=True)
        self.assertTrue(cplx.is_complex())
        self.assertEqual(np.asarray(cplx).dtype, np.complex128)

    def test_from_numpy_only_sets_the_shape_once(self):
        # Documented: on an already-shaped LatData from_numpy copies the data
        # and ignores the requested shape/complexity.
        ld = qu.LatData()
        ld.from_numpy(np.arange(3.0), is_complex=False)
        ld.from_numpy(np.arange(3.0), is_complex=True)
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.float64)

    def test_typed_values_survive_the_round_trip(self):
        for factory, dtype in (
            (qu.mk_lat_data_int, np.int32),
            (qu.mk_lat_data_long, np.int64),
        ):
            with self.subTest(factory=factory.__name__):
                ld = factory([["t", 4]])
                values = np.array([1, -2, 3, -4], dtype=dtype)
                ld.from_numpy(values)
                np.testing.assert_array_equal(np.asarray(ld), values)

### -------------------------------------------------------------------

class TestLatDataArithmetic(QlatUtilsTestCase):
    """Addition, subtraction, scaling and the reductions."""

    def make(self, values, info=None):
        info = info if info is not None else [["t", len(values)]]
        ld = qu.mk_lat_data(info)
        ld.from_numpy(np.asarray(values, dtype=np.float64))
        return ld

    def test_addition(self):
        a = self.make([1.0, 2.0, 3.0])
        b = self.make([10.0, 20.0, 30.0])
        np.testing.assert_allclose(
            np.real(np.asarray(a + b)), [11.0, 22.0, 33.0], rtol=EPS, atol=EPS
        )

    def test_subtraction(self):
        a = self.make([10.0, 20.0, 30.0])
        b = self.make([1.0, 2.0, 3.0])
        np.testing.assert_allclose(
            np.real(np.asarray(a - b)), [9.0, 18.0, 27.0], rtol=EPS, atol=EPS
        )

    def test_in_place_addition_and_subtraction(self):
        a = self.make([1.0, 2.0, 3.0])
        a += self.make([1.0, 1.0, 1.0])
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [2.0, 3.0, 4.0], rtol=EPS, atol=EPS
        )
        a -= self.make([1.0, 1.0, 1.0])
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )

    def test_multiplication_by_a_real_scalar(self):
        a = self.make([1.0, 2.0, 3.0])
        np.testing.assert_allclose(
            np.real(np.asarray(a * 2.5)), [2.5, 5.0, 7.5], rtol=EPS, atol=EPS
        )

    def test_multiplication_by_a_complex_scalar(self):
        a = self.make([1.0, 2.0, 3.0])
        got = np.asarray(a * (1 + 2j))
        np.testing.assert_allclose(got, [1 + 2j, 2 + 4j, 3 + 6j], rtol=EPS, atol=EPS)

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_in_place_multiplication_requires_a_float(self):
        # The in-place operator takes a RealD/ComplexD; a bare Python int is
        # rejected rather than silently converted (use ``a * 2.0`` instead).
        a = self.make([1.0, 2.0, 3.0])
        with self.assertRaises(AssertionError):
            a *= 2
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )
        a *= 2.0
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [2.0, 4.0, 6.0], rtol=EPS, atol=EPS
        )

    def test_qnorm_is_the_sum_of_squared_moduli(self):
        a = qu.mk_lat_data([["t", 3]])
        a.from_numpy(np.array([3 + 4j, 0 + 0j, 1 + 0j]))
        self.assert_close_arrays(a.qnorm(), 25.0 + 1.0)

    def test_glb_sum_is_the_node_sum(self):
        # ``glb_sum`` sums the *copies of the array held by the different MPI
        # nodes*; it is not a reduction over the array elements.  With one node
        # it is therefore the identity, and it must return a new object rather
        # than mutate the original.
        a = self.make([1.0, 2.0, 3.0])
        self.assert_single_node()
        total = a.glb_sum()
        np.testing.assert_allclose(
            np.real(np.asarray(total)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )
        self.assertIsNot(total, a)
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )

    def test_glb_sum_in_place_is_the_identity_on_one_node(self):
        a = self.make([1.0, 2.0, 3.0])
        self.assert_single_node()
        returned = a.glb_sum_in_place()
        self.assertIs(returned, a, "the in-place variant must return self")
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )

    def test_set_zero(self):
        a = self.make([1.0, 2.0, 3.0])
        a.set_zero()
        np.testing.assert_array_equal(np.asarray(a), np.zeros(3, dtype=complex))

    def test_is_match_compares_shape_and_metadata(self):
        a = self.make([1.0, 2.0, 3.0])
        b = self.make([4.0, 5.0, 6.0])
        c = qu.mk_lat_data([["t", 4]])
        self.assertTrue(a.is_match(b), "same shape and info must match")
        self.assertFalse(a.is_match(c), "different shape must not match")

    def test_copy_is_independent(self):
        a = self.make([1.0, 2.0, 3.0])
        b = a.copy()
        np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
        np.asarray(b)[0] = 99.0
        np.testing.assert_allclose(
            np.real(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )

    def test_copy_without_data_returns_a_default_object(self):
        # ``copy(is_copying_data=False)`` follows the qlat convention used by
        # ``Coordinate``, ``Mat`` and ``RngState``: it returns a default
        # (zero-initialized) object rather than a metadata-preserving copy.
        # The variant-parameterised suite pins the same contract for all four
        # classes, including the typed layouts.
        a = self.make([1.0, 2.0, 3.0])
        clone = a.copy(is_copying_data=False)
        self.assertIsInstance(clone, qu.LatData)
        self.assertEqual(clone.ndim(), 0)
        self.assertEqual(clone.info(), [])
        self.assertFalse(clone.is_complex())
        self.assertEqual(clone.to_list(), [0.0])

    def test_copy_and_deepcopy(self):
        import copy
        #
        a = self.make([1.0, 2.0, 3.0])
        for clone in (copy.copy(a), copy.deepcopy(a)):
            np.testing.assert_array_equal(np.asarray(clone), np.asarray(a))

    def test_bcast_on_a_single_node_is_a_no_op(self):
        a = self.make([1.0, 2.0, 3.0])
        self.assert_single_node()
        np.testing.assert_array_equal(np.asarray(a.bcast()), np.asarray(a))

### -------------------------------------------------------------------

class TestLatDataRealDOnlyOperators(QlatUtilsTestCase):
    """The RealD-only display and arithmetic block."""

    def make(self, values, info=None):
        info = info if info is not None else [["t", len(values)]]
        ld = qu.mk_lat_data(info)
        ld.from_numpy(np.asarray(values))
        return ld

    def make_real(self, values, info=None):
        info = info if info is not None else [["t", len(values)]]
        ld = qu.mk_lat_data(info, is_complex=False)
        ld.from_numpy(np.asarray(values, dtype=np.float64))
        return ld

    def test_show_formats_complex_and_real_data(self):
        complex_ld = self.make([1.0 + 2.0j, -3.5 + 0.25j], [["t", 2, ["t0", "t1"]]])
        text = complex_ld.show()
        self.assertEqual(str(complex_ld), text)
        lines = text.splitlines()
        self.assertEqual(len(lines), 3)
        self.assertIn("t", lines[0])
        self.assertIn("RE-VALUE", lines[0])
        self.assertIn("IM-VALUE", lines[0])
        parts = lines[1].split()
        self.assertEqual(parts[0], "t0")
        self.assertEqual(complex(float(parts[1]), float(parts[2])), 1.0 + 2.0j)
        real_ld = self.make_real([1.0, -2.5], [["t", 2, ["r0", "r1"]]])
        text = real_ld.show()
        self.assertEqual(str(real_ld), text)
        lines = text.splitlines()
        self.assertEqual(len(lines), 3)
        self.assertIn("t", lines[0])
        self.assertIn("VALUE", lines[0])
        self.assertNotIn("RE-VALUE", lines[0])
        parts = lines[1].split()
        self.assertEqual(parts[0], "r0")
        self.assertEqual(float(parts[1]), 1.0)
        parts = lines[2].split()
        self.assertEqual(parts[0], "r1")
        self.assertEqual(float(parts[1]), -2.5)

    def test_qnorm_of_real_and_empty_data(self):
        self.assertEqual(qu.LatData().qnorm(), 0.0)
        self.assertEqual(self.make_real([1.0, -2.0, 2.0]).qnorm(), 9.0)

    def test_left_multiplication_matches_right_multiplication(self):
        a = self.make([1.0 + 1.0j, 2.0 - 3.0j])
        scaled = 2.5 * a
        self.assertIsInstance(scaled, qu.LatData)
        self.assertIsNot(scaled, a)
        np.testing.assert_array_equal(np.asarray(scaled), np.asarray(a * 2.5))
        np.testing.assert_array_equal(np.asarray(scaled), [2.5 + 2.5j, 5.0 - 7.5j])
        np.testing.assert_array_equal(np.asarray(a), [1.0 + 1.0j, 2.0 - 3.0j])

    def test_complex_left_multiplication(self):
        a = self.make([1.0 + 2.0j, 3.0 - 1.0j])
        got = (1.0 + 2.0j) * a
        np.testing.assert_allclose(
            np.asarray(got), [-3.0 + 4.0j, 5.0 + 5.0j], rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(got), np.asarray(a * (1.0 + 2.0j)), rtol=EPS, atol=EPS
        )

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_multiplication_by_a_python_int_is_rejected(self):
        a = self.make([1.0, 2.0, 3.0])
        self.assertRaises(AssertionError, a.__mul__, 2)
        self.assertRaises(AssertionError, a.__rmul__, 2)
        np.testing.assert_array_equal(np.asarray(a), [1.0, 2.0, 3.0])

    def test_complex_scalar_is_rejected_for_real_data(self):
        real_ld = self.make_real([1.0, 2.0])
        self.assertRaises(RuntimeError, real_ld.__mul__, 1.0 + 2.0j)
        self.assertRaises(RuntimeError, real_ld.__imul__, 1.0 + 2.0j)
        self.assertRaises(RuntimeError, real_ld.__rmul__, 1.0 + 2.0j)
        np.testing.assert_array_equal(np.asarray(real_ld), [1.0, 2.0])

    def test_in_place_complex_multiplication(self):
        a = self.make([1.0 + 2.0j, 3.0 - 1.0j])
        before = a
        a *= 1.0 + 2.0j
        self.assertIs(a, before)
        np.testing.assert_allclose(
            np.asarray(a), [-3.0 + 4.0j, 5.0 + 5.0j], rtol=EPS, atol=EPS
        )

    def test_unary_minus_returns_a_new_negated_object(self):
        a = self.make([1.0 + 2.0j, 3.0 - 1.0j], [["t", 2, ["a", "b"]]])
        negated = -a
        self.assertIsInstance(negated, qu.LatData)
        self.assertIsNot(negated, a)
        np.testing.assert_allclose(
            np.asarray(negated), [-1.0 - 2.0j, -3.0 + 1.0j], rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(a), [1.0 + 2.0j, 3.0 - 1.0j], rtol=EPS, atol=EPS
        )
        self.assertEqual(negated.info(), a.info())

    def test_unary_plus_returns_the_same_object(self):
        a = self.make([1.0 + 2.0j, 3.0 - 1.0j])
        self.assertIs(+a, a)
        np.testing.assert_array_equal(np.asarray(+a), [1.0 + 2.0j, 3.0 - 1.0j])

    def test_arithmetic_rejects_mismatched_metadata(self):
        a = self.make([1.0, 2.0])
        b = self.make([1.0, 2.0, 3.0])
        self.assertRaises(RuntimeError, a.__add__, b)
        self.assertRaises(RuntimeError, a.__sub__, b)
        self.assertRaises(RuntimeError, a.__iadd__, b)
        self.assertRaises(RuntimeError, a.__isub__, b)
        np.testing.assert_array_equal(np.asarray(a), [1.0, 2.0])

    def test_in_place_arithmetic_into_an_empty_object_copies_the_metadata(self):
        b = self.make([5.0, 6.0], [["t", 2, ["a", "b"]]])
        added = qu.LatData()
        added += b
        self.assertEqual(added.info(), b.info())
        np.testing.assert_array_equal(np.asarray(added), [5.0, 6.0])
        subtracted = qu.LatData()
        subtracted -= b
        self.assertEqual(subtracted.info(), b.info())
        np.testing.assert_array_equal(np.asarray(subtracted), [-5.0, -6.0])

### -------------------------------------------------------------------

class TestLatDataAssignmentOperator(QlatUtilsTestCase):
    """The ``@=`` operator, including the RealD/RealF cross-type branches."""

    def test_imatmul_same_type_replaces_info_and_data(self):
        a = qu.mk_lat_data([["t", 2]])
        a.from_numpy(np.array([1.0 + 2.0j, 3.0 + 4.0j]))
        b = qu.mk_lat_data([["p", 3, ["p0", "p1", "p2"]]])
        b.from_numpy(np.array([10.0, 20.0, 30.0]))
        before = a
        returned = a.__imatmul__(b)
        self.assertIs(returned, before)
        self.assertIs(a, before)
        self.assertEqual(a.info(), b.info())
        np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
        np.asarray(b)[0] = 99.0
        np.testing.assert_array_equal(
            np.asarray(a), [10.0 + 0.0j, 20.0 + 0.0j, 30.0 + 0.0j]
        )

    def test_imatmul_accepts_real_f_and_replaces_the_metadata(self):
        a = qu.mk_lat_data([["t", 2]])
        a.from_numpy(np.array([1.0 + 2.0j, 3.0 + 4.0j]))
        source = qu.mk_lat_data_real_f([["p", 2]], is_complex=True)
        source.from_numpy(np.array([0.5 + 0.25j, -2.0 + 1.0j], dtype=np.complex64))
        returned = a.__imatmul__(source)
        self.assertIs(returned, a)
        self.assertIsInstance(a, qu.LatData)
        self.assertEqual(a.info(), source.info())
        self.assertTrue(a.is_complex())
        np.testing.assert_allclose(
            np.asarray(a),
            np.array([0.5 + 0.25j, -2.0 + 1.0j]),
            rtol=EPS,
            atol=EPS,
        )
        np.testing.assert_array_equal(
            np.asarray(source),
            np.array([0.5 + 0.25j, -2.0 + 1.0j], dtype=np.complex64),
        )

    def test_imatmul_real_f_accepts_real_d(self):
        real_f = qu.mk_lat_data_real_f([["t", 2]], is_complex=True)
        real_f.from_numpy(np.array([1.0 + 1.0j, 2.0 + 2.0j], dtype=np.complex64))
        source = qu.mk_lat_data([["p", 2]])
        source.from_numpy(np.array([7.5, -8.25]))
        returned = real_f.__imatmul__(source)
        self.assertIs(returned, real_f)
        self.assertIsInstance(real_f, qu.LatDataRealF)
        self.assertEqual(real_f.info(), source.info())
        self.assertEqual(np.asarray(real_f).dtype, np.complex64)
        np.testing.assert_array_equal(
            np.asarray(real_f),
            np.array([7.5, -8.25], dtype=np.complex64),
        )

    def test_imatmul_rejects_incompatible_types(self):
        a = qu.mk_lat_data([["t", 2]])
        a.from_numpy(np.array([1.0, 2.0]))
        bad_sources = [
            qu.mk_lat_data_int([["t", 2]]),
            qu.mk_lat_data_long([["t", 2]]),
            [1.0, 2.0],
            3,
        ]
        for source in bad_sources:
            with self.subTest(source=type(source).__name__):
                with self.assertRaises(Exception) as ctx:
                    a.__imatmul__(source)
                self.assertIs(type(ctx.exception), Exception)
                self.assertEqual(str(ctx.exception), str(type(source)))
        np.testing.assert_array_equal(np.asarray(a), [1.0, 2.0])
        real_f = qu.mk_lat_data_real_f([["t", 2]])
        real_f.from_numpy(np.array([1.0, 2.0], dtype=np.complex64))
        int_source = qu.mk_lat_data_int([["t", 2]])
        with self.assertRaises(Exception) as ctx:
            real_f.__imatmul__(int_source)
        self.assertIs(type(ctx.exception), Exception)
        self.assertEqual(str(ctx.exception), str(type(int_source)))

### -------------------------------------------------------------------

class TestLatDataMetadataSemantics(QlatUtilsTestCase):
    """Dimension, name and info edge cases."""

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_dimension_accessors_reject_negative_and_real_out_of_range_dims(self):
        ld = qu.mk_lat_data([["t", 2]])
        self.assertRaises(AssertionError, ld.dim_name, -1)
        self.assertRaises(AssertionError, ld.dim_size, -1)
        self.assertRaises(AssertionError, ld.dim_indices, -1)
        self.assertRaises(AssertionError, ld.set_dim_name, -1, "x")
        self.assertRaises(AssertionError, ld.info, -1)
        real_ld = qu.mk_lat_data([["t", 2]], is_complex=False)
        self.assertRaises(AssertionError, real_ld.dim_name, 1)
        self.assertRaises(AssertionError, real_ld.dim_size, 1)
        self.assertRaises(AssertionError, real_ld.dim_indices, 1)
        self.assertRaises(AssertionError, real_ld.set_dim_name, 1, "x")
        self.assertRaises(AssertionError, real_ld.info, 1)

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_dimension_accessors_reject_the_implicit_re_im_dimension(self):
        # ``ndim()`` hides the trailing re-im dimension, and the dimension
        # accessors bound against it too, so ``dim == ndim()`` is rejected
        # instead of reaching the internal re-im metadata.
        ld = qu.mk_lat_data([["t", 2]])
        self.assertEqual(ld.ndim(), 1)
        self.assertTrue(ld.is_complex())
        calls = (
            ("dim_name", lambda: ld.dim_name(1)),
            ("dim_size", lambda: ld.dim_size(1)),
            ("dim_indices", lambda: ld.dim_indices(1)),
            ("set_dim_name", lambda: ld.set_dim_name(1, "x")),
            ("info", lambda: ld.info(1)),
        )
        for label, call in calls:
            with self.subTest(call=label):
                with self.assertRaises(AssertionError):
                    call()

    def test_dim_indices_can_fill_default_labels(self):
        cases = [
            ([], 3, ["-1", "-2", "-3"]),
            (["a"], 3, ["a", "-2", "-3"]),
            (["a", "b"], 2, ["a", "b"]),
        ]
        for labels, size, expected in cases:
            info = [["t", size]] if not labels else [["t", size, labels]]
            ld = qu.mk_lat_data(info)
            with self.subTest(labels=labels):
                self.assertEqual(ld.dim_indices(0, is_filling_default=True), expected)
                self.assertEqual(ld.dim_indices(0), labels)

    def test_set_dim_name_can_clear_labels(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        ld.set_dim_name(0, "time")
        self.assertEqual(ld.dim_name(0), "time")
        self.assertEqual(ld.dim_indices(0), [])
        self.assertEqual(ld.dim_names(), ["time", "p"])
        self.assertEqual(ld.dim_indices(1), ["p0", "p1"])

    def test_set_dim_name_converts_and_sanitizes_labels(self):
        ld = qu.mk_lat_data([["t", 3]])
        ld.set_dim_name(0, "t", ["a\nb", 1, 2.5])
        self.assertEqual(ld.dim_indices(0), ["a  b", "1", "2.5"])
        ld.set_dim_name(0, b"tau")
        self.assertEqual(ld.dim_name(0), "tau")
        self.assertEqual(ld.dim_indices(0), [])

    def test_set_dim_sizes_sets_shape_complexity_and_dtype(self):
        ld = qu.LatData()
        ld.set_dim_sizes([2, 3])
        self.assertTrue(ld.is_complex())
        self.assertEqual(ld.dim_sizes(), [2, 3])
        self.assertEqual(np.asarray(ld).shape, (2, 3))
        self.assertEqual(np.asarray(ld).dtype, np.complex128)
        self.assertEqual(ld.view_count, 0)
        ld.set_dim_sizes([2, 2], is_complex=False)
        self.assertFalse(ld.is_complex())
        self.assertEqual(ld.dim_sizes(), [2, 2])
        self.assertEqual(np.asarray(ld).shape, (2, 2))
        self.assertEqual(np.asarray(ld).dtype, np.float64)

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_from_numpy_rejects_too_few_dim_names(self):
        ld = qu.LatData()
        self.assertRaises(AssertionError, ld.from_numpy, np.zeros((2, 3)), ["t"])

    def test_from_numpy_uses_only_the_leading_dim_names(self):
        ld = qu.LatData()
        ld.from_numpy(np.zeros((2, 3)), ["t", "p", "unused"])
        self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_from_numpy_on_a_shaped_object_ignores_names_and_complexity(self):
        ld = qu.mk_lat_data([["t", 2], ["p", 3]])
        ld.from_numpy(np.arange(6.0).reshape(2, 3), ["x", "y"], is_complex=False)
        self.assertEqual(ld.dim_names(), ["t", "p"])
        self.assertEqual(ld.dim_sizes(), [2, 3])
        self.assertTrue(ld.is_complex())
        np.testing.assert_array_equal(np.asarray(ld), np.arange(6.0).reshape(2, 3))

    def test_dim_idx_uses_default_labels_for_unlabelled_dimensions(self):
        ld = qu.mk_lat_data([["t", 3]])
        self.assertEqual(ld.dim_indices(0, is_filling_default=True), ["-1", "-2", "-3"])
        for expected, label in enumerate(["-1", "-2", "-3"]):
            self.assertEqual(ld.dim_idx(0, label), expected)
        for expected, label in enumerate(["0", "1", "2"]):
            self.assertEqual(ld.dim_idx(0, label), expected)

    def test_dim_idx_resolves_full_labels_and_rejects_ambiguous_or_missing(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        self.assertEqual(ld.dim_idx(0, "t1"), 1)
        self.assertEqual(ld.dim_idx(0, "1"), 1)
        self.assertRaises(RuntimeError, ld.dim_idx, 0, "t")
        self.assertRaises(RuntimeError, ld.dim_idx, 0, "missing")
        self.assertRaises(RuntimeError, ld.dim_idx, 1, "p")

    def test_dim_idx_partial_labels_use_default_indices(self):
        ld = qu.mk_lat_data([["t", 3, ["a"]]])
        self.assertEqual(ld.dim_idx(0, "a"), 0)
        self.assertEqual(ld.dim_idx(0, "-2"), 1)
        self.assertEqual(ld.dim_idx(0, "-3"), 2)
        self.assertRaises(RuntimeError, ld.dim_idx, 0, "-1")
        self.assertRaises(RuntimeError, ld.dim_idx, 0, "1")
        self.assertRaises(RuntimeError, ld.dim_idx, 0, "missing")

    def test_dim_idx_rejects_duplicate_exact_labels(self):
        # The docstring promises the match is unique: duplicate exact labels are
        # rejected both when every index is labelled and when only a prefix is.
        cases = (
            ("complete_labels", [["t", 3, ["x", "x", "y"]]], 0),
            ("partial_labels", [["t", 4, ["x", "x"]]], 0),
        )
        for label, info, dim in cases:
            with self.subTest(case=label):
                ld = qu.mk_lat_data(info)
                with self.assertRaises(RuntimeError):
                    ld.dim_idx(dim, "x")

    def test_dim_idx_rejects_an_unparseable_label_on_an_unlabelled_dimension(self):
        # Non-numeric labels are rejected instead of aliasing index 0, and the
        # parse must consume the whole label (``1x`` is not ``1``).
        ld = qu.mk_lat_data([["t", 3]])
        for bad in ("no-such-index", "x1", "1x", "1.5"):
            with self.subTest(label=bad), self.assertRaises(RuntimeError):
                ld.dim_idx(0, bad)
        self.assertEqual(ld.dim_idx(0, "0"), 0)
        self.assertEqual(ld.dim_idx(0, "2"), 2)
        self.assertEqual(ld.dim_idx(0, "-1"), 0)

    def test_dim_idx_rejects_an_out_of_range_dimension(self):
        ld = qu.mk_lat_data([["t", 3]])
        for dim in (-1, 1, 5):
            with self.subTest(dim=dim):
                self.assertRaises(RuntimeError, ld.dim_idx, dim, "0")

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_set_info_rejects_entries_shorter_than_two_fields(self):
        ld = qu.LatData()
        self.assertRaises(AssertionError, ld.set_info, [["t", 2], ["p"]])
        self.assertEqual(ld.info(), [])

    def test_set_info_rejects_entries_longer_than_three_fields(self):
        info_list = [["t", 2, [], "extra"]]
        ld = qu.LatData()
        with self.assertRaises(Exception) as ctx:
            ld.set_info(info_list)
        self.assertIs(type(ctx.exception), Exception)
        self.assertEqual(str(ctx.exception), f"LatData setinfo info_list={info_list}")

    def test_set_info_replaces_metadata_and_zeroes_the_data(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        ld.from_numpy(np.arange(6.0).reshape(3, 2) + 1.0)
        ld.set_info([["x", 3, ["p", "q", "r"]], ["y", 2]], is_complex=False)
        self.assertEqual(ld.info(), [["x", 3, ["p", "q", "r"]], ["y", 2, []]])
        self.assertFalse(ld.is_complex())
        self.assertEqual(np.asarray(ld).dtype, np.float64)
        self.assertEqual(ld.to_list(), [0.0] * 6)

    def test_set_info_with_two_fields_clears_old_labels(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        ld.set_info([["t", 2]])
        self.assertEqual(ld.info(), [["t", 2, []]])
        self.assertEqual(ld.to_list(), [0j] * 2)

    def test_info_of_one_dimension_returns_its_entry(self):
        ld = qu.mk_lat_data(LABELLED_INFO)
        self.assertEqual(ld.info(0), LABELLED_INFO[0])
        self.assertEqual(ld.info(1), LABELLED_INFO[1])

    def test_is_match_requires_same_names_and_sizes_but_ignores_labels(self):
        base = qu.mk_lat_data([["t", 2, ["a", "b"]]])
        other_labels = qu.mk_lat_data([["t", 2, ["c", "d"]]])
        other_name = qu.mk_lat_data([["s", 2]])
        other_complexity = qu.mk_lat_data([["t", 2]], is_complex=False)
        self.assertTrue(base.is_match(other_labels))
        # ``LatDim::operator==`` (lat-io.h) compares the name and size only;
        # index labels are display metadata and are deliberately not compared.
        self.assertFalse(base.is_match(other_name))
        self.assertFalse(base.is_match(other_complexity))

### -------------------------------------------------------------------

class TestLatDataViewCountGuards(QlatUtilsTestCase):
    """Every mutator that refuses to run while a NumPy view is live."""

    def make_ld(self):
        ld = qu.mk_lat_data(SMALL_INFO)
        ld.from_numpy(np.arange(6.0).reshape(2, 3) * 10.0)
        return ld

    def assert_view_guard(self, ld, operation, message="can't load while being viewed"):
        before_info = ld.info()
        before_values = ld.to_numpy()
        view = np.asarray(ld)
        try:
            self.assertEqual(ld.view_count, 1)
            with self.assertRaises(ValueError) as ctx:
                operation()
            self.assertEqual(str(ctx.exception), message)
            self.assertEqual(ld.info(), before_info)
            np.testing.assert_array_equal(ld.to_numpy(), before_values)
        finally:
            del view
        self.assertEqual(ld.view_count, 0)

    def test_load_node_refuses_while_viewed(self):
        source = qu.mk_lat_data([["x", 1]])
        source.from_numpy(np.array([99.0]))
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            source.save_node(path)
            ld = self.make_ld()
            self.assert_view_guard(ld, lambda: ld.load_node(path))
            ld.load_node(path)
            self.assertEqual(ld.info(), source.info())
            np.testing.assert_array_equal(ld.to_numpy(), source.to_numpy())

    def test_set_dim_sizes_refuses_while_viewed(self):
        ld = self.make_ld()
        self.assert_view_guard(
            ld,
            lambda: ld.set_dim_sizes([1, 1]),
            "can't change shape while being viewed",
        )

    def test_from_numpy_refuses_while_viewed(self):
        ld = self.make_ld()
        self.assert_view_guard(ld, lambda: ld.from_numpy(np.ones((2, 3))))
        ld.from_numpy(np.ones((2, 3)))
        np.testing.assert_array_equal(ld.to_numpy(), np.ones((2, 3)))
        self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_from_list_refuses_while_viewed(self):
        ld = self.make_ld()
        self.assert_view_guard(ld, lambda: ld.from_list(list(range(6))))
        ld.from_list([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        np.testing.assert_array_equal(ld.to_numpy(), np.arange(1.0, 7.0).reshape(2, 3))
        self.assertEqual(ld.dim_names(), ["t", "p"])

    def test_set_info_refuses_while_viewed(self):
        ld = self.make_ld()
        self.assert_view_guard(ld, lambda: ld.set_info([["x", 4]]))

    def test_setstate_refuses_while_viewed(self):
        ld = self.make_ld()
        state = ld.__getstate__()
        self.assert_view_guard(ld, lambda: ld.__setstate__(state))

    def test_imatmul_refuses_while_viewed(self):
        ld = self.make_ld()
        other = qu.mk_lat_data([["x", 1]])
        other.from_numpy(np.array([99.0]))
        self.assert_view_guard(ld, lambda: ld.__imatmul__(other))

    def test_getstate_works_while_viewed(self):
        ld = self.make_ld()
        view = np.asarray(ld)
        try:
            state = ld.__getstate__()
            self.assertEqual(state[1], [2, 3])
            self.assertTrue(state[0])
            self.assertEqual(ld.view_count, 1)
        finally:
            del view
        self.assertEqual(ld.view_count, 0)

    def test_load_str_refuses_while_viewed(self):
        # ``load_str`` takes the same view_count guard as the other loaders, so
        # it cannot replace the buffer underneath a live NumPy view.
        content = self.make_ld().save_str()
        ld = self.make_ld()
        before_info = ld.info()
        before_values = ld.to_numpy()
        view = np.asarray(ld)
        try:
            with self.assertRaises(ValueError) as ctx:
                ld.load_str(content)
            self.assertEqual(str(ctx.exception), "can't load while being viewed")
            self.assertEqual(ld.info(), before_info)
            np.testing.assert_array_equal(ld.to_numpy(), before_values)
        finally:
            del view
        self.assertEqual(ld.view_count, 0)

### -------------------------------------------------------------------

class TestLatDataSerialization(QlatUtilsTestCase):
    """``save_str``/``load_str`` and the on-disk ``save``/``load``."""

    def test_save_str_and_load_str_round_trip(self):
        source = get_test_lat_data(dim_sizes=(2, 3))
        content = source.save_str()
        self.assertIsInstance(content, bytes)
        target = qu.mk_lat_data(SMALL_INFO)
        target.load_str(content)
        np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_save_str_preserves_the_info(self):
        source = qu.mk_lat_data(LABELLED_INFO)
        source.from_numpy(np.arange(6.0).reshape(3, 2))
        target = qu.mk_lat_data([["a", 3], ["b", 2]])
        target.load_str(source.save_str())
        self.assertEqual(target.dim_sizes(), [3, 2])
        self.assertEqual(target.dim_indices(0), ["t0", "t1", "t2"])

    def test_save_str_of_different_values_differs(self):
        first = get_test_lat_data(dim_sizes=(2, 3)).save_str()
        second = get_test_lat_data(dim_sizes=(2, 3))
        np.asarray(second)[0, 0] = 100.0
        self.assertNotEqual(first, second.save_str())

    def test_save_and_load_round_trip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            source = get_test_lat_data(dim_sizes=(2, 3))
            source.save(path)
            self.assertTrue(os.path.exists(path), "save must create the file")
            target = qu.mk_lat_data(SMALL_INFO)
            target.load(path)
            np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_save_node_and_load_node(self):
        # The node-local variants are the ones the parallel code uses; on one
        # node they behave exactly like save/load.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld_node")
            source = get_test_lat_data(dim_sizes=(2, 3))
            source.save_node(path)
            target = qu.mk_lat_data(SMALL_INFO)
            target.load_node(path)
            np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_the_module_level_loaders(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            source = get_test_lat_data(dim_sizes=(2, 3))
            source.save(path)
            loaded = qu.load_lat_data(path)
            np.testing.assert_array_equal(loaded.to_numpy(), source.to_numpy())

    def test_the_typed_module_level_loaders(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld_int")
            source = qu.mk_lat_data_int([["t", 4]])
            source.from_numpy(np.array([1, -2, 3, -4], dtype=np.int32))
            source.save(path)
            loaded = qu.load_lat_data_int(path)
            np.testing.assert_array_equal(np.asarray(loaded), np.asarray(source))

    def test_save_creates_the_parent_directories(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a", "b", "c", "ld")
            get_test_lat_data(dim_sizes=(2, 3)).save(path)
            self.assertTrue(os.path.isfile(path))

    def test_check_all_files_crc32_info_accepts_the_saved_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            get_test_lat_data(dim_sizes=(2, 3)).save(path)
            # The checker reports problems by raising; a valid file returns None.
            self.assertIsNone(qu.check_all_files_crc32_info(path))

    def test_loading_a_missing_file_raises(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "does-not-exist")
            with self.assertRaises(RuntimeError):
                qu.load_lat_data(path)

    def test_save_str_preserves_full_metadata_and_real_data(self):
        complex_source = qu.mk_lat_data(
            [["t", 2, ["t0", "t1"]], ["p", 2, ["p0", "p1"]]]
        )
        complex_source.from_numpy(np.arange(4.0).reshape(2, 2) + 1.0j)
        real_source = qu.mk_lat_data([["t", 2, ["t0", "t1"]]], is_complex=False)
        real_source.from_numpy(np.array([1.5, -2.5]))
        for source in (complex_source, real_source):
            with self.subTest(is_complex=source.is_complex()):
                target = qu.mk_lat_data([["a", 3]])
                target.from_numpy(np.arange(3.0))
                target.load_str(source.save_str())
                self.assertEqual(target.info(), source.info())
                self.assertEqual(target.is_complex(), source.is_complex())
                np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_file_round_trip_preserves_full_metadata(self):
        source = qu.mk_lat_data(
            [["t", 2, ["t0", "t1"]], ["p", 2, ["p0", "p1"]]],
            is_complex=False,
        )
        source.from_numpy(np.array([[1.5, -2.5], [3.5, 4.0]]))
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld_meta")
            source.save(path)
            loaded = qu.load_lat_data(path)
            from_node = qu.LatData()
            from_node.load_node(path)
            from_load = qu.LatData()
            from_load.load(path)
            for label, target in (
                ("load_lat_data", loaded),
                ("load_node", from_node),
                ("load", from_load),
            ):
                with self.subTest(loader=label):
                    self.assertEqual(target.info(), source.info())
                    self.assertEqual(target.is_complex(), source.is_complex())
                    np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_load_str_rejects_corrupt_truncated_and_wrong_type_content(self):
        source = get_test_lat_data(dim_sizes=(2, 3))
        content = source.save_str()
        corrupt = content[:-1] + bytes([content[-1] ^ 0xFF])
        int_source = qu.mk_lat_data_int([["t", 2]])
        int_source.from_numpy(np.array([1, 2], dtype=np.int32))
        real_f_source = qu.mk_lat_data_real_f([["t", 2]], is_complex=False)
        real_f_source.from_numpy(np.array([1.5, -2.5], dtype=np.float32))
        long_source = qu.mk_lat_data_long([["t", 2]])
        long_source.from_numpy(np.array([3, 4], dtype=np.int64))
        cases = {
            "corrupt data": corrupt,
            "truncated data": content[:-8],
            "truncated header": content[:10],
            "bad magic": b"X" + content[1:],
            "int content": int_source.save_str(),
            "real_f content": real_f_source.save_str(),
            "long content": long_source.save_str(),
        }
        for label, bad_content in cases.items():
            with self.subTest(case=label):
                target = qu.LatData()
                self.assertRaises(RuntimeError, target.load_str, bad_content)

    def test_load_str_of_empty_content_resets_to_the_default_object(self):
        ld = get_test_lat_data(dim_sizes=(2, 3))
        ld.load_str(b"")
        self.assertEqual(ld.ndim(), 0)
        self.assertEqual(ld.info(), [])
        self.assertFalse(ld.is_complex())
        self.assertEqual(ld.to_list(), [0.0])
        self.assertEqual(ld.view_count, 0)

    def test_load_node_and_load_lat_data_reject_bad_files(self):
        source = get_test_lat_data(dim_sizes=(2, 3))
        content = source.save_str()
        int_source = qu.mk_lat_data_int([["t", 2]])
        int_source.from_numpy(np.array([1, 2], dtype=np.int32))
        cases = {
            "corrupt data": content[:-1] + bytes([content[-1] ^ 0xFF]),
            "truncated data": content[:-8],
            "truncated header": content[:10],
            "wrong type": int_source.save_str(),
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            for label, bad_content in cases.items():
                with self.subTest(case=label):
                    path = os.path.join(tmpdir, label.replace(" ", "_"))
                    with open(path, "wb") as fp:
                        fp.write(bad_content)
                    self.assertRaises(RuntimeError, qu.load_lat_data, path)
                    target = qu.mk_lat_data(SMALL_INFO)
                    self.assertRaises(RuntimeError, target.load_node, path)

    def test_loading_an_empty_file_resets_to_the_default_object(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "empty")
            with open(path, "wb") as fp:
                fp.write(b"")
            target = get_test_lat_data(dim_sizes=(2, 3))
            target.load_node(path)
            self.assertEqual(target.ndim(), 0)
            self.assertEqual(target.info(), [])
            self.assertFalse(target.is_complex())
            self.assertEqual(target.to_list(), [0.0])
            loaded = qu.load_lat_data(path)
            self.assertEqual(loaded.ndim(), 0)
            self.assertEqual(loaded.to_list(), [0.0])

    def test_save_str_stores_the_buffer_little_endian(self):
        values = np.array([1.0 + 2.0j, -3.5 + 0.25j, 10.0 - 20.0j, 7.0j])
        complex_ld = qu.mk_lat_data([["t", 4]])
        complex_ld.from_numpy(values)
        self.assertTrue(complex_ld.save_str().endswith(values.astype("<c16").tobytes()))
        real_values = np.array([1.0, -2.5, 3.25, 0.0])
        real_ld = qu.mk_lat_data([["t", 4]], is_complex=False)
        real_ld.from_numpy(real_values)
        self.assertTrue(
            real_ld.save_str().endswith(real_values.astype("<f8").tobytes())
        )

### -------------------------------------------------------------------

class TestLatDataLargeEncoding(QlatUtilsTestCase):
    """A larger array round trip through the string serializer.\n
    The 64x64 payload is deliberately bigger than the tiny arrays used
    elsewhere in this module, while still fast enough to run unconditionally.
    """

    def test_a_multichunk_array_round_trips(self):
        shape = (64, 64)
        source = qu.mk_lat_data([["a", shape[0]], ["b", shape[1]]])
        source.from_numpy(np.arange(float(np.prod(shape))).reshape(shape))
        content = source.save_str()
        target = qu.mk_lat_data([["a", shape[0]], ["b", shape[1]]])
        target.load_str(content)
        np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
