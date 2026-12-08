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
    _NO_XARRAY_REASON,
    DEBUG_ASSERTS,
    EPS,
    HAS_XARRAY,
    NO_DEBUG_REASON,
    NO_SLOW_REASON,
    SLOW,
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

    @unittest.skipUnless(HAS_XARRAY, _NO_XARRAY_REASON)
    def test_to_xarray_carries_the_dim_names(self):
        # ``LatData.to_xarray`` imports its optional dependency lazily
        # (``lat_data.pyx.in``: ``import xarray as xr`` inside the method), so
        # this is the only test that needs xarray and it skips when the extra is
        # absent -- a nix install check has no xarray by design, and a bare
        # ``pip install qlat-utils`` does not pull it in either.
        xarr = get_test_lat_data(dim_sizes=(2, 3)).to_xarray()
        self.assertEqual(xarr.dims, ("t", "p"))
        self.assertEqual(xarr.shape, (2, 3))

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

### -------------------------------------------------------------------

@unittest.skipUnless(SLOW, NO_SLOW_REASON)
class TestLatDataLargeEncoding(QlatUtilsTestCase):
    """A larger array than one chunk, gated behind ``QLAT_UTILS_SLOW``.\n
    ``save_str`` splits the buffer into fixed-size chunks, so a dataset that
    spans several chunks is the case where the chunk bookkeeping can go wrong.
    It is cheap enough to keep, but large enough to be a slow test.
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
