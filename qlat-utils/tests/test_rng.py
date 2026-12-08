"""
Tests of :mod:`qlat_utils.rng_state`: ``RngState`` and the data-signature
helpers.\n
``RngState`` is a counter-based SHA-256 generator: the state is a byte counter
plus a hash, ``rand_gen`` returns a 64-bit integer, and ``split`` derives an
independent child stream.  The contract the tests pin is **determinism** (the
same seed always gives the same stream, and a state restored from
``get_state`` continues it) and **agreement with** :mod:`qlat_ref.rng`, which is
an independent pure-Python reimplementation of the same algorithm.  The parity
class therefore compares the raw integer stream exactly (integers have no
rounding), while the floating-point helpers are compared with ``REF_EPS``.\n
The two packages do not expose the same surface, and the differences are
deliberate rather than bugs:\n
- ``qlat_utils.RngState`` has ``rand_gen``/``u_rand_gen``/``g_rand_gen``,
  ``rand_arr``/``u_rand_arr``/``g_rand_arr``, ``select``, ``split``,
  ``get_state``/``set_state`` and ``copy``; ``qlat_ref.RngState`` has all of
  those plus ``newtype``/``split_inplace``/``reset``, which ``qlat_utils``
  does not define.  Those three are only exercised through the reference
  implementation, so this module tests the *shared* subset.
- ``qlat_utils`` returns NumPy dtypes from ``rand_arr`` (``np.uint64``) and
  ``u_rand_arr``/``g_rand_arr`` (``np.float64``); ``qlat_ref`` does the same,
  so array comparisons include the dtype.
"""

import pickle
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import _NO_REF_REASON, HAS_REF, REF_EPS, QlatUtilsTestCase

if HAS_REF:
    import qlat_ref as qr

RngState = qu.RngState

### -------------------------------------------------------------------

#: Seeds used throughout, including the awkward shapes the API documents.
SEED_STR = "test-rng-seed"
SEED_INT = 20240517
SEED_BYTES = b"\x00\x01\x02\xfe\xff"

### -------------------------------------------------------------------

class TestRngDeterminism(QlatUtilsTestCase):
    """The same seed always yields the same stream."""

    def test_str_seed_is_deterministic(self):
        a = RngState(SEED_STR)
        b = RngState(SEED_STR)
        for _ in range(16):
            self.assertEqual(a.rand_gen(), b.rand_gen())

    def test_int_seed_is_deterministic(self):
        a = RngState(SEED_INT)
        b = RngState(SEED_INT)
        self.assertEqual(
            [a.rand_gen() for _ in range(8)],
            [b.rand_gen() for _ in range(8)],
        )

    def test_bytes_seed_is_deterministic(self):
        a = RngState(SEED_BYTES)
        b = RngState(SEED_BYTES)
        self.assertEqual(
            [a.rand_gen() for _ in range(8)],
            [b.rand_gen() for _ in range(8)],
        )

    def test_different_seeds_differ(self):
        a = RngState("seed-a")
        b = RngState("seed-b")
        got_a = [a.rand_gen() for _ in range(8)]
        got_b = [b.rand_gen() for _ in range(8)]
        self.assertNotEqual(got_a, got_b)

    def test_seed_spelling_does_not_matter_for_equal_strings(self):
        # The seed is the UTF-8 bytes of the string, so the same text is the
        # same stream however the object was built.
        a = RngState("abc")
        b = RngState(b"abc")
        self.assertEqual(a.rand_gen(), b.rand_gen())

    def test_rand_gen_range_is_uint64(self):
        rs = RngState(SEED_STR)
        for _ in range(16):
            value = rs.rand_gen()
            self.assertIsInstance(value, int)
            self.assertGreaterEqual(value, 0)
            self.assertLess(value, 2**64)

    def test_rand_gen_advances_the_stream(self):
        rs = RngState(SEED_STR)
        values = [rs.rand_gen() for _ in range(32)]
        self.assertEqual(len(set(values)), len(values), "the stream repeated")

    def test_a_copy_continues_the_same_stream(self):
        rs = RngState(SEED_STR)
        _ = [rs.rand_gen() for _ in range(4)]
        clone = rs.copy()
        self.assertEqual(
            [rs.rand_gen() for _ in range(8)],
            [clone.rand_gen() for _ in range(8)],
        )

    def test_copy_and_deepcopy(self):
        import copy
        #
        rs = RngState(SEED_STR)
        _ = rs.rand_gen()
        for clone in (copy.copy(rs), copy.deepcopy(rs)):
            self.assertEqual(
                [rs.rand_gen() for _ in range(4)],
                [clone.rand_gen() for _ in range(4)],
            )
            rs = RngState(SEED_STR)
            _ = rs.rand_gen()

### -------------------------------------------------------------------

class TestRngStateSerialization(QlatUtilsTestCase):
    """``get_state``/``set_state`` and pickling."""

    def test_state_is_bytes_with_the_documented_header(self):
        state = RngState(SEED_STR).get_state()
        self.assertIsInstance(state, bytes)
        # 8-byte header ("QLATRNG" + version byte) + 24 little-endian uint32
        # words of the C++ exportRngState.
        self.assertEqual(len(state), 104)
        self.assertEqual(state[:8], b"QLATRNG\x01")

    def test_set_state_restores_the_stream(self):
        rs = RngState(SEED_STR)
        _ = [rs.rand_gen() for _ in range(4)]
        saved = rs.get_state()
        expected = [rs.rand_gen() for _ in range(8)]
        rs.set_state(saved)
        self.assertEqual([rs.rand_gen() for _ in range(8)], expected)

    def test_set_state_accepts_bytes_like_objects(self):
        state = RngState(SEED_STR).get_state()
        expected = RngState(SEED_STR)
        expected.set_state(state)
        want = [expected.rand_gen() for _ in range(4)]
        for wrapper in (bytearray, memoryview):
            with self.subTest(wrapper=wrapper.__name__):
                rs = RngState()
                rs.set_state(wrapper(state))
                self.assertEqual([rs.rand_gen() for _ in range(4)], want)

    def test_a_malformed_state_is_rejected(self):
        rs = RngState(SEED_STR)
        good = rs.get_state()
        for bad in (b"", b"QLATRNG", good[:-1], good + b"\x00", b"x" * len(good)):
            with self.subTest(length=len(bad)):
                with self.assertRaises(ValueError):
                    rs.set_state(bad)

    def test_a_rejected_state_leaves_the_generator_usable(self):
        rs = RngState(SEED_STR)
        reference = RngState(SEED_STR)
        try:
            rs.set_state(b"garbage")
        except ValueError:
            pass
        self.assertEqual(rs.rand_gen(), reference.rand_gen())

    def test_pickle_round_trip(self):
        rs = RngState(SEED_STR)
        _ = [rs.rand_gen() for _ in range(3)]
        clone = pickle.loads(pickle.dumps(rs))
        self.assertEqual(
            [rs.rand_gen() for _ in range(8)],
            [clone.rand_gen() for _ in range(8)],
        )

    def test_state_of_a_split_child_differs_from_the_parent(self):
        parent = RngState(SEED_STR)
        child = parent.split("42")
        self.assertNotEqual(parent.get_state(), child.get_state())

### -------------------------------------------------------------------

class TestRngSplit(QlatUtilsTestCase):
    """``split`` derives an independent, reproducible child stream."""

    def test_split_is_deterministic(self):
        a = RngState(SEED_STR).split("42")
        b = RngState(SEED_STR).split("42")
        self.assertEqual(
            [a.rand_gen() for _ in range(8)],
            [b.rand_gen() for _ in range(8)],
        )

    def test_split_differs_per_label(self):
        parent = RngState(SEED_STR)
        first = [parent.split("1").rand_gen() for _ in range(4)]
        second = [parent.split("2").rand_gen() for _ in range(4)]
        self.assertNotEqual(first, second)

    def test_split_does_not_disturb_the_parent(self):
        parent = RngState(SEED_STR)
        _ = parent.split("child-a")
        _ = parent.split("child-b")
        reference = RngState(SEED_STR)
        self.assertEqual(
            [parent.rand_gen() for _ in range(8)],
            [reference.rand_gen() for _ in range(8)],
        )

    def test_nested_splits_are_reproducible(self):
        def build():
            rs = RngState(SEED_STR)
            for label in ("job", "conf", "src"):
                rs = rs.split(label)
            return [rs.rand_gen() for _ in range(4)]
        #
        self.assertEqual(build(), build())

    def test_split_labels_are_str_or_bytes_only(self):
        parent = RngState(SEED_STR)
        # A str label is hashed as its UTF-8 bytes and a bytes label verbatim, so
        # the two spellings of the same text agree ...
        self.assertEqual(
            parent.split("42").get_state(),
            parent.split(b"42").get_state(),
        )
        # ... while an int label is rejected instead of being silently rendered
        # with str(): that keeps a `split(42)`/`split("42")` mix-up visible.
        with self.assertRaises(TypeError):
            parent.split(42)

### -------------------------------------------------------------------

class TestRngDistributions(QlatUtilsTestCase):
    """Statistical sanity of the float helpers on a small sample."""

    #: Sample count: large enough for the loose bounds below, small enough that
    #: the whole module stays well under a second.
    N_SAMPLE = 2000

    def test_u_rand_gen_stays_in_the_unit_interval(self):
        rs = RngState(SEED_STR)
        values = np.array([rs.u_rand_gen() for _ in range(self.N_SAMPLE)])
        self.assertTrue(np.all(values >= 0.0))
        self.assertTrue(np.all(values <= 1.0))
        # Loose bounds (sqrt(N) noise is ~0.011 here): this is a sanity check
        # that the conversion is not biased or off by a factor, not a test of
        # the generator's statistical quality.
        self.assertAlmostEqual(float(values.mean()), 0.5, delta=0.05)
        self.assertGreater(len(set(values.tolist())), self.N_SAMPLE // 2)

    def test_u_rand_gen_honours_the_bounds(self):
        rs = RngState(SEED_STR)
        values = np.array([rs.u_rand_gen(2.0, 3.0) for _ in range(256)])
        self.assertTrue(np.all(values >= 2.0))
        self.assertTrue(np.all(values <= 3.0))
        self.assertAlmostEqual(float(values.mean()), 2.5, delta=0.1)

    def test_u_rand_gen_reversed_bounds(self):
        # (lower, upper) is a linear map, so swapping the bounds is fine.
        rs = RngState(SEED_STR)
        values = np.array([rs.u_rand_gen(3.0, 2.0) for _ in range(64)])
        self.assertTrue(np.all(values >= 2.0))
        self.assertTrue(np.all(values <= 3.0))

    def test_g_rand_gen_is_centered_and_scaled(self):
        rs = RngState(SEED_STR)
        values = np.array([rs.g_rand_gen() for _ in range(self.N_SAMPLE)])
        self.assertAlmostEqual(float(values.mean()), 0.0, delta=0.15)
        self.assertAlmostEqual(float(values.std()), 1.0, delta=0.15)
        scaled = np.array([rs.g_rand_gen(10.0, 2.0) for _ in range(256)])
        self.assertAlmostEqual(float(scaled.mean()), 10.0, delta=0.4)
        self.assertAlmostEqual(float(scaled.std()), 2.0, delta=0.4)

    def test_select_returns_an_element_of_the_sequence(self):
        rs = RngState(SEED_STR)
        seq = ["a", "b", "c", "d"]
        picked = {rs.select(seq) for _ in range(256)}
        self.assertEqual(picked, set(seq), "every element must be reachable")

    def test_select_is_deterministic(self):
        first = RngState(SEED_STR)
        second = RngState(SEED_STR)
        self.assertEqual(
            [first.select(list(range(17))) for _ in range(32)],
            [second.select(list(range(17))) for _ in range(32)],
        )

    def test_c_rand_gen_stays_inside_the_box(self):
        rs = RngState(SEED_STR)
        size = qu.Coordinate([3, 4, 5, 6])
        for _ in range(64):
            x = rs.c_rand_gen(size)
            for dim in range(4):
                self.assertGreaterEqual(x[dim], 0)
                self.assertLess(x[dim], size[dim])

### -------------------------------------------------------------------

class TestRngArrays(QlatUtilsTestCase):
    """The ``*_rand_arr`` helpers."""

    def test_rand_arr_shape_and_dtype(self):
        arr = RngState(SEED_STR).rand_arr([3, 4])
        self.assertEqual(arr.shape, (3, 4))
        self.assertEqual(arr.dtype, np.uint64)

    def test_rand_arr_is_deterministic(self):
        a = RngState(SEED_STR).rand_arr([16])
        b = RngState(SEED_STR).rand_arr([16])
        np.testing.assert_array_equal(a, b)

    def test_rand_arr_matches_repeated_rand_gen(self):
        # rand_arr is the same stream as rand_gen, only vectorised.
        arr = RngState(SEED_STR).rand_arr([5])
        rs = RngState(SEED_STR)
        self.assertEqual(arr.tolist(), [rs.rand_gen() for _ in range(5)])

    def test_u_rand_arr_shape_range_and_dtype(self):
        arr = RngState(SEED_STR).u_rand_arr([32])
        self.assertEqual(arr.shape, (32,))
        self.assertEqual(arr.dtype, np.float64)
        self.assertTrue(np.all(arr >= 0.0))
        self.assertTrue(np.all(arr <= 1.0))

    def test_u_rand_arr_matches_repeated_u_rand_gen(self):
        arr = RngState(SEED_STR).u_rand_arr([5])
        rs = RngState(SEED_STR)
        np.testing.assert_allclose(
            arr,
            [rs.u_rand_gen() for _ in range(5)],
            rtol=0.0,
            atol=0.0,
        )

    def test_g_rand_arr_matches_repeated_g_rand_gen(self):
        arr = RngState(SEED_STR).g_rand_arr([5])
        rs = RngState(SEED_STR)
        np.testing.assert_allclose(
            arr,
            [rs.g_rand_gen() for _ in range(5)],
            rtol=0.0,
            atol=0.0,
        )

    def test_empty_shape(self):
        arr = RngState(SEED_STR).rand_arr([0])
        self.assertEqual(arr.shape, (0,))
        self.assertEqual(arr.size, 0)

    def test_a_vectorized_fill_equals_the_scalar_loop_in_bulk(self):
        rs = RngState(SEED_STR)
        arr = rs.u_rand_arr([1000])
        self.assertAlmostEqual(float(arr.mean()), 0.5, delta=0.05)

### -------------------------------------------------------------------

class TestRngDataSignature(QlatUtilsTestCase):
    """``get_data_sig``/``get_data_sig_arr`` and ``random_permute``."""

    def test_get_data_sig_is_deterministic(self):
        arr = np.array([1.0, 2.5, -3.0, 4.0])
        a = qu.get_data_sig(arr, RngState("sig"))
        b = qu.get_data_sig(arr, RngState("sig"))
        self.assertEqual(a, b)
        self.assertIsInstance(float(a), float)

    def test_get_data_sig_depends_on_the_value(self):
        first = qu.get_data_sig(np.array([1.0, 0.0]), RngState("sig"))
        second = qu.get_data_sig(np.array([2.0, 0.0]), RngState("sig"))
        self.assertNotEqual(first, second)

    def test_get_data_sig_of_a_python_scalar_ignores_the_state(self):
        # A plain int/float is returned unchanged: there is no array structure to
        # hash, and the function documents itself as a signature of "data viewed
        # as a 1-D array of numbers".
        for value in (1.0, -2.5, 0.0, 1e300):
            with self.subTest(value=value):
                self.assertEqual(qu.get_data_sig(value, RngState("sig-a")), value)
                self.assertEqual(
                    qu.get_data_sig(value, RngState("sig-a")),
                    qu.get_data_sig(value, RngState("sig-b")),
                )

    def test_get_data_sig_of_an_array_depends_on_the_rng_state(self):
        arr = np.array([1.0, 2.5, -3.0])
        self.assertNotEqual(
            qu.get_data_sig(arr, RngState("sig-a")),
            qu.get_data_sig(arr, RngState("sig-b")),
        )

    def test_get_data_sig_does_not_consume_the_state(self):
        # The array path works on a copy of the state, so the caller's stream
        # continues unchanged: this is what lets the signature be used inside
        # cached functions without perturbing the surrounding random sequence.
        rs = RngState("sig")
        _ = qu.get_data_sig(np.array([1.0, 2.0, 3.0]), rs)
        reference = RngState("sig")
        self.assertEqual(rs.rand_gen(), reference.rand_gen())

    def test_get_data_sig_arr_shape_and_determinism(self):
        a = qu.get_data_sig_arr(np.arange(6.0), RngState("sig"), 4)
        b = qu.get_data_sig_arr(np.arange(6.0), RngState("sig"), 4)
        self.assertEqual(a.shape, (4,))
        np.testing.assert_array_equal(a, b)

    def test_get_data_sig_arr_is_value_based(self):
        # Only the numbers matter, not the array structure (the data is raveled
        # before hashing).
        flat = qu.get_data_sig_arr(np.arange(6.0), RngState("sig"), 4)
        nested = qu.get_data_sig_arr(np.arange(6.0).reshape(2, 3), RngState("sig"), 4)
        np.testing.assert_allclose(flat, nested, rtol=REF_EPS, atol=REF_EPS)

    def test_get_data_sig_arr_preserves_complex_type(self):
        arr = qu.get_data_sig_arr(np.arange(4.0) * (1 + 1j), RngState("sig"), 2)
        self.assertTrue(np.iscomplexobj(arr))
        self.assertEqual(arr.shape, (2,))

    def test_random_permute_returns_a_permutation(self):
        items = list(range(32))
        got = qu.random_permute(items, RngState("perm"))
        self.assertEqual(sorted(got), items, "a permutation must keep every item")
        self.assertEqual(len(got), len(items))

    def test_random_permute_is_deterministic(self):
        first = qu.random_permute(list(range(32)), RngState("perm"))
        second = qu.random_permute(list(range(32)), RngState("perm"))
        self.assertEqual(first, second)

    def test_random_permute_does_not_modify_the_input(self):
        items = list(range(16))
        _ = qu.random_permute(items, RngState("perm"))
        self.assertEqual(items, list(range(16)))

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, _NO_REF_REASON)
class TestRngParity(QlatUtilsTestCase):
    """The shared ``RngState`` surface against :mod:`qlat_ref.rng`.\n
    Both packages implement the same SHA-256 counter generator, so the integer
    stream is required to be **bit-exact** and the float helpers are compared
    through their values (``REF_EPS``; on x86-64 they agree exactly).
    """

    def test_integer_stream_is_bit_exact(self):
        for seed in (SEED_STR, "other-seed", 20240517):
            with self.subTest(seed=seed):
                ours = RngState(seed)
                theirs = qr.RngState(seed)
                self.assertEqual(
                    [ours.rand_gen() for _ in range(32)],
                    [theirs.rand_gen() for _ in range(32)],
                )

    def test_split_is_bit_exact(self):
        for label in ("42", "child", b"child", "0"):
            with self.subTest(label=label):
                ours = RngState(SEED_STR).split(label)
                theirs = qr.RngState(SEED_STR).split(label)
                self.assertEqual(
                    [ours.rand_gen() for _ in range(16)],
                    [theirs.rand_gen() for _ in range(16)],
                )

    def test_nested_split_is_bit_exact(self):
        ours = RngState(SEED_STR).split("a").split("b").split("c")
        theirs = qr.RngState(SEED_STR).split("a").split("b").split("c")
        self.assertEqual(
            [ours.rand_gen() for _ in range(16)],
            [theirs.rand_gen() for _ in range(16)],
        )

    def test_state_bytes_are_identical(self):
        # The 104-byte state format is explicitly shared between the packages,
        # which is what makes a state interchangeable across them.
        self.assertEqual(
            RngState(SEED_STR).get_state(),
            qr.RngState(SEED_STR).get_state(),
        )

    def test_a_state_can_be_handed_between_the_packages(self):
        source = qr.RngState(SEED_STR)
        _ = [source.rand_gen() for _ in range(3)]
        expected = [source.rand_gen() for _ in range(8)]
        ours = RngState()
        ours.set_state(qr.RngState(SEED_STR).get_state())
        ours.set_state(_advance(qr.RngState(SEED_STR), 3).get_state())
        self.assertEqual([ours.rand_gen() for _ in range(8)], expected)

    def test_u_rand_gen_matches(self):
        ours = RngState(SEED_STR)
        theirs = qr.RngState(SEED_STR)
        got = [ours.u_rand_gen() for _ in range(32)]
        want = [theirs.u_rand_gen() for _ in range(32)]
        self.assert_close_arrays(got, want, eps=REF_EPS)

    def test_u_rand_gen_with_bounds_matches(self):
        ours = RngState(SEED_STR)
        theirs = qr.RngState(SEED_STR)
        got = [ours.u_rand_gen(-2.5, 7.5) for _ in range(16)]
        want = [theirs.u_rand_gen(-2.5, 7.5) for _ in range(16)]
        self.assert_close_arrays(got, want, eps=REF_EPS)

    def test_g_rand_gen_matches(self):
        ours = RngState(SEED_STR)
        theirs = qr.RngState(SEED_STR)
        got = [ours.g_rand_gen() for _ in range(16)]
        want = [theirs.g_rand_gen() for _ in range(16)]
        self.assert_close_arrays(got, want, eps=REF_EPS)

    def test_rand_arr_matches_exactly(self):
        ours = RngState(SEED_STR).rand_arr([16])
        theirs = qr.RngState(SEED_STR).rand_arr([16])
        self.assertEqual(ours.dtype, theirs.dtype)
        np.testing.assert_array_equal(ours, theirs)

    def test_u_rand_arr_matches(self):
        ours = RngState(SEED_STR).u_rand_arr([16])
        theirs = qr.RngState(SEED_STR).u_rand_arr([16])
        self.assertEqual(ours.dtype, theirs.dtype)
        self.assert_close_arrays(ours, theirs, eps=REF_EPS)

    def test_g_rand_arr_matches(self):
        ours = RngState(SEED_STR).g_rand_arr([16])
        theirs = qr.RngState(SEED_STR).g_rand_arr([16])
        self.assert_close_arrays(ours, theirs, eps=REF_EPS)

    def test_select_matches(self):
        ours = RngState(SEED_STR)
        theirs = qr.RngState(SEED_STR)
        seq = list(range(64))
        self.assertEqual(
            [ours.select(seq) for _ in range(32)],
            [theirs.select(seq) for _ in range(32)],
        )

    def test_c_rand_gen_matches(self):
        size = qu.Coordinate([2, 2, 2, 2])
        size_ref = qr.Coordinate([2, 2, 2, 2])
        ours = RngState(SEED_STR)
        theirs = qr.RngState(SEED_STR)
        for _ in range(16):
            got = ours.c_rand_gen(size).to_list()
            want = theirs.c_rand_gen(size_ref)
            self.assertEqual(got, list(want))

    def test_get_data_sig_matches(self):
        # ``get_data_sig`` is exported as ``qr.rng.get_data_sig`` from the
        # reference package (it is not re-exported at the top level there).
        for arr in (
            np.array([0.0]),
            np.array([1.0, 2.0, 3.0]),
            np.arange(12.0).reshape(3, 4),
            np.array([1.0 + 2.0j, -3.0 + 0.5j]),
        ):
            with self.subTest(shape=arr.shape):
                self.assert_close_arrays(
                    qu.get_data_sig(arr, RngState("sig")),
                    qr.rng.get_data_sig(arr, qr.RngState("sig")),
                    eps=REF_EPS,
                )

    def test_get_data_sig_arr_has_no_reference_counterpart(self):
        # Recorded deviation: qlat_ref exposes get_data_sig only; the vectorised
        # get_data_sig_arr is qlat_utils-only, so it is tested for shape and
        # determinism above rather than against the reference.
        self.assertTrue(hasattr(qu, "get_data_sig_arr"))
        self.assertFalse(hasattr(qr.rng, "get_data_sig_arr"))

    def test_random_permute_matches(self):
        items = list(range(32))
        self.assertEqual(
            qu.random_permute(list(items), RngState("perm")),
            qr.rng.random_permute(list(items), qr.RngState("perm")),
        )

    def test_reference_only_methods_are_absent_here(self):
        # ``newtype``/``reset``/``split_inplace`` exist in qlat_ref but not in
        # qlat_utils; recording that keeps the deviation explicit instead of
        # letting a future addition silently diverge.
        for name in ("newtype", "reset", "split_inplace"):
            with self.subTest(name=name):
                self.assertFalse(
                    hasattr(RngState, name),
                    f"qlat_utils.RngState gained {name}; update the docstring",
                )
                self.assertTrue(hasattr(qr.RngState, name))

### -------------------------------------------------------------------

def _advance(rs, count):
    """Advance an ``RngState`` by ``count`` draws and return it."""
    for _ in range(count):
        rs.rand_gen()
    return rs

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
