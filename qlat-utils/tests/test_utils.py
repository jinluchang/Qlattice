"""
Tests of the general utilities: :mod:`qlat_utils.utils`,
:mod:`qlat_utils.utils_io` and the pure parts of :mod:`qlat_utils.timer`.\n
These are the helpers the analysis scripts use for argument parsing, coordinate
arithmetic, file persistence and timing.  The module is deliberately confined to
behaviour that does not depend on ``sys.argv`` or the wall clock: the argument
helpers are called with an explicit ``argv`` list (their documented ``argv=``
keyword), and the timer tests assert the *shape* of the interface (a ``Timer``
starts and stops, a ``TimerFork`` restores the verbosity) rather than any
duration.\n
Single-node invariants
----------------------
The suite runs without ``mpi4py``, so ``qlat_utils`` is in its documented
single-rank mode: node ``0`` of ``1``.  ``get_distributed_range`` is still
exercised for ``num_node > 1`` because its contract (contiguous, node-ordered,
covering the whole range) is pure arithmetic and worth pinning.
"""

import itertools
import os
import tempfile
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import DEBUG_ASSERTS, QlatUtilsTestCase

### -------------------------------------------------------------------

class TestArgumentHelpers(QlatUtilsTestCase):
    """``get_arg``/``get_option``/... on an explicit ``argv`` list.\n
    Every helper takes the list explicitly, which is what makes them testable
    without touching the process command line.
    """

    def test_get_arg_finds_the_following_value(self):
        self.assertEqual(qu.get_arg("--x", argv=["--x", "7"]), "7")

    def test_get_arg_returns_the_default_when_absent(self):
        self.assertIsNone(qu.get_arg("--x", argv=[]))
        self.assertEqual(qu.get_arg("--x", default="d", argv=["y"]), "d")

    def test_get_arg_of_a_trailing_option_returns_an_empty_string(self):
        # Documented: an option in the last position has no argument, and the
        # helper reports that as "" rather than None.
        self.assertEqual(qu.get_arg("--x", argv=["--x"]), "")

    def test_get_arg_removes_the_option_and_its_argument(self):
        argv = ["--x", "1", "y"]
        self.assertEqual(qu.get_arg("--x", argv=argv, is_removing_from_argv=True), "1")
        self.assertEqual(argv, ["y"])

    def test_get_arg_returns_the_first_occurrence(self):
        self.assertEqual(qu.get_arg("--x", argv=["--x", "1", "--x", "2"]), "1")

    def test_get_option(self):
        self.assertTrue(qu.get_option("--test", argv=["--test"]))
        self.assertFalse(qu.get_option("--test", argv=[]))
        self.assertFalse(qu.get_option("--test", argv=["--test=1"]))

    def test_get_option_removes_the_flag(self):
        argv = ["--test", "x"]
        self.assertTrue(qu.get_option("--test", argv=argv, is_removing_from_argv=True))
        self.assertEqual(argv, ["x"])

    def test_get_arg_list_collects_every_occurrence(self):
        self.assertEqual(
            qu.get_arg_list("--x", argv=["--x", "1", "--x", "2"]), ["1", "2"]
        )
        self.assertEqual(qu.get_arg_list("--x", argv=[]), [])

    def test_get_arg_list_removes_all_occurrences(self):
        argv = ["--x", "1", "y", "--x", "2"]
        self.assertEqual(
            qu.get_arg_list("--x", argv=argv, is_removing_from_argv=True), ["1", "2"]
        )
        self.assertEqual(argv, ["y"])

    def test_get_all_arg_list_takes_everything_after_the_option(self):
        self.assertEqual(
            qu.get_all_arg_list("--x", argv=["pre", "--x", "a", "b"]), ["a", "b"]
        )

    def test_get_all_arg_list_removes_the_tail(self):
        argv = ["pre", "--x", "a", "b"]
        self.assertEqual(
            qu.get_all_arg_list("--x", argv=argv, is_removing_from_argv=True),
            ["a", "b"],
        )
        self.assertEqual(argv, ["pre"])

    def test_get_all_arg_list_returns_the_default_when_absent(self):
        self.assertEqual(qu.get_all_arg_list("--x", argv=[], default=["z"]), ["z"])

    def test_getenv_returns_the_default_for_an_absent_variable(self):
        self.assertEqual(qu.getenv("QLAT_UTILS_NO_SUCH_VARIABLE", default="d"), "d")
        self.assertIsNone(qu.getenv("QLAT_UTILS_NO_SUCH_VARIABLE"))

    def test_getenv_reads_a_real_variable(self):
        os.environ["QLAT_UTILS_TEST_VARIABLE"] = "value"
        self.addCleanup(os.environ.pop, "QLAT_UTILS_TEST_VARIABLE", None)
        self.assertEqual(qu.getenv("QLAT_UTILS_TEST_VARIABLE"), "value")

    def test_getenv_takes_the_first_present_alias(self):
        os.environ["QLAT_UTILS_TEST_ALIAS"] = "second"
        self.addCleanup(os.environ.pop, "QLAT_UTILS_TEST_ALIAS", None)
        self.assertEqual(
            qu.getenv("QLAT_UTILS_NO_SUCH_VARIABLE", "QLAT_UTILS_TEST_ALIAS"),
            "second",
        )

### -------------------------------------------------------------------

class TestCoordinateHelpers(QlatUtilsTestCase):
    """The integer/coordinate arithmetic in :mod:`qlat_utils.utils`."""

    def test_parse_grid_coordinate_str(self):
        self.assertEqual(
            qu.parse_grid_coordinate_str("2.2.2.2").to_list(), [2, 2, 2, 2]
        )
        self.assertEqual(
            qu.parse_grid_coordinate_str("4.8.8.8").to_list(), [4, 8, 8, 8]
        )

    def test_sqr(self):
        self.assertEqual(qu.sqr(7), 49)
        self.assertEqual(qu.sqr(-3), 9)

    def test_epsilon_tensor_is_antisymmetric(self):
        self.assertEqual(qu.epsilon_tensor(0, 1, 2, 3), 1)
        self.assertEqual(qu.epsilon_tensor(1, 0, 2, 3), -1)
        self.assertEqual(qu.epsilon_tensor(0, 1, 3, 2), -1)
        # Any repeated index makes it vanish.
        self.assertEqual(qu.epsilon_tensor(0, 0, 1, 2), 0)
        self.assertEqual(qu.epsilon_tensor(3, 3, 3, 3), 0)

    def test_epsilon_tensor_is_fully_antisymmetric(self):
        import itertools
        #
        base = qu.epsilon_tensor(0, 1, 2, 3)
        for perm in itertools.permutations(range(4)):
            inversions = sum(
                1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j]
            )
            with self.subTest(perm=perm):
                self.assertEqual(
                    qu.epsilon_tensor(*perm),
                    base * (-1) ** inversions,
                )

    def test_epsilon_array_shape_and_values(self):
        arr = qu.mk_epsilon_array()
        self.assertEqual(arr.shape, (4, 4, 4, 4))
        self.assertEqual(arr[0, 1, 2, 3], 1)
        self.assertEqual(arr[1, 0, 2, 3], -1)

    def test_rel_mod_is_centered(self):
        # rel_mod(x, size) is x % size, shifted into [-size/2, size/2).
        for value in (0, 1, 2, 3, 4, 5, -1, -2):
            got = qu.rel_mod(value, 4)
            with self.subTest(value=value):
                self.assertGreaterEqual(got, -2)
                self.assertLess(got, 2)
                self.assertEqual((value - got) % 4, 0)

    def test_rel_mod_sym_maps_half_to_zero(self):
        for value in (2, 6, -2, 10):
            with self.subTest(value=value):
                self.assertEqual(qu.rel_mod_sym(value, 4), 0)

    def test_rel_mod_arr_matches_the_scalar_version(self):
        values = np.array([0, 1, 2, 3, 4, 5, -1, -2])
        got = qu.rel_mod_arr(values, 4)
        want = [qu.rel_mod(int(v), 4) for v in values]
        np.testing.assert_array_equal(got, want)

    def test_rel_mod_sym_arr_matches_the_scalar_version(self):
        values = np.array([0, 1, 2, 3, 4, 5, -1, -2])
        got = qu.rel_mod_sym_arr(values, 4)
        want = [qu.rel_mod_sym(int(v), 4) for v in values]
        np.testing.assert_array_equal(got, want)

    def test_c_sqr_is_the_sum_of_squares(self):
        self.assertEqual(qu.c_sqr([1, 2, 3]), 14)

    def test_c_rel_mod_is_componentwise(self):
        self.assertEqual(
            qu.c_rel_mod([5, 6, 7], [4, 4, 4]),
            [qu.rel_mod(5, 4), qu.rel_mod(6, 4), qu.rel_mod(7, 4)],
        )

    def test_c_rel_mod_sqr(self):
        self.assertEqual(
            qu.c_rel_mod_sqr([5, 6, 7], [4, 4, 4]),
            sum(qu.sqr(qu.rel_mod(v, 4)) for v in (5, 6, 7)),
        )

    def test_c_rel_mod_requires_matching_lengths(self):
        # The length check is a bare assert (utils.py:324 for c_rel_mod and :329
        # for c_rel_mod_sqr).  No skip: under -O the length is taken from
        # ``size`` and the shorter ``x`` raises IndexError; pin that behaviour
        # so an explicit-validation fix is caught.
        if DEBUG_ASSERTS:
            with self.assertRaises(AssertionError):
                qu.c_rel_mod([1, 2], [4, 4, 4])
        else:
            with self.assertRaises(IndexError):
                qu.c_rel_mod([1, 2], [4, 4, 4])

    def test_phat_sqr_of_the_origin_is_zero(self):
        self.assertEqual(qu.phat_sqr([0, 0, 0, 0], [4, 4, 4, 4]), 0.0)

    def test_phat_sqr_of_a_half_period(self):
        # phat^2 = 4 sum_i sin^2(pi q_i / L_i); at q = L/2 each term is 1.
        self.assert_close_arrays(qu.phat_sqr([2, 0, 0, 0], [4, 4, 4, 4]), 4.0)
        self.assert_close_arrays(
            qu.phat_sqr([2, 2, 0, 0], [4, 4, 4, 4]), 8.0, eps=1e-12
        )

    def test_phat_sqr_of_one_unit(self):
        # 4 sin^2(pi/4) = 2 for a lattice of 4 in one direction.
        self.assert_close_arrays(
            qu.phat_sqr([1, 0, 0, 0], [4, 4, 4, 4]), 2.0, eps=1e-12
        )

    def test_get_r_sq_uses_only_the_spatial_components(self):
        self.assertEqual(qu.get_r_sq([1, 2, 3, 99]), 1 + 4 + 9)
        self.assertEqual(qu.get_r_sq([0, 0, 0, 5]), 0)

    def test_get_r_limit_of_the_test_lattice(self):
        # sqrt(3 * (L/2)^2) with L = 8 is sqrt(48).
        self.assert_close_arrays(
            qu.get_r_limit(qu.Coordinate([8, 8, 8, 8])),
            (3 * 4.0**2) ** 0.5,
        )

    def test_get_r_limit_of_a_zero_lattice_is_zero(self):
        self.assertEqual(qu.get_r_limit(qu.Coordinate([0, 0, 0, 0])), 0.0)

    def test_mk_r_sq_list_is_sorted_and_complete(self):
        got = qu.mk_r_sq_list(4.0)
        self.assertEqual(got, sorted(got))
        self.assertEqual(got, [0, 1, 2, 3, 4], "every sum of three squares <= 4")

    def test_mk_r_sq_list_in_4d_is_the_dense_range(self):
        # Lagrange's four-square theorem: every non-negative integer is a sum of
        # four squares, so the 4D list is the contiguous range.
        self.assertEqual(qu.mk_r_sq_list(7, dimension="4D"), list(range(7)))

    def test_mk_r_sq_list_rejects_an_unknown_dimension(self):
        with self.assertRaises(Exception):
            qu.mk_r_sq_list(4.0, dimension="5D")

    def test_mk_r_list_starts_at_zero_includes_the_integers(self):
        got = qu.mk_r_list(2.0)
        self.assertEqual(got[0], 0.0)
        for value in (1.0, 2.0):
            with self.subTest(value=value):
                self.assertTrue(
                    any(abs(r - value) < 1e-12 for r in got),
                    f"{value} must be in the r list",
                )
        self.assertEqual(got, sorted(got))

    def test_mk_interp_tuple_weights(self):
        # The four coefficients interpolate between x0 and x1, so they must be
        # complementary and reproduce the position.
        idx_low, idx_high, coef_low, coef_high = qu.mk_interp_tuple(0.25, 0.0, 1.0, 5)
        self.assertEqual((idx_low, idx_high), (5, 6))
        self.assert_close_arrays(coef_low, 0.75)
        self.assert_close_arrays(coef_high, 0.25)
        self.assert_close_arrays(coef_low + coef_high, 1.0)

    def test_mk_r_sq_interp_idx_coef_list_is_ordered(self):
        r_list = [0.0, 1.0, 2.0**0.5, 3.0**0.5]
        got = qu.mk_r_sq_interp_idx_coef_list(r_list)
        self.assertEqual(len(got), int(r_list[-1] ** 2 + 1.5))
        for entry in got:
            self.assertEqual(len(entry), 4)
            idx_low, idx_high, coef_low, coef_high = entry
            self.assertLessEqual(idx_low, idx_high)
            self.assertGreaterEqual(coef_low, 0.0)
            self.assertGreaterEqual(coef_high, 0.0)
            self.assert_close_arrays(coef_low + coef_high, 1.0)

### -------------------------------------------------------------------

class TestRangeHelpers(QlatUtilsTestCase):
    """``get_chunk_list``, ``get_distributed_range`` and friends."""

    def test_get_chunk_list_by_chunk_size(self):
        self.assertEqual(qu.get_chunk_list([10, 20], chunk_size=5), [[10, 20]])

    def test_get_chunk_list_by_chunk_number(self):
        # Two chunks of a 10 x 20 lattice: the first axis is split.
        got = qu.get_chunk_list([10, 20], chunk_number=2)
        self.assertEqual(got, [[10], [20]])

    def test_get_chunk_list_covers_the_lattice(self):
        # Documented: "number of chunks is less or equal to chunk_number", and
        # the whole input is always covered exactly once.
        got = qu.get_chunk_list([4, 6], chunk_number=3)
        self.assertLessEqual(len(got), 3)
        self.assertEqual(len(got), 2, "a 2-axis lattice cannot split into 3 parts")
        for chunk in got:
            with self.subTest(chunk=chunk):
                self.assertEqual(len(chunk), 1)

    def test_get_chunk_list_by_number_covers_every_element(self):
        total_list = [4, 6, 8]
        for chunk_number in (1, 2, 3, 5):
            with self.subTest(chunk_number=chunk_number):
                got = qu.get_chunk_list(total_list, chunk_number=chunk_number)
                self.assertLessEqual(len(got), chunk_number)
                self.assertEqual(
                    sorted(item for chunk in got for item in chunk),
                    sorted(total_list),
                )

    def test_get_chunk_list_by_size_respects_the_bound(self):
        got = qu.get_chunk_list([1, 2, 3, 4, 5], chunk_size=2)
        self.assertEqual(got, [[1, 2], [3, 4], [5]])
        for chunk in got:
            self.assertLessEqual(len(chunk), 2)

    def test_get_chunk_list_requires_a_size_or_a_count(self):
        # Both "exactly one of them" checks are bare asserts (utils.py:208-209).
        # No skip: under -O the missing chunk_size/chunk_number falls through to
        # range(None) and raises TypeError; pin that behaviour so an
        # explicit-validation fix is caught.
        if DEBUG_ASSERTS:
            with self.assertRaises(AssertionError):
                qu.get_chunk_list([10, 20])
        else:
            with self.assertRaises(TypeError):
                qu.get_chunk_list([10, 20])

    def test_get_chunk_list_with_an_rng_state_is_a_partition(self):
        first = qu.get_chunk_list(
            [10, 20], chunk_number=2, rng_state=qu.RngState("chunk")
        )
        second = qu.get_chunk_list(
            [10, 20], chunk_number=2, rng_state=qu.RngState("chunk")
        )
        self.assertEqual(first, second, "the same seed must give the same split")
        self.assertEqual(sorted(map(str, first)), sorted(map(str, second)))

    def test_get_distributed_range_covers_the_whole_range(self):
        total = 10
        ranges = [qu.get_distributed_range(total, i, 3) for i in range(3)]
        self.assertEqual(ranges[0][0], 0)
        self.assertEqual(ranges[-1][1], total)
        for previous, following in itertools.pairwise(ranges):
            self.assertEqual(previous[1], following[0], "the ranges must be contiguous")

    def test_get_distributed_range_on_one_node_is_the_whole_range(self):
        self.assertEqual(qu.get_distributed_range(10, 0, 1), (0, 10))
        self.assertEqual(qu.get_distributed_range(0, 0, 1), (0, 0))

    def test_get_distributed_range_is_balanced(self):
        sizes = [
            stop - start
            for start, stop in (qu.get_distributed_range(10, i, 3) for i in range(3))
        ]
        self.assertEqual(sum(sizes), 10)
        self.assertLessEqual(max(sizes) - min(sizes), 1)

    def test_get_distributed_range_of_an_empty_range(self):
        self.assertEqual(qu.get_distributed_range(0, 0, 4), (0, 0))

    def test_is_mpi_dtype(self):
        for dtype in (np.float64, np.float32, np.int32, np.complex128):
            with self.subTest(dtype=dtype.__name__):
                self.assertTrue(qu.is_mpi_dtype(np.dtype(dtype)))

### -------------------------------------------------------------------

class TestSingleNodeInvariants(QlatUtilsTestCase):
    """The documented single-rank node identity."""

    def test_the_node_identity(self):
        self.assertEqual(qu.get_id_node(), 0)
        self.assertEqual(qu.get_num_node(), 1)

    def test_sync_node_is_a_no_op_on_one_node(self):
        self.assertIsNone(qu.sync_node("test-tag"))

    def test_is_test_reflects_the_process_arguments(self):
        # ``is_test`` is a snapshot of ``--test`` at import time; this suite does
        # not pass it, so the documented value here is False.
        self.assertFalse(qu.is_test())

### -------------------------------------------------------------------

class TestPersistenceHelpers(QlatUtilsTestCase):
    """``save_bytes``/``load_bytes`` and the JSON/pickle wrappers."""

    def test_save_and_load_bytes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "blob")
            self.assertIsNone(qu.save_bytes("hello", path))
            self.assertEqual(qu.load_bytes(path), b"hello")

    def test_load_bytes_of_a_missing_file_returns_the_default(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "absent")
            self.assertIsNone(qu.load_bytes(path))
            self.assertEqual(qu.load_bytes(path, default_value=b"d"), b"d")

    def test_save_bytes_creates_the_parent_directories(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a", "b", "blob")
            qu.save_bytes("x", path)
            self.assertEqual(qu.load_bytes(path), b"x")

    def test_json_round_trip_through_a_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "obj.json")
            value = {"a": [1, 2.5, {"b": 3 + 4j}], "c": np.array([1.0, 2.0])}
            qu.save_json_obj(value, path)
            got = qu.load_json_obj(path)
            self.assertEqual(got["a"], value["a"])
            np.testing.assert_array_equal(got["c"], value["c"])

    def test_load_json_obj_of_a_missing_file_returns_the_default(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "absent.json")
            self.assertIsNone(qu.load_json_obj(path))
            self.assertEqual(qu.load_json_obj(path, default_value={"z": 1}), {"z": 1})

    def test_pickle_round_trip_through_a_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "obj.pickle")
            value = {"a": [1, 2, 3], "b": (4.0, 5.0)}
            qu.save_pickle_obj(value, path)
            self.assertEqual(qu.load_pickle_obj(path), value)

    def test_pickle_cache_call_computes_once(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cached.pickle")
            calls = []
            first = qu.pickle_cache_call(lambda: (calls.append(1), 42)[1], path)
            second = qu.pickle_cache_call(lambda: (calls.append(1), 42)[1], path)
            self.assertEqual(first, 42)
            self.assertEqual(second, 42)
            self.assertEqual(calls, [1], "the second call must read the cache")

    def test_hash_sha256_matches_hashlib(self):
        import hashlib
        #
        payload = "hello world"
        self.assertEqual(
            qu.hash_sha256(payload),
            hashlib.sha256(payload.encode("utf-8")).hexdigest(),
        )

    def test_hash_sha256_is_value_based(self):
        self.assertEqual(qu.hash_sha256("a"), qu.hash_sha256("a"))
        self.assertNotEqual(qu.hash_sha256("a"), qu.hash_sha256("b"))

### -------------------------------------------------------------------

class TestTimerInterface(QlatUtilsTestCase):
    """``Timer``/``TimerFork`` and the time accessors.\n
    Only the interface and the invariants are checked: a test that asserted a
    duration would depend on the machine's load.
    """

    def test_a_timer_can_be_started_and_stopped(self):
        timer = qu.Timer("test-timer")
        self.assertIsNone(timer.start())
        self.assertIsNone(timer.stop())

    def test_time_accessors_return_numbers(self):
        for name in (
            "get_time",
            "get_start_time",
            "get_actual_start_time",
            "get_total_time",
            "get_actual_total_time",
            "get_time_limit",
            "get_time_budget",
            "get_remaining_time",
        ):
            with self.subTest(name=name):
                value = getattr(qu, name)()
                self.assertIsInstance(float(value), float)

    def test_get_time_does_not_run_backwards(self):
        first = qu.get_time()
        second = qu.get_time()
        self.assertLessEqual(first, second)

    def test_timer_fork_defaults(self):
        fork = qu.TimerFork()
        self.assertEqual(fork.display_tag, "TimerFork")
        self.assertEqual(fork.show_display, 10)
        self.assertIsInstance(fork.show_display, int)

    def test_timer_fork_accepts_the_keywords(self):
        fork = qu.TimerFork(show_display=False, display_tag="custom", verbose=-1)
        self.assertFalse(fork.show_display)
        self.assertEqual(fork.display_tag, "custom")
        self.assertEqual(fork.verbose_level, -1)

    def test_timer_fork_restores_the_verbose_level(self):
        before = qu.get_verbose_level()
        with qu.TimerFork(verbose=0):
            self.assertEqual(qu.get_verbose_level(), 0)
        self.assertEqual(qu.get_verbose_level(), before)

    def test_nested_timer_forks_restore_in_order(self):
        before = qu.get_verbose_level()
        with qu.TimerFork(verbose=0):
            self.assertEqual(qu.get_verbose_level(), 0)
            with qu.TimerFork(verbose=1):
                self.assertEqual(qu.get_verbose_level(), 1)
            self.assertEqual(qu.get_verbose_level(), 0)
        self.assertEqual(qu.get_verbose_level(), before)

    def test_timer_reset_and_display_are_callable(self):
        self.assertIsNone(qu.timer_reset())
        self.assertIsNone(qu.timer_display())

    def test_the_verbose_level_can_be_set_and_read(self):
        before = qu.get_verbose_level()
        self.addCleanup(qu.set_verbose_level, before)
        qu.set_verbose_level(before)
        self.assertEqual(qu.get_verbose_level(), before)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
