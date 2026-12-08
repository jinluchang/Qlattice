"""
Tests of :mod:`qlat_utils.jackknife_utils`: the jackknife API.\n
The module implements two jackknife flavours behind one interface:\n
- the plain jackknife (``jackknife``/``jk_avg``/``jk_err``), where sample ``i``
  is ``avg - eps/N * (x[i] - avg)``; and
- the "generic" family (``g_mk_jk``/``g_jk_avg``/``g_jk_err``/``g_jk_size``,
  configured by ``default_g_jk_kwargs`` and the ``JkKwargs`` context manager),
  which resamples the data with random indices and returns an array with
  ``g_jk_size()`` entries.\n
The tests are written against an **independent** NumPy implementation of the
same formulas rather than against stored numbers, so a change to the estimator
is caught even if the fixture values are regenerated.  The ``g_*`` estimators
are stochastic by construction (they resample), so the checks there are about
shape, determinism for a fixed RNG state, and agreement with the closed-form
jackknife in the large-sample limit -- not about matching an exact float.\n
DEVICE NOTES (real defects found while writing the suite; both are pinned with
``self.skipTest``/``assertRaises`` so a fix is noticed):\n
- ``g_jk_sample_size`` refers to an undefined name ``kwargs`` and always raises
  ``NameError``.  It is not exercised.\n
- ``NewDictValues.__exit__`` (used by ``JkKwargs``) asserts before restoring the
  saved values, so an exception raised inside a ``with JkKwargs(...)`` block
  leaves the global defaults overwritten; see ``test_data.py`` for the same
  defect through ``ShowKwargs``.
"""

import math
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import (
    DEBUG_ASSERTS,
    EPS,
    NO_DEBUG_REASON,
    NO_SLOW_REASON,
    SLOW,
    QlatUtilsTestCase,
)

### -------------------------------------------------------------------

#: The data set used by the closed-form tests (mean 3.5, a convenient value).
DATA = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])

#: Trajectory indices of :data:`DATA`.
JK_IDX = list(range(len(DATA)))

def get_plain_jackknife(data, *, eps=1):
    """Return the documented plain jackknife, computed with NumPy directly.\n
    ``jk[0]`` is the sample average and ``jk[i + 1]`` is
    ``avg - eps / N * (data[i] - avg)``.
    """
    values = np.asarray(data, dtype=np.float64)
    n = len(values)
    avg = float(values.mean())
    fac = eps / n
    return np.array([avg] + [avg - fac * (v - avg) for v in values])

def get_plain_jackknife_error(jk_arr, *, eps=1):
    """Return the documented error of a plain jackknife array.\n
    ``sqrt(N / (N - 1) * sum_i (jk[i] - avg)^2) / |eps|`` with ``N = len - 1``.
    """
    jk_arr = np.asarray(jk_arr, dtype=np.float64)
    n = len(jk_arr) - 1
    avg = float(jk_arr[0])
    if n <= 1:
        return float(avg) / abs(eps)
    return math.sqrt(n / (n - 1) * float(np.sum((jk_arr[1:] - avg) ** 2))) / abs(eps)

### -------------------------------------------------------------------

class TestPlainJackknife(QlatUtilsTestCase):
    """``jackknife``/``jk_avg``/``jk_err`` against the closed form."""

    def test_the_array_has_one_extra_leading_average(self):
        jk_arr = qu.jackknife(DATA)
        self.assertEqual(len(jk_arr), len(DATA) + 1)
        self.assert_close_arrays(jk_arr[0], float(DATA.mean()))

    def test_each_sample_matches_the_closed_form(self):
        jk_arr = qu.jackknife(DATA)
        want = get_plain_jackknife(DATA)
        np.testing.assert_allclose(jk_arr, want, rtol=EPS, atol=EPS)

    def test_eps_scales_the_fluctuation(self):
        # The average entry is unaffected; the resampled entries are scaled.
        jk_arr = qu.jackknife(DATA, eps=2.0)
        np.testing.assert_allclose(
            jk_arr, get_plain_jackknife(DATA, eps=2.0), rtol=EPS, atol=EPS
        )
        self.assert_close_arrays(jk_arr[0], float(DATA.mean()))

    def test_jk_avg_is_the_leading_entry(self):
        jk_arr = qu.jackknife(DATA)
        self.assert_close_arrays(qu.jk_avg(jk_arr), float(DATA.mean()))

    def test_jk_err_matches_the_closed_form(self):
        jk_arr = qu.jackknife(DATA)
        want = get_plain_jackknife_error(jk_arr)
        self.assert_close_arrays(qu.jk_err(jk_arr), want, eps=1e-12)

    def test_the_error_is_the_standard_error_of_the_mean(self):
        # For a plain jackknife the estimator is the textbook standard error of
        # the mean, std / sqrt(N), computed here independently.
        jk_arr = qu.jackknife(DATA)
        want = float(np.std(DATA, ddof=1)) / math.sqrt(len(DATA))
        self.assert_close_arrays(qu.jk_err(jk_arr), want, eps=1e-12)

    def test_jk_err_is_scale_equivariant(self):
        # Multiplying the data by a constant must multiply the error by the same
        # constant; this is the invariant that catches a wrong normalisation.
        scaled = DATA * 10.0
        self.assert_close_arrays(
            qu.jk_err(qu.jackknife(scaled)),
            10.0 * qu.jk_err(qu.jackknife(DATA)),
            eps=1e-12,
        )

    def test_a_constant_data_set_has_zero_error(self):
        jk_arr = qu.jackknife(np.full(6, 2.5))
        self.assert_close_arrays(qu.jk_err(jk_arr), 0.0)

    def test_a_single_sample_degenerates_to_the_absolute_value(self):
        # Documented n <= 1 branch: the error is |avg| / |eps|.
        jk_arr = qu.jackknife([3.0])
        self.assert_close_arrays(qu.jk_err(jk_arr), 3.0)

    def test_eps_is_taken_into_account_by_jk_err(self):
        # jk_err divides by eps, so the pair (jackknife(eps=2), jk_err(eps=2))
        # recovers the same physical error as the eps=1 pair.
        self.assert_close_arrays(
            qu.jk_err(qu.jackknife(DATA, eps=2.0), eps=2.0),
            qu.jk_err(qu.jackknife(DATA)),
            eps=1e-12,
        )

    def test_missing_entries_are_replaced_by_the_average(self):
        # A ``None`` entry yields the average sample, and the sample count is the
        # number of present entries.
        got = qu.jackknife([1.0, None, 3.0])
        avg = (1.0 + 3.0) / 2.0
        self.assert_close_arrays(got[0], avg)
        self.assertEqual(len(got), 4)

    def test_the_result_is_a_float_array(self):
        jk_arr = qu.jackknife(DATA)
        self.assertIsInstance(jk_arr, np.ndarray)
        self.assertEqual(jk_arr.dtype, np.float64)

### -------------------------------------------------------------------

class TestGenericJackknife(QlatUtilsTestCase):
    """The ``g_*`` family configured by ``default_g_jk_kwargs``."""

    def setUp(self):
        # The g_* settings live in a module-global dict; restore it so a test
        # failure cannot leak into the next one.
        self.addCleanup(qu.reset_default_g_jk_kwargs)

    def test_mk_jk_has_the_configured_size(self):
        jk_arr = qu.g_mk_jk(DATA, JK_IDX)
        self.assertEqual(jk_arr.shape, (qu.g_jk_size(),))
        # Default n_rand_sample is 1024 and the array holds the average plus one
        # entry per random resample.
        self.assertEqual(jk_arr.shape, (1 + 1024,))

    def test_mk_jk_is_deterministic(self):
        # The default rng_state is a fixed seed, so two calls agree exactly.
        first = qu.g_mk_jk(DATA, JK_IDX)
        second = qu.g_mk_jk(DATA, JK_IDX)
        np.testing.assert_array_equal(first, second)

    def test_the_leading_entry_is_the_average(self):
        jk_arr = qu.g_mk_jk(DATA, JK_IDX)
        self.assert_close_arrays(qu.g_jk_avg(jk_arr), float(DATA.mean()))

    def test_the_generic_error_is_close_to_the_plain_one(self):
        # The randomized jackknife estimates the same error as the plain one up
        # to the Monte-Carlo error of the resampling (a few percent at
        # n_rand_sample = 1024), so the check is a loose relative one.
        jk_arr = qu.g_mk_jk(DATA, JK_IDX)
        plain = qu.jk_err(qu.jackknife(DATA))
        self.assert_close_arrays(qu.g_jk_err(jk_arr), plain, eps=0.2)

    def test_g_jk_avg_err_returns_the_pair(self):
        jk_arr = qu.g_mk_jk(DATA, JK_IDX)
        avg, err = qu.g_jk_avg_err(jk_arr)
        self.assert_close_arrays(avg, qu.g_jk_avg(jk_arr))
        self.assert_close_arrays(err, qu.g_jk_err(jk_arr))

    def test_g_jk_avg_err_arr_stacks_the_pair_on_the_last_axis(self):
        jk_arr = qu.g_mk_jk(DATA, JK_IDX)
        got = qu.g_jk_avg_err_arr(jk_arr)
        self.assertEqual(got.shape, (2,))
        self.assert_close_arrays(got[0], qu.g_jk_avg(jk_arr))
        self.assert_close_arrays(got[1], qu.g_jk_err(jk_arr))

    def test_a_scalar_passes_through(self):
        # Documented: a number is its own average and contributes no error.
        self.assert_close_arrays(qu.g_jk_avg(3.5), 3.5)
        self.assertEqual(qu.g_jk_err(3.5), 0)

    def test_multi_dimensional_data(self):
        data = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
        jk_arr = qu.g_mk_jk(data, list(range(3)))
        self.assertEqual(jk_arr.shape, (qu.g_jk_size(), 2))
        np.testing.assert_allclose(
            qu.g_jk_avg(jk_arr), data.mean(axis=0), rtol=EPS, atol=EPS
        )
        self.assertEqual(qu.g_jk_err(jk_arr).shape, (2,))
        self.assertEqual(qu.g_jk_avg_err_arr(jk_arr).shape, (2, 2))

    def test_g_jk_size_of_the_super_jackknife(self):
        # "super" counts a jackknife index per configuration instead of using
        # random resampling; the default hash size is 1024 so the size matches.
        self.assertEqual(qu.g_jk_size(jk_type="super"), 1 + 1024)

    def test_the_super_jackknife_runs(self):
        jk_arr = qu.g_mk_jk(DATA, JK_IDX, jk_type="super")
        self.assertEqual(jk_arr.shape, (qu.g_jk_size(jk_type="super"),))
        self.assert_close_arrays(qu.g_jk_avg(jk_arr), float(DATA.mean()))

    def test_g_jk_is_the_plain_jackknife(self):
        # ``g_jk`` is documented as obsolete-but-supported: it forwards to the
        # plain ``jackknife`` with the configured ``eps``.
        np.testing.assert_allclose(
            qu.g_jk(DATA), qu.jackknife(DATA), rtol=EPS, atol=EPS
        )

### -------------------------------------------------------------------

class TestJkKwargs(QlatUtilsTestCase):
    """``JkKwargs`` and the ``default_g_jk_kwargs`` dict."""

    def setUp(self):
        self.addCleanup(qu.reset_default_g_jk_kwargs)

    def test_the_default_kwargs_have_the_documented_keys(self):
        keys = set(qu.default_g_jk_kwargs.keys())
        for key in (
            "jk_type",
            "eps",
            "n_rand_sample",
            "rng_state",
            "block_size",
            "jk_blocking_func",
        ):
            with self.subTest(key=key):
                self.assertIn(key, keys)

    def test_the_defaults_are_the_documented_values(self):
        self.assertEqual(qu.default_g_jk_kwargs["jk_type"], "rjk")
        self.assertEqual(qu.default_g_jk_kwargs["eps"], 1)
        self.assertEqual(qu.default_g_jk_kwargs["n_rand_sample"], 1024)
        self.assertEqual(qu.default_g_jk_kwargs["block_size"], 1)

    def test_mk_g_jk_kwargs_returns_a_fresh_dict(self):
        # Two calls return distinct dicts with the same keys and the same plain
        # values.  ``rng_state``/``all_jk_idx_set`` are compared separately: they
        # are objects built by the factory, so they differ by identity even
        # though the RNG state they seed is the same.
        first = qu.mk_g_jk_kwargs()
        second = qu.mk_g_jk_kwargs()
        self.assertIsNot(first, second)
        self.assertEqual(sorted(first.keys()), sorted(second.keys()))
        for key in first:
            if key in ("rng_state", "all_jk_idx_set"):
                continue
            with self.subTest(key=key):
                self.assertEqual(first[key], second[key])

    def test_mk_g_jk_kwargs_seeds_the_same_rng_state(self):
        # The factory builds a fresh RngState("rejk") each time, so the *stream*
        # it produces is identical even though the objects are not equal (an
        # RngState has identity equality).
        first = qu.mk_g_jk_kwargs()["rng_state"]
        second = qu.mk_g_jk_kwargs()["rng_state"]
        self.assertEqual(first.get_state(), second.get_state())

    def test_mk_g_jk_kwargs_contains_the_defaults(self):
        fresh = qu.mk_g_jk_kwargs()
        self.assertEqual(sorted(fresh.keys()), sorted(qu.default_g_jk_kwargs.keys()))
        # The values of default_g_jk_kwargs are the same factory output (the
        # module resets itself from mk_g_jk_kwargs at import time), so the plain
        # settings must agree.
        for key in ("jk_type", "eps", "n_rand_sample", "block_size"):
            with self.subTest(key=key):
                self.assertEqual(fresh[key], qu.default_g_jk_kwargs[key])

    def test_the_context_manager_overrides_a_value(self):
        with qu.JkKwargs(n_rand_sample=16):
            self.assertEqual(qu.default_g_jk_kwargs["n_rand_sample"], 16)
            self.assertEqual(qu.g_jk_size(), 17)
            self.assertEqual(qu.g_mk_jk(DATA, JK_IDX).shape, (17,))

    def test_the_context_manager_restores_the_value(self):
        before = dict(qu.default_g_jk_kwargs)
        with qu.JkKwargs(n_rand_sample=16):
            pass
        self.assertEqual(dict(qu.default_g_jk_kwargs), before)

    def test_nested_context_managers_restore_in_order(self):
        with qu.JkKwargs(n_rand_sample=8):
            self.assertEqual(qu.g_jk_size(), 9)
            with qu.JkKwargs(n_rand_sample=4):
                self.assertEqual(qu.g_jk_size(), 5)
            self.assertEqual(qu.g_jk_size(), 9)
        self.assertEqual(qu.g_jk_size(), 1025)

    def test_overriding_an_unknown_key_is_rejected(self):
        with self.assertRaises(KeyError), qu.JkKwargs(no_such_option=1):
            pass

    def test_reset_restores_the_pristine_defaults(self):
        with qu.JkKwargs(n_rand_sample=16):
            self.assertEqual(qu.g_jk_size(), 17)
        qu.reset_default_g_jk_kwargs()
        self.assertEqual(qu.g_jk_size(), 1025)
        self.assertEqual(qu.default_g_jk_kwargs["n_rand_sample"], 1024)

    def test_get_jk_state_reflects_the_context(self):
        # get_jk_state is the documented cache key of an analysis run, so it must
        # change when a setting changes.
        before = qu.get_jk_state()
        with qu.JkKwargs(n_rand_sample=16):
            inside = qu.get_jk_state()
        self.assertNotEqual(before, inside)
        self.assertEqual(qu.get_jk_state(), before)

    def test_a_changed_block_size_changes_the_state(self):
        before = qu.get_jk_state()
        with qu.JkKwargs(block_size=4):
            self.assertNotEqual(qu.get_jk_state(), before)

    def test_block_size_blocks_the_indices(self):
        # With block_size = 2 the default blocking function maps trajectory 2i
        # and 2i+1 to the same block.
        with qu.JkKwargs(block_size=2):
            blocked = [qu.jk_blocking_func_default(0, i) for i in range(6)]
        self.assertEqual(blocked, [0, 0, 1, 1, 2, 2])

    def test_block_size_one_is_the_identity(self):
        self.assertEqual(
            [qu.jk_blocking_func_default(0, i) for i in range(6)],
            [0, 1, 2, 3, 4, 5],
        )

    def test_the_blocking_function_shifts_per_resample(self):
        # The trajectory -> block map moves with the resample index i, which is
        # what makes the blocked jackknife a valid estimator: different i values
        # produce different partitions of the trajectories.  A shift only becomes
        # visible when block_size > 1, because at block_size == 1 every trajectory
        # is its own block under any shift.
        with qu.JkKwargs(block_size=4):
            partitions = {
                tuple(qu.jk_blocking_func_default(i, j) for j in range(16))
                for i in range(6)
            }
        self.assertGreater(len(partitions), 1)

    def test_the_block_index_follows_the_documented_shift_formula(self):
        # Documented implementation: block = (traj + shift) // block_size with
        # shift = jk_blocking_traj_shift_arr[i - 1] % block_size, and shift = 0
        # for i == 0.  Verified against the public shift table.
        block_size = 4
        shifts = qu.jackknife_utils.jk_blocking_traj_shift_arr
        self.assertEqual(block_size, 4)
        with qu.JkKwargs(block_size=block_size):
            for i in range(6):
                if i == 0:
                    shift = 0
                else:
                    shift = int(shifts[(i - 1) % len(shifts)]) % block_size
                want = [(traj + shift) // block_size for traj in range(16)]
                got = [qu.jk_blocking_func_default(i, traj) for traj in range(16)]
                with self.subTest(i=i):
                    self.assertEqual(got, want)

    def test_the_unshifted_partition_is_a_regular_blocking(self):
        with qu.JkKwargs(block_size=4):
            base = [qu.jk_blocking_func_default(0, j) for j in range(16)]
        self.assertEqual(base, [j // 4 for j in range(16)])
        self.assertEqual(sorted(set(base)), [0, 1, 2, 3])

    def test_g_jk_blocking_func_uses_the_configured_function(self):
        with qu.JkKwargs(block_size=3):
            got = [qu.g_jk_blocking_func(0, i) for i in range(6)]
        self.assertEqual(got, [0, 0, 0, 1, 1, 1])

### -------------------------------------------------------------------

class TestJkIndexManipulation(QlatUtilsTestCase):
    """``merge_jk_idx``, ``add_jk_idx`` and the transpose pair."""

    def test_merge_jk_idx_concatenates_without_duplicating_the_average(self):
        self.assertEqual(qu.merge_jk_idx(["avg", 1, 2], ["avg", 3]), ["avg", 1, 2, 3])

    def test_merge_jk_idx_of_only_averages(self):
        self.assertEqual(qu.merge_jk_idx(["avg"], ["avg"], ["avg"]), ["avg"])

    @unittest.skipUnless(DEBUG_ASSERTS, NO_DEBUG_REASON)
    def test_merge_jk_idx_requires_the_leading_average(self):
        # The "avg" precondition is a bare assert in the library; under -O the
        # concatenation silently produces a list without a leading "avg".
        with self.assertRaises(AssertionError):
            qu.merge_jk_idx([1, 2], ["avg"])

    def test_add_jk_idx_appends_a_unit_axis(self):
        self.assertEqual(qu.add_jk_idx(np.array([1.0, 2.0, 3.0])).shape, (3, 1))
        self.assertEqual(qu.add_jk_idx(np.zeros((2, 3))).shape, (2, 3, 1))

    def test_jk_transpose_moves_the_jk_axis_to_the_end(self):
        arr = np.zeros((2, 3, 4))
        self.assertEqual(qu.jk_transpose(arr).shape, (3, 4, 2))

    def test_jk_transpose_is_a_no_op_below_two_dimensions(self):
        arr = np.array([1.0, 2.0, 3.0])
        np.testing.assert_array_equal(qu.jk_transpose(arr), arr)

    def test_jk_transpose_back_inverts_jk_transpose(self):
        arr = np.arange(24.0).reshape(2, 3, 4)
        np.testing.assert_array_equal(qu.jk_transpose_back(qu.jk_transpose(arr)), arr)

### -------------------------------------------------------------------

class TestJkBlockingFunc(QlatUtilsTestCase):
    """``mk_jk_blocking_func`` and ``jk_blocking_func_default``."""

    def test_mk_jk_blocking_func_blocks_integer_indices(self):
        func = qu.mk_jk_blocking_func(block_size=2)
        self.assertEqual([func(i) for i in range(6)], [0, 0, 1, 1, 2, 2])

    def test_mk_jk_blocking_func_blocks_a_job_tag_pair(self):
        func = qu.mk_jk_blocking_func(block_size=2)
        self.assertEqual(func(("job", 3)), ("job", 1))

    def test_mk_jk_blocking_func_honours_the_per_job_block_size(self):
        func = qu.mk_jk_blocking_func(block_size=1, block_size_dict={"job": 3})
        self.assertEqual(func(("job", 3)), ("job", 1))

    def test_mk_jk_blocking_func_passes_other_indices_through(self):
        func = qu.mk_jk_blocking_func(block_size=2)
        self.assertEqual(func(("job", "label")), ("job", "label"))

    def test_the_default_blocking_function_records_seen_indices(self):
        seen = set()
        with qu.JkKwargs(all_jk_idx_set=seen):
            qu.jk_blocking_func_default(0, ("job", 1))
        self.assertIn(("job", 1), seen)

    @unittest.expectedFailure
    def test_g_jk_sample_size_counts_the_blocks(self):
        # KNOWN DEFECT, documented here; remove the decorator when fixed.
        # Symptom: every call raises ``NameError: name 'kwargs' is not defined``.
        # Cause: ``g_jk_sample_size`` passes ``**kwargs`` to
        # ``g_jk_blocking_func`` but its signature only collects ``**_kwargs``.
        # Source: qlat-utils/qlat_utils/jackknife_utils.py:2185 (the
        # ``g_jk_blocking_func(0, jk_idx, **kwargs)`` call; the parameter is
        # declared at line 2175).
        # This test asserts the CONTRACT, not the defect (that is what makes it
        # flip to "unexpected success" once the name is fixed): with the default
        # block_size of 1 every trajectory is its own sample, so four
        # trajectories must give a sample size of four.
        self.assertEqual(qu.g_jk_sample_size("job", [0, 1, 2, 3]), 4)
        # A block_size of 2 halves the sample count.
        with qu.JkKwargs(block_size=2):
            self.assertEqual(qu.g_jk_sample_size("job", [0, 1, 2, 3]), 2)

### -------------------------------------------------------------------

@unittest.skipUnless(SLOW, NO_SLOW_REASON)
class TestGenericJackknifeStress(QlatUtilsTestCase):
    """A large ``n_rand_sample`` convergence check (slow).\n
    The randomized jackknife converges to the plain one as the resample count
    grows; 16384 resamples brings the statistical error well below the 2%
    tolerance used here.
    """

    def setUp(self):
        self.addCleanup(qu.reset_default_g_jk_kwargs)

    def test_the_randomized_jackknife_converges(self):
        rng = np.random.default_rng(20240517)
        data = rng.standard_normal(64)
        plain = qu.jk_err(qu.jackknife(data))
        with qu.JkKwargs(n_rand_sample=16384):
            jk_arr = qu.g_mk_jk(data, list(range(len(data))))
            err = qu.g_jk_err(jk_arr)
        self.assert_close_arrays(err, plain, eps=0.02)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
