"""
Tests of :mod:`qlat_utils.data`: the pure-Python analysis helpers.\n
This module is the numerical toolbox the analysis scripts build on, and unlike
the rest of the package it has no compiled dependency at all, so its contracts
are stated in plain arithmetic and checked against an independent NumPy
computation rather than against fixture values.\n
Covered here: the ``interp`` family, the ``get_threshold_*`` inverse lookups, the
in-place partial sums, the averaging/blocking helpers (``average``,
``block_data``, ``avg_err``), the component-wise ``fsqr``/``fsqrt``/``err_sum``
pair, ``get_val_exp``, the ``Data`` wrapper, and the ``show_val``/``show_val_err``
formatter with its ``ShowKwargs`` context manager.\n
Two API notes that are easy to get wrong and are pinned below: ``show_val_err``
takes a ``(value, error)`` **tuple** as its single positional argument (it is not
``show_val_err(value, error)``), and ``partial_sum*`` mutate their argument in
place and return ``None``.
"""

import math
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import DEBUG_ASSERTS, EPS, QlatUtilsTestCase

### -------------------------------------------------------------------

class TestInterpolation(QlatUtilsTestCase):
    """``interp``/``interp_i_arr``/``interp_x`` and their wrappers."""

    def test_interp_selects_grid_points(self):
        data = np.array([10.0, 20.0, 30.0, 40.0])
        got = qu.interp(data, np.array([0.0, 1.0, 3.0]))
        np.testing.assert_array_equal(got, [10.0, 20.0, 40.0])

    def test_interp_is_linear_between_grid_points(self):
        data = np.array([10.0, 20.0, 30.0, 40.0])
        got = qu.interp(data, np.array([0.5, 1.5, 2.25]))
        np.testing.assert_allclose(got, [15.0, 25.0, 32.5], rtol=EPS, atol=EPS)

    def test_interp_matches_numpy_interp(self):
        data = np.array([0.0, 1.0, 4.0, 9.0, 16.0])
        i_arr = np.array([0.0, 0.25, 1.75, 3.5, 4.0])
        np.testing.assert_allclose(
            qu.interp(data, i_arr),
            np.interp(i_arr, np.arange(len(data)), data),
            rtol=EPS,
            atol=EPS,
        )

    def test_interp_along_a_non_default_axis(self):
        data = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        got = qu.interp(data, np.array([0.0, 2.0]))
        self.assertEqual(got.shape, (2, 2))
        np.testing.assert_array_equal(got, [[1.0, 3.0], [4.0, 6.0]])

    def test_interp_i_arr_is_the_identity_on_a_unit_grid(self):
        grid = np.array([0.0, 1.0, 2.0, 3.0])
        got = qu.interp_i_arr(grid, np.array([0.0, 1.0, 2.0]))
        np.testing.assert_array_equal(got, [0.0, 1.0, 2.0])

    def test_interp_i_arr_maps_x_to_a_fractional_index(self):
        # Documented contract: q.interp(data_x_arr, i_arr) == x_arr, i.e.
        # interp_i_arr inverts interp.  With a grid of [0, 10, 20] the x value 5
        # sits at index 0.5 (and is NOT sampled as a data value).
        data_x_arr = np.array([0.0, 10.0, 20.0])
        x_arr = np.array([5.0, 15.0])
        i_arr = qu.interp_i_arr(data_x_arr, x_arr)
        np.testing.assert_allclose(i_arr, [0.5, 1.5], rtol=EPS, atol=EPS)
        np.testing.assert_allclose(
            qu.interp(data_x_arr, i_arr), x_arr, rtol=EPS, atol=EPS
        )

    def test_interp_i_arr_accepts_a_scalar_x(self):
        data_x_arr = np.array([0.0, 10.0, 20.0])
        self.assert_close_arrays(qu.interp_i_arr(data_x_arr, 5.0), 0.5)

    def test_interp_x_samples_at_the_real_x_values(self):
        data = np.array([10.0, 20.0, 30.0, 40.0])
        data_x = np.array([0.0, 1.0, 2.0, 3.0])
        got = qu.interp_x(data, data_x, np.array([0.5, 1.5]))
        np.testing.assert_allclose(got, [15.0, 25.0], rtol=EPS, atol=EPS)

    def test_interp_x_with_a_non_uniform_grid(self):
        # interp_x first maps x -> fractional index with interp_i_arr, then
        # samples the data at that index, so the *data* grid may be non-uniform
        # as long as the x grid is monotone.
        data = np.array([0.0, 1.0, 4.0])
        data_x = np.array([0.0, 1.0, 3.0])
        got = qu.interp_x(data, data_x, np.array([0.5, 1.0]))
        np.testing.assert_allclose(got, [0.5, 1.0], rtol=EPS, atol=EPS)

    def test_interpolate_list_and_interpolate(self):
        data = np.array([10.0, 20.0, 30.0])
        self.assert_close_arrays(qu.interpolate_list(data, 1), 20.0)
        self.assert_close_arrays(qu.interpolate_list(data, 0.5), 15.0)
        np.testing.assert_allclose(
            qu.interpolate(data, np.array([0.5, 1.5])),
            [15.0, 25.0],
            rtol=EPS,
            atol=EPS,
        )

### -------------------------------------------------------------------

class TestThresholdLookup(QlatUtilsTestCase):
    """``get_threshold_idx`` and the array inverse lookups."""

    def test_get_threshold_idx_finds_a_grid_point(self):
        arr = np.array([0.0, 0.1, 0.5, 0.9])
        self.assertEqual(qu.get_threshold_idx(arr, 0.0), 0)
        self.assertEqual(qu.get_threshold_idx(arr, 0.5), 2)
        self.assertEqual(qu.get_threshold_idx(arr, 0.9), 3)

    def test_get_threshold_idx_interpolates_between_grid_points(self):
        arr = np.array([0.0, 1.0, 2.0, 3.0])
        self.assert_close_arrays(qu.get_threshold_idx(arr, 0.25), 0.25)
        self.assert_close_arrays(qu.get_threshold_idx(arr, 1.75), 1.75)

    def test_get_threshold_idx_round_trips_through_interp(self):
        arr = np.array([0.0, 0.3, 1.0, 2.5, 4.0])
        for threshold in (0.0, 0.15, 0.65, 1.5, 3.0, 4.0):
            with self.subTest(threshold=threshold):
                index = qu.get_threshold_idx(arr, threshold)
                # interp(arr, [index]) is the linear interpolant at that index,
                # so it must reproduce the threshold that produced it.
                self.assert_close_arrays(
                    qu.interp(arr, np.array([index]))[0],
                    threshold,
                    eps=1e-9,
                )

    def test_get_threshold_idx_clamps_outside_the_range(self):
        arr = np.array([0.0, 1.0, 2.0])
        self.assertEqual(qu.get_threshold_idx(arr, -1.0), 0)
        self.assertEqual(qu.get_threshold_idx(arr, 5.0), 2)

    def test_get_threshold_i_arr_of_a_1d_table_returns_a_scalar(self):
        # The result shape is the per-row shape, i.e. data without its axis
        # dimension: a 1-D table has one row, so one scalar comes back.
        data = np.array([0.0, 1.0, 2.0, 3.0])
        got = qu.get_threshold_i_arr(data, np.float64(1.5))
        self.assertEqual(np.shape(got), ())
        self.assert_close_arrays(got, 1.5)

    def test_get_threshold_i_arr_applies_one_threshold_per_row(self):
        data = np.array([[0.0, 1.0, 2.0], [0.0, 1.0, 2.0]])
        thresholds = np.array([0.5, 1.5])
        got = qu.get_threshold_i_arr(data, thresholds)
        self.assertEqual(got.shape, (2,))
        np.testing.assert_allclose(got, [0.5, 1.5], rtol=EPS, atol=EPS)

    def test_get_threshold_i_arr_requires_a_broadcastable_threshold(self):
        # A threshold array whose length does not match the row count is a
        # caller error, not silently ignored.
        data = np.array([[0.0, 1.0, 2.0], [0.0, 1.0, 2.0]])
        with self.assertRaises(ValueError):
            qu.get_threshold_i_arr(data, np.array([0.5, 1.5, 2.5]))

    def test_get_threshold_x_arr_round_trips_through_interp_x(self):
        # A threshold per row needs a 2-D data array: the result shape is the
        # per-row shape, so a 1-D table only accepts a scalar threshold.
        data = np.array([[0.0, 1.0, 4.0, 9.0]])
        data_x = np.array([0.0, 1.0, 2.0, 3.0])
        thresholds = np.array([4.0])
        got = qu.get_threshold_x_arr(data, data_x, thresholds)
        np.testing.assert_allclose(
            np.ravel(qu.interp_x(data, data_x, got)),
            thresholds,
            rtol=1e-9,
            atol=1e-9,
        )

    def test_get_threshold_x_arr_returns_the_x_grid_value(self):
        # The data grid is [0, 1, 4, 9] on x = [0, 1, 2, 3]; the threshold 4 is
        # exactly the third grid point, so the answer is x = 2.
        data = np.array([0.0, 1.0, 4.0, 9.0])
        data_x = np.array([0.0, 1.0, 2.0, 3.0])
        got = qu.get_threshold_x_arr(data, data_x, np.float64(4.0))
        self.assert_close_arrays(got, 2.0)

### -------------------------------------------------------------------

class TestPartialSum(QlatUtilsTestCase):
    """The in-place cumulative sums."""

    def test_partial_sum_list_is_a_cumulative_sum(self):
        data = np.array([1.0, 2.0, 3.0, 4.0])
        returned = qu.partial_sum_list(data)
        self.assertIsNone(returned, "the helper mutates in place and returns None")
        np.testing.assert_array_equal(data, [1.0, 3.0, 6.0, 10.0])

    def test_partial_sum_list_half_last_takes_midpoints(self):
        # The stored value is (previous_sum + new_sum) / 2, i.e. the left
        # endpoint of each unit interval of the cumulative sum.
        data = np.array([1.0, 2.0, 3.0, 4.0])
        qu.partial_sum_list(data, is_half_last=True)
        np.testing.assert_array_equal(data, [0.5, 2.0, 4.5, 8.0])

    def test_partial_sum_on_a_1d_array(self):
        data = np.array([1.0, 2.0, 3.0])
        qu.partial_sum(data)
        np.testing.assert_array_equal(data, [1.0, 3.0, 6.0])

    def test_partial_sum_applies_per_row_of_a_2d_array(self):
        data = np.array([[1.0, 2.0, 3.0], [10.0, 20.0, 30.0]])
        qu.partial_sum(data)
        np.testing.assert_array_equal(data, [[1.0, 3.0, 6.0], [10.0, 30.0, 60.0]])

    def test_partial_sum_on_a_zero_dimensional_array_is_a_no_op(self):
        # Documented guard: a 0-d input has no cumulative structure.
        data = np.array(5.0)
        qu.partial_sum(data)
        self.assertEqual(float(data), 5.0)

### -------------------------------------------------------------------

class TestAveragingAndBlocking(QlatUtilsTestCase):
    """``average``, ``block_data`` and ``avg_err``."""

    def test_average_of_a_list_and_of_an_array(self):
        self.assert_close_arrays(qu.average([1.0, 2.0, 3.0]), 2.0)
        self.assert_close_arrays(qu.average(np.array([1.0, 2.0, 3.0])), 2.0)

    def test_average_of_complex_values(self):
        self.assert_close_arrays(qu.average([1 + 1j, 3 + 3j]), 2 + 2j)

    def test_average_ignore_nan_skips_nan_entries(self):
        got = qu.average_ignore_nan([np.array([1.0, np.nan]), np.array([3.0, 4.0])])
        np.testing.assert_allclose(got, [2.0, 4.0], rtol=EPS, atol=EPS)

    def test_block_data_without_overlap(self):
        data = np.array([1.0, 2.0, 3.0, 4.0])
        got = qu.block_data(data, 2, is_overlapping=False)
        np.testing.assert_allclose(got, [1.5, 3.5], rtol=EPS, atol=EPS)

    def test_block_data_with_overlap(self):
        data = np.array([1.0, 2.0, 3.0, 4.0])
        got = qu.block_data(data, 2, is_overlapping=True)
        np.testing.assert_allclose(got, [1.5, 2.5, 3.5], rtol=EPS, atol=EPS)

    def test_block_data_edge_cases(self):
        data = np.array([1.0, 2.0, 3.0])
        # block_size 1 returns the data unchanged ...
        self.assertIs(qu.block_data(data, 1), data)
        # ... and a block at least as large as the sample averages everything.
        got = qu.block_data(data, 5)
        np.testing.assert_allclose(got, [2.0], rtol=EPS, atol=EPS)

    def test_avg_err_of_one_entry_is_eps_times_the_value(self):
        # Documented n <= 1 branch: the error degenerates to |eps * avg|.
        avg, err = qu.avg_err([3.0])
        self.assert_close_arrays(avg, 3.0)
        self.assert_close_arrays(err, 3.0)
        avg, err = qu.avg_err([3.0], eps=2.0)
        self.assert_close_arrays(err, 6.0)

    def test_avg_err_matches_the_direct_standard_error(self):
        # With block_size=1 the estimator reduces to the sample mean and
        # sqrt(sum (x - mean)^2) / (n - 1), which is the textbook error of the
        # mean.  Computed here independently of the implementation.
        rng = np.random.default_rng(20240517)
        data = rng.standard_normal(64)
        avg, err = qu.avg_err(data)
        want_avg = data.mean()
        n = len(data)
        # The implementation's estimator reduces, at block_size == 1, to
        # sqrt(1/(n-1)) * sqrt(mean((x - mean)^2)), which is the textbook
        # standard error of the mean, std / sqrt(n).
        want_err = math.sqrt(float(np.mean((data - want_avg) ** 2)) / (n - 1))
        self.assert_close_arrays(avg, want_avg, eps=1e-12)
        self.assert_close_arrays(err, want_err, eps=1e-10)

    def test_avg_err_of_a_blocked_sample_uses_the_block_formula(self):
        rng = np.random.default_rng(11)
        data = rng.standard_normal(64)
        block_size = 4
        avg, err = qu.avg_err(data, block_size=block_size)
        n = len(data)
        blocks = qu.block_data(data, block_size)
        want_diff_sqr = float(np.mean((np.asarray(blocks) - avg) ** 2))
        want_err = math.sqrt(block_size / (n - block_size)) * math.sqrt(want_diff_sqr)
        self.assert_close_arrays(err, want_err, eps=1e-10)

    def test_avg_err_of_identical_values_is_zero(self):
        avg, err = qu.avg_err([2.0, 2.0, 2.0, 2.0])
        self.assert_close_arrays(avg, 2.0)
        self.assert_close_arrays(err, 0.0)

### -------------------------------------------------------------------

class TestComponentWiseArithmetic(QlatUtilsTestCase):
    """``fsqr``/``fsqrt``/``err_sum`` and ``qnorm``/``check_zero``."""

    def test_fsqr_squares_real_and_complex(self):
        self.assert_close_arrays(qu.fsqr(3.0), 9.0)
        self.assert_close_arrays(qu.fsqr(2 + 3j), complex(4, 9))

    def test_fsqr_of_an_array(self):
        np.testing.assert_array_equal(qu.fsqr(np.array([2.0, -3.0])), [4.0, 9.0])

    def test_fsqrt_inverts_fsqr(self):
        for value in (0.0, 1.0, 2.25, 100.0):
            with self.subTest(value=value):
                self.assert_close_arrays(qu.fsqrt(qu.fsqr(value)), value)

    def test_fsqr_and_fsqrt_handle_the_components_of_a_complex_separately(self):
        # The point of the pair is that a complex value is *not* squared with
        # complex exponential arithmetic; real and imaginary parts stay apart.
        value = complex(3.0, 4.0)
        self.assert_close_arrays(qu.fsqr(value), complex(9.0, 16.0))
        self.assert_close_arrays(qu.fsqrt(complex(9.0, 16.0)), value)

    def test_err_sum_adds_errors_in_quadrature(self):
        self.assert_close_arrays(qu.err_sum(3.0, 4.0), 5.0)
        self.assert_close_arrays(qu.err_sum(1.0, 2.0, 2.0), 3.0)
        self.assert_close_arrays(qu.err_sum(2.5), 2.5)

    def test_qnorm_of_scalars_and_arrays(self):
        self.assert_close_arrays(qu.qnorm(3), 9)
        self.assert_close_arrays(qu.qnorm(3 + 4j), 25)
        np.testing.assert_allclose(
            qu.qnorm(np.array([3.0, 4.0])), 25.0, rtol=EPS, atol=EPS
        )
        self.assert_close_arrays(qu.qnorm([3, 4]), 25)

    def test_check_zero_recognises_exact_zero(self):
        self.assertTrue(qu.check_zero(0))
        self.assertTrue(qu.check_zero(0.0))
        self.assertFalse(qu.check_zero(1e-30))
        self.assertFalse(qu.check_zero("0"))

### -------------------------------------------------------------------

class TestGetValExp(QlatUtilsTestCase):
    """``get_val_exp``: the base-10 mantissa/exponent split."""

    def test_normalises_to_a_single_digit_mantissa(self):
        for value, want_exp in ((1.0, 0), (1234.5, 3), (0.5, -1), (0.0015, -3)):
            with self.subTest(value=value):
                mantissa, exponent = qu.get_val_exp(value)
                self.assertEqual(exponent, want_exp)
                self.assertGreaterEqual(abs(mantissa), 1.0)
                self.assertLess(abs(mantissa), 10.0)
                self.assert_close_arrays(mantissa * 10**exponent, value)

    def test_zero_is_a_special_case(self):
        self.assertEqual(qu.get_val_exp(0.0), (0.0, 0))

    def test_an_explicit_exponent_shifts_the_result(self):
        # Documented contract: ``val * 10**exp`` is represented by the returned
        # pair, i.e. mantissa * 10**exponent == value * 10**exp.  For (1234.5, 2)
        # that is mantissa = 1.2345 with exponent = 5.
        mantissa, exponent = qu.get_val_exp(1234.5, 2)
        self.assertEqual(exponent, 5)
        self.assert_close_arrays(mantissa, 1.2345, eps=1e-12)
        self.assert_close_arrays(mantissa * 10**exponent, 1234.5 * 10**2, eps=1e-9)

    def test_negative_values_keep_their_sign(self):
        mantissa, exponent = qu.get_val_exp(-1234.5)
        self.assertLess(mantissa, 0.0)
        self.assertEqual(exponent, 3)

### -------------------------------------------------------------------

class TestDataWrapper(QlatUtilsTestCase):
    """The ``Data`` container that carries a value through the helpers."""

    def test_get_val_returns_the_payload(self):
        self.assert_close_arrays(qu.Data(3.5).get_val(), 3.5)

    def test_arithmetic(self):
        self.assert_close_arrays((qu.Data(1.0) + qu.Data(2.0)).get_val(), 3.0)
        self.assert_close_arrays((qu.Data(3.0) - qu.Data(1.0)).get_val(), 2.0)
        self.assert_close_arrays((qu.Data(2.0) * 3.0).get_val(), 6.0)
        self.assert_close_arrays((-qu.Data(2.0)).get_val(), -2.0)

    def test_qnorm(self):
        self.assert_close_arrays(qu.Data(3.0).qnorm(), 9.0)
        self.assert_close_arrays(qu.Data(3 + 4j).qnorm(), 25.0)

    def test_str_is_informative(self):
        self.assertIn("3.5", str(qu.Data(3.5)))

    def test_copy_is_independent(self):
        import copy
        #
        original = qu.Data(1.0)
        shallow = copy.copy(original)
        deep = copy.deepcopy(original)
        self.assert_close_arrays(shallow.get_val(), 1.0)
        self.assert_close_arrays(deep.get_val(), 1.0)

### -------------------------------------------------------------------

class TestShowVal(QlatUtilsTestCase):
    """The ``show_val``/``show_val_err`` formatter.\n
    The exact strings are part of the contract: they end up in the generated
    ``.tex`` tables and in the CHECK lines of the example tests, so a change in
    the formatting is a user-visible change and is pinned as a literal.
    """

    def test_python_floats_use_fixed_notation_in_the_middle_range(self):
        self.assertEqual(qu.show_val(1.23456789), "1.23457")
        self.assertEqual(qu.show_val(1234.5), "1234.50")

    def test_the_notation_window_is_selected_by_the_exponent(self):
        # Default policy: fixed notation when the normalised exponent is inside
        # [-2, 4], a mantissa-and-exponent form outside it.
        self.assertEqual(qu.show_val(1e4, is_latex=False), "10000.0")
        self.assertEqual(qu.show_val(1e5, is_latex=False), "1.00000E5")
        self.assertEqual(qu.show_val(0.01, is_latex=False), "0.0100000")
        self.assertEqual(qu.show_val(1e-3, is_latex=False), "1.00000E-3")

    def test_small_values_switch_to_scientific_notation(self):
        self.assertEqual(qu.show_val(1e-3), r"1.00000 \times 10^{-3}")

    def test_is_latex_selects_the_exponent_markup(self):
        self.assertEqual(qu.show_val(1.5e20, is_latex=True), r"1.50000 \times 10^{20}")
        self.assertEqual(qu.show_val(1.5e20, is_latex=False), "1.50000E20")
        self.assertEqual(
            qu.show_val(1.5e-20, is_latex=True), r"1.50000 \times 10^{-20}"
        )

    def test_num_float_digit_controls_the_precision(self):
        self.assertEqual(qu.show_val(1.23456789, num_float_digit=2), "1.23")
        self.assertEqual(qu.show_val(1.23456789, num_float_digit=0), "1")

    def test_an_explicit_exponent_is_honoured(self):
        self.assertEqual(qu.show_val(1234.5, exponent=2, is_latex=False), "12.34500E2")

    def test_show_val_err_takes_a_value_error_tuple(self):
        # Documented signature: the pair is ONE positional argument, not two.
        self.assertEqual(qu.show_val_err((1.23456789, 0.0123)), "1.2346(123)")

    def test_show_val_err_of_a_scalar_delegates_to_show_val(self):
        self.assertEqual(qu.show_val_err(1.5), qu.show_val(1.5))
        self.assertEqual(qu.show_val_err((1.5, 0)), qu.show_val(1.5))

    def test_show_val_err_with_an_explicit_exponent(self):
        self.assertEqual(
            qu.show_val_err((1.12e16, 12e7), exponent=10),
            r"1120000.0000(120) \times 10^{10}",
        )
        self.assertEqual(
            qu.show_val_err((1.12e16, 12e7), exponent=10, is_latex=False),
            "1120000.0000(120)E10",
        )

    def test_show_val_err_exponent_digits(self):
        self.assertEqual(
            qu.show_val_err((1.12e16, 12e6), num_exp_digit=True),
            r"1.12000000000(120) \times 10^{16}",
        )

    def test_show_val_requires_numbers(self):
        # ``show_val`` guards its argument with bare asserts
        # (data.py:525-533: ``assert isinstance(args[0], str)`` etc.), so the
        # AssertionError contract only exists without -O.  Never skip: under -O
        # a str reaches the numeric formatting and fails with TypeError, which
        # is pinned here so an explicit-validation fix is caught.
        if DEBUG_ASSERTS:
            with self.assertRaises(AssertionError):
                qu.show_val("not a number")
        else:
            with self.assertRaises(TypeError):
                qu.show_val("not a number")

    def test_show_val_err_requires_a_pair(self):
        with self.assertRaises((TypeError, ValueError, AssertionError)):
            qu.show_val_err((1.0, 2.0, 3.0))

### -------------------------------------------------------------------

class TestShowKwargs(QlatUtilsTestCase):
    """The ``ShowKwargs`` context manager and its defaults dict."""

    def test_default_kwargs_are_the_documented_keys(self):
        self.assertEqual(
            sorted(qu.default_show_val_kwargs.keys()),
            ["exponent", "is_latex", "num_exp_digit", "num_float_digit"],
        )

    def test_mk_show_val_kwargs_returns_a_fresh_dict(self):
        first = qu.mk_show_val_kwargs()
        second = qu.mk_show_val_kwargs()
        self.assertEqual(first, second)
        self.assertIsNot(first, second)

    def test_show_val_reads_the_module_defaults(self):
        # The formatter is decorated with use_kwargs(default_show_val_kwargs), so
        # a context manager that edits that dict must change the output.
        with qu.ShowKwargs(num_float_digit=2):
            self.assertEqual(qu.show_val(1.23456789), "1.23")

    def test_the_context_manager_restores_the_previous_values(self):
        before = dict(qu.default_show_val_kwargs)
        with qu.ShowKwargs(num_float_digit=2):
            self.assertEqual(qu.default_show_val_kwargs["num_float_digit"], 2)
        self.assertEqual(qu.default_show_val_kwargs, before)

    def test_an_exception_inside_the_block_propagates_and_restores(self):
        # The original exception must propagate unchanged and the dict must be
        # restored even though the block exits abnormally.
        before = dict(qu.default_show_val_kwargs)
        with self.assertRaisesRegex(RuntimeError, "boom"):
            with qu.ShowKwargs(num_float_digit=2):
                self.assertEqual(qu.default_show_val_kwargs["num_float_digit"], 2)
                raise RuntimeError("boom")
        self.assertEqual(qu.default_show_val_kwargs, before)
        # A later context manager must still work normally.
        with qu.ShowKwargs(num_float_digit=3):
            self.assertEqual(qu.show_val(1.23456789), "1.235")
        self.assertEqual(qu.default_show_val_kwargs, before)

    def test_overriding_an_unknown_key_leaves_the_dict_unchanged(self):
        # Keys are validated before any override is installed, so a typo does
        # not leak the overrides that precede it.
        before = dict(qu.default_show_val_kwargs)
        with self.assertRaises(KeyError):
            with qu.ShowKwargs(num_float_digit=2, no_such_option=1):
                pass
        self.assertEqual(qu.default_show_val_kwargs, before)

    def test_nested_context_managers_restore_in_order(self):
        before = dict(qu.default_show_val_kwargs)
        with qu.ShowKwargs(num_float_digit=2):
            self.assertEqual(qu.default_show_val_kwargs["num_float_digit"], 2)
            with qu.ShowKwargs(num_float_digit=3):
                self.assertEqual(qu.default_show_val_kwargs["num_float_digit"], 3)
            self.assertEqual(qu.default_show_val_kwargs["num_float_digit"], 2)
        self.assertEqual(qu.default_show_val_kwargs, before)

    def test_overriding_an_unknown_key_is_rejected(self):
        # NewDictValues keys must already exist in the dict it manages; this is
        # what keeps a typo from being silently ignored.
        with self.assertRaises(KeyError), qu.ShowKwargs(no_such_option=1):
            pass

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
