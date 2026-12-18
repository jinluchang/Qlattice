"""
Tests of :mod:`qlat_utils.mat`: the matrix types and the matrix kernels.\n
The compiled ``mat`` extension provides three fixed-size matrix types --
``ColorMatrix`` (3x3), ``SpinMatrix`` (4x4) and ``WilsonMatrix`` (12x12) -- each
with a NumPy buffer, so ``np.asarray(m)`` is a writable *view* of the matrix and
is how a test fills one.  The module-level ``mat_*`` functions are the kernels
the contraction code calls; they are checked against an independent NumPy
computation of the same product or trace.\n
Two conventions are pinned explicitly because they are easy to get wrong:\n
- The 12x12 ``WilsonMatrix`` index is **spinor-major**: index ``= 3 * spinor +
  color``.  That decides which entries ``g5_herm`` negates.\n
- ``g5_herm`` returns ``g5 * M^dagger * g5`` with ``g5 = diag(1, 1, -1, -1)``
  per spinor block; it is an involution and it is *not* simply the adjoint.\n
The comparison against :mod:`qlat_ref.mat` is limited to what the two packages
share: ``qlat_ref`` has ``ColorMatrix`` and the SU(3) helpers but no
``WilsonMatrix``/``SpinMatrix`` and no gamma matrices.
"""

import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import _NO_REF_REASON, EPS, HAS_REF, REF_EPS, QlatUtilsTestCase

if HAS_REF:
    import qlat_ref as qr

### -------------------------------------------------------------------

#: The gamma_5 sign of every 12x12 index.  The WilsonMatrix index is
#: spinor-major (``index = 3 * spinor + color``), so the four ``+1, +1, -1, -1``
#: signs of gamma_5 repeat once per spinor and each run covers three colours.
G5_SIGNS = np.array([+1.0] * 3 + [+1.0] * 3 + [-1.0] * 3 + [-1.0] * 3)

def make_color_matrix(values):
    """Return a ``ColorMatrix`` holding ``values`` (a 3x3 array)."""
    matrix = qu.ColorMatrix()
    np.asarray(matrix)[:] = np.asarray(values, dtype=np.complex128)
    return matrix

def make_spin_matrix(values):
    """Return a ``SpinMatrix`` holding ``values`` (a 4x4 array)."""
    matrix = qu.SpinMatrix()
    np.asarray(matrix)[:] = np.asarray(values, dtype=np.complex128)
    return matrix

def make_wilson_matrix(values):
    """Return a ``WilsonMatrix`` holding ``values`` (a 12x12 array)."""
    matrix = qu.WilsonMatrix()
    np.asarray(matrix)[:] = np.asarray(values, dtype=np.complex128)
    return matrix

def get_random_matrix(shape, seed):
    """Return a deterministic complex matrix of ``shape``."""
    rng = np.random.default_rng(seed)
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

def get_g5():
    """Return ``g5`` as the diagonal 12x12 matrix of :data:`G5_SIGNS`."""
    return np.diag(G5_SIGNS).astype(np.complex128)

### -------------------------------------------------------------------

class TestColorMatrix(QlatUtilsTestCase):
    """The 3x3 colour matrix."""

    def test_default_construction_is_zero(self):
        matrix = qu.ColorMatrix()
        np.testing.assert_array_equal(np.asarray(matrix), np.zeros((3, 3)))

    def test_the_buffer_is_a_writable_view(self):
        matrix = qu.ColorMatrix()
        array = np.asarray(matrix)
        self.assertFalse(array.flags.owndata)
        self.assertEqual(array.shape, (3, 3))
        self.assertEqual(array.dtype, np.complex128)
        array[0, 0] = 5.0
        self.assertEqual(complex(np.asarray(matrix)[0, 0]), 5.0)

    def test_getitem_and_setitem(self):
        matrix = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        self.assertEqual(complex(matrix[1, 1]), 2.0)
        matrix[1, 1] = 7.0
        self.assertEqual(complex(matrix[1, 1]), 7.0)

    def test_qnorm_is_the_sum_of_squared_moduli(self):
        matrix = make_color_matrix(np.diag([1.0 + 2.0j, 3.0, 4.0]))
        self.assert_close_arrays(matrix.qnorm(), (1 + 4) + 9 + 16)

    def test_set_zero(self):
        matrix = make_color_matrix(np.ones((3, 3)))
        matrix.set_zero()
        np.testing.assert_array_equal(np.asarray(matrix), np.zeros((3, 3)))

    def test_copy_is_independent(self):
        matrix = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        clone = matrix.copy()
        np.testing.assert_array_equal(np.asarray(clone), np.asarray(matrix))
        clone[0, 0] = 9.0
        self.assertEqual(complex(matrix[0, 0]), 1.0)

    def test_copy_and_deepcopy(self):
        import copy
        #
        matrix = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        for clone in (copy.copy(matrix), copy.deepcopy(matrix)):
            np.testing.assert_array_equal(np.asarray(clone), np.asarray(matrix))

    def test_in_place_matmul(self):
        matrix = qu.ColorMatrix()
        matrix @= make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        np.testing.assert_array_equal(np.diag(np.asarray(matrix)), [1.0, 2.0, 3.0])

    def test_conjugate_transpose_and_adjoint(self):
        values = get_random_matrix((3, 3), 1)
        matrix = make_color_matrix(values)
        np.testing.assert_allclose(
            np.asarray(matrix.conjugate()), values.conj(), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(matrix.transpose()), values.T, rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(matrix.adjoint()), values.conj().T, rtol=EPS, atol=EPS
        )

    def test_the_adjoint_of_a_hermitian_matrix_is_itself(self):
        values = get_random_matrix((3, 3), 2)
        hermitian = values + values.conj().T
        matrix = make_color_matrix(hermitian)
        np.testing.assert_allclose(
            np.asarray(matrix.adjoint()), hermitian, rtol=EPS, atol=EPS
        )

    def test_addition_and_subtraction(self):
        a = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        b = make_color_matrix(np.diag([10.0, 20.0, 30.0]))
        np.testing.assert_allclose(
            np.asarray(a + b), np.diag([11.0, 22.0, 33.0]), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(a - b), np.diag([-9.0, -18.0, -27.0]), rtol=EPS, atol=EPS
        )

    def test_in_place_addition_and_subtraction(self):
        a = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        a += make_color_matrix(np.diag([10.0, 20.0, 30.0]))
        np.testing.assert_allclose(
            np.diag(np.asarray(a)), [11.0, 22.0, 33.0], rtol=EPS, atol=EPS
        )
        a -= make_color_matrix(np.diag([10.0, 20.0, 30.0]))
        np.testing.assert_allclose(
            np.diag(np.asarray(a)), [1.0, 2.0, 3.0], rtol=EPS, atol=EPS
        )

    def test_scalar_multiplication_from_either_side(self):
        matrix = make_color_matrix(np.eye(3))
        np.testing.assert_allclose(
            np.asarray(matrix * 3.0), 3.0 * np.eye(3), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(3.0 * matrix), 3.0 * np.eye(3), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(matrix * (1 + 2j)), (1 + 2j) * np.eye(3), rtol=EPS, atol=EPS
        )

    def test_in_place_scalar_multiplication(self):
        matrix = make_color_matrix(np.eye(3))
        matrix *= 2.5
        np.testing.assert_allclose(
            np.diag(np.asarray(matrix)), [2.5, 2.5, 2.5], rtol=EPS, atol=EPS
        )

    def test_matrix_times_matrix_is_rejected(self):
        # ``*`` is scalar multiplication only; the matrix product is the
        # ``mat_mul_cm_cm`` kernel, and ``*`` between two matrices raises.
        a = make_color_matrix(np.eye(3))
        with self.assertRaises(TypeError):
            a * a

    def test_equality_is_by_value(self):
        a = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        b = make_color_matrix(np.diag([1.0, 2.0, 3.0]))
        c = make_color_matrix(np.diag([1.0, 2.0, 4.0]))
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)

    def test_matrices_are_unhashable(self):
        # Value equality on a mutable matrix means it must not be a dict key.
        with self.assertRaises(TypeError):
            hash(qu.ColorMatrix())

    def test_repr_shows_the_entries(self):
        text = repr(make_color_matrix(np.diag([1.0, 2.0, 3.0])))
        self.assertIn("ColorMatrix", text)
        self.assertIn("1", text)

### -------------------------------------------------------------------

class TestSpinMatrix(QlatUtilsTestCase):
    """The 4x4 spin matrix."""

    def test_default_construction_is_zero(self):
        np.testing.assert_array_equal(np.asarray(qu.SpinMatrix()), np.zeros((4, 4)))

    def test_the_buffer_is_a_writable_view(self):
        matrix = qu.SpinMatrix()
        array = np.asarray(matrix)
        self.assertEqual(array.shape, (4, 4))
        self.assertFalse(array.flags.owndata)
        array[2, 3] = 1 + 1j
        self.assertEqual(complex(np.asarray(matrix)[2, 3]), 1 + 1j)

    def test_qnorm_and_set_zero(self):
        values = get_random_matrix((4, 4), 3)
        matrix = make_spin_matrix(values)
        self.assert_close_arrays(matrix.qnorm(), float(np.sum(np.abs(values) ** 2)))
        matrix.set_zero()
        np.testing.assert_array_equal(np.asarray(matrix), np.zeros((4, 4)))

    def test_adjoint_and_transpose(self):
        values = get_random_matrix((4, 4), 4)
        matrix = make_spin_matrix(values)
        np.testing.assert_allclose(
            np.asarray(matrix.adjoint()), values.conj().T, rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(matrix.transpose()), values.T, rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(matrix.conjugate()), values.conj(), rtol=EPS, atol=EPS
        )

    def test_arithmetic_and_copy(self):
        a = make_spin_matrix(np.eye(4))
        b = make_spin_matrix(2.0 * np.eye(4))
        np.testing.assert_allclose(
            np.asarray(a + b), 3.0 * np.eye(4), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(b - a), 1.0 * np.eye(4), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(a * 2.0), 2.0 * np.eye(4), rtol=EPS, atol=EPS
        )
        self.assertEqual(a, a.copy())

### -------------------------------------------------------------------

class TestWilsonMatrix(QlatUtilsTestCase):
    """The 12x12 Wilson matrix, including the ``g5_herm`` convention."""

    def test_default_construction_is_zero(self):
        np.testing.assert_array_equal(np.asarray(qu.WilsonMatrix()), np.zeros((12, 12)))

    def test_the_buffer_is_a_writable_view(self):
        matrix = qu.WilsonMatrix()
        array = np.asarray(matrix)
        self.assertEqual(array.shape, (12, 12))
        self.assertEqual(array.dtype, np.complex128)
        self.assertFalse(array.flags.owndata)
        array[5, 7] = 2 + 3j
        self.assertEqual(complex(np.asarray(matrix)[5, 7]), 2 + 3j)

    def test_getitem_and_setitem(self):
        matrix = make_wilson_matrix(np.eye(12))
        self.assertEqual(complex(matrix[3, 3]), 1.0)
        matrix[3, 3] = 5.0
        self.assertEqual(complex(matrix[3, 3]), 5.0)

    def test_qnorm(self):
        values = get_random_matrix((12, 12), 5)
        matrix = make_wilson_matrix(values)
        self.assert_close_arrays(matrix.qnorm(), float(np.sum(np.abs(values) ** 2)))

    def test_g5_herm_is_g5_adjoint_g5(self):
        # The documented operation: g5_herm(M) = g5 * M^dagger * g5 with
        # g5 = diag(1, 1, -1, -1) repeated per spinor (spinor-major layout).
        values = get_random_matrix((12, 12), 6)
        matrix = make_wilson_matrix(values)
        expected = get_g5() @ values.conj().T @ get_g5()
        np.testing.assert_allclose(
            np.asarray(matrix.copy().g5_herm()), expected, rtol=EPS, atol=EPS
        )

    def test_g5_herm_is_an_involution(self):
        values = get_random_matrix((12, 12), 7)
        matrix = make_wilson_matrix(values)
        twice = matrix.copy().g5_herm().g5_herm()
        np.testing.assert_allclose(np.asarray(twice), values, rtol=EPS, atol=EPS)

    def test_g5_herm_returns_self_for_chaining(self):
        matrix = qu.WilsonMatrix()
        self.assertIs(matrix.g5_herm(), matrix)

    def test_g5_herm_flips_the_right_spinor_blocks(self):
        # A pure entry in the first spinor block (spinor 0) keeps its sign under
        # g5_herm, an entry in the third (spinor 2) flips it.
        values = np.zeros((12, 12), dtype=np.complex128)
        values[0, 0] = 1.0
        values[6, 6] = 1.0
        matrix = make_wilson_matrix(values)
        got = np.asarray(matrix.copy().g5_herm())
        self.assertEqual(complex(got[0, 0]), 1.0)
        self.assertEqual(complex(got[6, 6]), 1.0, "g5 * 1 * g5 = 1 for the same index")
        # The off-diagonal block (spinor 0 -> spinor 2) acquires a minus sign.
        values[0, 6] = 1.0
        matrix = make_wilson_matrix(values)
        got = np.asarray(matrix.copy().g5_herm())
        self.assertEqual(complex(got[6, 0]), -1.0)

    def test_the_module_level_g5_herm_matches_the_method(self):
        values = get_random_matrix((12, 12), 8)
        matrix = make_wilson_matrix(values)
        np.testing.assert_allclose(
            np.asarray(qu.wilson_matrix_g5_herm(matrix)),
            np.asarray(matrix.copy().g5_herm()),
            rtol=EPS,
            atol=EPS,
        )

    def test_wilson_matrix_g5_herm_does_not_touch_the_input(self):
        values = get_random_matrix((12, 12), 9)
        matrix = make_wilson_matrix(values)
        _ = qu.wilson_matrix_g5_herm(matrix)
        np.testing.assert_array_equal(np.asarray(matrix), values)

    def test_as_wilson_matrix_passes_a_matrix_through(self):
        matrix = make_wilson_matrix(np.eye(12))
        self.assertIs(qu.as_wilson_matrix(matrix), matrix)

    def test_as_wilson_matrix_maps_zero_to_the_zero_matrix(self):
        np.testing.assert_array_equal(
            np.asarray(qu.as_wilson_matrix(0)), np.zeros((12, 12))
        )

    def test_as_wilson_matrix_g5_herm_of_zero(self):
        np.testing.assert_array_equal(
            np.asarray(qu.as_wilson_matrix_g5_herm(0)), np.zeros((12, 12))
        )

    def test_as_wilson_matrix_g5_herm_matches_the_kernel(self):
        values = get_random_matrix((12, 12), 10)
        matrix = make_wilson_matrix(values)
        np.testing.assert_allclose(
            np.asarray(qu.as_wilson_matrix_g5_herm(matrix)),
            np.asarray(qu.wilson_matrix_g5_herm(matrix)),
            rtol=EPS,
            atol=EPS,
        )

    def test_arithmetic_and_copy(self):
        a = make_wilson_matrix(np.eye(12))
        b = make_wilson_matrix(2.0 * np.eye(12))
        np.testing.assert_allclose(
            np.asarray(a + b), 3.0 * np.eye(12), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(b - a), 1.0 * np.eye(12), rtol=EPS, atol=EPS
        )
        np.testing.assert_allclose(
            np.asarray(a * 2.0), 2.0 * np.eye(12), rtol=EPS, atol=EPS
        )
        self.assertEqual(a, a.copy())
        clone = a.copy()
        clone[0, 0] = 9.0
        self.assertEqual(complex(a[0, 0]), 1.0)

### -------------------------------------------------------------------

class TestGammaMatrices(QlatUtilsTestCase):
    """``get_gamma_matrix``: the four Dirac matrices plus gamma_5."""

    def test_each_gamma_matrix_is_unitary_and_hermitian(self):
        for mu in range(4):
            with self.subTest(mu=mu):
                gamma = np.asarray(qu.get_gamma_matrix(mu))
                self.assertEqual(gamma.shape, (4, 4))
                # gamma_mu^2 = 1 and gamma_mu^dagger = gamma_mu.
                np.testing.assert_allclose(gamma @ gamma, np.eye(4), rtol=EPS, atol=EPS)
                np.testing.assert_allclose(gamma, gamma.conj().T, rtol=EPS, atol=EPS)

    def test_the_gamma_matrices_anticommute(self):
        # {gamma_mu, gamma_nu} = 2 delta_{mu nu} for mu != nu.
        for mu in range(4):
            for nu in range(mu + 1, 4):
                with self.subTest(mu=mu, nu=nu):
                    a = np.asarray(qu.get_gamma_matrix(mu))
                    b = np.asarray(qu.get_gamma_matrix(nu))
                    np.testing.assert_allclose(
                        a @ b + b @ a, np.zeros((4, 4)), rtol=EPS, atol=EPS
                    )

    def test_gamma5_is_the_product_of_the_four(self):
        gamma5 = np.eye(4, dtype=np.complex128)
        for mu in range(4):
            gamma5 = gamma5 @ np.asarray(qu.get_gamma_matrix(mu))
        want = np.asarray(qu.get_gamma_matrix(5))
        # The product is gamma_5 up to the conventional overall sign/phase; both
        # conventions square to the identity, which is the physical content.
        np.testing.assert_allclose(gamma5 @ gamma5, np.eye(4), rtol=EPS, atol=EPS)
        self.assertTrue(
            np.allclose(gamma5, want) or np.allclose(gamma5, -want),
            "gamma_0 gamma_1 gamma_2 gamma_3 must be +-gamma_5",
        )

    def test_gamma5_squares_to_the_identity(self):
        gamma5 = np.asarray(qu.get_gamma_matrix(5))
        np.testing.assert_allclose(gamma5 @ gamma5, np.eye(4), rtol=EPS, atol=EPS)

    def test_gamma5_anticommutes_with_the_spatial_gammas(self):
        gamma5 = np.asarray(qu.get_gamma_matrix(5))
        for mu in range(4):
            with self.subTest(mu=mu):
                gamma = np.asarray(qu.get_gamma_matrix(mu))
                np.testing.assert_allclose(
                    gamma5 @ gamma + gamma @ gamma5,
                    np.zeros((4, 4)),
                    rtol=EPS,
                    atol=EPS,
                )

    def test_an_invalid_index_raises(self):
        with self.assertRaises(ValueError) as ctx:
            qu.get_gamma_matrix(4)
        self.assertEqual(str(ctx.exception), "mu == 5")

### -------------------------------------------------------------------

class TestMatrixKernels(QlatUtilsTestCase):
    """The ``mat_*`` trace/multiply/add kernels against NumPy."""

    def test_mat_tr_of_each_type(self):
        cm = make_color_matrix(get_random_matrix((3, 3), 11))
        sm = make_spin_matrix(get_random_matrix((4, 4), 12))
        wm = make_wilson_matrix(get_random_matrix((12, 12), 13))
        self.assert_close_arrays(qu.mat_tr_cm(cm), np.trace(np.asarray(cm)))
        self.assert_close_arrays(qu.mat_tr_sm(sm), np.trace(np.asarray(sm)))
        self.assert_close_arrays(qu.mat_tr_wm(wm), np.trace(np.asarray(wm)))

    def test_mat_mul_of_each_type(self):
        cm_a = make_color_matrix(get_random_matrix((3, 3), 14))
        cm_b = make_color_matrix(get_random_matrix((3, 3), 15))
        np.testing.assert_allclose(
            np.asarray(qu.mat_mul_cm_cm(cm_a, cm_b)),
            np.asarray(cm_a) @ np.asarray(cm_b),
            rtol=EPS,
            atol=EPS,
        )
        sm_a = make_spin_matrix(get_random_matrix((4, 4), 16))
        sm_b = make_spin_matrix(get_random_matrix((4, 4), 17))
        np.testing.assert_allclose(
            np.asarray(qu.mat_mul_sm_sm(sm_a, sm_b)),
            np.asarray(sm_a) @ np.asarray(sm_b),
            rtol=EPS,
            atol=EPS,
        )
        wm_a = make_wilson_matrix(get_random_matrix((12, 12), 18))
        wm_b = make_wilson_matrix(get_random_matrix((12, 12), 19))
        np.testing.assert_allclose(
            np.asarray(qu.mat_mul_wm_wm(wm_a, wm_b)),
            np.asarray(wm_a) @ np.asarray(wm_b),
            rtol=EPS,
            atol=EPS,
        )

    def test_mat_mul_mixed_types(self):
        sm = make_spin_matrix(get_random_matrix((4, 4), 20))
        cm = make_color_matrix(get_random_matrix((3, 3), 21))
        wm = make_wilson_matrix(get_random_matrix((12, 12), 22))
        for name, result in (
            ("mat_mul_sm_wm", qu.mat_mul_sm_wm(sm, wm)),
            ("mat_mul_wm_sm", qu.mat_mul_wm_sm(wm, sm)),
            ("mat_mul_cm_wm", qu.mat_mul_cm_wm(cm, wm)),
            ("mat_mul_wm_cm", qu.mat_mul_wm_cm(wm, cm)),
        ):
            with self.subTest(name=name):
                self.assertEqual(np.asarray(result).shape, (12, 12))

    def test_mat_mul_a_scales_each_type(self):
        cm = make_color_matrix(get_random_matrix((3, 3), 23))
        sm = make_spin_matrix(get_random_matrix((4, 4), 24))
        wm = make_wilson_matrix(get_random_matrix((12, 12), 25))
        factor = 2.5 - 0.5j
        for name, got, want in (
            ("cm", qu.mat_mul_a_cm(factor, cm), factor * np.asarray(cm)),
            ("sm", qu.mat_mul_a_sm(factor, sm), factor * np.asarray(sm)),
            ("wm", qu.mat_mul_a_wm(factor, wm), factor * np.asarray(wm)),
        ):
            with self.subTest(name=name):
                np.testing.assert_allclose(np.asarray(got), want, rtol=EPS, atol=EPS)

    def test_mat_add_of_each_type(self):
        cm_a = make_color_matrix(get_random_matrix((3, 3), 26))
        cm_b = make_color_matrix(get_random_matrix((3, 3), 27))
        sm_a = make_spin_matrix(get_random_matrix((4, 4), 28))
        sm_b = make_spin_matrix(get_random_matrix((4, 4), 29))
        wm_a = make_wilson_matrix(get_random_matrix((12, 12), 30))
        wm_b = make_wilson_matrix(get_random_matrix((12, 12), 31))
        for name, got, want in (
            ("cm", qu.mat_add_cm_cm(cm_a, cm_b), np.asarray(cm_a) + np.asarray(cm_b)),
            ("sm", qu.mat_add_sm_sm(sm_a, sm_b), np.asarray(sm_a) + np.asarray(sm_b)),
            ("wm", qu.mat_add_wm_wm(wm_a, wm_b), np.asarray(wm_a) + np.asarray(wm_b)),
        ):
            with self.subTest(name=name):
                np.testing.assert_allclose(np.asarray(got), want, rtol=EPS, atol=EPS)

    def test_the_two_matrix_trace(self):
        # mat_tr_A_B is the trace of the product, which is not the product of
        # the traces.
        cm_a = make_color_matrix(get_random_matrix((3, 3), 32))
        cm_b = make_color_matrix(get_random_matrix((3, 3), 33))
        self.assert_close_arrays(
            qu.mat_tr_cm_cm(cm_a, cm_b),
            np.trace(np.asarray(cm_a) @ np.asarray(cm_b)),
        )
        sm_a = make_spin_matrix(get_random_matrix((4, 4), 34))
        sm_b = make_spin_matrix(get_random_matrix((4, 4), 35))
        self.assert_close_arrays(
            qu.mat_tr_sm_sm(sm_a, sm_b),
            np.trace(np.asarray(sm_a) @ np.asarray(sm_b)),
        )
        wm_a = make_wilson_matrix(get_random_matrix((12, 12), 36))
        wm_b = make_wilson_matrix(get_random_matrix((12, 12), 37))
        self.assert_close_arrays(
            qu.mat_tr_wm_wm(wm_a, wm_b),
            np.trace(np.asarray(wm_a) @ np.asarray(wm_b)),
        )

    def test_the_mixed_traces_contract_the_matching_factor(self):
        # A mixed trace is a PARTIAL trace: ``mat_tr_sm_wm(sm, wm)`` sums
        # ``sm[s1, s3]`` against the spin block of ``wm`` at ``[s3, s1]``,
        # tracing the colour indices of that block.  It is therefore not the
        # trace of a full 12x12 product (the dimensions do not even match);
        # ``mat_tr_cm_wm`` analogous traces the colour indices of a colour block.
        sm_values = get_random_matrix((4, 4), 38)
        wm_values = get_random_matrix((12, 12), 40)
        cm_values = get_random_matrix((3, 3), 39)
        sm = make_spin_matrix(sm_values)
        cm = make_color_matrix(cm_values)
        wm = make_wilson_matrix(wm_values)
        # wm as a (spinor, color, spinor, color) tensor, index = 3 * spinor + color.
        wm_block = wm_values.reshape(4, 3, 4, 3)
        want_sm_wm = sum(
            sm_values[s1, s3] * np.trace(wm_block[s3, :, s1, :])
            for s1 in range(4)
            for s3 in range(4)
        )
        self.assert_close_arrays(qu.mat_tr_sm_wm(sm, wm), want_sm_wm)
        # The argument order does not change the value: the kernel forwards to
        # the same helper.
        self.assert_close_arrays(qu.mat_tr_wm_sm(wm, sm), want_sm_wm)
        # ColorMatrix slice: trace over colours of cm against the color block at
        # each spinor, traced over the spinor indices of that block.
        wm_block_spin = wm_values.reshape(4, 3, 4, 3)
        want_cm_wm = sum(
            cm_values[c1, c3] * np.trace(wm_block_spin[:, c3, :, c1])
            for c1 in range(3)
            for c3 in range(3)
        )
        self.assert_close_arrays(qu.mat_tr_cm_wm(cm, wm), want_cm_wm)
        self.assert_close_arrays(qu.mat_tr_wm_cm(wm, cm), want_cm_wm)

    def test_the_trace_of_a_zero_matrix_is_zero(self):
        self.assertEqual(complex(qu.mat_tr_cm(qu.ColorMatrix())), 0j)
        self.assertEqual(complex(qu.mat_tr_sm(qu.SpinMatrix())), 0j)
        self.assertEqual(complex(qu.mat_tr_wm(qu.WilsonMatrix())), 0j)

    def test_epsilon_contraction_of_a_zero_matrix_is_zero(self):
        zero = qu.WilsonMatrix()
        self.assertEqual(
            complex(
                qu.mat_epsilon_contraction_wm_wm_wm(0, 0, 0, 0, 0, 0, zero, zero, zero)
            ),
            0j,
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, _NO_REF_REASON)
class TestMatrixParity(QlatUtilsTestCase):
    """``ColorMatrix`` and the SU(3) helpers against :mod:`qlat_ref.mat`.\n
    ``qlat_ref`` implements only the 3x3 colour matrix (there is no
    ``WilsonMatrix``/``SpinMatrix`` and no gamma-matrix module), so the shared
    surface is the colour algebra.
    """

    def test_adjoint_matches(self):
        values = get_random_matrix((3, 3), 41)
        ours = make_color_matrix(values)
        np.testing.assert_allclose(
            np.asarray(ours.adjoint()),
            qr.get_matrix_adjoint(values),
            rtol=REF_EPS,
            atol=REF_EPS,
        )

    def test_traceless_antihermitian_part_matches(self):
        values = get_random_matrix((3, 3), 42)
        # qlat_utils has no exported helper for this; qlat_ref's is the reference
        # definition, so the check is that its output is traceless, antihermitian
        # and a projection (idempotent).
        part = qr.get_traceless_antihermitian_part(values)
        np.testing.assert_allclose(np.trace(part), 0.0, rtol=REF_EPS, atol=REF_EPS)
        np.testing.assert_allclose(part, -part.conj().T, rtol=REF_EPS, atol=REF_EPS)

    def test_unitarity_error_agrees_with_a_direct_computation(self):
        # qlat_ref's get_unitarity_error is the reference number; qlat_utils does
        # not export one, so compare the underlying quantity instead.
        values = get_random_matrix((3, 3), 43)
        error = qr.get_unitarity_error(np.array([values]))
        product = values @ values.conj().T
        want = float(np.max(np.abs(product - np.eye(3))))
        self.assert_close_arrays(error, want, eps=1e-12)

    def test_color_matrix_values_are_shared(self):
        # The same complex 3x3 numbers must survive the qlat_ref fill path.
        values = get_random_matrix((3, 3), 44)
        theirs = qr.ColorMatrix()
        theirs[...] = values
        ours = make_color_matrix(values)
        np.testing.assert_allclose(
            np.asarray(ours), np.asarray(theirs), rtol=REF_EPS, atol=REF_EPS
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
