"""
Tests of gauge-field smearing and the SU(3) projection: the APE
trace-maximizing projection (including its tolerance and non-convergence
contract), full APE, spatial APE, HYP, the mutation semantics and the plain
array input extension.\n
The numerical parity against a live ``qlat`` build is
``qlat/tests/test_ref_parity.py::TestSmearParity``; this module is qlat-free.
"""

import unittest

import numpy as np
import qlat_ref as qr
from qlat_ref import field as qf
from tests.helpers import SEED, TOTAL_SITE, get_max_difference, get_random_field

### -------------------------------------------------------------------

def _get_field(seed=SEED, total_site=TOTAL_SITE):
    """Return a deterministic random ``GaugeField`` for the smearing tests."""
    U = get_random_field(seed=seed, total_site=total_site)
    geo = qr.Geometry(qr.Coordinate(total_site))
    return qf.get_field_from_array(U, geo)

def _get_unit_field(total_site=TOTAL_SITE):
    """Return the unit ``GaugeField`` on ``total_site``."""
    geo = qr.Geometry(qr.Coordinate(total_site))
    gf = qr.GaugeField(geo)
    gf.set_unit()
    return gf

### -------------------------------------------------------------------

class TestSuProjection(unittest.TestCase):
    def test_projection_matches_ape_zero_and_is_unitary(self):
        gf = _get_field()
        projected = qr.gf_su_projection(gf)
        ape_zero = qr.gf_ape_smear(gf, 0.0, 1)
        self.assertIsInstance(projected, qr.GaugeField)
        self.assertLessEqual(get_max_difference(projected, ape_zero), 1e-13)
        self.assertLessEqual(qr.get_unitarity_error(projected), 1e-12)
        # Projecting an already-projected field is a no-op up to rounding.
        twice = qr.gf_su_projection(projected)
        self.assertLessEqual(qr.get_unitarity_error(twice), 1e-12)

    def test_projection_suits_non_unitary_fields(self):
        gf = _get_field(seed=SEED + 3)
        gf[:] = 1.3 * np.asarray(gf)
        self.assertGreater(qr.get_unitarity_error(gf), 1e-2)
        projected = qr.gf_su_projection(gf)
        self.assertLessEqual(qr.get_unitarity_error(projected), 1e-12)
        # The Gram-Schmidt step alone is a different map: the trace-maximizing
        # projection is the one the APE step uses.
        unitarized = gf.copy()
        unitarized.unitarize()
        self.assertGreater(get_max_difference(projected, unitarized), 1e-6)

    def test_tolerance_is_a_trace_gain_threshold(self):
        gf = _get_field(seed=SEED + 3)
        gf[:] = 1.3 * np.asarray(gf)
        tight = qr.gf_su_projection(gf, tolerance=1e-12)
        loose = qr.gf_su_projection(gf, tolerance=1e-2)
        # A looser trace-gain threshold stops the SU(2) sweeps earlier, so the
        # two projected fields differ; both are then unitarized.
        self.assertGreater(get_max_difference(tight, loose), 1e-8)
        self.assertLessEqual(qr.get_unitarity_error(tight), 1e-12)
        self.assertLessEqual(qr.get_unitarity_error(loose), 1e-12)

    def test_non_convergence_raises(self):
        # An exact unit field has zero trace gain, which is not below a zero
        # tolerance, so the sweep exhausts the iteration cap.  qlat's C++
        # implementation asserts there; the reference raises RuntimeError.
        gf = _get_unit_field((1, 1, 1, 1))
        with self.assertRaises(RuntimeError):
            qr.gf_su_projection(gf, tolerance=0.0)

    def test_input_is_not_mutated_and_plain_array_is_accepted(self):
        gf = _get_field(seed=SEED + 4)
        gf_before = np.array(np.asarray(gf))
        U = qf.get_array_from_field(gf)
        before = U.copy()
        projected = qr.gf_su_projection(gf)
        projected_from_array = qr.gf_su_projection(U)
        self.assertTrue(np.array_equal(U, before))
        self.assertTrue(np.array_equal(np.asarray(gf), gf_before))
        self.assertIsInstance(projected_from_array, qr.GaugeField)
        self.assertTrue(
            np.array_equal(np.asarray(projected), np.asarray(projected_from_array))
        )

    def test_gauge_field_su_projection_method_matches_the_kernel(self):
        gf = _get_field(seed=SEED + 5)
        gf[:] = 1.3 * np.asarray(gf)
        expected = qr.gf_su_projection(gf, tolerance=1e-4)
        before = np.array(np.asarray(gf))
        gf.su_projection(tolerance=1e-4)
        self.assertLessEqual(get_max_difference(gf, expected), 1e-13)
        self.assertFalse(np.array_equal(np.asarray(gf), before))
        self.assertLessEqual(qr.get_unitarity_error(gf), 1e-12)

### -------------------------------------------------------------------

class TestApeSmear(unittest.TestCase):
    def test_ape_returns_new_unitary_field_and_keeps_input(self):
        gf = _get_field(seed=SEED + 6)
        before = np.array(np.asarray(gf))
        out = qr.gf_ape_smear(gf, 0.5, 2)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        self.assertLessEqual(qr.get_unitarity_error(out), 1e-12)
        self.assertGreater(get_max_difference(out, gf), 1e-6)

    def test_num_step_zero_returns_an_unchanged_copy(self):
        gf = _get_field(seed=SEED + 6)
        out = qr.gf_ape_smear(gf, 0.5, 0)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(out), np.asarray(gf)))
        self.assertTrue(
            np.array_equal(np.asarray(qr.gf_ape_smear(gf, 0.5, -2)), np.asarray(gf))
        )

    def test_plain_array_input_matches_field_input(self):
        gf = _get_field(seed=SEED + 7)
        U = qf.get_array_from_field(gf)
        out_field = qr.gf_ape_smear(gf, 0.5, 2)
        out_array = qr.gf_ape_smear(U, 0.5, 2)
        self.assertIsInstance(out_array, qr.GaugeField)
        self.assertTrue(np.array_equal(np.asarray(out_field), np.asarray(out_array)))

class TestSpatialApeSmear(unittest.TestCase):
    def test_spatial_links_are_smeared_and_temporal_links_untouched(self):
        gf = _get_field(seed=SEED + 8)
        before = np.array(np.asarray(gf))
        out = qr.gf_ape_smear_spatial(gf, 0.5, 2)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        out_arr = np.asarray(out)
        self.assertFalse(np.array_equal(out_arr[:, :3], before[:, :3]))
        # Temporal links are left exactly unchanged, including no projection.
        self.assertTrue(np.array_equal(out_arr[:, 3], before[:, 3]))
        self.assertLessEqual(qr.get_unitarity_error(out), 1e-12)

    def test_temporal_links_are_untouched_even_when_non_unitary(self):
        gf = _get_unit_field()
        gf_arr = np.asarray(gf)
        gf_arr[:, 3] *= 1.3
        before = np.array(gf_arr)
        out = qr.gf_ape_smear_spatial(gf, 0.5, 3)
        out_arr = np.asarray(out)
        self.assertTrue(np.array_equal(out_arr[:, 3], before[:, 3]))
        self.assertGreater(qr.get_unitarity_error(out), 1e-2)

    def test_num_step_zero_and_plain_array_input(self):
        gf = _get_field(seed=SEED + 8)
        out0 = qr.gf_ape_smear_spatial(gf, 0.5, 0)
        self.assertTrue(np.array_equal(np.asarray(out0), np.asarray(gf)))
        U = qf.get_array_from_field(gf)
        out_field = qr.gf_ape_smear_spatial(gf, 0.5, 2)
        out_array = qr.gf_ape_smear_spatial(U, 0.5, 2)
        self.assertTrue(np.array_equal(np.asarray(out_field), np.asarray(out_array)))

class TestHypSmear(unittest.TestCase):
    def test_hyp_returns_new_unitary_field_and_keeps_input(self):
        gf = _get_field(seed=SEED + 9)
        before = np.array(np.asarray(gf))
        out = qr.gf_hyp_smear(gf, 0.75, 0.6, 0.3, 2)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        self.assertLessEqual(qr.get_unitarity_error(out), 1e-12)
        self.assertGreater(get_max_difference(out, gf), 1e-6)

    def test_zero_alphas_reduce_to_su_projection(self):
        gf = _get_field(seed=SEED + 9)
        gf[:] = 1.3 * np.asarray(gf)
        out = qr.gf_hyp_smear(gf, 0.0, 0.0, 0.0, 1)
        expected = qr.gf_su_projection(gf)
        self.assertLessEqual(get_max_difference(out, expected), 1e-13)

    def test_num_step_zero_and_plain_array_input(self):
        gf = _get_field(seed=SEED + 10)
        out0 = qr.gf_hyp_smear(gf, 0.75, 0.6, 0.3, 0)
        self.assertTrue(np.array_equal(np.asarray(out0), np.asarray(gf)))
        U = qf.get_array_from_field(gf)
        out_field = qr.gf_hyp_smear(gf, 0.75, 0.6, 0.3, 1)
        out_array = qr.gf_hyp_smear(U, 0.75, 0.6, 0.3, 1)
        self.assertTrue(np.array_equal(np.asarray(out_field), np.asarray(out_array)))
