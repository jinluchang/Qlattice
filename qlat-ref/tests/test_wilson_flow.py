"""
Tests of Wilson flow, stout smearing, the energy density and the in-place flow
driver: mutation semantics, the Euler and Runge-Kutta integrators, the
rectangle coefficient ``c1``, the energy-density normalization and the
``FieldRealD`` layout.\n
The numerical parity against a live ``qlat`` build is
``qlat/tests/test_ref_parity.py::TestWilsonFlowParity``; this module is
qlat-free.
"""

import unittest

import numpy as np
import qlat_ref as qr
from qlat_ref import field as qf
from tests.helpers import SEED, TOTAL_SITE, get_max_difference, get_random_field

### -------------------------------------------------------------------

def _get_field(seed=SEED, total_site=TOTAL_SITE):
    """Return a deterministic random ``GaugeField`` for the flow tests."""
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

class TestStoutSmear(unittest.TestCase):
    def test_stout_equals_repeated_euler_flow_steps(self):
        gf = _get_field(seed=SEED + 20)
        eps = 0.05
        stout = qr.gf_stout_smear(gf, eps, 3)
        cur = gf
        for _ in range(3):
            cur = qr.gf_wilson_flow_step(cur, eps, wilson_flow_integrator_type="euler")
        self.assertLessEqual(get_max_difference(stout, cur), 1e-13)

    def test_stout_is_non_mutating_and_unitary(self):
        gf = _get_field(seed=SEED + 20)
        before = np.array(np.asarray(gf))
        out = qr.gf_stout_smear(gf, 0.1, 2)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        self.assertLessEqual(qr.get_unitarity_error(out), 1e-12)
        self.assertGreater(get_max_difference(out, gf), 1e-6)

    def test_num_step_zero_and_plain_array_input(self):
        gf = _get_field(seed=SEED + 21)
        out0 = qr.gf_stout_smear(gf, 0.1, 0)
        self.assertTrue(np.array_equal(np.asarray(out0), np.asarray(gf)))
        U = qf.get_array_from_field(gf)
        out_field = qr.gf_stout_smear(gf, 0.1, 2)
        out_array = qr.gf_stout_smear(U, 0.1, 2)
        self.assertTrue(np.array_equal(np.asarray(out_field), np.asarray(out_array)))

### -------------------------------------------------------------------

class TestWilsonFlowStep(unittest.TestCase):
    def test_step_is_non_mutating_and_returns_new_unitary_field(self):
        gf = _get_field(seed=SEED + 22)
        before = np.array(np.asarray(gf))
        out = qr.gf_wilson_flow_step(gf, 0.1)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        self.assertLessEqual(qr.get_unitarity_error(out), 1e-12)
        self.assertGreater(get_max_difference(out, gf), 1e-6)

    def test_default_integrator_is_runge_kutta(self):
        gf = _get_field(seed=SEED + 22)
        out_default = qr.gf_wilson_flow_step(gf, 0.1)
        out_rk = qr.gf_wilson_flow_step(
            gf, 0.1, wilson_flow_integrator_type="runge-kutta"
        )
        out_euler = qr.gf_wilson_flow_step(gf, 0.1, wilson_flow_integrator_type="euler")
        self.assertLessEqual(get_max_difference(out_default, out_rk), 1e-14)
        self.assertGreater(get_max_difference(out_rk, out_euler), 1e-6)

    def test_c1_rectangle_term_changes_the_step(self):
        gf = _get_field(seed=SEED + 22)
        out0 = qr.gf_wilson_flow_step(gf, 0.05, c1=0.0)
        out1 = qr.gf_wilson_flow_step(gf, 0.05, c1=-0.331)
        self.assertGreater(get_max_difference(out0, out1), 1e-6)
        self.assertLessEqual(qr.get_unitarity_error(out1), 1e-12)

    def test_unknown_integrator_raises_value_error(self):
        gf = _get_field(seed=SEED + 22)
        before = np.array(np.asarray(gf))
        for bad in ("bad", "rk3", ""):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError) as context:
                    qr.gf_wilson_flow_step(gf, 0.1, wilson_flow_integrator_type=bad)
                message = str(context.exception)
                self.assertIn("unknown wilson_flow_integrator_type", message)
                self.assertIn("accepted values are", message)
        self.assertTrue(np.array_equal(np.asarray(gf), before))

    def test_plain_array_input_matches_field_input(self):
        gf = _get_field(seed=SEED + 23)
        U = qf.get_array_from_field(gf)
        out_field = qr.gf_wilson_flow_step(gf, 0.1, c1=0.1)
        out_array = qr.gf_wilson_flow_step(U, 0.1, c1=0.1)
        self.assertIsInstance(out_array, qr.GaugeField)
        self.assertTrue(np.array_equal(np.asarray(out_field), np.asarray(out_array)))

### -------------------------------------------------------------------

class TestEnergyDensity(unittest.TestCase):
    def test_unit_field_has_zero_energy_density(self):
        gf = _get_unit_field()
        self.assertLessEqual(abs(qr.gf_energy_density(gf)), 1e-14)
        field = qr.gf_energy_density_field(gf)
        self.assertIsInstance(field, qr.FieldRealD)
        arr = np.asarray(field)
        self.assertEqual(arr.shape, (gf.n_sites, 1))
        self.assertEqual(arr.dtype, np.float64)
        self.assertEqual(field.multiplicity, 1)
        self.assertLessEqual(float(np.max(np.abs(arr))), 1e-14)

    def test_energy_density_field_matches_the_scalar_average(self):
        gf = _get_field(seed=SEED + 24)
        before = np.array(np.asarray(gf))
        field = qr.gf_energy_density_field(gf)
        scalar = qr.gf_energy_density(gf)
        arr = np.asarray(field)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        self.assertGreater(scalar, 1e-6)
        self.assertAlmostEqual(float(np.sum(arr)) / gf.n_sites, scalar, places=13)
        self.assertLessEqual(
            get_max_difference(np.asarray(qr.gf_energy_density_field(gf)), arr), 0.0
        )

    def test_energy_density_field_uses_first_coordinate_fastest_order(self):
        total_site = (2, 3, 2, 2)
        gf = _get_field(seed=SEED + 25, total_site=total_site)
        U = qf.get_array_from_field(gf)
        site_energy = qr.wilson_flow._get_energy_density_site(U)
        expected = site_energy.reshape((gf.n_sites, 1), order="F")
        field = qr.gf_energy_density_field(gf)
        self.assertTrue(np.array_equal(np.asarray(field), expected))
        # The asymmetric lattice makes the order observable: a C-order flatten
        # of the same site field is a different ordering.
        self.assertFalse(np.array_equal(expected, site_energy.reshape((gf.n_sites, 1))))

    def test_plain_array_input_matches_field_input(self):
        gf = _get_field(seed=SEED + 26)
        U = qf.get_array_from_field(gf)
        self.assertEqual(qr.gf_energy_density(U), qr.gf_energy_density(gf))
        field_array = qr.gf_energy_density_field(U)
        field = qr.gf_energy_density_field(gf)
        self.assertTrue(np.array_equal(np.asarray(field_array), np.asarray(field)))

### -------------------------------------------------------------------

class TestGfWilsonFlow(unittest.TestCase):
    def test_driver_mutates_in_place_and_returns_energy_list(self):
        gf = _get_field(seed=SEED + 27)
        start = _get_field(seed=SEED + 27)
        original = np.array(np.asarray(gf))
        energies = qr.gf_wilson_flow(gf, 0.1, 2)
        self.assertIsInstance(energies, list)
        self.assertEqual(len(energies), 2)
        self.assertTrue(all(isinstance(e, float) for e in energies))
        self.assertFalse(np.array_equal(np.asarray(gf), original))
        # Compare with the explicit repeated non-mutating steps.
        cur = start
        expected_energies = []
        for _ in range(2):
            cur = qr.gf_wilson_flow_step(cur, 0.05)
            expected_energies.append(qr.gf_energy_density(cur))
        self.assertLessEqual(get_max_difference(gf, cur), 1e-13)
        self.assertLessEqual(
            max(abs(a - b) for a, b in zip(energies, expected_energies)), 1e-13
        )

    def test_euler_and_c1_driver_paths(self):
        for kwargs in (
            {"wilson_flow_integrator_type": "euler"},
            {"c1": -0.331},
        ):
            with self.subTest(kwargs=kwargs):
                gf = _get_field(seed=SEED + 28)
                start = _get_field(seed=SEED + 28)
                energies = qr.gf_wilson_flow(gf, 0.1, 2, **kwargs)
                cur = start
                expected = []
                for _ in range(2):
                    cur = qr.gf_wilson_flow_step(cur, 0.05, **kwargs)
                    expected.append(qr.gf_energy_density(cur))
                self.assertLessEqual(get_max_difference(gf, cur), 1e-13)
                self.assertLessEqual(
                    max(abs(a - b) for a, b in zip(energies, expected)), 1e-13
                )

    def test_plain_array_is_mutated_in_place(self):
        gf = _get_field(seed=SEED + 29)
        U = qf.get_array_from_field(gf)
        start = U.copy()
        energies = qr.gf_wilson_flow(U, 0.1, 2)
        cur = start
        for _ in range(2):
            cur = qf.get_array_from_field(qr.gf_wilson_flow_step(cur, 0.05))
        self.assertLessEqual(get_max_difference(U, cur), 1e-13)
        self.assertEqual(len(energies), 2)
        # Plain-array and GaugeField runs agree bit for bit.
        gf2 = qf.get_field_from_array(start, gf.geo)
        qr.gf_wilson_flow(gf2, 0.1, 2)
        self.assertTrue(np.array_equal(qf.get_array_from_field(gf2), U))

    def test_existing_flow_time_does_not_change_the_flow(self):
        gf_a = _get_field(seed=SEED + 30)
        gf_b = _get_field(seed=SEED + 30)
        energies_a = qr.gf_wilson_flow(gf_a, 0.1, 2)
        energies_b = qr.gf_wilson_flow(gf_b, 0.1, 2, existing_flow_time=0.5)
        self.assertTrue(np.array_equal(np.asarray(gf_a), np.asarray(gf_b)))
        self.assertEqual(energies_a, energies_b)

    def test_unknown_integrator_raises_even_for_zero_steps(self):
        gf = _get_field(seed=SEED + 31)
        before = np.array(np.asarray(gf))
        with self.assertRaises(ValueError) as context:
            qr.gf_wilson_flow(gf, 0.1, 0, wilson_flow_integrator_type="bad")
        self.assertIn("unknown wilson_flow_integrator_type", str(context.exception))
        self.assertTrue(np.array_equal(np.asarray(gf), before))
