"""
Numerical parity of :mod:`qlat` against the pure-NumPy :mod:`qlat_ref`.\n
These tests are the executable form of the parity claim: for every shared name
the *value* must agree with ``qlat_ref`` wherever the operation is deterministic.
They live here, in the package that depends on ``qlat_ref``, and not in
``qlat-ref/tests/``: the reference package must stay importable with nothing but
``numpy``, so a test file that imports ``qlat`` -- and starts MPI -- cannot be
part of its suite.  Every class therefore skips with a one-line reason when
``qlat_ref`` is absent instead of failing collection.\n
Intentional deviations are listed in :data:`DEVIATIONS` with a rationale and are
checked *as* deviations -- never silently skipped.  Anything not listed there
must match.\n
Rank agnosticism
----------------
The reference package is single-process and always holds the whole lattice,
while ``qlat`` distributes it over ``q.get_num_node()`` ranks.  Every comparison
below therefore goes through the helpers of :mod:`tests.helpers`, which reassemble
the global array (:func:`tests.helpers.gather_field_array`) or compare a reduced
scalar, so the module passes at one rank and at several.  The only exception is
:meth:`TestGaugeFixingParity.test_gauge_action_value`'s rectangle term, which
needs each node to own at least two sites per direction; it skips (with a reason)
on a distribution that does not provide that, because qlat's expanded geometry
cannot reach a next-nearest neighbour across a single-site node direction.\n
Run with::
    cd qlat && python3 -m unittest tests.test_ref_parity -v
    mpiexec -n 2 --oversubscribe --bind-to none python3 -m unittest tests.test_ref_parity -v
"""

import inspect
import unittest

import numpy as np

import qlat as q

from .helpers import (
    EPS,
    HAS_REF,
    NO_REF_REASON,
    SEED,
    TRAJECTORY_EPS,
    begin_mpi_once,
    collective_tmp_path,
    gather_field_array,
    gather_site_major_array,
    get_geometry,
    get_global_hamilton_node,
    get_global_momentum_hamilton_node,
    get_max_difference,
    get_total_site,
    qr,
    qr_field,
    remove_tmp_dir,
)

### -------------------------------------------------------------------

#: The intentional behavioural deviations, name -> reason.  A key must be a name
#: that exists in *both* packages: a deviation is about behaviour, never about a
#: missing or invented interface (that is ``test_ref_interface_parity.py``).
DEVIATIONS = {
    "fix_gauge": "qlat_ref adds an extra 'dirs' key to info; every qlat key is present",
    "fix_coulomb_gauge": (
        "qlat_ref fixes the CORRECT spatial directions (0, 1, 2) instead of"
        " qlat's (1, 2, 3). Component 3 is time in qlat's own convention"
        " (total_site = (Lx, Ly, Lz, Lt); Geometry::spatial_volume divides out"
        " component 3; get_psel_tslice slices t_dir=3; qlat_gpt.gauge_fix_coulomb"
        " separates axis 3), so qlat's gf_fix_coulomb_gauge fixes the three"
        " directions that INCLUDE time and excludes spatial direction 0."
        " This is qlat-issue-8 in tmp/qlat-ref-reorg/qlat-issues.md: a qlat bug,"
        " decided by the user to be fixed in qlat_ref rather than reproduced."
        " The same algorithm is still bit-comparable via fix_gauge(dirs=[...])."
    ),
}

### -------------------------------------------------------------------

def _get_signature(fn):
    """Return the comparable ``(name, kind, default)`` view of a signature."""
    try:
        sig = inspect.signature(fn)
    except (ValueError, TypeError):
        return None
    return [(p.name, p.kind.name, p.default) for p in sig.parameters.values()]

def _get_ref_field(geo_ref, arr):
    """Return a qlat_ref GaugeField holding the ``(4, ...)`` array ``arr``."""
    return qr_field.get_field_from_array(arr, geo_ref)

### -------------------------------------------------------------------

def setUpModule():
    """Start MPI once for the whole module.\n
    ``q.begin_with_mpi`` may be called only once per process, so the per-class
    ``setUpClass`` hooks cannot own it, and there is deliberately no
    ``tearDownModule``: a ``begin -> end -> begin`` cycle aborts in the C++
    layer, so the session is left open for the rest of the interpreter.
    :func:`tests.helpers.begin_mpi_once` makes a second call a no-op, which is
    what lets several test modules share one process.
    """
    if not HAS_REF:
        return
    begin_mpi_once()

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestSignatureParity(unittest.TestCase):
    """The shared names must expose qlat's exact positional signatures."""

    # (qlat name, qlat_ref module name) pairs sharing an interface.
    SHARED = [
        ("fix_gauge", "gauge_fixing"),
        ("fix_landau_gauge", "gauge_fixing"),
        ("fix_coulomb_gauge", "gauge_fixing"),
        ("get_gauge_functional", "observables"),
        ("get_gauge_divergence", "observables"),
    ]

    def test_shared_function_signatures(self):
        for name, module_name in self.SHARED:
            with self.subTest(name=name):
                q_sig = _get_signature(getattr(q, name))
                ref_mod = getattr(qr, module_name)
                ref_sig = _get_signature(getattr(ref_mod, name))
                self.assertIsNotNone(q_sig, f"qlat.{name} has no signature")
                self.assertIsNotNone(ref_sig, f"qlat_ref.{name} has no signature")
                self.assertEqual(
                    q_sig,
                    ref_sig,
                    f"{name}: qlat {q_sig} != qlat_ref {ref_sig}",
                )

    def test_unitarity_error_signature(self):
        # Same single positional argument on both sides; the accepted types are
        # the same too (GaugeField and GaugeTransform), so this is no longer a
        # deviation and must NOT be listed in DEVIATIONS.
        name = "get_unitarity_error"
        q_sig = _get_signature(getattr(q, name))
        ref_sig = _get_signature(qr.observables.get_unitarity_error_typed)
        self.assertEqual(q_sig, ref_sig)
        self.assertNotIn(name, DEVIATIONS)

    def test_gauge_action_methods_are_methods(self):
        # beta()/c1() must be METHODS on both sides, not properties.
        self.assertTrue(callable(q.GaugeAction(5.5, 0.1).beta))
        self.assertTrue(callable(qr.GaugeAction(5.5, 0.1).beta))
        self.assertEqual(
            _get_signature(q.GaugeAction.beta),
            _get_signature(qr.GaugeAction.beta),
        )
        self.assertEqual(
            _get_signature(q.GaugeAction.c1), _get_signature(qr.GaugeAction.c1)
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestEmptyGeometryParity(unittest.TestCase):
    """
    The empty-but-safe ``Geometry()`` contract must be identical in both
    packages (qlat-issue-9).\n
    qlat guards its zero-extent divisions, so the bare ``Geometry()`` is an
    empty but safe object; ``qlat_ref`` must report exactly the same values and
    must not raise where qlat returns a value.\n
    This class needs no lattice and no rank split: the empty geometry owns no
    site, so every rank sees the same object.
    """

    # Properties whose value must match qlat exactly for the empty geometry.
    SCALAR_PROPERTIES = [
        "num_node",
        "id_node",
        "eo",
        "is_only_local",
        "total_volume",
        "spatial_volume",
        "local_volume",
        "local_volume_expanded",
    ]
    COORDINATE_PROPERTIES = [
        "total_site",
        "local_site",
        "node_site",
        "size_node",
        "coor_node",
        "expansion_left",
        "expansion_right",
    ]

    def setUp(self):
        self.geo = q.Geometry()
        self.geo_ref = qr.Geometry()

    def test_scalar_properties_match(self):
        for name in self.SCALAR_PROPERTIES:
            with self.subTest(name=name):
                self.assertEqual(getattr(self.geo, name), getattr(self.geo_ref, name))

    def test_coordinate_properties_match(self):
        for name in self.COORDINATE_PROPERTIES:
            with self.subTest(name=name):
                self.assertEqual(
                    getattr(self.geo, name).to_list(),
                    getattr(self.geo_ref, name).to_list(),
                )

    def test_volumes_are_zero_and_do_not_crash(self):
        # The regression itself: qlat used to die with SIGFPE here.
        values = [self.geo.spatial_volume, self.geo.total_volume]
        values += [self.geo.local_volume, self.geo.local_volume_expanded]
        self.assertEqual(values, [0, 0, 0, 0])
        self.assertEqual(
            [
                self.geo_ref.spatial_volume,
                self.geo_ref.total_volume,
                self.geo_ref.local_volume,
                self.geo_ref.local_volume_expanded,
            ],
            values,
        )

    def test_display_matches(self):
        self.assertEqual(repr(self.geo), repr(self.geo_ref))
        self.assertEqual(str(self.geo), str(self.geo_ref))

    def test_coordinate_index_maps_are_safe_in_both(self):
        x = q.Coordinate([1, 1, 1, 1])
        x_ref = qr.Coordinate([1, 1, 1, 1])
        self.assertEqual(
            self.geo.coordinate_from_index(0).to_list(),
            self.geo_ref.coordinate_from_index(0).to_list(),
        )
        self.assertEqual(
            self.geo.g_coordinate_from_index(0).to_list(),
            self.geo_ref.g_coordinate_from_index(0).to_list(),
        )
        self.assertEqual(
            self.geo.coordinate_l_from_g(x).to_list(),
            self.geo_ref.coordinate_l_from_g(x_ref).to_list(),
        )
        self.assertEqual(
            self.geo.coordinate_g_from_l(x).to_list(),
            self.geo_ref.coordinate_g_from_l(x_ref).to_list(),
        )
        self.assertEqual(self.geo.xg_arr().shape, self.geo_ref.xg_arr().shape)

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestFieldValueParity(unittest.TestCase):
    """Deterministic field operations must reproduce qlat's values.\n
    The fields are compared *globally*: ``qlat_ref`` always holds the whole
    lattice, while ``qlat`` owns one slab per rank, so
    :func:`tests.helpers.gather_field_array` reassembles the global array on
    every rank before the comparison.
    """

    geo = None
    geo_ref = None

    @classmethod
    def setUpClass(cls):
        # MPI is started once by setUpModule(); this only builds the geometries.
        cls.geo, cls.geo_ref = get_geometry()

    def get_fields(self, sigma=0.5, n_step=1):
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED), sigma, n_step)
        gf_ref = qr.GaugeField(self.geo_ref)
        gf_ref.set_rand(qr.RngState(SEED), sigma, n_step)
        return gf, gf_ref

    def assertFieldMatches(self, gf, gf_ref, eps=EPS):
        """Assert that the two fields hold the same *global* array."""
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gf), qr_field.get_array_from_field(gf_ref)
            ),
            eps,
        )

    def test_set_rand(self):
        gf, gf_ref = self.get_fields()
        self.assertFieldMatches(gf, gf_ref)

    def test_set_rand_n_step(self):
        gf, gf_ref = self.get_fields(sigma=0.7, n_step=3)
        self.assertFieldMatches(gf, gf_ref)

    def test_unitarize(self):
        gf, gf_ref = self.get_fields(sigma=1.0)
        gf.unitarize()
        gf_ref.unitarize()
        self.assertFieldMatches(gf, gf_ref)

    def test_plaq_and_link_trace(self):
        gf, gf_ref = self.get_fields()
        self.assertAlmostEqual(gf.plaq(), gf_ref.plaq(), places=12)
        self.assertAlmostEqual(gf.link_trace(), gf_ref.link_trace(), places=12)

    def test_gauge_transform_set_rand(self):
        gt = q.GaugeTransform(self.geo)
        gt.set_rand(q.RngState(SEED), 0.5, 1)
        gt_ref = qr.GaugeTransform(self.geo_ref)
        gt_ref.set_rand(qr.RngState(SEED), 0.5, 1)
        self.assertFieldMatches(gt, gt_ref)

    def test_gt_times_gf(self):
        gf, gf_ref = self.get_fields()
        gt = q.GaugeTransform(self.geo)
        gt.set_rand(q.RngState(SEED + "-gt"), 0.4, 1)
        gt_ref = qr.GaugeTransform(self.geo_ref)
        gt_ref.set_rand(qr.RngState(SEED + "-gt"), 0.4, 1)
        self.assertFieldMatches(gt * gf, gt_ref * gf_ref)

    def test_gt_composition_and_inverse(self):
        gt1 = q.GaugeTransform(self.geo)
        gt1.set_rand(q.RngState(SEED + "-1"), 0.4, 1)
        gt2 = q.GaugeTransform(self.geo)
        gt2.set_rand(q.RngState(SEED + "-2"), 0.5, 1)
        gt1_ref = qr.GaugeTransform(self.geo_ref)
        gt1_ref.set_rand(qr.RngState(SEED + "-1"), 0.4, 1)
        gt2_ref = qr.GaugeTransform(self.geo_ref)
        gt2_ref.set_rand(qr.RngState(SEED + "-2"), 0.5, 1)
        self.assertFieldMatches(gt1 * gt2, gt1_ref * gt2_ref)
        self.assertFieldMatches(gt1.inv(), gt1_ref.inv())

    def test_gauge_momentum(self):
        gm = q.GaugeMomentum(self.geo)
        gm.set_rand(q.RngState(SEED), 1.0)
        gm_ref = qr.GaugeMomentum(self.geo_ref)
        gm_ref.set_rand(qr.RngState(SEED), 1.0)
        self.assertFieldMatches(gm, gm_ref)
        gt = q.GaugeTransform(self.geo)
        gt.set_rand(q.RngState(SEED), 0.5, 1)
        gt_ref = qr.GaugeTransform(self.geo_ref)
        gt_ref.set_rand(qr.RngState(SEED), 0.5, 1)
        self.assertFieldMatches(gt * gm, gt_ref * gm_ref)

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestCgfhmcParity(unittest.TestCase):
    """The CGFHMC layer must be qlat's, value for value.\n
    Every comparison here is between two *independent* implementations of the
    same Fourier construction: qlat's distributed ``mk_fft`` and this package's
    ``numpy.fft``.  A wrong axis order, folding convention or FFT normalisation
    would show up immediately, so the values are compared numerically rather
    than only structurally.\n
    The golden vectors in ``qlat-ref/tests/data/cgfhmc-vectors.json`` already
    pin the whole trajectory; what they cannot pin is the ``c(k)`` *grid*, which
    is why the helpers are compared directly as well.\n
    ``k_vectors``, ``generate_c_field`` and the c(k) field itself are global
    quantities on both sides -- qlat's are even returned as global-shaped arrays
    under MPI -- so they need no rank split.  The momentum refreshes do need one:
    they are compared through the global gather.
    """

    geo = None
    geo_ref = None

    @classmethod
    def setUpClass(cls):
        cls.geo, cls.geo_ref = get_geometry()

    def get_cgk(self, name):
        """Return the qlat and qlat_ref implementations of ``name``."""
        if not hasattr(q, name) or not hasattr(qr, name):
            self.skipTest(f"the installed qlat has no {name}: needs a rebuild")
        return getattr(q, name), getattr(qr, name)

    def test_k_vectors_match(self):
        q_fn, ref_fn = self.get_cgk("k_vectors")
        self.assertLessEqual(
            get_max_difference(q_fn(self.geo), ref_fn(self.geo_ref)), EPS
        )

    def test_k_squared_match(self):
        q_fn, ref_fn = self.get_cgk("k_squared")
        self.assertLessEqual(
            get_max_difference(q_fn(self.geo), ref_fn(self.geo_ref)), 10 * EPS
        )

    def test_resolve_k_cut_matches(self):
        q_fn, ref_fn = self.get_cgk("resolve_k_cut")
        for units in (0, 1, 2, 3.5):
            with self.subTest(units=units):
                self.assertEqual(
                    float(q_fn(self.geo, units)), float(ref_fn(self.geo_ref, units))
                )

    def test_regularize_c_field_matches(self):
        q_fn, ref_fn = self.get_cgk("regularize_c_field")
        rng = np.random.default_rng(12345)
        # In range, out of range and non-finite entries in one array: the clip,
        # the evenness projection and the NaN policy must all agree.
        raw = rng.uniform(-0.5, 1.5, size=get_total_site())
        raw[0, 0, 0, 0] = np.nan
        raw[1, 1, 1, 1] = 2.5
        raw[0, 1, 0, 1] = -0.25
        got = q_fn(raw.copy(), allow_nan="zero")
        expected = ref_fn(raw.copy(), allow_nan="zero")
        self.assertLessEqual(get_max_difference(got, expected), EPS)

    def test_generate_c_field_matches(self):
        q_fn, ref_fn = self.get_cgk("generate_c_field")
        q_cut, ref_cut = self.get_cgk("resolve_k_cut")
        threshold = float(q_cut(self.geo, 1))
        expected_threshold = float(ref_cut(self.geo_ref, 1))
        self.assertEqual(threshold, expected_threshold)
        #
        def func(kv):
            return np.where(np.sum(kv**2, axis=0) <= threshold**2, 0.3, 0.95)
        #
        got = q_fn(self.geo, func)
        expected = ref_fn(self.geo_ref, func)
        self.assertLessEqual(get_max_difference(got, expected), EPS)

    def test_partial_refresh_matches(self):
        q_refresh, ref_refresh = self.get_cgk("partial_refresh_momentum_mode")
        q_gen, ref_gen = self.get_cgk("generate_c_field")
        q_cut, _ref_cut = self.get_cgk("resolve_k_cut")
        # Same c(k) on both sides, then the SAME momentum and the same RNG seed:
        # any difference is the transform, not the inputs.
        cut = float(q_cut(self.geo, 1))
        c_q = q_gen(
            self.geo, lambda kv: np.where(np.sum(kv**2, axis=0) <= cut**2, 0.4, 0.9)
        )
        c_ref = ref_gen(
            self.geo_ref,
            lambda kv: np.where(np.sum(kv**2, axis=0) <= cut**2, 0.4, 0.9),
        )
        gm = q.GaugeMomentum(self.geo)
        gm.set_rand(q.RngState(SEED + "-cgfhmc"), 1.0)
        gm_ref = qr.GaugeMomentum(self.geo_ref)
        gm_ref.set_rand(qr.RngState(SEED + "-cgfhmc"), 1.0)
        applied, dk, _info = q_refresh(gm, q.RngState(SEED + "-refresh"), c_q)
        applied_ref, dk_ref, _info_ref = ref_refresh(
            gm_ref, qr.RngState(SEED + "-refresh"), c_ref
        )
        self.assertEqual(bool(applied), bool(applied_ref))
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gm), qr_field.get_array_from_field(gm_ref)
            ),
            1e-12,
        )
        self.assertAlmostEqual(dk, dk_ref, delta=1e-10)

    def test_uniform_refresh_matches(self):
        q_refresh, ref_refresh = self.get_cgk("partial_refresh_momentum_mode")
        q_gen, ref_gen = self.get_cgk("generate_c_field")
        c_q = q_gen(self.geo, lambda kv: 0.55)
        c_ref = ref_gen(self.geo_ref, lambda kv: 0.55)
        gm = q.GaugeMomentum(self.geo)
        gm.set_rand(q.RngState(SEED + "-uniform"), 1.0)
        gm_ref = qr.GaugeMomentum(self.geo_ref)
        gm_ref.set_rand(qr.RngState(SEED + "-uniform"), 1.0)
        q_refresh(gm, q.RngState(SEED + "-uniform-refresh"), c_q)
        ref_refresh(gm_ref, qr.RngState(SEED + "-uniform-refresh"), c_ref)
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gm), qr_field.get_array_from_field(gm_ref)
            ),
            EPS,
        )

    def test_reverse_test_message_matches(self):
        # The wording is part of the contract: the two must raise the identical
        # NotImplementedError text so a caller can match on it.
        if not hasattr(q, "run_hmc_cgfhmc_pure_gauge"):
            self.skipTest(
                "the installed qlat has no run_hmc_cgfhmc_pure_gauge: needs a rebuild"
            )
        gf0 = q.GaugeField(self.geo)
        gf0.set_unit()
        gf_ref = qr.GaugeField(self.geo_ref)
        gf_ref.set_unit()
        c_q = q.generate_c_field(self.geo, lambda kv: 0.5)
        c_ref = qr.generate_c_field(self.geo_ref, lambda kv: 0.5)
        with self.assertRaises(NotImplementedError) as q_context:
            q.run_hmc_cgfhmc_pure_gauge(
                gf0,
                q.GaugeAction(5.5, 0.0),
                1,
                q.RngState(SEED),
                c_field=c_q,
                is_reverse_test=True,
            )
        with self.assertRaises(NotImplementedError) as ref_context:
            qr.run_hmc_cgfhmc_pure_gauge(
                gf_ref,
                qr.GaugeAction(5.5, 0.0),
                1,
                qr.RngState(SEED),
                c_field=c_ref,
                is_reverse_test=True,
            )
        self.assertEqual(str(q_context.exception), str(ref_context.exception))

    def test_full_trajectory_matches_at_several_step_counts(self):
        # Compare whole CGFHMC trajectories, not just the helper functions: the
        # per-step gauge-fixing + refresh must sit at the SAME point inside the
        # integrator in both drivers, and only a multi-step trajectory shows a
        # difference in that schedule.
        #
        # This is not hypothetical: qlat's driver once hoisted one ``lam*dt``
        # drift out of the step loop (a copy of run_hmc_evolve_pure_gauge's
        # shape) while qlat_ref closed each step with the self-contained
        # ``lam, (1-2*lam), lam`` sandwich. The two agreed at n_step=1 and
        # diverged by O(10) in delta_h from n_step=2 on -- the helpers compared
        # by the tests above all matched. Hence n_step > 1 here.
        if not hasattr(q, "run_hmc_cgfhmc_pure_gauge"):
            self.skipTest(
                "the installed qlat has no run_hmc_cgfhmc_pure_gauge: needs a rebuild"
            )
        cut = float(q.resolve_k_cut(self.geo, 1))
        #
        # The two-zone profile exercises the Fourier refresh path; the uniform
        # value is checked by the golden vectors in ``qlat-ref/tests/test_cgfhmc.py``.
        def func(kv):
            return np.where(np.sum(kv**2, axis=0) <= cut**2, 0.2, 0.9)
        #
        c_q = q.generate_c_field(self.geo, func)
        c_ref = qr.generate_c_field(self.geo_ref, func)
        for n_step, md_time in ((2, 0.25), (3, 0.375), (8, 1.0)):
            with self.subTest(n_step=n_step):
                gf = q.GaugeField(self.geo)
                gf.set_rand(q.RngState(SEED + "-cgfhmc-traj"), 0.3, 2)
                gf.unitarize()
                # The reference must integrate the SAME starting field, so the
                # qlat field is gathered into a global array first.  Using
                # qlat_ref's own ``set_rand`` would work at one rank but not at
                # several: the reference package has no MPI, so it would build a
                # field qlat never sees.
                gf_ref = _get_ref_field(self.geo_ref, gather_field_array(gf))
                info = {}
                info_ref = {}
                flag, delta_h = q.run_hmc_cgfhmc_pure_gauge(
                    gf,
                    q.GaugeAction(5.5, 0.0),
                    1,
                    q.RngState(SEED + "-cgfhmc-traj-run"),
                    c_field=c_q,
                    n_step=n_step,
                    md_time=md_time,
                    is_always_accept=True,
                    info_out=info,
                )
                flag_ref, delta_h_ref = qr.run_hmc_cgfhmc_pure_gauge(
                    gf_ref,
                    qr.GaugeAction(5.5, 0.0),
                    1,
                    qr.RngState(SEED + "-cgfhmc-traj-run"),
                    c_field=c_ref,
                    n_step=n_step,
                    md_time=md_time,
                    is_always_accept=True,
                    info_out=info_ref,
                )
                self.assertEqual(int(flag), int(flag_ref))
                # Absolute tolerances: delta_h is O(V * md_time) here (hundreds
                # at 2^4), so 1e-9 is ~1e-11 relative and far below the O(10)
                # signature of a wrong insertion point.
                self.assertAlmostEqual(delta_h, delta_h_ref, delta=TRAJECTORY_EPS)
                self.assertAlmostEqual(
                    info["dK_sum"], info_ref["dK_sum"], delta=TRAJECTORY_EPS
                )
                self.assertEqual(info["n_fix"], info_ref["n_fix"])
                self.assertLessEqual(
                    get_max_difference(gather_site_major_array(gf), np.asarray(gf_ref)),
                    1e-12,
                )
                self.assertAlmostEqual(
                    float(gf.plaq()), float(gf_ref.plaq()), delta=1e-12
                )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestGaugeFixingParity(unittest.TestCase):
    """The fixing paths must converge to the same field as qlat's.\n
    The starting field is built identically on both sides from the same seed,
    then compared through the global gather, so the class is rank agnostic.
    """

    geo = None
    geo_ref = None

    @classmethod
    def setUpClass(cls):
        cls.geo, cls.geo_ref = get_geometry()

    def get_pair(self):
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED), 0.5, 1)
        # Same field on the reference side: qlat_ref has no MPI, so its own
        # ``set_rand`` would agree at one rank only.
        gf_ref = _get_ref_field(self.geo_ref, gather_field_array(gf))
        return gf, gf_ref

    def test_fix_landau_gauge(self):
        gf, gf_ref = self.get_pair()
        gt, info = q.fix_landau_gauge(gf, max_iter=300, eps=1e-10, alpha=0.1)
        gt_ref, info_ref = qr.gauge_fixing.fix_landau_gauge(
            gf_ref, max_iter=300, eps=1e-10, alpha=0.1
        )
        self.assertEqual(info["n_iter"], info_ref["n_iter"])
        self.assertAlmostEqual(info["functional"], info_ref["functional"], places=10)
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gt * gf),
                qr_field.get_array_from_field(gt_ref * gf_ref),
            ),
            1e-9,
        )

    def test_fix_coulomb_gauge_uses_the_correct_directions(self):
        """
        qlat_ref's Coulomb fixing is INTENTIONALLY different from qlat's.\n
        Component 3 is time in qlat's convention (`total_site` is
        (Lx, Ly, Lz, Lt), `Geometry::spatial_volume` divides out component 3,
        `get_psel_tslice` slices `t_dir=3`), so the spatial directions are
        (0, 1, 2).  qlat's `fix_coulomb_gauge` uses {1, 2, 3} -- qlat-issue-8.
        Instead of comparing against the buggy fixer, this test asserts the
        deviation is real in both directions: qlat_ref reproduces qlat's
        algorithm exactly when given the same `dirs` via `fix_gauge`, and its
        own Coulomb default matches the *correct* directions.
        """
        gf, gf_ref = self.get_pair()
        # 1) Same algorithm: fix_gauge with qlat's dirs must agree bit-for-bit.
        # The iteration budget is generous because the lattice grows with the
        # rank count (each node owns NODE_SITE sites per direction), and a
        # converged run is required for the divergence assertions below: at
        # 300 sweeps a three-rank run stops unconverged and leaves a 1e-6
        # residue that is iteration count, not a wrong direction set.
        gt_q, info_q = q.fix_gauge(
            gf, dirs=[1, 2, 3], max_iter=2000, eps=1e-9, alpha=0.1
        )
        gt_ref, info_ref = qr.gauge_fixing.fix_gauge(
            gf_ref, (1, 2, 3), max_iter=2000, eps=1e-9, alpha=0.1
        )
        self.assertEqual(info_q["n_iter"], info_ref["n_iter"])
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gt_q * gf),
                qr_field.get_array_from_field(gt_ref * gf_ref),
            ),
            1e-9,
        )
        # qlat's own coulomb fixer IS fix_gauge(dirs=[1,2,3]) -- no third
        # convention is hiding here.
        gt_qc, info_qc = q.fix_coulomb_gauge(gf, max_iter=2000, eps=1e-9)
        self.assertEqual(info_qc["n_iter"], info_q["n_iter"])
        self.assertLessEqual(
            get_max_difference(
                gather_field_array(gt_qc * gf), gather_field_array(gt_q * gf)
            ),
            1e-9,
        )
        # 2) qlat_ref's Coulomb default is the CORRECT {0,1,2}.
        gt_ours, info_ours = qr.gauge_fixing.fix_coulomb_gauge(
            gf_ref, max_iter=2000, eps=1e-9, alpha=0.1
        )
        self.assertEqual(tuple(info_ours["dirs"]), (0, 1, 2))
        fixed_ours = gt_ours * gf_ref
        self.assertLessEqual(
            qr.observables.get_gauge_divergence(fixed_ours, (0, 1, 2)), 1e-9
        )
        self.assertGreater(
            qr.observables.get_gauge_divergence(fixed_ours, (1, 2, 3)), 1e-2
        )
        # 3) ... and qlat's fixed field shows the opposite signature, which is
        # what makes the deviation observable rather than cosmetic.
        fixed_qlat = gt_qc * gf
        self.assertGreater(q.get_gauge_divergence(fixed_qlat, [0, 1, 2]), 1e-2)
        self.assertLessEqual(q.get_gauge_divergence(fixed_qlat, [1, 2, 3]), 1e-9)
        self.assertIn("fix_coulomb_gauge", DEVIATIONS)

    def test_functional_and_divergence_values(self):
        gf, gf_ref = self.get_pair()
        dirs = (0, 1, 2, 3)
        self.assertAlmostEqual(
            q.get_gauge_functional(gf, list(dirs)),
            qr.observables.get_gauge_functional(gf_ref, dirs),
            places=12,
        )
        self.assertAlmostEqual(
            q.get_gauge_divergence(gf, list(dirs)),
            qr.observables.get_gauge_divergence(gf_ref, dirs),
            places=12,
        )

    def test_check_every_cadence_matches_qlat(self):
        """
        The check cadence must agree with qlat sweep for sweep: the same
        checked sweeps, the same history values and the same stopping sweep.
        A converged run stops at different sweeps for different cadences, so
        every cadence is compared at its own stopping point, and the fixed
        fields are compared bit for bit (the updates are never throttled).
        """
        gf, gf_ref = self.get_pair()
        for check_every in (1, 10, 25):
            with self.subTest(check_every=check_every):
                gt, info = q.fix_landau_gauge(
                    gf, max_iter=300, eps=1e-10, alpha=0.1, check_every=check_every
                )
                gt_ref, info_ref = qr.gauge_fixing.fix_landau_gauge(
                    gf_ref,
                    max_iter=300,
                    eps=1e-10,
                    alpha=0.1,
                    check_every=check_every,
                )
                self.assertEqual(info["n_iter"], info_ref["n_iter"])
                self.assertEqual(info["converged"], info_ref["converged"])
                self.assertEqual(
                    len(info["functional_list"]), len(info_ref["functional_list"])
                )
                self.assertEqual(
                    len(info["divergence_list"]), len(info_ref["divergence_list"])
                )
                self.assertAlmostEqual(
                    info["functional"], info_ref["functional"], places=10
                )
                self.assertAlmostEqual(
                    info["divergence"], info_ref["divergence"], places=14
                )
                self.assertLessEqual(
                    get_max_difference(
                        gather_field_array(gt * gf),
                        qr_field.get_array_from_field(gt_ref * gf_ref),
                    ),
                    1e-9,
                )

    def test_info_keys_are_a_superset_of_qlat(self):
        gf, gf_ref = self.get_pair()
        _, info = q.fix_landau_gauge(gf, max_iter=50, eps=1e-8)
        _, info_ref = qr.gauge_fixing.fix_landau_gauge(gf_ref, max_iter=50, eps=1e-8)
        missing = set(info.keys()) - set(info_ref.keys())
        extra = set(info_ref.keys()) - set(info.keys())
        self.assertEqual(missing, set(), f"qlat_ref lost the qlat keys {missing}")
        # 'dirs' is the one documented addition.
        self.assertEqual(extra, {"dirs"})
        self.assertIn("fix_gauge", DEVIATIONS)

    def test_gauge_action_value(self):
        """The gauge action must match for the plaquette and rectangle terms.\n
        qlat's ``gf_hamilton_node`` evaluates both sums on an *expanded*
        geometry (``expand_left = 0``, ``expand_right = 2`` when ``c1 != 0``).
        A rectangle reaches two links in one direction, so a node that owns a
        single site along some direction cannot reach the far link and qlat's
        node value stops being the global one -- visible as a ``c1 != 0``
        mismatch against the single-process reference while ``c1 == 0`` still
        matches exactly.  :func:`tests.helpers.get_total_site` keeps
        :data:`tests.helpers.NODE_SITE` sites per node direction precisely so
        this comparison is meaningful at every rank count; the guard below turns
        a future change of that constant into a skip with a reason rather than a
        confusing numeric failure.
        """
        gf, gf_ref = self.get_pair()
        node_site = gf.geo.node_site.to_list()
        if min(node_site) < 2:
            self.skipTest(
                "the rectangle term of qlat's gf_hamilton_node needs at least two"
                f" sites per node direction; this run distributes as {node_site}"
            )
        for beta, c1 in ((5.5, 0.0), (5.5, -0.331), (6.0, 0.1)):
            with self.subTest(beta=beta, c1=c1):
                self.assertAlmostEqual(
                    get_global_hamilton_node(gf, q.GaugeAction(beta, c1)),
                    qr.gauge_action.get_gauge_action(gf_ref, qr.GaugeAction(beta, c1)),
                    places=9,
                )

    def test_momentum_hamiltonian_value(self):
        gm = q.GaugeMomentum(self.geo)
        gm.set_rand(q.RngState(SEED), 1.0)
        gm_ref = qr.GaugeMomentum(self.geo_ref)
        gm_ref.set_rand(qr.RngState(SEED), 1.0)
        self.assertAlmostEqual(
            get_global_momentum_hamilton_node(gm),
            qr.hmc_utils.gm_hamilton_node(gm_ref),
            places=9,
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestFileFormatParity(unittest.TestCase):
    """Files must be interchangeable in both directions.\n
    The two packages have *different* I/O collectivity, and getting it wrong
    deadlocks or corrupts the file:\n
    - ``qlat``'s ``save``/``load`` are **collective**: they communicate over
      ``q.get_comm()``, so every rank must call them.  Calling them on rank 0
      alone hangs the run;\n
    - ``qlat_ref``'s are **single-process**: the reference package has no MPI, so
      two ranks writing the same path race on the ``.partial`` rename and one of
      them loses the file.  Only rank 0 may touch a reference file.\n
    The tests therefore save with every rank on the qlat side, and on rank 0
    only on the reference side, with a ``q.sync_node()`` barrier between the two
    so the file is complete before it is read.  The reference array is then
    broadcast, so both ranks compare the same thing.\n
    The formats are not bit-exact (qlat stores the NERSC single-precision
    ``Real`` and converts), so the comparison uses a tolerance.
    """

    geo = None
    geo_ref = None

    @classmethod
    def setUpClass(cls):
        cls.geo, cls.geo_ref = get_geometry()

    def get_broadcast_array(self, array):
        """Broadcast a rank-0 array to every rank (``None`` stays ``None``)."""
        array = q.get_comm().bcast(array, root=0)
        return None if array is None else np.asarray(array)

    def test_qlat_written_file_is_readable(self):
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED), 0.5, 1)
        directory, path = collective_tmp_path("qlat.lat")
        try:
            gf.save(path)
            q.sync_node()
            array_ref = None
            if q.get_id_node() == 0:
                gf_ref = qr.GaugeField(self.geo_ref)
                gf_ref.load(path)
                array_ref = np.asarray(gf_ref)
            array_ref = self.get_broadcast_array(array_ref)
            q.sync_node()
        finally:
            remove_tmp_dir(directory)
        self.assertLessEqual(
            get_max_difference(gather_site_major_array(gf), array_ref), 1e-13
        )

    def test_qlat_reads_our_file(self):
        directory, path = collective_tmp_path("ref.lat")
        try:
            array_ref = None
            if q.get_id_node() == 0:
                gf_ref = qr.GaugeField(self.geo_ref)
                gf_ref.set_rand(qr.RngState(SEED), 0.5, 1)
                gf_ref.save(path)
                array_ref = np.asarray(gf_ref)
            q.sync_node()
            gf = q.GaugeField(self.geo)
            gf.load(path)
            array_ref = self.get_broadcast_array(array_ref)
            q.sync_node()
        finally:
            remove_tmp_dir(directory)
        self.assertLessEqual(
            get_max_difference(gather_site_major_array(gf), array_ref), 1e-13
        )
