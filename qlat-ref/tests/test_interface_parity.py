"""
Interface contract of :mod:`qlat_ref`'s public API.\n
This module is the executable form of the surface documented in
``docs/qlat-ref/qlat_ref_overview.md``.  It needs **nothing but numpy**, so it
runs in the nix install check of the package as well as in a checkout:\n
1. **The declared surface.**  ``qlat_ref.__all__`` must resolve, be sorted and
   unique, and every public name must be either a shared name
   (:data:`SHARED_FUNCTIONS`) or a registered extra (:data:`EXTRAS`) with a
   one-line justification.  An unregistered new name fails, and so does an extra
   whose justification has gone missing.\n
2. **The topic modules.**  Every module of :data:`TOPIC_MODULES` must import; a
   definition a mirrored module adds beyond the shared surface must be
   registered in :data:`MODULE_EXTRAS` with a reason.\n
3. **The declared deviations.**  Every entry of :data:`DEVIATIONS` must name a
   real ``qlat_ref`` name and carry a rationale, and the deviations observable
   from this side alone -- the extra ``info['dirs']`` key, the array-level
   ``get_unitarity_error``, the ``FieldRealD`` reduction type, the Wilson-flow
   logging switch and the smearing projection error -- are pinned by
   :class:`TestDeclaredBehaviourWithoutQlat`.  Both packages now use the
   spatial Coulomb directions ``(0, 1, 2)``, so there is no Coulomb deviation.\n
4. **The historical facade.**  ``qlat_ref.gauge`` keeps the gauge-only names of
   the package's first release working, with the one-argument
   ``get_gauge_functional(U)`` / ``get_gauge_divergence(U)`` defaults.\n
The *comparison* against a live ``qlat`` -- the signature, module-subset and
type-interface checks, and the numerical parity tests -- lives in ``qlat/tests/``
instead, because the reference package must stay importable with nothing but
``numpy`` and therefore cannot import ``qlat`` at all.\n
Run it with::
    cd qlat-ref && python3 -m unittest tests.test_interface_parity -v
"""

import contextlib
import inspect
import io
import os
import re
import unittest

import numpy as np
import qlat_ref as qr

### -------------------------------------------------------------------
### The declared contract
### -------------------------------------------------------------------

# Shared function names: qlat_ref's exported name -> qlat's name.  They are the
# same string everywhere, and the mapping exists so a future rename is one line.
SHARED_FUNCTIONS = {
    "DataType": "DataType",
    "Field": "Field",
    "FieldSelection": "FieldSelection",
    "LatData": "LatData",
    "PointsSelection": "PointsSelection",
    "SelectedField": "SelectedField",
    "SelectedPoints": "SelectedPoints",
    "ShuffledFieldsReader": "ShuffledFieldsReader",
    "ShuffledFieldsWriter": "ShuffledFieldsWriter",
    "fields_build_index": "fields_build_index",
    "fields_has_duplicates": "fields_has_duplicates",
    "is_matching_fsel": "is_matching_fsel",
    "CommMarks": "CommMarks",
    "CommPlan": "CommPlan",
    "FastFourierTransform": "FastFourierTransform",
    "field_char_shift": "field_char_shift",
    "field_shift": "field_shift",
    "get_psel_single": "get_psel_single",
    "get_psel_tslice": "get_psel_tslice",
    "make_field_expand_comm_plan": "make_field_expand_comm_plan",
    "mk_fft": "mk_fft",
    "mk_left_expanded_field": "mk_left_expanded_field",
    "mk_phase_field": "mk_phase_field",
    "set_marks_field_all": "set_marks_field_all",
    "shuffle_field": "shuffle_field",
    "shuffle_field_back": "shuffle_field_back",
    "shuffle_field_char": "shuffle_field_char",
    "shuffle_field_char_back": "shuffle_field_char_back",
    "list_fields": "list_fields",
    "load_lat_data": "load_lat_data",
    "open_fields": "open_fields",
    "c_field_from_file": "c_field_from_file",
    "c_field_from_schedule": "c_field_from_schedule",
    "schedule_from_periods": "schedule_from_periods",
    "schedule_from_steps": "schedule_from_steps",
    "schedule_from_tk": "schedule_from_tk",
    "schedule_sha256": "schedule_sha256",
    "schedule_fire_steps": "schedule_fire_steps",
    "schedule_step_weights": "schedule_step_weights",
    "schedule_n_step_hint": "schedule_n_step_hint",
    "fix_coulomb_gauge": "fix_coulomb_gauge",
    "fix_gauge": "fix_gauge",
    "fix_landau_gauge": "fix_landau_gauge",
    "gf_ape_smear": "gf_ape_smear",
    "gf_ape_smear_spatial": "gf_ape_smear_spatial",
    "gf_energy_density": "gf_energy_density",
    "gf_energy_density_field": "gf_energy_density_field",
    "gf_hyp_smear": "gf_hyp_smear",
    "gf_stout_smear": "gf_stout_smear",
    "gf_su_projection": "gf_su_projection",
    "gf_wilson_flow": "gf_wilson_flow",
    "gf_wilson_flow_step": "gf_wilson_flow_step",
    "get_gauge_divergence": "get_gauge_divergence",
    "get_schedule_summary": "get_schedule_summary",
    "get_gauge_functional": "get_gauge_functional",
    "get_shell_mask": "get_shell_mask",
    "get_unitarity_error": "get_unitarity_error",
    "gf_evolve": "gf_evolve",
    "gf_evolve_dual": "gf_evolve_dual",
    "generate_c_field": "generate_c_field",
    "gf_hamilton_node": "gf_hamilton_node",
    "gm_apply_gauge_transformation": "gm_apply_gauge_transformation",
    "gm_evolve_fg_pure_gauge": "gm_evolve_fg_pure_gauge",
    "gm_hamilton_node": "gm_hamilton_node",
    "k_squared": "k_squared",
    "k_vectors": "k_vectors",
    "metropolis_accept": "metropolis_accept",
    "partial_refresh_momentum_mode": "partial_refresh_momentum_mode",
    "regularize_c_field": "regularize_c_field",
    "resolve_k_cut": "resolve_k_cut",
    "run_hmc_cgfhmc_pure_gauge": "run_hmc_cgfhmc_pure_gauge",
    "run_hmc_evolve_pure_gauge": "run_hmc_evolve_pure_gauge",
    "run_hmc_pure_gauge": "run_hmc_pure_gauge",
    "set_gm_force": "set_gm_force",
    "set_gm_force_dual": "set_gm_force_dual",
    "set_rand_gauge_momentum": "set_rand_gauge_momentum",
    "validate_schedule": "validate_schedule",
}

# Public names with no ``qlat`` counterpart, with the reason they are exported.
# ``qlat``'s Python API deliberately has no equivalent of these (they are the
# array bridge, the deterministic fixtures and the matrix helpers of the
# reference implementation), so exporting them is an addition, not an invented
# alias for something qlat already has.
EXTRAS = {
    "LatDim": "the per-dimension LatData metadata record (qlat keeps it C++-side)",
    "get_dtype": "dtype lookup helper (dtype-str / numpy dtype -> DataType)",
    "lat_dim_number": "LatData dimension-count utility",
    "save_lat_data": "write a LatData file (qlat exposes only LatData.save/load_lat_data)",
    "load_fields": "load several named fields from an archive directory",
    "save_fields": "save several named fields to an archive directory",
    "load_points_selection": "load a PointsSelection from .lati",
    "save_points_selection": "save a PointsSelection to .lati",
    "lat_data_from_points_selection": "PointsSelection <-> LatData bridge",
    "points_selection_from_lat_data": "PointsSelection <-> LatData bridge",
    "save_cps_prop_double": "CPS QIO propagator writer (qlat-cps API)",
    "load_cps_prop_double": "CPS QIO propagator reader (qlat-cps API)",
    "save_grid_prop_float": "Grid SciDAC propagator writer (qlat-grid API)",
    "load_grid_prop_float": "Grid SciDAC propagator reader (qlat-grid API)",
    "save_grid_prop_double": "Grid SciDAC propagator writer (qlat-grid API)",
    "load_grid_prop_double": "Grid SciDAC propagator reader (qlat-grid API)",
    "NC": "the colour dimension, a module constant of the reference",
    "_fix_gauge": "internal fixing core that also returns the iterated field",
    "apply_gauge_transform": "array bridge: apply gt to a plain link array",
    "apply_gauge_transform_to_momentum": "array bridge: adjoint action on a momentum array",
    "check_unitarity": "array bridge: unitarity predicate on any matrix field",
    "get_array_from_field": "array bridge: field -> (4, ...) NumPy array",
    "get_coulomb_divergence_list": "per-time-slice convergence monitor",
    "get_coulomb_functional_list": "per-time-slice Coulomb functional",
    "get_dirs": "direction-set helper used by the fixing defaults",
    "get_divergence_from_gradient": "divergence of a gradient field, used by the monitors",
    "get_field_from_array": "array bridge: (4, ...) NumPy array -> field",
    "get_gauge_action": "the action value behind qlat's gf_hamilton_node",
    "get_link_array": "array bridge: link field of any type -> (4, ...) array",
    "get_local_gauge_gradient": "the local gradient D(x) of the fixing",
    "get_matrix_adjoint": "matrix helper used by the reference formulas",
    "get_random_gauge_field": "deterministic fixture (qlat has no such constructor)",
    "get_random_gauge_transform": "deterministic fixture",
    "get_random_su3_field": "deterministic fixture",
    "get_site_array": "array bridge: site field of any type -> (Nt, ...) array",
    "get_staple_sum": "the staple sum K(x) of the fixing",
    "get_su3_exp": "the matrix exponential of the fixing and of gf_evolve",
    "get_total_site": "shape helper used by the fixtures",
    "get_traceless_antihermitian_part": "Lie-algebra projection helper",
    "get_unit_gauge_field": "deterministic fixture",
    "get_unitarity_error_typed": "the strict, qlat-identical type contract",
    "get_unitarized": "Gram-Schmidt unitarization of gf_evolve",
}

# The topic modules are exported so that ``qr.hmc.set_gm_force`` (say) works the
# way ``q.hmc.set_gm_force`` does.  A module name may or may not exist at qlat's
# top level (``qlat.hmc`` and ``qlat.mat`` do, ``qlat.rng`` does not), so the
# modules are classified separately from the function extras.
TOPIC_MODULES = {
    "data_type": "topic split of the reference package",
    "field_io": "generic Field/SelectedField/PointsSelection/archive I/O",
    "lat_data": "LatData .lat codec and bridge",
    "base": "topic split of the reference package",
    "cgfhmc": "mirrors qlat.cgfhmc",
    "field_utils": "clean qlat field utility helpers",
    "field": "topic split of the reference package",
    "gauge": "backward-compatible facade (kept permanently, see AGENTS.md)",
    "gauge_action": "mirrors qlat.gauge_action",
    "gauge_fixing": "mirrors qlat.gauge_fixing",
    "hmc": "mirrors qlat.hmc",
    "hmc_utils": "mirrors qlat.hmc_utils",
    "mat": "mirrors qlat.mat",
    "observables": "topic split of the reference package",
    "rng": "mirrors qlat_utils.rng_state",
    "smear": "mirrors qlat.smear",
    "wilson_flow": "mirrors qlat.wilson_flow",
    "wilson_flow_utils": "mirrors qlat.wilson_flow_utils",
}

# Functions a topic module may define that its qlat counterpart does not.
# Every entry needs a reason; an unlisted definition fails the subset test.
MODULE_EXTRAS = {
    ("gauge_action", "get_gauge_action"): (
        "the action value itself; qlat only exposes it through gf_hamilton_node,"
        " which qlat_ref provides as the qlat-named wrapper"
    ),
}

# Type -> the methods and attributes both packages must expose.  ``inspect``
# cannot read the signature of a Cython class (or of its ``__init__``), so the
# types are compared by presence; the method *signatures* are compared wherever
# both sides are inspectable (see ``TestMethodSignatures``).
TYPE_INTERFACES = {
    "Geometry": {
        "methods": (
            "coordinate_from_index",
            "copy",
            "coordinate_g_from_l",
            "coordinate_l_from_g",
            "g_coordinate_from_index",
            "index_from_coordinate",
            "index_from_g_coordinate",
            "is_local",
            "is_local_xg",
            "show",
            "xg_arr",
        ),
        "attributes": (
            "coor_node",
            "eo",
            "expansion_left",
            "expansion_right",
            "id_node",
            "is_only_local",
            "local_site",
            "local_volume",
            "local_volume_expanded",
            "node_site",
            "num_node",
            "size_node",
            "spatial_volume",
            "total_site",
            "total_volume",
        ),
    },
    "Coordinate": {
        "methods": (
            "copy",
            "from_index",
            "from_list",
            "r_sqr",
            "spatial_volume",
            "sqr",
            "to_index",
            "to_list",
            "to_numpy",
            "to_tuple",
            "volume",
        ),
        "attributes": (),
    },
    "ColorMatrix": {
        "methods": ("adjoint", "conjugate", "copy", "qnorm", "set_zero", "transpose"),
        "attributes": (),
        "dunders": ("__getitem__", "__iadd__", "__imul__", "__isub__", "__mul__"),
    },
    "FieldColorMatrix": {
        "methods": (
            "copy",
            "glb_sum",
            "init_from_geo",
            "qnorm",
            "qnorm_field",
            "set_rand",
            "set_rand_g",
            "set_unit",
            "set_zero",
            "swap",
        ),
        "attributes": ("geo", "multiplicity", "n_sites", "sizeof_m", "total_site"),
    },
    "FieldRealD": {
        "methods": (
            "copy",
            "glb_sum",
            "init_from_geo",
            "qnorm",
            "set_unit",
            "set_zero",
        ),
        "attributes": ("geo", "multiplicity", "n_sites", "sizeof_m", "total_site"),
        "dunders": ("__imatmul__",),
    },
    "GaugeField": {
        "methods": (
            "copy",
            "glb_sum",
            "init_from_geo",
            "link_trace",
            "load",
            "plaq",
            "qnorm",
            "qnorm_field",
            "save",
            "set_rand",
            "set_rand_g",
            "set_unit",
            "set_zero",
            "su_projection",
            "swap",
            "twist_boundary_at_boundary",
            "unitarize",
        ),
        "attributes": ("geo", "multiplicity", "n_sites", "sizeof_m", "total_site"),
    },
    "GaugeTransform": {
        "methods": (
            "copy",
            "glb_sum",
            "init_from_geo",
            "inv",
            "load",
            "qnorm",
            "qnorm_field",
            "save",
            "set_rand",
            "set_rand_g",
            "set_unit",
            "set_zero",
            "swap",
            "unitarize",
        ),
        "attributes": ("geo", "multiplicity"),
        "dunders": ("__mul__",),
    },
    "GaugeMomentum": {
        "methods": (
            "copy",
            "glb_sum",
            "init_from_geo",
            "qnorm",
            "qnorm_field",
            "set_rand",
            "set_rand_fa",
            "set_rand_g",
            "set_unit",
            "set_zero",
            "swap",
        ),
        "attributes": ("geo", "multiplicity"),
        "dunders": ("__rmul__",),
    },
    "GaugeAction": {
        "methods": ("beta", "c1"),
        "attributes": (),
        "dunders": ("__imatmul__",),
    },
    "RngState": {
        "methods": (
            "c_rand_gen",
            "copy",
            "g_rand_arr",
            "g_rand_gen",
            "get_state",
            "rand_arr",
            "rand_gen",
            "select",
            "set_state",
            "split",
            "u_rand_arr",
            "u_rand_gen",
        ),
        "attributes": (),
    },
}

# Public members a qlat_ref type has that qlat's does not, with the reason.
TYPE_EXTRAS = {
    ("RngState", "newtype"): "C++ RngState::newtype is not exposed by qlat's binding",
    ("RngState", "reset"): "the C++ RngState::reset is not exposed by qlat's binding",
    (
        "RngState",
        "split_inplace",
    ): "the in-place split the constructor uses; no qlat binding",
    (
        "FieldColorMatrix",
        "show_geo",
    ): "a __repr__ helper of the reference, not part of qlat's API",
}

# Intentional behavioural deviations, name -> reason.  A key must be a name that
# exists in both packages: a deviation is about *behaviour*, never about a
# missing or invented interface.
DEVIATIONS = {
    "fix_gauge": (
        "qlat_ref's info dict is a superset: it also records 'dirs', the link"
        " directions actually fixed.  Every qlat key is present."
    ),
    "GaugeField": (
        "su_projection uses the trace-maximizing SU(2)-sweep kernel; on"
        " non-convergence qlat's C++ qassert fires while qlat_ref raises"
        " RuntimeError."
    ),
    "gf_su_projection": (
        "same trace-maximizing projection and tolerance threshold; on"
        " non-convergence qlat's C++ qassert fires while qlat_ref raises"
        " RuntimeError, and qlat_ref also accepts a plain link array."
    ),
    "gf_ape_smear": "also accepts a plain (4, ...) link array; same values",
    "gf_ape_smear_spatial": (
        "also accepts a plain (4, ...) link array; same values, including the"
        " bitwise-unchanged temporal links"
    ),
    "gf_hyp_smear": "also accepts a plain (4, ...) link array; same values",
    "gf_stout_smear": "also accepts a plain (4, ...) link array; same values",
    "gf_wilson_flow_step": (
        "also accepts a plain (4, ...) link array; same values and the same"
        " non-mutating return-new-field semantics; an unknown integrator type"
        " raises ValueError in both packages"
    ),
    "gf_energy_density": "also accepts a plain (4, ...) link array; same value",
    "gf_energy_density_field": (
        "also accepts a plain (4, ...) link array; same values and FieldRealD"
        " (local_volume, 1) float64 layout"
    ),
    "gf_wilson_flow": (
        "same in-place driver and list[float] return; qlat prints one"
        " displayln_info line per sub-step while qlat_ref is silent unless"
        " qlat_ref.hmc_utils._VERBOSE is set, and qlat_ref also accepts a plain"
        " link array"
    ),
    "FieldRealD": (
        "single process; glb_sum returns a (multiplicity,) NumPy array while"
        " qlat returns a one-point SelectedPointsRealD, and the documented"
        " array bridge is the (local_volume, multiplicity) float64 buffer"
    ),
    "get_unitarity_error": (
        "qlat_ref's array-level version also accepts a ColorMatrix, a plain"
        " NumPy link/site array and any field of matrices; qlat accepts only a"
        " GaugeField or a GaugeTransform.  The strict qlat-identical contract is"
        " observables.get_unitarity_error_typed."
    ),
    "RngState": (
        "the shared surface is identical; qlat_ref adds newtype/reset/"
        "split_inplace (see TYPE_EXTRAS) and no MPI broadcast"
    ),
    "Geometry": "single process: node quantities are the global ones, no MPI",
    "metropolis_accept": "single process: no broadcast of flag/accept_prob",
    "run_hmc_pure_gauge": "single process: no glb_sum_double of delta_h",
    "regularize_c_field": (
        "same name, signature, clipping and evenness projection; qlat_ref's"
        " last_report adds is_even next to qlat's diagnostics keys, and its"
        " error messages carry a 'qlat_ref:' prefix"
    ),
    "generate_c_field": (
        "same name, signature, always-regularized output and last_report keys;"
        " the report also records total_site (qlat's does not)"
    ),
    "partial_refresh_momentum_mode": (
        "same name, signature, (applied, dK, info) return, c=0 no-op with no"
        " RNG draw, uniform fast path and Fourier path.  qlat_ref validates the"
        " c(k) field itself (range/evenness/finiteness) so its info adds"
        " is_even, max_asymmetry and n_site; every qlat key is present with the"
        " same value.  Single process instead of a distributed FFT."
    ),
    "run_hmc_cgfhmc_pure_gauge": (
        "same name, signature, defaults, in-place-on-accept semantics, dK"
        " accounting and the identical NotImplementedError text for"
        " is_reverse_test; single process instead of MPI, and no verbose line"
        " unless qlat_ref.hmc_utils._VERBOSE is set"
    ),
}

### -------------------------------------------------------------------
### Helpers
### -------------------------------------------------------------------

def find_meson_build():
    """Return the path of ``qlat-ref/meson.build``, or ``None``.\n
    The tests live in ``tests/`` next to ``meson.build``, so the source-tree
    candidate is checked first; the package-parent and cwd fallbacks cover a
    source tree reachable through another path.
    """
    source_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(qr.__file__)))
    candidates = [
        os.path.join(source_root, "meson.build"),
        os.path.join(package_parent, "meson.build"),
        os.path.join(os.getcwd(), "meson.build"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None

def get_installed_sources():
    """Return the ``qlat_ref/*.py`` files meson.build installs (sorted).\n
    ``meson.build`` is meson's own language, not Python, so the ``files(...)``
    list is read with a regex over the quoted paths.  A commented-out entry is
    still an entry: the test only needs to detect a *missing* module, and a
    stale comment cannot hide one.
    """
    path = find_meson_build()
    if path is None:
        return None
    with open(path, encoding="utf-8") as fp:
        text = fp.read()
    pattern = re.compile(r"['\"](qlat_ref/[^'\"]+\.py)['\"]")
    return {match.group(1)[len("qlat_ref/") :] for match in pattern.finditer(text)}

def get_package_sources():
    """Return the ``*.py`` files of the package directory (sorted)."""
    package_dir = os.path.dirname(os.path.abspath(qr.__file__))
    return {
        name
        for name in os.listdir(package_dir)
        if name.endswith(".py") and not name.startswith(".")
    }

### -------------------------------------------------------------------
### Tests that need only numpy (they run in the nix install check too)
### -------------------------------------------------------------------

class TestPublicSurface(unittest.TestCase):
    """``qlat_ref.__all__`` must resolve and be exactly the declared surface."""

    def test_every_public_name_imports(self):
        missing = [name for name in qr.__all__ if not hasattr(qr, name)]
        self.assertEqual(
            missing, [], f"qlat_ref.__all__ names that do not import: {missing}"
        )

    def test_all_is_sorted_and_unique(self):
        names = list(qr.__all__)
        self.assertEqual(len(names), len(set(names)), "duplicate names in __all__")
        rest = [name for name in names if name != "NC"]
        self.assertEqual(rest, sorted(rest), "__all__ is not sorted")

    def test_no_undeclared_public_names(self):
        declared = (
            set(SHARED_FUNCTIONS)
            | set(EXTRAS)
            | set(TOPIC_MODULES)
            | set(TYPE_INTERFACES)
        )
        undeclared = sorted(set(qr.__all__) - declared)
        self.assertEqual(
            undeclared,
            [],
            "public names must be registered in SHARED_FUNCTIONS or EXTRAS:"
            f" {undeclared}",
        )

    def test_no_bare_precision_alias_names(self):
        # Precision names are always explicit (RealD/RealF/ComplexD/ComplexF);
        # the forbidden short alias tokens are assembled at run time so this
        # test's own source stays free of them.
        alias_names = ("Re" + "al", "Com" + "plex")
        modules = [qr] + [getattr(qr, name) for name in sorted(TOPIC_MODULES)]
        for module in modules:
            for alias in alias_names:
                with self.subTest(module=getattr(module, "__name__", "?"), alias=alias):
                    self.assertFalse(
                        hasattr(module, alias),
                        f"{module.__name__} defines the bare alias {alias}",
                    )
                    self.assertNotIn(alias, getattr(module, "__all__", ()))
        for name in list(SHARED_FUNCTIONS) + list(EXTRAS):
            self.assertNotIn(name, alias_names)

    def test_every_topic_module_imports(self):
        for name in sorted(TOPIC_MODULES):
            with self.subTest(name=name):
                self.assertTrue(inspect.ismodule(getattr(qr, name)))
                self.assertTrue(TOPIC_MODULES[name].strip())

    def test_every_extra_is_justified(self):
        for name in sorted(EXTRAS):
            with self.subTest(name=name):
                self.assertTrue(
                    EXTRAS[name].strip(),
                    f"the extra {name!r} needs a one-line justification",
                )

    def test_module_extras_are_justified(self):
        for key, reason in MODULE_EXTRAS.items():
            with self.subTest(key=str(key)):
                self.assertTrue(
                    reason.strip(), f"the module extra {key!r} needs a reason"
                )

    def test_measured_deviations_are_declared(self):
        for name in sorted(DEVIATIONS):
            with self.subTest(name=name):
                self.assertTrue(
                    DEVIATIONS[name].strip(), f"the deviation {name!r} needs a reason"
                )
                self.assertTrue(
                    hasattr(qr, name), f"the deviation {name!r} is not a qlat_ref name"
                )

class TestGaugeFacadeBackwardCompatibility(unittest.TestCase):
    """``qlat_ref.gauge`` keeps the historical gauge-only names working."""

    HISTORICAL_NAMES = (
        "NC",
        "apply_gauge_transform",
        "apply_gauge_transform_to_momentum",
        "check_unitarity",
        "fix_coulomb_gauge",
        "fix_gauge",
        "fix_landau_gauge",
        "get_coulomb_divergence_list",
        "get_coulomb_functional_list",
        "get_dirs",
        "get_divergence_from_gradient",
        "get_gauge_divergence",
        "get_gauge_functional",
        "get_local_gauge_gradient",
        "get_matrix_adjoint",
        "get_random_gauge_field",
        "get_random_gauge_transform",
        "get_staple_sum",
        "get_su3_exp",
        "get_traceless_antihermitian_part",
        "get_unit_gauge_field",
        "get_unitarity_error",
    )

    def test_historical_names_still_exist(self):
        missing = [n for n in self.HISTORICAL_NAMES if not hasattr(qr.gauge, n)]
        self.assertEqual(missing, [], f"qlat_ref.gauge lost {missing}")

    def test_the_one_argument_accessors_still_work(self):
        # The facade is the one place where `dirs` defaults, so the historical
        # qr.get_gauge_functional(U) / qr.get_gauge_divergence(U) calls keep
        # working.  The top level keeps qlat's exact signatures instead.
        U = qr.get_random_gauge_field((2, 2, 2, 2), seed=0)
        # The one-argument call must equal the explicit all-directions call,
        # and the two accessors must agree with their topic-module versions.
        self.assertEqual(
            qr.gauge.get_gauge_functional(U),
            qr.observables.get_gauge_functional(U, (0, 1, 2, 3)),
        )
        self.assertEqual(
            qr.gauge.get_gauge_divergence(U),
            qr.observables.get_gauge_divergence(U, (0, 1, 2, 3)),
        )
        self.assertGreater(qr.gauge.get_gauge_divergence(U), 1e-2)
        # ... and the top level requires `dirs`, like qlat.
        self.assertEqual(len(inspect.signature(qr.get_gauge_functional).parameters), 2)
        self.assertEqual(
            len(inspect.signature(qr.gauge.get_gauge_functional).parameters), 2
        )
        self.assertTrue(
            inspect.signature(qr.gauge.get_gauge_functional).parameters["dirs"].default
            == (0, 1, 2, 3)
        )

class TestDeclaredBehaviourWithoutQlat(unittest.TestCase):
    """The deviations that are observable from the reference side alone."""

    def test_coulomb_gauge_fixes_the_spatial_directions(self):
        U = qr.get_random_gauge_field((2, 2, 2, 2), seed=1)
        gt, info = qr.fix_coulomb_gauge(U, max_iter=2000, eps=1e-10, alpha=0.1)
        self.assertEqual(tuple(info["dirs"]), (0, 1, 2))
        self.assertTrue(info["converged"])
        fixed = qr.apply_gauge_transform(U, gt)
        # The gauge condition holds for the spatial set (0, 1, 2) only; the
        # divergence over (1, 2, 3), which includes time, is O(1).  This is a
        # property of the Coulomb condition, not a difference from qlat: both
        # packages use (0, 1, 2), so there is no Coulomb deviation.
        self.assertNotIn("fix_coulomb_gauge", DEVIATIONS)
        self.assertEqual(tuple(qr.base._SPATIAL_DIRS), (0, 1, 2))
        self.assertLessEqual(qr.get_gauge_divergence(fixed, (0, 1, 2)), info["eps"])
        self.assertGreater(qr.get_gauge_divergence(fixed, (1, 2, 3)), 1e-2)

    def test_landau_info_is_a_superset_of_qlat_keys(self):
        # The qlat keys are the ones the qlat side of the cross-check reads; the
        # one addition is 'dirs'.
        qlat_info_keys = {
            "gauge",
            "dirs",
            "functional",
            "functional_list",
            "divergence",
            "divergence_list",
            "converged",
            "n_iter",
            "eps",
            "max_iter",
            "alpha",
        }
        U = qr.get_random_gauge_field((2, 2, 2, 2), seed=2)
        _, info = qr.fix_landau_gauge(U, max_iter=200, eps=1e-10, alpha=0.1)
        self.assertTrue(qlat_info_keys <= set(info), sorted(qlat_info_keys - set(info)))
        self.assertIn("dirs", DEVIATIONS["fix_gauge"])

    def test_unitarity_error_accepts_arrays_and_the_typed_entry_point_rejects_them(
        self,
    ):
        U = qr.get_random_gauge_field((2, 2, 2, 2), seed=3)
        gf = qr.field.get_field_from_array(U, qr.Geometry(qr.Coordinate((2, 2, 2, 2))))
        # The exported get_unitarity_error is the array bridge: any field works.
        self.assertLessEqual(qr.get_unitarity_error(U), 1e-12)
        self.assertLessEqual(qr.get_unitarity_error(gf), 1e-12)
        # The typed entry point has qlat's exact (strict) type contract.
        self.assertLessEqual(qr.observables.get_unitarity_error_typed(gf), 1e-12)
        with self.assertRaises(TypeError):
            qr.observables.get_unitarity_error_typed(U)
        self.assertIn("get_unitarity_error", DEVIATIONS)

    def test_field_real_d_layout_and_reduction_are_declared(self):
        geo = qr.Geometry(qr.Coordinate((2, 2, 2, 2)))
        f = qr.FieldRealD(geo, 1)
        f.set_unit(3.0)
        self.assertEqual(np.asarray(f).shape, (16, 1))
        self.assertEqual(f.glb_sum().shape, (1,))
        self.assertIn("FieldRealD", DEVIATIONS)

    def test_wilson_flow_logging_switch_is_declared(self):
        self.assertIn("gf_wilson_flow", DEVIATIONS)
        gf = qr.GaugeField(qr.Geometry(qr.Coordinate((2, 2, 2, 2))))
        gf.set_rand(qr.RngState("verbose-seed"), 0.5, 1)
        gf_copy = gf.copy()
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            energies = qr.gf_wilson_flow(gf, 0.1, 2)
        self.assertEqual(out.getvalue(), "")
        self.assertEqual(len(energies), 2)
        self.assertFalse(np.array_equal(np.asarray(gf), np.asarray(gf_copy)))
        old_verbose = qr.hmc_utils._VERBOSE
        try:
            qr.hmc_utils._VERBOSE = True
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                qr.gf_wilson_flow(gf_copy, 0.1, 2)
        finally:
            qr.hmc_utils._VERBOSE = old_verbose
        self.assertIn("gf_wilson_flow: t=", out.getvalue())

    def test_wilson_flow_step_contract_and_errors_are_declared(self):
        self.assertIn("gf_wilson_flow_step", DEVIATIONS)
        self.assertIn("gf_su_projection", DEVIATIONS)
        gf = qr.GaugeField(qr.Geometry(qr.Coordinate((2, 2, 2, 2))))
        gf.set_rand(qr.RngState("step-seed"), 0.5, 1)
        before = np.array(np.asarray(gf))
        out = qr.gf_wilson_flow_step(gf, 0.1)
        self.assertIsInstance(out, qr.GaugeField)
        self.assertIsNot(out, gf)
        self.assertTrue(np.array_equal(np.asarray(gf), before))
        with self.assertRaises(ValueError):
            qr.gf_wilson_flow_step(gf, 0.1, wilson_flow_integrator_type="bad")

class TestPackaging(unittest.TestCase):
    """Every module of the package must be in ``meson.build``."""

    def test_every_module_is_installed(self):
        installed = get_installed_sources()
        if installed is None:
            self.fail("qlat-ref/meson.build was not found next to the tests")
        package_sources = get_package_sources()
        # ``tests.py`` is the historical shim: it discovers the source-tree
        # ``tests/`` directory, which is not installed, so it is deliberately
        # not part of the wheel.
        package_sources.discard("tests.py")
        missing = sorted(package_sources - installed)
        stale = sorted(installed - package_sources)
        self.assertEqual(
            missing,
            [],
            "these modules are missing from qlat-ref/meson.build, so the"
            f" installed package would fail to import them: {missing}",
        )
        self.assertEqual(
            stale, [], f"meson.build lists files that do not exist: {stale}"
        )

    def test_the_tests_shim_is_deliberately_not_installed(self):
        installed = get_installed_sources()
        if installed is None:
            self.fail("qlat-ref/meson.build was not found next to the tests")
        self.assertNotIn("tests.py", installed)
        self.assertTrue(
            os.path.isfile(os.path.join(os.path.dirname(qr.__file__), "tests.py"))
        )
