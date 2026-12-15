"""
Interface parity of :mod:`qlat` against the pure-NumPy :mod:`qlat_ref`.\n
These tests are the **cheap** half of the cross-check (the numerical half is
:mod:`tests.test_ref_parity`): they only look at names and signatures, so they
run in milliseconds and never touch a lattice or MPI.  They live here, in the
package that depends on ``qlat_ref``, and not in ``qlat-ref/tests/``: the
reference package must stay importable with nothing but ``numpy``, so a file
that imports ``qlat`` cannot be part of its suite.  Every class skips with a
one-line reason when ``qlat_ref`` is absent.\n
The contract they enforce is the one documented in
``docs/qlat-ref/qlat_ref_overview.md``:\n
1. **Shared names are qlat's.**  Every ``qlat_ref`` function that has a ``qlat``
   counterpart exposes the same *name*, the same parameter names, the same
   parameter kinds and the same defaults (compared through
   ``inspect.signature``).  ``inspect`` works on qlat's Cython *functions*; it
   does not work on its classes, so the types are compared by an explicit
   ``hasattr`` table of methods and attributes instead.\n
2. **The subset rule.**  A name in ``qlat_ref.__all__`` is either a shared name
   (checked by 1.) or a registered extra in :data:`EXTRAS` with a one-line
   justification.  An unregistered new name fails these tests, and an extra
   that turns out to exist in ``qlat`` after all is rejected too: if the
   functionality is shared, the name must be shared.\n
3. **Module-level subsets.**  The topic modules that mirror a ``qlat`` module
   (``hmc``, ``hmc_utils``, ``cgfhmc``, ``gauge_fixing``, ``gauge_action``,
   ``smear``, ``wilson_flow``, ``wilson_flow_utils``) may only define functions
   whose names and signatures ``qlat``'s module also defines.  This is what
   stops a plausible-looking
   ``gm_hamilton``/``gm_evolve`` invention from creeping back in.\n
4. **Deviations are declared.**  The intentional behavioural differences are
   listed in :data:`DEVIATIONS` and pinned here.\n
Run with::
    cd qlat && python3 -m unittest tests.test_ref_interface_parity -v
"""

import importlib
import inspect
import unittest

import qlat as q

from .helpers import HAS_REF, NO_REF_REASON, qr

### -------------------------------------------------------------------
### The declared contract
### -------------------------------------------------------------------

# Shared function names: qlat_ref's exported name -> qlat's name.  They are the
# same string everywhere, and the mapping exists so a future rename is one line.
SHARED_FUNCTIONS = {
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
    "base": "topic split of the reference package",
    "cgfhmc": "mirrors qlat.cgfhmc",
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

def get_signature(fn):
    """Return the comparable view of a signature, or ``None`` if unavailable."""
    try:
        sig = inspect.signature(fn)
    except (TypeError, ValueError):
        return None
    return [(p.name, p.kind.name, p.default) for p in sig.parameters.values()]

def get_public_defined(module):
    """Return the public functions and classes *defined in* ``module``."""
    out = {}
    for name, obj in inspect.getmembers(module):
        if name.startswith("_"):
            continue
        if getattr(obj, "__module__", None) != module.__name__:
            continue
        if inspect.isfunction(obj) or inspect.isclass(obj):
            out[name] = obj
    return out

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestSharedFunctionSignatures(unittest.TestCase):
    """Every shared function must have qlat's exact positional signature."""

    def test_shared_functions_exist_in_qlat(self):
        missing = [n for n in SHARED_FUNCTIONS if not hasattr(q, n)]
        self.assertEqual(missing, [], f"the installed qlat lacks {missing}")

    def test_shared_function_signatures_match(self):
        mismatches = []
        for ref_name, qlat_name in SHARED_FUNCTIONS.items():
            with self.subTest(name=ref_name):
                ref_sig = get_signature(getattr(qr, ref_name))
                qlat_sig = get_signature(getattr(q, qlat_name))
                self.assertIsNotNone(qlat_sig, f"qlat.{qlat_name} has no signature")
                self.assertIsNotNone(ref_sig, f"qlat_ref.{ref_name} has no signature")
                if ref_sig != qlat_sig:
                    mismatches.append((ref_name, qlat_sig, ref_sig))
        self.assertEqual(
            mismatches,
            [],
            "signature mismatches (name, qlat, qlat_ref):" + repr(mismatches),
        )

    def test_shared_function_parameter_names_match(self):
        # The parameter *names* are part of qlat's interface (keyword calls and
        # error messages depend on them), so they are asserted separately from
        # kinds/defaults: this is the check that would have caught the old
        # `U` / `gf` divergence.
        for ref_name, qlat_name in SHARED_FUNCTIONS.items():
            with self.subTest(name=ref_name):
                ref_sig = inspect.signature(getattr(qr, ref_name))
                qlat_sig = inspect.signature(getattr(q, qlat_name))
                self.assertEqual(list(ref_sig.parameters), list(qlat_sig.parameters))

    def test_no_extra_shared_functions_are_hidden(self):
        # A function that exists in qlat at the top level *and* in qlat_ref must
        # be declared in SHARED_FUNCTIONS; being in EXTRAS is a contradiction
        # (we would claim a name has no counterpart when it has one).
        contradictions = []
        for name in EXTRAS:
            if hasattr(q, name):
                contradictions.append(name)
        self.assertEqual(
            contradictions,
            [],
            "these names exist in qlat, so they belong in SHARED_FUNCTIONS,"
            f" not EXTRAS: {contradictions}",
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestModuleSubsets(unittest.TestCase):
    """A mirrored topic module may only define what qlat's module defines."""

    MIRRORED = (
        "hmc",
        "hmc_utils",
        "cgfhmc",
        "gauge_fixing",
        "gauge_action",
        "smear",
        "wilson_flow",
        "wilson_flow_utils",
    )

    def test_mirrored_modules_exist(self):
        missing = [name for name in self.MIRRORED if not hasattr(q, name)]
        self.assertEqual(missing, [], f"the installed qlat lacks the modules {missing}")

    def test_module_definitions_are_a_subset(self):
        for module_name in self.MIRRORED:
            with self.subTest(module=module_name):
                ref_module = importlib.import_module(f"qlat_ref.{module_name}")
                qlat_module = getattr(q, module_name)
                ref_names = set(get_public_defined(ref_module))
                qlat_names = {n for n in dir(qlat_module) if not n.startswith("_")}
                extras = {
                    name
                    for name in ref_names - qlat_names
                    if (module_name, name) not in MODULE_EXTRAS
                }
                self.assertEqual(
                    extras,
                    set(),
                    f"qlat_ref.{module_name} defines names qlat.{module_name} does"
                    f" not have (register them in MODULE_EXTRAS if intended):"
                    f" {sorted(extras)}",
                )

    def test_module_function_signatures_match(self):
        mismatches = []
        for module_name in self.MIRRORED:
            ref_module = importlib.import_module(f"qlat_ref.{module_name}")
            qlat_module = getattr(q, module_name)
            for name, ref_obj in sorted(get_public_defined(ref_module).items()):
                if not inspect.isfunction(ref_obj) or not hasattr(qlat_module, name):
                    continue
                qlat_obj = getattr(qlat_module, name)
                ref_sig = get_signature(ref_obj)
                qlat_sig = get_signature(qlat_obj)
                if ref_sig is not None and qlat_sig is not None and ref_sig != qlat_sig:
                    mismatches.append((f"{module_name}.{name}", qlat_sig, ref_sig))
        self.assertEqual(
            mismatches,
            [],
            "module function signature mismatches (name, qlat, qlat_ref):"
            + repr(mismatches),
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestTypeInterfaces(unittest.TestCase):
    """The shared types must expose the same methods and attributes."""

    def test_shared_types_exist(self):
        missing = [name for name in TYPE_INTERFACES if not hasattr(q, name)]
        self.assertEqual(missing, [], f"the installed qlat lacks the types {missing}")

    def test_type_members_exist_on_both_sides(self):
        problems = []
        for type_name, table in TYPE_INTERFACES.items():
            ref_type = getattr(qr, type_name)
            qlat_type = getattr(q, type_name)
            for kind in ("methods", "attributes", "dunders"):
                for member in table.get(kind, ()):
                    if not hasattr(qlat_type, member):
                        problems.append(f"qlat.{type_name}.{member} is missing")
                    if not hasattr(ref_type, member):
                        problems.append(f"qlat_ref.{type_name}.{member} is missing")
        self.assertEqual(problems, [], "member mismatches: " + repr(problems))

    def test_ref_only_type_members_are_declared(self):
        undeclared = []
        for type_name in TYPE_INTERFACES:
            ref_type = getattr(qr, type_name)
            qlat_type = getattr(q, type_name)
            for name in dir(ref_type):
                if name.startswith("_"):
                    continue
                if hasattr(qlat_type, name):
                    continue
                if (type_name, name) in TYPE_EXTRAS:
                    continue
                if self.is_inherited_declared_extra(name, qlat_type):
                    continue
                undeclared.append(f"{type_name}.{name}")
        self.assertEqual(
            undeclared,
            [],
            "qlat_ref members with no qlat counterpart must be registered in"
            f" TYPE_EXTRAS: {undeclared}",
        )

    @staticmethod
    def is_inherited_declared_extra(name, qlat_type):
        """Whether ``name`` is declared for a qlat_ref base class instead."""
        return (
            name in ("show_geo",)
            and isinstance(qlat_type, type)
            and not hasattr(qlat_type, "show_geo")
            and ("FieldColorMatrix", name) in TYPE_EXTRAS
        )

    def test_declared_type_extras_really_are_extras(self):
        for type_name, member in TYPE_EXTRAS:
            with self.subTest(member=f"{type_name}.{member}"):
                self.assertTrue(hasattr(getattr(qr, type_name), member))
                self.assertFalse(hasattr(getattr(q, type_name), member))

    def test_method_signatures_match_where_inspectable(self):
        mismatches = []
        for type_name, table in TYPE_INTERFACES.items():
            ref_type = getattr(qr, type_name)
            qlat_type = getattr(q, type_name)
            for member in table.get("methods", ()):
                ref_sig = get_signature(getattr(ref_type, member))
                qlat_sig = get_signature(getattr(qlat_type, member))
                if ref_sig is None or qlat_sig is None:
                    continue
                if ref_sig != qlat_sig:
                    mismatches.append((f"{type_name}.{member}", qlat_sig, ref_sig))
        self.assertEqual(
            mismatches,
            [],
            "method signature mismatches (name, qlat, qlat_ref):" + repr(mismatches),
        )

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, NO_REF_REASON)
class TestDeviationsAgainstLiveQlat(unittest.TestCase):
    """The declared deviations are exactly the ones a live qlat exhibits."""

    def test_every_deviation_is_a_shared_name(self):
        not_shared = sorted(
            set(DEVIATIONS) - set(SHARED_FUNCTIONS) - set(TYPE_INTERFACES)
        )
        self.assertEqual(
            not_shared,
            [],
            f"a deviation must be about a name both packages have: {not_shared}",
        )

    def test_coulomb_directions_match_between_the_packages(self):
        # Both packages fix the spatial directions (0, 1, 2); the numerical
        # comparison is in tests/test_ref_parity.py (TestGaugeFixingParity),
        # where the two fixers are run side by side.  Here we only assert the
        # declaration on both sides: no Coulomb deviation is listed, the
        # reference's spatial set is (0, 1, 2), and qlat's Coulomb docstring
        # documents the same set (component 3 is time).
        self.assertNotIn("fix_coulomb_gauge", DEVIATIONS)
        self.assertEqual(tuple(qr.base._SPATIAL_DIRS), (0, 1, 2))
        self.assertIn("(0, 1, 2)", q.fix_coulomb_gauge.__doc__ or "")

    def test_gauge_action_accessors_are_methods_on_both_sides(self):
        self.assertTrue(callable(q.GaugeAction(5.5, 0.1).beta))
        self.assertTrue(callable(qr.GaugeAction(5.5, 0.1).beta))
        self.assertEqual(
            q.GaugeAction(5.5, 0.1).beta(), qr.GaugeAction(5.5, 0.1).beta()
        )
        self.assertEqual(q.GaugeAction(5.5, 0.1).c1(), qr.GaugeAction(5.5, 0.1).c1())

    def test_rng_shared_surface_behaves_identically(self):
        self.assertEqual(
            [q.RngState("parity-seed").rand_gen() for _ in range(4)],
            [qr.RngState("parity-seed").rand_gen() for _ in range(4)],
        )
        self.assertEqual(
            q.RngState("parity-split").split("a").rand_gen(),
            qr.RngState("parity-split").split("a").rand_gen(),
        )
