"""
Package ``qlat_ref``
====================\n
Pure-NumPy reference implementations used to cross-check the qlat C++/Cython
code.  The modules are split by topic and mirror qlat's names, signatures and
behaviour:\n
======================  ================================================
module                  contents
======================  ================================================
:mod:`qlat_ref.base`    ``Coordinate``, ``Geometry``, ``NC``
:mod:`qlat_ref.mat`     ``ColorMatrix`` and the matrix algebra
:mod:`qlat_ref.field`   ``FieldColorMatrix``, ``GaugeField``,
                        ``GaugeTransform``, ``GaugeMomentum``, ``FieldRealD``
:mod:`qlat_ref.observables`  gauge functionals and divergences
:mod:`qlat_ref.gauge_fixing` Landau and Coulomb gauge fixing
:mod:`qlat_ref.gauge_action` ``GaugeAction`` and the gauge action
:mod:`qlat_ref.rng`     ``RngState``
:mod:`qlat_ref.hmc`     pure-gauge HMC building blocks
:mod:`qlat_ref.hmc_utils` the HMC trajectory drivers
:mod:`qlat_ref.smear`   SU(3) projection, APE, spatial APE and HYP smearing
:mod:`qlat_ref.wilson_flow` Wilson flow step, stout smearing, energy density
:mod:`qlat_ref.wilson_flow_utils` the in-place Wilson flow driver
:mod:`qlat_ref.cgfhmc`  Canonical Gauge-Fixed HMC (mode-dependent
                        partial momentum refresh)
======================  ================================================\n
``import qlat_ref`` re-exports the qlat-parity surface of every module, so the
types (``Geometry``, ``Coordinate``, ``ColorMatrix``, ``FieldColorMatrix``,
``FieldRealD``, ``GaugeField``, ``GaugeMomentum``, ``GaugeTransform``,
``GaugeAction``), the gauge-fixing, smearing, Wilson-flow and observable
functions, ``RngState`` and the HMC functions are all reachable as
``qr.<name>``.  :mod:`qlat_ref.gauge` is the stable facade
that keeps the historical gauge-only call style (plain NumPy arrays, ``dirs``
defaults) working.  Every module docstring names its own documentation file.\n
Documentation: ``docs/qlat-ref/qlat_ref_overview.md``\n
.. note:: Update the documentation when updating this source file.
"""

from . import (
    base,
    cgfhmc,
    data_type,
    field,
    field_io,
    field_utils,
    gauge,
    gauge_action,
    gauge_fixing,
    hmc,
    hmc_utils,
    lat_data,
    mat,
    observables,
    rng,
    smear,
    wilson_flow,
    wilson_flow_utils,
)
from .base import NC, Coordinate, Geometry, get_dirs, get_total_site
from .cgfhmc import (
    c_field_from_file,
    c_field_from_schedule,
    generate_c_field,
    get_schedule_summary,
    get_shell_mask,
    k_squared,
    k_vectors,
    partial_refresh_momentum_mode,
    regularize_c_field,
    resolve_k_cut,
    run_hmc_cgfhmc_pure_gauge,
    schedule_fire_steps,
    schedule_from_periods,
    schedule_from_steps,
    schedule_from_tk,
    schedule_n_step_hint,
    schedule_sha256,
    schedule_step_weights,
    validate_schedule,
)
from .data_type import DataType, get_dtype
from .field import (
    FieldColorMatrix,
    FieldRealD,
    GaugeField,
    GaugeMomentum,
    GaugeTransform,
    apply_gauge_transform,
    apply_gauge_transform_to_momentum,
    get_array_from_field,
    get_field_from_array,
    get_local_gauge_gradient,
    get_random_gauge_field,
    get_random_gauge_transform,
    get_staple_sum,
    get_unit_gauge_field,
    gm_apply_gauge_transformation,
)
from .field_io import (
    Field,
    FieldSelection,
    PointsSelection,
    SelectedField,
    SelectedPoints,
    ShuffledFieldsReader,
    ShuffledFieldsWriter,
    fields_build_index,
    fields_has_duplicates,
    get_psel_single,
    get_psel_tslice,
    is_matching_fsel,
    lat_data_from_points_selection,
    list_fields,
    load_cps_prop_double,
    load_fields,
    load_grid_prop_double,
    load_grid_prop_float,
    load_lat_data,
    load_points_selection,
    open_fields,
    points_selection_from_lat_data,
    save_cps_prop_double,
    save_fields,
    save_grid_prop_double,
    save_grid_prop_float,
    save_lat_data,
    save_points_selection,
)
from .field_utils import (
    CommMarks,
    CommPlan,
    FastFourierTransform,
    field_char_shift,
    field_shift,
    make_field_expand_comm_plan,
    mk_fft,
    mk_left_expanded_field,
    mk_phase_field,
    set_marks_field_all,
    shuffle_field,
    shuffle_field_back,
    shuffle_field_char,
    shuffle_field_char_back,
)

# The compatibility fixers re-export the facade's wrappers (they forward to the
# topic module, so the object is qlat's).  ``get_gauge_functional`` and
# ``get_gauge_divergence`` are qlat's exact signatures here, with ``dirs`` a
# required positional argument, because the top level of ``qlat_ref`` mirrors
# ``qlat``; ``qlat_ref.gauge`` keeps the historical one-argument call style by
# defaulting ``dirs`` to all four directions.
from .gauge import _fix_gauge, fix_coulomb_gauge, fix_gauge, fix_landau_gauge
from .gauge_action import GaugeAction, get_gauge_action

# ``gm_apply_gauge_transformation`` is NOT imported again below: ``.field`` is
# its single implementation and ``qlat_ref.hmc`` re-exports the same function
# object, so a second binding here would only suggest two implementations.
from .hmc import (
    gf_evolve,
    gf_evolve_dual,
    gf_hamilton_node,
    gm_hamilton_node,
    set_gm_force,
    set_gm_force_dual,
    set_rand_gauge_momentum,
)
from .hmc_utils import (
    gm_evolve_fg_pure_gauge,
    metropolis_accept,
    run_hmc_evolve_pure_gauge,
    run_hmc_pure_gauge,
)
from .lat_data import LatData, LatDim, lat_dim_number
from .mat import (
    ColorMatrix,
    check_unitarity,
    get_matrix_adjoint,
    get_random_su3_field,
    get_su3_exp,
    get_traceless_antihermitian_part,
    get_unitarity_error,
    get_unitarized,
)
from .observables import (
    get_coulomb_divergence_list,
    get_coulomb_functional_list,
    get_divergence_from_gradient,
    get_gauge_divergence,
    get_gauge_functional,
    get_link_array,
    get_site_array,
    get_unitarity_error_typed,
)
from .rng import RngState
from .smear import gf_ape_smear, gf_ape_smear_spatial, gf_hyp_smear, gf_su_projection
from .wilson_flow import (
    gf_energy_density,
    gf_energy_density_field,
    gf_stout_smear,
    gf_wilson_flow_step,
)
from .wilson_flow_utils import gf_wilson_flow

__all__ = [
    "NC",
    "ColorMatrix",
    "CommMarks",
    "CommPlan",
    "Coordinate",
    "DataType",
    "FastFourierTransform",
    "Field",
    "FieldColorMatrix",
    "FieldRealD",
    "FieldSelection",
    "GaugeAction",
    "GaugeField",
    "GaugeMomentum",
    "GaugeTransform",
    "Geometry",
    "LatData",
    "LatDim",
    "PointsSelection",
    "RngState",
    "SelectedField",
    "SelectedPoints",
    "ShuffledFieldsReader",
    "ShuffledFieldsWriter",
    "_fix_gauge",
    "apply_gauge_transform",
    "apply_gauge_transform_to_momentum",
    "base",
    "c_field_from_file",
    "c_field_from_schedule",
    "cgfhmc",
    "check_unitarity",
    "data_type",
    "field",
    "field_char_shift",
    "field_io",
    "field_shift",
    "field_utils",
    "fields_build_index",
    "fields_has_duplicates",
    "fix_coulomb_gauge",
    "fix_gauge",
    "fix_landau_gauge",
    "gauge",
    "gauge_action",
    "gauge_fixing",
    "generate_c_field",
    "get_array_from_field",
    "get_coulomb_divergence_list",
    "get_coulomb_functional_list",
    "get_dirs",
    "get_divergence_from_gradient",
    "get_dtype",
    "get_field_from_array",
    "get_gauge_action",
    "get_gauge_divergence",
    "get_gauge_functional",
    "get_link_array",
    "get_local_gauge_gradient",
    "get_matrix_adjoint",
    "get_psel_single",
    "get_psel_tslice",
    "get_random_gauge_field",
    "get_random_gauge_transform",
    "get_random_su3_field",
    "get_schedule_summary",
    "get_shell_mask",
    "get_site_array",
    "get_staple_sum",
    "get_su3_exp",
    "get_total_site",
    "get_traceless_antihermitian_part",
    "get_unit_gauge_field",
    "get_unitarity_error",
    "get_unitarity_error_typed",
    "get_unitarized",
    "gf_ape_smear",
    "gf_ape_smear_spatial",
    "gf_energy_density",
    "gf_energy_density_field",
    "gf_evolve",
    "gf_evolve_dual",
    "gf_hamilton_node",
    "gf_hyp_smear",
    "gf_stout_smear",
    "gf_su_projection",
    "gf_wilson_flow",
    "gf_wilson_flow_step",
    "gm_apply_gauge_transformation",
    "gm_evolve_fg_pure_gauge",
    "gm_hamilton_node",
    "hmc",
    "hmc_utils",
    "is_matching_fsel",
    "k_squared",
    "k_vectors",
    "lat_data",
    "lat_data_from_points_selection",
    "lat_dim_number",
    "list_fields",
    "load_cps_prop_double",
    "load_fields",
    "load_grid_prop_double",
    "load_grid_prop_float",
    "load_lat_data",
    "load_points_selection",
    "make_field_expand_comm_plan",
    "mat",
    "metropolis_accept",
    "mk_fft",
    "mk_left_expanded_field",
    "mk_phase_field",
    "observables",
    "open_fields",
    "partial_refresh_momentum_mode",
    "points_selection_from_lat_data",
    "regularize_c_field",
    "resolve_k_cut",
    "rng",
    "run_hmc_cgfhmc_pure_gauge",
    "run_hmc_evolve_pure_gauge",
    "run_hmc_pure_gauge",
    "save_cps_prop_double",
    "save_fields",
    "save_grid_prop_double",
    "save_grid_prop_float",
    "save_lat_data",
    "save_points_selection",
    "schedule_fire_steps",
    "schedule_from_periods",
    "schedule_from_steps",
    "schedule_from_tk",
    "schedule_n_step_hint",
    "schedule_sha256",
    "schedule_step_weights",
    "set_gm_force",
    "set_gm_force_dual",
    "set_marks_field_all",
    "set_rand_gauge_momentum",
    "shuffle_field",
    "shuffle_field_back",
    "shuffle_field_char",
    "shuffle_field_char_back",
    "smear",
    "validate_schedule",
    "wilson_flow",
    "wilson_flow_utils",
]
