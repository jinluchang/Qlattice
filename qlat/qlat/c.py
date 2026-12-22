# ruff: noqa: I001  # explicit order avoids circular imports at package init
"""
Module ``qlat.c``
=================\n
Central C extension loader and API aggregator for the qlat package.
Re-exports all public symbols from the qlat C++ extension modules.\n
Documentation: ``docs/qlat/qlat_c.md``\n
.. note:: Update the documentation when updating this source file.
"""

### -------------------------------------------------------------------------

__all__ = []

__all__ += [
    "bcast_complex",
    "bcast_double",
    "bcast_lat_data",
    "bcast_lat_data_in_place",
    "bcast_long",
    "begin",
    "end",
    "get_coor_node",
    "get_id_node_in_shuffle_list",
    "get_id_node_list_for_shuffle",
    "get_size_node",
    "glb_sum",
    "glb_sum_complex",
    "glb_sum_double",
    "glb_sum_lat_data",
    "glb_sum_lat_data_in_place",
    "glb_sum_long",
    "glb_sum_np",
]

__all__ += [
    "Geometry",
    "geo_eo",
    "geo_resize",
]

__all__ += [
    "Field",
    "FieldBase",
    "SelectedField",
    "SelectedFieldBase",
    "SelectedPoints",
    "SelectedPointsBase",
]

__all__ += [
    "SelectedShufflePlan",
]

__all__ += [
    "FieldSelection",
    "PointsSelection",
    "get_psel_tslice",
    "is_matching_fsel",
    "mk_xg_field",
]

__all__ += [
    "field_ctypes_complex",
    "field_ctypes_double",
    "field_ctypes_float",
    "field_ctypes_long",
]

__all__ += [
    "merge_fields",
    "merge_fields_ms",
    "mk_merged_fields_ms",
    "split_fields",
]

__all__ += [
    "check_stop",
    "check_time_limit",
    "obtain_lock",
    "obtained_lock_history_list",
    "qquit",
    "release_lock",
]

__all__ += [
    "CommMarks",
    "CommPlan",
    "FastFourierTransform",
    "field_char_shift",
    "field_expanded",
    "field_shift",
    "make_field_expand_comm_plan",
    "mk_fft",
    "mk_phase_field",
    "qnorm_field",
    "refresh_expanded",
    "refresh_expanded_1",
    "shuffle_field",
    "shuffle_field_back",
    "shuffle_field_char",
    "shuffle_field_char_back",
    "sqrt_field",
]

__all__ += [
    "GaugeField",
    "GaugeTransform",
    "cg_with_m_dwf_qed",
    "gf_avg_link_trace",
    "gf_avg_plaq",
    "gf_avg_spatial_plaq",
    "gf_avg_wilson_loop_normalized_tr",
    "gf_plaq_field",
    "gf_reduce_half",
    "gf_show_info",
    "gf_twist_boundary_at_boundary",
    "gf_wilson_line_no_comm",
    "gf_wilson_lines_no_comm",
    "invert_dwf_qed",
    "mk_left_expanded_field",
    "multiply_m_dwf_qed",
    "set_g_rand_color_matrix_field",
    "set_tr_less_anti_herm_matrix",
]

__all__ += [
    "FermionField4d",
    "Prop",
    "PselProp",
    "SelProp",
    "SpinProp",
    "convert_mspincolor_from_wm",
    "convert_wm_from_mspincolor",
    "flip_tpbc_with_tslice",
    "free_invert",
    "free_mom_invert",
    "free_scalar_deriv_mom",
    "free_scalar_invert",
    "free_scalar_invert_deriv",
    "free_scalar_mom_invert",
    "get_rand_u1_sol",
    "invert_qed",
    "mk_ff_list_from_prop",
    "mk_point_src",
    "mk_prop_from_ff_list",
    "mk_rand_u1_prop",
    "mk_rand_u1_src",
    "mk_rand_vol_u1",
    "mk_rand_vol_u1_src",
    "mk_wall_src",
    "set_point_src",
    "set_wall_src",
]

__all__ += [
    "gf_ape_smear",
    "gf_ape_smear_no_proj",
    "gf_ape_smear_no_proj_rescaling",
    "gf_ape_smear_spatial",
    "gf_hyp_smear",
    "gf_su_projection",
    "prop_smear",
    "prop_spatial_smear_no_comm",
]

__all__ += [
    "fix_coulomb_gauge",
    "fix_gauge",
    "fix_landau_gauge",
    "get_gauge_divergence",
    "get_gauge_functional",
    "get_unitarity_error",
]

__all__ += [
    "gf_plaq_action_density",
    "gf_plaq_action_density_field",
    "gf_spatial_plaq_action_density",
    "gf_spatial_plaq_action_density_field",
    "gf_topology",
    "gf_topology_clf",
    "gf_topology_field",
    "gf_topology_field_clf",
    "gf_topology_terms",
    "gf_topology_terms_field",
]

__all__ += [
    "gf_energy_density",
    "gf_energy_density_dir_field",
    "gf_energy_density_field",
    "gf_energy_derivative_density_field",
    "gf_plaq_flow_force",
    "gf_stout_smear",
    "gf_stout_smear_block",
    "gf_stout_smear_local",
    "gf_wilson_flow",
    "gf_wilson_flow_force",
    "gf_wilson_flow_step",
    "gt_block_tree_gauge",
    "gt_local_tree_gauge",
    "mk_local_tree_gauge_f_dir",
]

__all__ += [
    "GaugeAction",
]

__all__ += [
    "GaugeMomentum",
    "dot_gauge_momentum",
    "field_color_matrix_exp",
    "field_color_matrix_mul",
    "gf_evolve",
    "gf_evolve_dual",
    "gf_evolve_fa",
    "gf_evolve_fa_dual",
    "gf_hamilton_node",
    "gm_apply_gauge_transformation",
    "gm_evolve_fg_pure_gauge",
    "gm_hamilton_node",
    "gm_hamilton_node_fa",
    "metropolis_accept",
    "project_gauge_transform",
    "run_hmc_evolve_pure_gauge",
    "run_hmc_pure_gauge",
    "set_anti_hermitian_matrix_from_basis",
    "set_basis_from_anti_hermitian_matrix",
    "set_gauge_transform_momentum",
    "set_gm_force",
    "set_gm_force_dual",
    "set_rand_gauge_momentum",
    "set_rand_gauge_momentum_fa",
]

__all__ += [
    "calc_muon_line_m",
    "clear_muon_line_interpolations",
    "compute_save_muonline_interpolation",
    "get_muon_line_m",
    "get_muon_line_m_extra",
    "get_muon_line_m_extra_lat",
    "get_muon_line_m_extra_weights",
    "get_number_of_muon_line_interpolations",
    "has_cuba",
    "load_multiple_muonline_interpolations",
    "set_muon_line_m_extra_weights",
    "test_integration_multi_dimensional",
]

__all__ += [
    "CurrentMoments",
    "contract_four_pair_labels",
    "contract_four_pair_no_glb_sum",
    "contract_two_plus_two_pair_labels",
    "contract_two_plus_two_pair_no_glb_sum",
    "mk_local_current_from_props",
    "mk_m_z_field_tag",
    "mk_psel_d_prob_xy",
]

__all__ += [
    "ShuffledBitSet",
    "ShuffledFieldsReader",
    "ShuffledFieldsWriter",
    "check_compressed_eigen_vectors",
    "check_fields",
    "eigen_system_repartition",
    "fields_build_index",
    "list_fields",
    "open_fields",
    "properly_truncate_fields",
    "show_all_shuffled_fields_writer",
    "truncate_fields",
]

### -------------------------------------------------------------------------

import ctypes
import os
import sys

from qlat_utils.c import *

flags = sys.getdlopenflags()
sys.setdlopenflags(flags | os.RTLD_GLOBAL)

lib_path = os.path.join(os.path.dirname(__file__), "lib/libqlat.so")

if not os.path.isfile(lib_path):
    lib_path = os.path.join(os.path.dirname(__file__), "lib/libqlat.dylib")

assert os.path.isfile(lib_path)

ctypes.CDLL(lib_path, mode=ctypes.RTLD_GLOBAL)

from .utils_io import *
from .mpi import *
from .geometry import *
from .field_type_dict import *

from .field_base import *
from .field_base_utils import *
from .field_types import *
from .field_selection import *
from .selected_field_types import *
from .selected_points_types import *
from .field_utils import *
from .field_utils_utils import *
from .field_double import *
from .qcd import *
from .qcd_utils import *
from .propagator import *
from .propagator_utils import *
from .vector_utils import *
from .smear import *
from .hmc import *
from .hmc_utils import *
from .gauge_action import *
from .gauge_fixing import *
from .topology import *
from .topology_utils import *
from .wilson_flow import *
from .wilson_flow_utils import *
from .muon_line import *
from .hlbl_contract import *
from .fields_io import *
from .fields_io_utils import *
from .qm_action import *
from .fermion_action import *
from .scalar_action import *
from .scalar_action_utils import *
from .fthmc import *
from .hmc_stats import *
from .contract_pion import *
from .contract_field import *
from .contract_hvp import *
from .inverter import *
from .inverter_utils import *

sys.setdlopenflags(flags)
