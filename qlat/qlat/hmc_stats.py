"""
Module ``qlat.hmc_stats``
===========================\n
Public HMC diagnostic and analysis utilities over ``qlat.hmc_stats_core``.
"""

from qlat_utils import mk_file_dirs_info

from .hmc_stats_core import (
    _display_gauge_field_info_table_with_wilson_flow_core,
    _display_gm_force_magnitudes_core,
    _get_gm_force_magnitudes_core,
    _save_gm_force_magnitudes_list_core,
)

def get_gm_force_magnitudes(gm_force, n_elems):
    return _get_gm_force_magnitudes_core(gm_force, n_elems)

def display_gm_force_magnitudes(gm_force, n_elems):
    return _display_gm_force_magnitudes_core(gm_force, n_elems)

def save_gm_force_magnitudes_list(fn):
    mk_file_dirs_info(fn)
    return _save_gm_force_magnitudes_list_core(fn)

def display_gauge_field_info_table_with_wilson_flow(
    fn_gf_info,
    fn_wilson_flow_energy,
    gf,
    flow_time,
    flow_steps,
    steps,
    c1=0.0,
):
    return _display_gauge_field_info_table_with_wilson_flow_core(
        fn_gf_info,
        fn_wilson_flow_energy,
        gf,
        flow_time,
        flow_steps,
        steps,
        c1,
    )
