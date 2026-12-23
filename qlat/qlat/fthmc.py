"""
Module ``qlat.fthmc``
=====================\n
Public flowed-HMC utilities over the private ``qlat.fthmc_core`` leaf.
"""

from .fthmc_core import (
    FlowInfoCore as _FlowInfoCore,
)
from .fthmc_core import (
    _add_flow_flow_info_core,
    _add_rand_order_flow2_flow_info_core,
    _add_rand_order_flow_flow_info_core,
    _gf_flow_core,
    _gf_flow_inv_core,
    _gf_hamilton_flowed_node_core,
    _set_gm_force_flowed_core,
    _set_gm_force_flowed_no_det_core,
    _show_flow_info_core,
)

class FlowInfo:
    """Container describing a sequence of gradient-flow steps."""

    def __init__(self):
        self._core = _FlowInfoCore()

    def add_flow(self, eo, mu, epsilon, flow_size=1):
        return self._core._add_flow(eo, mu, epsilon, flow_size)

    def add_rand_order_flow(self, rng, epsilon, *args):
        return self._core._add_rand_order_flow(rng, epsilon, *args)

    def show(self):
        return self._core._show()

def _fi_core(fi):
    if not isinstance(fi, FlowInfo):
        raise TypeError(f"expected FlowInfo, got {type(fi).__name__}")
    return fi._core

def _add_flow_flow_info(fi, eo, mu, epsilon, flow_size=1):
    return _add_flow_flow_info_core(_fi_core(fi), eo, mu, epsilon, flow_size)

def _show_flow_info(fi):
    return _show_flow_info_core(_fi_core(fi))

def _add_rand_order_flow_flow_info(fi, rng, epsilon):
    return _add_rand_order_flow_flow_info_core(_fi_core(fi), rng, epsilon)

def _add_rand_order_flow2_flow_info(fi, rng, epsilon, epsilon2):
    return _add_rand_order_flow2_flow_info_core(_fi_core(fi), rng, epsilon, epsilon2)

def _gf_flow(gf, gf0, fi):
    return _gf_flow_core(gf, gf0, _fi_core(fi))

def _gf_flow_inv(gf, gf1, fi):
    return _gf_flow_inv_core(gf, gf1, _fi_core(fi))

def _gf_hamilton_flowed_node(gf0, ga, fi):
    return _gf_hamilton_flowed_node_core(gf0, ga, _fi_core(fi))

def _set_gm_force_flowed(gm_force, gf0, ga, fi):
    return _set_gm_force_flowed_core(gm_force, gf0, ga, _fi_core(fi))

def _set_gm_force_flowed_no_det(gm_force, gm_force_pre, gf0, fi):
    return _set_gm_force_flowed_no_det_core(gm_force, gm_force_pre, gf0, _fi_core(fi))

# Public names
def add_flow_flow_info(fi, eo, mu, epsilon, flow_size=1):
    return _add_flow_flow_info(fi, eo, mu, epsilon, flow_size)

def show_flow_info(fi):
    return _show_flow_info(fi)

def add_rand_order_flow_flow_info(fi, rng, epsilon):
    return _add_rand_order_flow_flow_info(fi, rng, epsilon)

def add_rand_order_flow2_flow_info(fi, rng, epsilon, epsilon2):
    return _add_rand_order_flow2_flow_info(fi, rng, epsilon, epsilon2)

def gf_flow(gf, gf0, fi):
    return _gf_flow(gf, gf0, fi)

def gf_flow_inv(gf, gf1, fi):
    return _gf_flow_inv(gf, gf1, fi)

def gf_hamilton_flowed_node(gf0, ga, fi):
    return _gf_hamilton_flowed_node(gf0, ga, fi)

def set_gm_force_flowed(gm_force, gf0, ga, fi):
    return _set_gm_force_flowed(gm_force, gf0, ga, fi)

def set_gm_force_flowed_no_det(gm_force, gm_force_pre, gf0, fi):
    return _set_gm_force_flowed_no_det(gm_force, gm_force_pre, gf0, fi)
