"""
Module ``qlat.topology``
========================\n
Topology charge and plaquette action density measurements for gauge fields.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .field import Field, _wrap_core
from .qcd import _require_color_matrix_field

@timer
def gf_plaq_action_density_field(gf):
    _require_color_matrix_field(gf, "gf_plaq_action_density_field", 4)
    return _wrap_core(leaf_ops_core.gf_topology_core(gf, 0), Field)

@timer
def gf_spatial_plaq_action_density_field(gf):
    _require_color_matrix_field(gf, "gf_spatial_plaq_action_density_field", 4)
    return _wrap_core(leaf_ops_core.gf_topology_core(gf, 1), Field)

@timer
def gf_plaq_action_density(gf):
    _require_color_matrix_field(gf, "gf_plaq_action_density", 4)
    pa = gf_plaq_action_density_field(gf).glb_sum()[:].item()
    return float(pa) / gf.geo.total_volume

@timer
def gf_spatial_plaq_action_density(gf):
    _require_color_matrix_field(gf, "gf_spatial_plaq_action_density", 4)
    pa = gf_spatial_plaq_action_density_field(gf).glb_sum()[:].item()
    return float(pa) / gf.geo.total_volume

@timer
def gf_topology_field_clf(gf):
    _require_color_matrix_field(gf, "gf_topology_field_clf", 4)
    return _wrap_core(leaf_ops_core.gf_topology_core(gf, 2), Field)

@timer
def gf_topology_field(gf):
    _require_color_matrix_field(gf, "gf_topology_field", 4)
    return _wrap_core(leaf_ops_core.gf_topology_core(gf, 3), Field)

@timer
def gf_topology_terms_field(gf):
    _require_color_matrix_field(gf, "gf_topology_terms_field", 4)
    return _wrap_core(leaf_ops_core.gf_topology_core(gf, 4), Field)

@timer
def gf_topology_charge_5(gf):
    _require_color_matrix_field(gf, "gf_topology_charge_5", 4)
    return float(leaf_ops_core.gf_topology_charge_5_core(gf))
