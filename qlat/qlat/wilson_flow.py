"""
Module ``qlat.wilson_flow``
============================\n
Wilson flow, stout smearing and local tree gauge fixing utilities.\n
"""

from qlat_utils import Coordinate, RngState, displayln_info, get_fname, timer

from . import leaf_ops_core
from .field import Field, _wrap_core
from .field_utils import shuffle_field, shuffle_field_back
from .hmc import GaugeMomentum
from .mpi_utils import glb_sum
from .qcd import GaugeField, GaugeTransform, _require_color_matrix_field

@timer
def gf_energy_density(gf):
    _require_color_matrix_field(gf, "gf_energy_density", 4)
    return float(leaf_ops_core.gf_energy_density_core(gf))

@timer
def gf_energy_density_field(gf):
    _require_color_matrix_field(gf, "gf_energy_density_field", 4)
    return _wrap_core(leaf_ops_core.gf_energy_density_field_core(gf), Field)

@timer
def gf_energy_density_dir_field(gf):
    _require_color_matrix_field(gf, "gf_energy_density_dir_field", 4)
    return _wrap_core(leaf_ops_core.gf_energy_density_dir_field_core(gf), Field)

@timer
def gf_plaq_flow_force(gf, plaq_factor):
    _require_color_matrix_field(gf, "gf_plaq_flow_force", 4)
    if not isinstance(plaq_factor, Field):
        raise TypeError(
            "gf_plaq_flow_force: plaq_factor must be a Field, got "
            f"{type(plaq_factor).__name__}"
        )
    return _wrap_core(
        leaf_ops_core.gf_plaq_flow_force_core(gf, plaq_factor),
        GaugeMomentum,
    )

@timer
def gf_wilson_flow_force(gf, c1=0.0):
    _require_color_matrix_field(gf, "gf_wilson_flow_force", 4)
    return _wrap_core(leaf_ops_core.gf_wilson_flow_force_core(gf, c1), GaugeMomentum)

@timer
def gf_wilson_flow_step(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None):
    _require_color_matrix_field(gf, "gf_wilson_flow_step", 4)
    if wilson_flow_integrator_type is None:
        wilson_flow_integrator_type = "runge-kutta"
    if wilson_flow_integrator_type == "runge-kutta":
        euler = False
    elif wilson_flow_integrator_type == "euler":
        euler = True
    else:
        raise ValueError(
            "gf_wilson_flow_step: unknown wilson_flow_integrator_type ="
            f" {wilson_flow_integrator_type!r}; accepted values are"
            " None, 'runge-kutta', and 'euler'"
        )
    return _wrap_core(
        leaf_ops_core.gf_wilson_flow_step_core(gf, epsilon, c1, euler),
        GaugeField,
    )

@timer
def gf_energy_derivative_density_field(
    gf, *, epsilon=0.0125, c1=0.0, wilson_flow_integrator_type=None
):
    gf1 = gf_wilson_flow_step(
        gf,
        epsilon,
        c1=c1,
        wilson_flow_integrator_type=wilson_flow_integrator_type,
    )
    fd1 = gf_energy_density_field(gf1)
    gf2 = gf_wilson_flow_step(
        gf,
        -epsilon,
        c1=c1,
        wilson_flow_integrator_type=wilson_flow_integrator_type,
    )
    fd2 = gf_energy_density_field(gf2)
    fd1 -= fd2
    fd1 *= 1 / (2 * epsilon)
    return fd1

@timer
def gf_stout_smear(gf, step_size, num_step=1):
    _require_color_matrix_field(gf, "gf_stout_smear", 4)
    return _wrap_core(
        leaf_ops_core.gf_stout_smear_core(gf, step_size, num_step),
        GaugeField,
    )

@timer
def gf_stout_smear_block(gf, block_site, step_size, num_step=1):
    _require_color_matrix_field(gf, "gf_stout_smear_block", 4)
    return _wrap_core(
        leaf_ops_core.gf_stout_smear_block_core(gf, block_site, step_size, num_step),
        GaugeField,
    )

@timer
def gf_stout_smear_local(gf, block_site, step_size, num_step=1):
    _require_color_matrix_field(gf, "gf_stout_smear_local", 4)
    return _wrap_core(
        leaf_ops_core.gf_stout_smear_local_core(gf, block_site, step_size, num_step),
        GaugeField,
    )

@timer
def gf_local_avg_plaq(gf, block_site):
    _require_color_matrix_field(gf, "gf_local_avg_plaq", 4)
    return float(leaf_ops_core.gf_local_avg_plaq_core(gf, block_site))

@timer
def mk_local_tree_gauge_f_dir(geo, block_site, is_uniform, rs):
    return _wrap_core(
        leaf_ops_core.mk_local_tree_gauge_f_dir_core(
            geo, block_site, bool(is_uniform), rs
        ),
        Field,
    )

@timer
def gt_local_tree_gauge(gf, f_dir, num_step):
    _require_color_matrix_field(gf, "gt_local_tree_gauge", 4)
    if not isinstance(f_dir, Field):
        raise TypeError(
            "gt_local_tree_gauge: f_dir must be an Int Field, got "
            f"{type(f_dir).__name__}"
        )
    return _wrap_core(
        leaf_ops_core.gt_local_tree_gauge_core(gf, f_dir, num_step),
        GaugeTransform,
    )

@timer
def gt_block_tree_gauge(
    gf,
    *,
    block_site=None,
    new_size_node=None,
    is_uniform=True,
    stout_smear_step_size=0.125,
    num_smear_step=4,
    f_dir_list=None,
    rs_f_dir=None,
):
    _require_color_matrix_field(gf, "gt_block_tree_gauge", 4)
    fname = get_fname()
    if block_site is None:
        block_site = Coordinate([4, 4, 4, 4])
    if not isinstance(block_site, Coordinate):
        raise TypeError("gt_block_tree_gauge: block_site must be a Coordinate")
    num_step = 0
    for mu in range(4):
        num_step += block_site[mu] // 2
    geo = gf.geo
    total_site = geo.total_site
    if new_size_node is None:
        new_size_node = total_site // block_site
    if not isinstance(new_size_node, Coordinate):
        raise TypeError(
            "gt_block_tree_gauge: new_size_node must be a Coordinate or None"
        )
    new_node_site = total_site // new_size_node
    assert new_node_site * new_size_node == total_site
    assert (new_node_site // block_site) * block_site == new_node_site
    size_node = geo.size_node
    is_shuffle = size_node != new_size_node
    if is_shuffle:
        gf_list = shuffle_field(gf, new_size_node)
    else:
        gf_list = [gf.copy()]
    geo_list = [gf_local.geo for gf_local in gf_list]
    if f_dir_list is None:
        if rs_f_dir is None:
            rs_f_dir = RngState("seed-gt_block_tree_gauge-rs_f_dir")
        f_dir_list = [
            mk_local_tree_gauge_f_dir(geo_local, block_site, is_uniform, rs_f_dir)
            for geo_local in geo_list
        ]
    gt_inv_list = []
    avg_plaq_sum = 0.0
    avg_plaq_count = 0
    for gf_local, f_dir_local in zip(gf_list, f_dir_list):
        for step in range(num_smear_step):
            gf_local = gf_stout_smear_local(gf_local, block_site, stout_smear_step_size)
        avg_plaq_count += 1
        avg_plaq_sum = gf_local_avg_plaq(gf_local, block_site)
        gt_inv = gt_local_tree_gauge(gf_local, f_dir_local, num_step)
        gt_inv_list.append(gt_inv)
    gt_inv = GaugeTransform(geo)
    if is_shuffle:
        shuffle_field_back(gt_inv, gt_inv_list, new_size_node)
    else:
        [gt_inv] = gt_inv_list
    avg_plaq = glb_sum(avg_plaq_sum) / glb_sum(avg_plaq_count)
    displayln_info(0, f"{fname}: avg_plaq = {avg_plaq}")
    return (gt_inv, f_dir_list)
