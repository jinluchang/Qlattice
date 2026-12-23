"""
Module ``qlat.smear``
=====================\n
Gauge-field and propagator smearing helpers.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .field import _wrap_core
from .field_core import FieldCore
from .qcd import GaugeField, _require_color_matrix_field

def _require_prop(prop, name):
    if not isinstance(prop, FieldCore):
        raise TypeError(f"{name}: expected a Field, got {type(prop).__name__}")
    return prop

@timer
def gf_ape_smear(gf, alpha, num_step=1):
    _require_color_matrix_field(gf, "gf_ape_smear", 4)
    return _wrap_core(
        leaf_ops_core.gf_ape_smear_core(gf, alpha, num_step, 0), GaugeField
    )

@timer
def gf_su_projection(gf, tolerance=1.0e-8):
    _require_color_matrix_field(gf, "gf_su_projection", 4)
    gf1 = gf.copy()
    gf1.su_projection(tolerance)
    return gf1

@timer
def gf_ape_smear_no_proj(gf, alpha, num_step=1, accumulated_alpha=0.5):
    _require_color_matrix_field(gf, "gf_ape_smear_no_proj", 4)
    return _wrap_core(
        leaf_ops_core.gf_ape_smear_core(
            gf,
            alpha,
            num_step,
            3,
            accumulated_alpha=accumulated_alpha,
        ),
        GaugeField,
    )

@timer
def gf_ape_smear_no_proj_rescaling(gf, alpha, num_step=1):
    _require_color_matrix_field(gf, "gf_ape_smear_no_proj_rescaling", 4)
    return _wrap_core(
        leaf_ops_core.gf_ape_smear_core(gf, alpha, num_step, 2),
        GaugeField,
    )

@timer
def gf_ape_smear_spatial(gf, alpha, num_step=1):
    _require_color_matrix_field(gf, "gf_ape_smear_spatial", 4)
    return _wrap_core(
        leaf_ops_core.gf_ape_smear_core(gf, alpha, num_step, 4),
        GaugeField,
    )

@timer
def gf_hyp_smear(gf, alpha1, alpha2, alpha3, num_step=1):
    _require_color_matrix_field(gf, "gf_hyp_smear", 4)
    return _wrap_core(
        leaf_ops_core.gf_ape_smear_core(
            gf,
            0.0,
            num_step,
            5,
            alpha1=alpha1,
            alpha2=alpha2,
            alpha3=alpha3,
        ),
        GaugeField,
    )

@timer
def prop_smear(
    prop, gf, coef, num_step=1, mom=None, smear_in_time_dir=False, mode="qlat"
):
    _require_prop(prop, "prop_smear")
    _require_color_matrix_field(gf, "prop_smear", 4)
    if mode not in ("standard", "qlat"):
        raise ValueError(
            f"prop_smear: unknown mode {mode!r}; expected 'qlat' or 'standard'"
        )
    return _wrap_core(
        leaf_ops_core.prop_smear_core(
            prop, gf, coef, num_step, mom, bool(smear_in_time_dir), mode
        ),
        type(prop),
    )

@timer
def prop_spatial_smear_no_comm(ff_list, gf, coef, step, mom=None):
    _require_color_matrix_field(gf, "prop_spatial_smear_no_comm", 4)
    for ff in ff_list:
        _require_prop(ff, "prop_spatial_smear_no_comm")
    leaf_ops_core.prop_spatial_smear_no_comm_core(ff_list, gf, coef, step, mom)
