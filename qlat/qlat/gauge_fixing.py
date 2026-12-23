"""
Module ``qlat.gauge_fixing``
=============================\n
Plain local steepest-descent Landau and Coulomb gauge fixing.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .qcd import GaugeField, GaugeTransform, _require_color_matrix_field

def _check_check_every(check_every):
    if check_every < 1:
        raise ValueError(f"qlat: check_every must be at least 1: {check_every}")

def _wrap_result(result):
    gt_core, info = result
    gt = GaugeTransform()
    gt._adopt_core(gt_core)
    return gt, info

@timer
def fix_gauge(
    gf, dirs, max_iter=10000, eps=1.0e-10, alpha=0.1, verbose=False, check_every=10
):
    _check_check_every(check_every)
    _require_color_matrix_field(gf, "fix_gauge", 4)
    return _wrap_result(
        leaf_ops_core.gf_fix_gauge_core(
            gf,
            list(dirs),
            "dirs",
            int(max_iter),
            float(eps),
            float(alpha),
            bool(verbose),
            int(check_every),
        )
    )

@timer
def fix_landau_gauge(
    gf, max_iter=10000, eps=1.0e-10, alpha=0.1, verbose=False, check_every=10
):
    """Fix Landau gauge using all four directions (0, 1, 2, 3)."""
    _check_check_every(check_every)
    _require_color_matrix_field(gf, "fix_landau_gauge", 4)
    return _wrap_result(
        leaf_ops_core.gf_fix_gauge_core(
            gf,
            (),
            "landau",
            int(max_iter),
            float(eps),
            float(alpha),
            bool(verbose),
            int(check_every),
        )
    )

@timer
def fix_coulomb_gauge(
    gf, max_iter=10000, eps=1.0e-10, alpha=0.1, verbose=False, check_every=10
):
    """Fix Coulomb gauge using spatial directions (0, 1, 2); time is 3."""
    _check_check_every(check_every)
    _require_color_matrix_field(gf, "fix_coulomb_gauge", 4)
    return _wrap_result(
        leaf_ops_core.gf_fix_gauge_core(
            gf,
            (),
            "coulomb",
            int(max_iter),
            float(eps),
            float(alpha),
            bool(verbose),
            int(check_every),
        )
    )

@timer
def get_gauge_functional(gf, dirs):
    _require_color_matrix_field(gf, "get_gauge_functional", 4)
    return float(leaf_ops_core.gf_gauge_functional_core(gf, list(dirs)))

@timer
def get_gauge_divergence(gf, dirs):
    _require_color_matrix_field(gf, "get_gauge_divergence", 4)
    return float(leaf_ops_core.gf_gauge_divergence_core(gf, list(dirs)))

@timer
def get_unitarity_error(gf):
    if not isinstance(gf, (GaugeField, GaugeTransform)):
        raise TypeError(
            "get_unitarity_error: expected a GaugeField or GaugeTransform, "
            f"got {type(gf).__name__}"
        )
    return float(leaf_ops_core.gf_gauge_unitarity_error_core(gf))
