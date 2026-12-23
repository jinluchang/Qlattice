"""
Module ``qlat.hmc``
===================\n
Pure-Python public HMC domain field wrappers over the private
``qlat.hmc_core`` leaf.
"""

from qlat_utils import DataType

from .field import Field

class GaugeMomentum(Field):
    """Gauge momentum field: ColorMatrix elements, four directions per site."""

    def __init__(self, geo=None, multiplicity=4):
        if not isinstance(multiplicity, int):
            raise TypeError(
                "GaugeMomentum: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity != 4:
            raise ValueError(
                f"GaugeMomentum: multiplicity must be 4, got {multiplicity}"
            )
        super().__init__(DataType.ColorMatrix, geo, 4)

    def set_rand(self, rng, sigma=1.0):
        """Fill with Gaussian anti-Hermitian traceless momentum matrices."""
        return set_rand_gauge_momentum(self, sigma, rng)

    def set_rand_fa(self, mf, rng):
        """Fill with Gaussian momentum scaled by ``sqrt(mf)`` per site."""
        return set_rand_gauge_momentum_fa(self, mf, rng)

    def __rmul__(self, other):
        """Gauge transformation acting on the momentum field."""
        return gm_apply_gauge_transformation(self, other)

__all__ = [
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
    "gm_hamilton_node",
    "gm_hamilton_node_fa",
    "project_gauge_transform",
    "set_anti_hermitian_matrix_from_basis",
    "set_basis_from_anti_hermitian_matrix",
    "set_gauge_transform_momentum",
    "set_gm_force",
    "set_gm_force_dual",
    "set_rand_gauge_momentum",
    "set_rand_gauge_momentum_fa",
]

from .hmc_core import (
    dot_gauge_momentum,
    field_color_matrix_exp,
    field_color_matrix_mul,
    gf_evolve,
    gf_evolve_dual,
    gf_evolve_fa,
    gf_evolve_fa_dual,
    gf_hamilton_node,
    gm_apply_gauge_transformation,
    gm_hamilton_node,
    gm_hamilton_node_fa,
    project_gauge_transform,
    set_anti_hermitian_matrix_from_basis,
    set_basis_from_anti_hermitian_matrix,
    set_gauge_transform_momentum,
    set_gm_force,
    set_gm_force_dual,
    set_rand_gauge_momentum,
    set_rand_gauge_momentum_fa,
)
