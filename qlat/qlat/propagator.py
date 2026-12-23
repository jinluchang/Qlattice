"""
Module ``qlat.propagator``
==========================\n
Pure-Python public domain skeleton for propagator field wrappers.
C++-backed propagator operations and the selected-field/selected-points
wrappers are added after the C++ field headers and ops freeze; this module is
not installed until the propagator migration replaces the old Cython module.
"""

from qlat_utils import DataType

from .field import Field, SelectedField, SelectedPoints

class Prop(Field):
    """Propagator field: one WilsonMatrix element per site."""

    def __init__(self, geo=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"Prop: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(f"Prop: multiplicity must be 1, got {multiplicity}")
        super().__init__(DataType.WilsonMatrix, geo, 1)

class SpinProp(Field):
    """Spin propagator field: one SpinMatrix element per site."""

    def __init__(self, geo=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"SpinProp: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(f"SpinProp: multiplicity must be 1, got {multiplicity}")
        super().__init__(DataType.SpinMatrix, geo, 1)

class SelProp(SelectedField):
    """Selected propagator field: WilsonMatrix elements."""

    def __init__(self, fsel=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                "SelProp: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(f"SelProp: multiplicity must be 1, got {multiplicity}")
        super().__init__(DataType.WilsonMatrix, fsel, 1)

class PselProp(SelectedPoints):
    """Propagator on selected points: WilsonMatrix elements."""

    def __init__(self, psel=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                "PselProp: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(f"PselProp: multiplicity must be 1, got {multiplicity}")
        super().__init__(DataType.WilsonMatrix, psel, 1)

class FermionField4d(Field):
    """Fermion field: WilsonVector elements."""

    def __init__(self, geo=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                "FermionField4d: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(
                f"FermionField4d: multiplicity must be 1, got {multiplicity}"
            )
        super().__init__(DataType.WilsonVector, geo, 1)

__all__ = [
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
    "free_scalar_mom_invert",
    "get_rand_u1_sol",
    "invert_qed",
    "mk_ff_list_from_prop",
    "mk_point_src",
    "mk_prop_from_ff_list",
    "mk_rand_u1_src",
    "mk_rand_vol_u1",
    "mk_rand_vol_u1_src",
    "mk_wall_src",
    "set_point_src",
    "set_rand_vol_u1",
    "set_rand_vol_u1_src",
    "set_wall_src",
]

from .propagator_core import (
    convert_mspincolor_from_wm,
    convert_wm_from_mspincolor,
    flip_tpbc_with_tslice,
    free_invert,
    free_mom_invert,
    free_scalar_deriv_mom,
    free_scalar_mom_invert,
    get_rand_u1_sol,
    invert_qed,
    mk_ff_list_from_prop,
    mk_point_src,
    mk_prop_from_ff_list,
    mk_rand_u1_src,
    mk_rand_vol_u1,
    mk_rand_vol_u1_src,
    mk_wall_src,
    set_point_src,
    set_rand_vol_u1,
    set_rand_vol_u1_src,
    set_wall_src,
)
