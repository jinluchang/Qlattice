"""
Module ``qlat.hlbl_contract``
===============================\n
Public HLbL contraction wrappers over the private ``qlat.hlbl_contract_core``
leaf.
"""

from qlat_utils import Coordinate, timer

from .field import SelectedPoints, _wrap_core
from .hlbl_contract_core import (
    CurrentMomentsCore as _CurrentMomentsCore,
)
from .hlbl_contract_core import (
    _contract_four_pair_labels_core,
    _contract_four_pair_no_glb_sum_core,
    _contract_two_plus_two_pair_labels_core,
    _contract_two_plus_two_pair_no_glb_sum_core,
    _mk_local_current_from_props_core,
    _mk_m_z_field_tag_core,
    _mk_psel_d_prob_xy_core,
)

def _wrap_sp(core):
    return _wrap_core(core, SelectedPoints)

class CurrentMoments:
    """Accumulated current moments for HLbL contractions."""

    def __init__(self, *args):
        self._core = _CurrentMomentsCore()
        if len(args) > 0:
            if len(args) == 2 and isinstance(args[0], SelectedPoints):
                current, psel_d_prob_xy = args
                self.set_from_current(current, psel_d_prob_xy)
            else:
                raise Exception("CurrentMoments.__init__")

    def __imatmul__(self, v1):
        if not isinstance(v1, CurrentMoments):
            raise TypeError(f"expected CurrentMoments, got {type(v1).__name__}")
        self._core._assign(v1._core)
        return self

    def copy(self, is_copying_data=True):
        x = CurrentMoments()
        if is_copying_data:
            x @= self
        return x

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    @timer
    def set_from_current(self, current, psel_d_prob_xy):
        if not isinstance(current, SelectedPoints) or not isinstance(
            psel_d_prob_xy, SelectedPoints
        ):
            raise TypeError("expected SelectedPoints")
        return self._core._set_from_current(current, psel_d_prob_xy)

    @timer
    def glb_sum(self):
        """Return the globally summed copy without modifying self."""
        out = CurrentMoments()
        out._core = self._core._glb_sum()
        return out

@timer
def mk_m_z_field_tag(psel_d, xg_x, xg_y, a, tag):
    """Return a RealD SelectedPoints muon-line field for vertex z."""
    if not isinstance(xg_x, Coordinate) or not isinstance(xg_y, Coordinate):
        raise TypeError("xg_x and xg_y must be Coordinate")
    return _wrap_sp(_mk_m_z_field_tag_core(psel_d, xg_x, xg_y, a, tag))

def contract_four_pair_labels(tags):
    return _contract_four_pair_labels_core(list(tags))

def contract_two_plus_two_pair_labels():
    return _contract_two_plus_two_pair_labels_core()

@timer
def mk_local_current_from_props(sprop1, sprop2):
    """Return the local current selected-points field from two propagators."""
    if not isinstance(sprop1, SelectedPoints) or not isinstance(sprop2, SelectedPoints):
        raise TypeError("expected SelectedPoints from mk_local_current_from_props")
    return _wrap_sp(_mk_local_current_from_props_core(sprop1, sprop2))

@timer
def mk_psel_d_prob_xy(psel_prob, psel_d_prob, idx_xg_x, idx_xg_y):
    """Return (prob_pair, psel_d_prob_xy)."""
    if not isinstance(psel_prob, SelectedPoints) or not isinstance(
        psel_d_prob, SelectedPoints
    ):
        raise TypeError("expected SelectedPoints")
    prob_pair, core = _mk_psel_d_prob_xy_core(
        psel_prob, psel_d_prob, idx_xg_x, idx_xg_y
    )
    return prob_pair, _wrap_sp(core)

@timer
def contract_four_pair_no_glb_sum(
    coef,
    psel_prob,
    psel_d_prob,
    idx_xg_x,
    idx_xg_y,
    smf_d,
    sc_xy,
    sc_yx,
    cm_xy,
    cm_yx,
    inv_type,
    tags,
    r_sq_limit,
    muon_mass,
    z_v,
):
    """Return the four-pair contraction array before global summation."""
    for obj in (psel_prob, psel_d_prob, smf_d, sc_xy, sc_yx):
        if not isinstance(obj, SelectedPoints):
            raise TypeError("expected SelectedPoints")
    if not isinstance(cm_xy, CurrentMoments) or not isinstance(cm_yx, CurrentMoments):
        raise TypeError("expected CurrentMoments")
    return _contract_four_pair_no_glb_sum_core(
        coef,
        psel_prob,
        psel_d_prob,
        idx_xg_x,
        idx_xg_y,
        smf_d,
        sc_xy,
        sc_yx,
        cm_xy._core,
        cm_yx._core,
        inv_type,
        tags,
        r_sq_limit,
        muon_mass,
        z_v,
    )

@timer
def contract_two_plus_two_pair_no_glb_sum(
    coef,
    psel_prob,
    psel_lps_prob,
    idx_xg_x,
    lps_hvp_x,
    edl_list_c,
    r_sq_limit,
    muon_mass,
    z_v,
):
    """Return (n_points_selected, n_points_computed, contraction array)."""
    for obj in (psel_prob, lps_hvp_x, psel_lps_prob, edl_list_c):
        if not isinstance(obj, SelectedPoints):
            raise TypeError("expected SelectedPoints")
    return _contract_two_plus_two_pair_no_glb_sum_core(
        coef,
        psel_prob,
        lps_hvp_x,
        psel_lps_prob,
        edl_list_c,
        idx_xg_x,
        r_sq_limit,
        muon_mass,
        z_v,
    )
