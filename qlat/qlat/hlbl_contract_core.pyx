# cython: binding=True, embedsignature=True

"""
Private Cython leaf for HLbL contraction routines; public classes and
functions live in pure-Python ``qlat.hlbl_contract``.
"""

from . cimport everything as cc
from qlat_utils.all cimport *
from qlat_utils.string_utils cimport as_bytes, as_str_std
from qlat_utils import DataType as DataTypePy
cimport numpy
import numpy as np

from .geometry cimport Geometry
from .field_core cimport (
    SelectedPointsCore as CleanSelectedPointsCore,
    SelectedFieldCore as CleanSelectedFieldCore,
    FieldCore as CleanFieldCore,
)
from .field_selection_core cimport PointsSelectionCore as CleanPointsSelectionCore

cdef inline cc.ComplexD _ccpy_d(cc.PyComplexD x):
    return (<cc.ComplexD*>(&x))[0]

cdef numpy.ndarray sl_arr_from_sl_table(const cc.SlTable& x):
    cdef cc.Long s_limit = x.s_limit
    cdef cc.Long l_limit = x.l_limit
    cdef numpy.ndarray sl_arr = np.zeros((s_limit, l_limit,), dtype=np.complex128)
    cdef cc.PyComplexD[:] ptr = sl_arr.ravel()
    cdef cc.Long table_size = x.table.size()
    cc.memcpy(&ptr[0], x.table.data(), table_size * sizeof(cc.PyComplexD))
    return sl_arr

def _mk_m_z_field_tag_core(
        object psel_d, Coordinate xg_x, Coordinate xg_y, cc.RealD a, cc.Int tag):
    cdef CleanPointsSelectionCore psel_d_c = psel_d
    cdef Geometry geo = Geometry(psel_d_c._get_total_site())
    cdef CleanSelectedPointsCore smf_d = CleanSelectedPointsCore()
    smf_d._init_from_psel(DataTypePy.RealD, psel_d_c, 0)
    cc.set_m_z_field_tag(
        (<cc.SelectedPoints*>&smf_d.xx)[0],
        (<cc.PointsSelection*>&psel_d_c.xx)[0],
        geo.xx,
        xg_x.xx,
        xg_y.xx,
        a,
        tag,
    )
    return smf_d

def _contract_four_pair_labels_core(list tags):
    cdef cc.std_vector[cc.std_string] tags_v = [as_bytes(x) for x in tags]
    return [as_str_std(v) for v in cc.contract_four_pair_labels(tags_v)]

def _contract_two_plus_two_pair_labels_core():
    return [as_str_std(v) for v in cc.contract_two_plus_two_pair_labels()]

def _mk_local_current_from_props_core(object sprop1, object sprop2):
    cdef CleanSelectedPointsCore sp1 = sprop1
    cdef CleanSelectedPointsCore sp2 = sprop2
    cdef CleanPointsSelectionCore psel_d = sp1._get_psel_core()
    cdef Geometry geo = sp1._get_geo()
    cdef CleanSelectedPointsCore scf = CleanSelectedPointsCore()
    scf._init_from_psel(DataTypePy.WilsonMatrix, psel_d, 0)
    cc.set_local_current_from_props(
        (<cc.SelectedPoints*>&scf.xx)[0],
        (<cc.SelectedPoints*>&sp1.xx)[0],
        (<cc.SelectedPoints*>&sp2.xx)[0],
        (<cc.PointsSelection*>&psel_d.xx)[0],
        geo.xx,
    )
    return scf

def _mk_psel_d_prob_xy_core(
        object psel_prob, object psel_d_prob, cc.Long idx_xg_x, cc.Long idx_xg_y):
    cdef CleanSelectedPointsCore sp_prob = psel_prob
    cdef CleanSelectedPointsCore sp_d_prob = psel_d_prob
    cdef CleanPointsSelectionCore psel = sp_prob._get_psel_core()
    cdef CleanPointsSelectionCore psel_d = sp_d_prob._get_psel_core()
    cdef Geometry geo = sp_prob._get_geo()
    cdef Geometry geo_d = sp_d_prob._get_geo()
    if geo.local_site != geo_d.local_site:
        raise Exception(f"psel site: {geo.local_site} ; psel_d site: {geo_d.local_site}.")
    cdef CleanSelectedPointsCore psel_d_prob_xy = CleanSelectedPointsCore()
    psel_d_prob_xy._init_from_psel(DataTypePy.RealD, psel_d, 0)
    cdef cc.RealD prob_pair = cc.set_psel_d_prob_xy(
        (<cc.SelectedPoints*>&psel_d_prob_xy.xx)[0],
        (<cc.PointsSelection*>&psel.xx)[0],
        (<cc.SelectedPoints*>&sp_prob.xx)[0],
        (<cc.PointsSelection*>&psel_d.xx)[0],
        (<cc.SelectedPoints*>&sp_d_prob.xx)[0],
        idx_xg_x,
        idx_xg_y,
    )
    return prob_pair, psel_d_prob_xy

cdef class CurrentMomentsCore:

    def __cinit__(self):
        self.xx.init()

    def _set_from_current(self, current, psel_d_prob_xy):
        cdef CleanSelectedPointsCore cur = current
        cdef CleanSelectedPointsCore sp = psel_d_prob_xy
        cdef CleanPointsSelectionCore psel_d = sp._get_psel_core()
        cdef Geometry geo = sp._get_geo()
        cc.set_current_moments_from_current(
            self.xx,
            (<cc.SelectedPoints*>&cur.xx)[0],
            (<cc.PointsSelection*>&psel_d.xx)[0],
            (<cc.SelectedPoints*>&sp.xx)[0],
            geo.xx,
        )

    def _assign(self, CurrentMomentsCore other):
        cc.assign_direct(self.xx, other.xx)

    def _copy(self):
        cdef CurrentMomentsCore out = CurrentMomentsCore()
        cc.assign_direct(out.xx, self.xx)
        return out

    def _glb_sum(self):
        cdef CurrentMomentsCore out = self._copy()
        cc.glb_sum_in_place(out.xx)
        return out

def _contract_four_pair_no_glb_sum_core(
        cc.PyComplexD coef,
        object psel_prob,
        object psel_d_prob,
        cc.Long idx_xg_x,
        cc.Long idx_xg_y,
        object smf_d,
        object sc_xy,
        object sc_yx,
        CurrentMomentsCore cm_xy,
        CurrentMomentsCore cm_yx,
        cc.Int inv_type,
        tags,
        cc.Long r_sq_limit,
        cc.RealD muon_mass,
        cc.RealD z_v,
        ):
    cdef CleanSelectedPointsCore sp_prob = psel_prob
    cdef CleanSelectedPointsCore sp_d_prob = psel_d_prob
    cdef CleanSelectedPointsCore sp_smf = smf_d
    cdef CleanSelectedPointsCore sp_sc_xy = sc_xy
    cdef CleanSelectedPointsCore sp_sc_yx = sc_yx
    cdef CleanPointsSelectionCore psel = sp_prob._get_psel_core()
    cdef CleanPointsSelectionCore psel_d = sp_d_prob._get_psel_core()
    cdef Geometry geo = sp_prob._get_geo()
    cdef Geometry geo_d = sp_d_prob._get_geo()
    if geo.local_site != geo_d.local_site:
        raise Exception(f"psel site: {geo.local_site} ; psel_d site: {geo_d.local_site}.")
    cdef cc.std_vector[cc.std_string] tags_v = [as_bytes(x) for x in tags]
    cdef cc.std_vector[cc.SlTable] sl_table_vec = cc.contract_four_pair_no_glb_sum(
        _ccpy_d(coef),
        (<cc.PointsSelection*>&psel.xx)[0],
        (<cc.PointsSelection*>&psel_d.xx)[0],
        (<cc.SelectedPoints*>&sp_d_prob.xx)[0],
        geo.xx,
        idx_xg_x,
        idx_xg_y,
        (<cc.SelectedPoints*>&sp_smf.xx)[0],
        (<cc.SelectedPoints*>&sp_sc_xy.xx)[0],
        (<cc.SelectedPoints*>&sp_sc_yx.xx)[0],
        (<cc.CurrentMomentsWilsonMatrix*>&cm_xy.xx)[0],
        (<cc.CurrentMomentsWilsonMatrix*>&cm_yx.xx)[0],
        inv_type,
        tags_v,
        r_sq_limit,
        muon_mass,
        z_v,
    )
    cdef cc.Long s = sl_table_vec.size()
    cdef list sl_arr_list = []
    for i in range(s):
        sl_arr_list.append(sl_arr_from_sl_table(sl_table_vec[i]))
    return np.array(sl_arr_list, dtype=np.complex128)

def _contract_two_plus_two_pair_no_glb_sum_core(
        cc.PyComplexD coef,
        object psel_prob,
        object lps_hvp_x,
        object psel_lps_prob,
        object edl_list_c,
        cc.Long idx_xg_x,
        cc.Long r_sq_limit,
        cc.RealD muon_mass,
        cc.RealD z_v,
        ):
    cdef CleanSelectedPointsCore sp_prob = psel_prob
    cdef CleanSelectedPointsCore sp_hvp = lps_hvp_x
    cdef CleanSelectedPointsCore sp_lps = psel_lps_prob
    cdef CleanSelectedPointsCore sp_edl = edl_list_c
    cdef CleanPointsSelectionCore psel = sp_prob._get_psel_core()
    cdef CleanPointsSelectionCore psel_lps = sp_lps._get_psel_core()
    cdef Geometry geo = sp_prob._get_geo()
    cdef cc.Long n_points_selected = 0
    cdef cc.Long n_points_computed = 0
    cdef cc.std_vector[cc.SlTable] sl_table_vec = cc.contract_two_plus_two_pair_no_glb_sum(
        n_points_selected,
        n_points_computed,
        _ccpy_d(coef),
        geo.xx,
        (<cc.PointsSelection*>&psel.xx)[0],
        (<cc.SelectedPoints*>&sp_prob.xx)[0],
        (<cc.PointsSelection*>&psel_lps.xx)[0],
        (<cc.SelectedPoints*>&sp_lps.xx)[0],
        idx_xg_x,
        (<cc.SelectedPoints*>&sp_hvp.xx)[0],
        (<cc.SelectedPoints*>&sp_edl.xx)[0],
        r_sq_limit,
        muon_mass,
        z_v,
    )
    cdef cc.Long s = sl_table_vec.size()
    cdef list sl_arr_list = []
    for i in range(s):
        sl_arr_list.append(sl_arr_from_sl_table(sl_table_vec[i]))
    return n_points_selected, n_points_computed, np.array(sl_arr_list, dtype=np.complex128)
