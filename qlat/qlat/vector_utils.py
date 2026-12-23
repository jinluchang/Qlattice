"""
Module ``qlat.vector_utils``
=============================\n
Legacy vector-utility routines: field comparison, gwu/qlat I/O, source
construction and meson contraction helpers.\n
"""

from . import leaf_ops_core
from .field_core import FieldCore

def _require_field(obj, name):
    if not isinstance(obj, FieldCore):
        raise TypeError(f"{name}: expected a Field, got {type(obj).__name__}")
    return obj

def diff_gauge(g0, g1):
    _require_field(g0, "diff_gauge")
    _require_field(g1, "diff_gauge")
    return leaf_ops_core.diff_gauge_core(g0, g1)

def diff_prop(p0, p1):
    _require_field(p0, "diff_prop")
    _require_field(p1, "diff_prop")
    leaf_ops_core.diff_prop_core(p0, p1)

def load_gwu_link(g0, path):
    _require_field(g0, "load_gwu_link")
    leaf_ops_core.load_gwu_link_core(g0, path)

def save_gwu_prop(prop, path):
    _require_field(prop, "save_gwu_prop")
    leaf_ops_core.save_gwu_prop_core(prop, path)

def load_gwu_prop(prop, path):
    _require_field(prop, "load_gwu_prop")
    leaf_ops_core.load_gwu_prop_core(prop, path)

def save_gwu_noiP(prop, path):
    _require_field(prop, "save_gwu_noiP")
    leaf_ops_core.save_gwu_noiP_core(prop, path)

def load_gwu_noiP(prop, path):
    _require_field(prop, "load_gwu_noiP")
    leaf_ops_core.load_gwu_noiP_core(prop, path)

def load_qlat_link(g0, path):
    _require_field(g0, "load_qlat_link")
    leaf_ops_core.load_qlat_link_core(g0, path)

def save_qlat_link(g0, path):
    _require_field(g0, "save_qlat_link")
    leaf_ops_core.save_qlat_link_core(g0, path)

def random_point_src(prop, seed=0):
    _require_field(prop, "random_point_src")
    leaf_ops_core.random_point_src_core(prop, int(seed))

def make_point_prop(prop, sp=None):
    _require_field(prop, "make_point_prop")
    leaf_ops_core.make_point_prop_core(prop, sp)

def make_volume_src(prop, seed=0, mix_color=0, mix_spin=0, tini=-1):
    _require_field(prop, "make_volume_src")
    leaf_ops_core.make_volume_src_core(
        prop, int(seed), int(mix_color), int(mix_spin), int(tini)
    )

def local_sequential_source(res, src, tseq, gammai=-1):
    _require_field(res, "local_sequential_source")
    _require_field(src, "local_sequential_source")
    leaf_ops_core.local_sequential_source_core(res, src, list(tseq), int(gammai))

def meson_corr(
    p0, p1, filename, g0, g1, tini=0, invmode=1, info="NONE", shift_end=1, mom=None
):
    _require_field(p0, "meson_corr")
    _require_field(p1, "meson_corr")
    leaf_ops_core.meson_corr_core(
        p0,
        p1,
        filename,
        int(g0),
        int(g1),
        int(tini),
        int(invmode),
        info,
        int(shift_end),
        mom,
    )

def corr_dat_create(filename, key_T, dimN, info="NONE"):
    leaf_ops_core.corr_dat_create_core(filename, key_T, dimN, info)

def corr_dat_info(filename, info="NONE"):
    leaf_ops_core.corr_dat_info_core(filename, info)

def prop4d_conj(prop, rotate=1):
    _require_field(prop, "prop4d_conj")
    leaf_ops_core.prop4d_conj_core(prop, int(rotate))

def prop4d_src_gamma(prop, g0=0, Conj=0):
    _require_field(prop, "prop4d_src_gamma")
    leaf_ops_core.prop4d_src_gamma_core(prop, int(g0), int(Conj))

def prop4d_sink_gamma(prop, g0=0, Conj=0):
    _require_field(prop, "prop4d_sink_gamma")
    leaf_ops_core.prop4d_sink_gamma_core(prop, int(g0), int(Conj))
