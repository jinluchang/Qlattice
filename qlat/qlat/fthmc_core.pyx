# cython: binding=True, embedsignature=True

"""
Private Cython leaf for flowed-HMC utilities; public ``FlowInfo`` and
functions live in pure-Python ``qlat.fthmc``.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_core cimport FieldCore as CleanFieldCore
from .gauge_action cimport GaugeAction

cdef cc.Field* _fptr(object obj) except NULL:
    if isinstance(obj, CleanFieldCore):
        return <cc.Field*>&((<CleanFieldCore>obj).xx)
    raise TypeError(f"expected a Field, got {type(obj).__name__}")

cdef class FlowInfoCore:

    cdef cc.FlowInfo xx

    def __cinit__(self):
        self.xx = cc.FlowInfo()

    def _add_flow(self, eo, mu, epsilon, flow_size=1):
        self.xx.v.push_back(cc.FlowStepInfo(eo, mu, epsilon, flow_size))

    def _add_rand_order_flow(self, rng, epsilon, *args):
        if len(args) == 0:
            _add_rand_order_flow_flow_info_core(self, rng, epsilon)
        elif len(args) == 1:
            epsilon2 = args[0]
            _add_rand_order_flow2_flow_info_core(self, rng, epsilon, epsilon2)
        else:
            raise Exception("add_rand_order_flow")

    def _show(self):
        return as_str_std(cc.show(self.xx))

### -------------------------------------------------------------------

def _add_flow_flow_info_core(FlowInfoCore fi, eo, mu, epsilon, flow_size=1):
    fi._add_flow(eo, mu, epsilon, flow_size)

def _show_flow_info_core(FlowInfoCore fi):
    return fi._show()

def _add_rand_order_flow_flow_info_core(FlowInfoCore fi, RngState rs, cc.RealD epsilon):
    cdef cc.FlowInfo step = cc.mk_flow_info_step(rs.xx, epsilon)
    cdef size_t i
    for i in range(step.v.size()):
        fi.xx.v.push_back(step.v[i])

def _add_rand_order_flow2_flow_info_core(
        FlowInfoCore fi, RngState rs, cc.RealD epsilon, cc.RealD epsilon2):
    cdef cc.FlowInfo step = cc.mk_flow_info_step(rs.xx, epsilon, epsilon2)
    cdef size_t i
    for i in range(step.v.size()):
        fi.xx.v.push_back(step.v[i])

def _gf_flow_core(object gf, object gf0, FlowInfoCore fi):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* gp0 = _fptr(gf0)
    cc.gf_flow(gp[0], gp0[0], fi.xx)

def _gf_flow_inv_core(object gf, object gf1, FlowInfoCore fi):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* gp1 = _fptr(gf1)
    cc.gf_flow_inv(gp[0], gp1[0], fi.xx)

def _gf_hamilton_flowed_node_core(object gf0, GaugeAction ga, FlowInfoCore fi):
    cdef cc.Field* gp0 = _fptr(gf0)
    return cc.gf_hamilton_flowed_node(gp0[0], ga.xx, fi.xx)

def _set_gm_force_flowed_core(
        object gm_force, object gf0, GaugeAction ga, FlowInfoCore fi):
    cdef cc.Field* gmp = _fptr(gm_force)
    cdef cc.Field* gp0 = _fptr(gf0)
    cc.set_gm_force_flowed(gmp[0], gp0[0], ga.xx, fi.xx)

def _set_gm_force_flowed_no_det_core(
        object gm_force, object gm_force_pre, object gf0, FlowInfoCore fi):
    cdef cc.Field* gmp = _fptr(gm_force)
    cdef cc.Field* gmpp = _fptr(gm_force_pre)
    cdef cc.Field* gp0 = _fptr(gf0)
    cc.set_gm_force_flowed_no_det(gmp[0], gmpp[0], gp0[0], fi.xx)
