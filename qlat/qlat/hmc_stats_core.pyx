# cython: binding=True, embedsignature=True

"""
Private Cython leaf for HMC diagnostics; public wrappers live in
pure-Python ``qlat.hmc_stats``.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_core cimport FieldCore as CleanFieldCore

cdef cc.Field* _fptr(object obj) except NULL:
    if isinstance(obj, CleanFieldCore):
        return <cc.Field*>&((<CleanFieldCore>obj).xx)
    raise TypeError(f"expected a Field, got {type(obj).__name__}")

def _get_gm_force_magnitudes_core(object gm_force, cc.Int n_elems):
    cdef cc.Field* gmp = _fptr(gm_force)
    cdef cc.std_vector[cc.RealD] mag_vec = cc.get_gm_force_magnitudes(
        gmp[0], n_elems)
    cdef size_t i
    cdef list ret = []
    for i in range(mag_vec.size()):
        ret.append(mag_vec[i])
    return ret

def _display_gm_force_magnitudes_core(object gm_force, cc.Int n_elems):
    cdef cc.Field* gmp = _fptr(gm_force)
    cc.display_gm_force_magnitudes(gmp[0], n_elems)

def _save_gm_force_magnitudes_list_core(object fn):
    cc.save_gm_force_magnitudes_list(as_bytes(fn))

def _display_gauge_field_info_table_with_wilson_flow_core(
    object fn_gf_info, object fn_wilson_flow_energy, object gf,
    cc.RealD flow_time, cc.Int flow_steps, cc.Int steps, cc.RealD c1=0.0
):
    cdef cc.Field* gfp = _fptr(gf)
    cc.display_gauge_field_info_table_with_wilson_flow(
        as_bytes(fn_gf_info), as_bytes(fn_wilson_flow_energy), gfp[0],
        flow_time, flow_steps, steps, c1
    )
