# cython: binding=True, embedsignature=True

"""
Module ``qlat.qcd``
====================\n
Gauge field operations, gauge transformations, Wilson lines, and
domain-wall fermion (DWF) QED solvers for lattice QCD simulations.\n
Documentation: ``docs/qlat/qlat_qcd.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .geometry cimport Geometry
from .field_types cimport Field
from .propagator cimport (
    Prop,
    SelProp,
    PselProp,
    FermionField4d,
    SpinProp,
)
from .field_selection cimport (
    FieldSelection,
    PointsSelection,
)

from cpython cimport Py_buffer
from cpython.buffer cimport PyBUF_FORMAT

class q:
    from qlat_utils import (
        timer,
    )

import numpy as np

cdef class GaugeField(Field):

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeColorMatrix:
            raise ValueError(f"GaugeField: dtype must be ElemTypeColorMatrix, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"GaugeField: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 4
        if multiplicity != 4:
            raise ValueError(f"GaugeField: multiplicity must be 4, got {multiplicity}")
        super().__init__(dtype=ElemTypeColorMatrix, geo=geo, multiplicity=4)

    @q.timer
    def save(self, path):
        """
        Save with the standard NERSC format
        """
        cdef bytes path_b = as_bytes(path)
        return cc.save_gauge_field(self.xx, path_b)

    @q.timer
    def load(self, path):
        """
        Load with the standard NERSC format
        """
        cdef bytes path_b = as_bytes(path)
        return cc.load_gauge_field(self.xx, path_b)

    def set_rand(self, RngState rng, cc.RealD sigma=0.5, cc.Int n_step=1):
        set_g_rand_color_matrix_field(self, rng, sigma, n_step)

    def unitarize(self):
        cc.unitarize(self.xx)

    def su_projection(self, cc.RealD tolerance=1.0e-8):
        """
        Project each link onto SU(3) with the APE trace-maximizing algorithm
        (in place).  Per link this is the projection of
        `gf_ape_smear(gf, 0.0, 1)`; `tolerance` is the trace-gain threshold of
        the SU(2) subgroup sweep.
        """
        cc.gf_su_projection(self.xx, tolerance)

    def plaq(self):
        return gf_avg_plaq(self)

    def link_trace(self):
        return gf_avg_link_trace(self)

    def twist_boundary_at_boundary(self, cc.RealD lmom=-0.5, cc.Int mu=3):
        """
        modify in place
        """
        gf_twist_boundary_at_boundary(self, lmom, mu)

    def show_info(self):
        gf_show_info(self)

###

cdef class GaugeTransform(Field):

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeColorMatrix:
            raise ValueError(f"GaugeTransform: dtype must be ElemTypeColorMatrix, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"GaugeTransform: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 1
        if multiplicity != 1:
            raise ValueError(f"GaugeTransform: multiplicity must be 1, got {multiplicity}")
        super().__init__(dtype=ElemTypeColorMatrix, geo=geo, multiplicity=1)

    @q.timer
    def save(self, path):
        """
        Save as RealD precision with the generic Field format ``save_double``
        """
        return self.save_double(path)

    @q.timer
    def load(self, path):
        """
        Load as RealD precision with the generic Field format ``load_double``
        """
        return self.load_double(path)

    @q.timer
    def save_cps(self, path):
        """
        Save with the format used in CPS
        """
        cdef bytes path_b = as_bytes(path)
        return cc.save_gauge_transform_cps(self.xx, path_b)

    @q.timer
    def load_cps(self, path):
        """
        Load with the format used in CPS
        """
        cdef bytes path_b = as_bytes(path)
        return cc.load_gauge_transform_cps(self.xx, path_b)

    def set_rand(self, RngState rng, cc.RealD sigma=0.5, cc.Int n_step=1):
        set_g_rand_color_matrix_field(self, rng, sigma, n_step)

    def unitarize(self):
        cc.unitarize(self.xx)

    def __mul__(self, other):
        """
        other can be GaugeTransform, GaugeField, GaugeMomentum, Prop, SelProp,
        PselProp, list
        #
        A ``GaugeMomentum`` is handled by its own ``__rmul__`` (not by a branch
        here); an unsupported operand returns ``NotImplemented``, so Python
        raises ``TypeError``.
        """
        cdef GaugeTransform gt, gt1
        cdef GaugeField gf, gf1
        cdef Prop prop, prop1
        cdef SelProp s_prop, s_prop1
        cdef PselProp ps_prop, ps_prop1
        cdef FermionField4d ff, ff1
        cdef FieldSelection fsel
        cdef PointsSelection psel
        if isinstance(other, GaugeTransform):
            gt1 = other
            gt = GaugeTransform()
            cc.gt_apply_gauge_transformation(gt.xx, gt1.xx, self.xx)
            return gt
        elif isinstance(other, GaugeField):
            gf1 = other
            gf = GaugeField()
            cc.gf_apply_gauge_transformation(gf.xx, gf1.xx, self.xx, False)
            return gf
        elif isinstance(other, Prop):
            prop1 = other
            prop = Prop()
            cc.prop_apply_gauge_transformation(prop.xx, prop1.xx, self.xx)
            return prop
        elif isinstance(other, SelProp):
            s_prop1 = other
            fsel = other.fsel
            s_prop = SelProp(fsel)
            cc.prop_apply_gauge_transformation(s_prop.xx, s_prop1.xx, self.xx, fsel.xx)
            return s_prop
        elif isinstance(other, PselProp):
            ps_prop1 = other
            psel = other.psel
            ps_prop = PselProp(psel)
            cc.prop_apply_gauge_transformation(ps_prop.xx, ps_prop1.xx, self.xx, psel.xx)
            return ps_prop
        elif isinstance(other, FermionField4d):
            ff1 = other
            ff = FermionField4d()
            cc.ff_apply_gauge_transformation(ff.xx, ff1.xx, self.xx)
            return ff
        elif isinstance(other, list):
            return [ self * p for p in other ]
        else:
            return NotImplemented

    def inv(self):
        cdef GaugeTransform gt_inv = GaugeTransform()
        cc.gt_invert(gt_inv.xx, self.xx)
        return gt_inv

###

def gf_avg_plaq(GaugeField gf):
    assert gf is not None
    return cc.gf_avg_plaq(gf.xx)

def gf_avg_spatial_plaq(GaugeField gf):
    assert gf is not None
    return cc.gf_avg_spatial_plaq(gf.xx)

def gf_avg_link_trace(GaugeField gf):
    assert gf is not None
    return cc.gf_avg_link_trace(gf.xx)

def gf_plaq_field(GaugeField gf):
    assert gf is not None
    cdef Field f_plaq = Field(dtype=ElemTypeRealD)
    cc.gf_plaq_field(f_plaq.xx, gf.xx)
    return f_plaq

@q.timer
def set_tr_less_anti_herm_matrix(Field fc):
    cc.make_tr_less_anti_herm_matrix(fc.xx)

def gf_wilson_line_no_comm(wlf, m, gf_ext, path, path_n=None):
    """
    wlf = Field(dtype=ElemTypeColorMatrix, geo=geo)
    will only modify the m'th component
    e.g. path = [ mu, mu, nu, -mu-1, -mu-1, ]
    e.g. path = [ mu, nu, -mu-1, ], path_n = [ 2, 1, 2, ]
    """
    cdef cc.std_vector[cc.Int] path_v = cc.std_vector[cc.Int]()
    cdef cc.std_vector[cc.Int] path_n_v = cc.std_vector[cc.Int]()
    cdef Py_ssize_t i
    cdef Field wlf_f = wlf
    cdef GaugeField gf_f = gf_ext
    for i in range(len(path)):
        path_v.push_back(path[i])
    if path_n is None:
        cc.gf_wilson_line_no_comm(wlf_f.xx, m, gf_f.xx, path_v)
    else:
        for i in range(len(path_n)):
            path_n_v.push_back(path_n[i])
        cc.gf_wilson_line_no_comm(wlf_f.xx, m, gf_f.xx, path_v, path_n_v)

def gf_avg_wilson_loop_normalized_tr(GaugeField gf, int l, int t):
    cdef cc.PyComplexD tr = cc.pycc_d(
        cc.matrix_trace(cc.gf_avg_wilson_loop(gf.xx, l, t)))
    return tr.real / 3.0

def set_g_rand_color_matrix_field(Field fc, RngState rng,
                                  cc.RealD sigma, cc.Int n_steps=1):
    cc.set_g_rand_color_matrix_field(fc.xx, rng.xx, sigma, n_steps)

def gf_twist_boundary_at_boundary(GaugeField gf, cc.RealD lmom=-0.5, int mu=3):
    """
    modify gf in place
    """
    cc.py_twist_boundary_at_boundary(gf.xx, lmom, mu)

### -------------------------------------------------------------------
### cqlat-compatible entry points

def save_gauge_transform_cps(GaugeTransform gt, path):
    """
    Save a GaugeTransform with the format used in CPS.
    """
    cdef bytes path_b = as_bytes(path)
    return cc.save_gauge_transform_cps(gt.xx, path_b)

def load_gauge_transform_cps(GaugeTransform gt, path):
    """
    Load a GaugeTransform with the format used in CPS.
    """
    cdef bytes path_b = as_bytes(path)
    return cc.load_gauge_transform_cps(gt.xx, path_b)

def gf_reduce_half(GaugeField gf):
    """
    return hgf with half of the size in all directions
    Do not modify `gf`.
    Can perform some shift before call this function, e.g.
    `gf_reduce_half(gf.shift())`
    """
    cdef GaugeField hgf = GaugeField()
    cc.gf_reduce_half(hgf.xx, gf.xx)
    return hgf

###

@q.timer
def invert_dwf_qed(
        Field f_in4d, Field gf1,
        cc.RealD mass, cc.RealD m5, cc.Int ls,
        *,
        t_wick_phase_factor_arr=None,
        cc.Bool is_dagger=False,
        cc.RealD stop_rsd=1e-8, cc.Long max_num_iter=50000,
        ):
    """
    properly project to 4d fermion field
    if is_dagger is false (default), then M out = in
    if is_dagger is true, then M^dag out = in
    #
    gf1 = q.mk_left_expanded_field(gf)
    """
    cdef Field f_out4d = Field(dtype=ElemTypeComplexD)
    cdef cc.vector[cc.ComplexD] t_wick_phase_factor_vec = cc.vector[cc.ComplexD]()
    cdef cc.Int t_size
    cdef cc.Int i
    if t_wick_phase_factor_arr is not None:
        t_size = len(t_wick_phase_factor_arr)
        t_wick_phase_factor_vec.resize(t_size)
        for i in range(t_size):
            t_wick_phase_factor_vec[i] = cc.ccpy_d(t_wick_phase_factor_arr[i])
    cc.invert_dwf_qed(
        f_out4d.xx, f_in4d.xx, gf1.xx,
        mass, m5, ls, t_wick_phase_factor_vec, is_dagger, stop_rsd, max_num_iter)
    return f_out4d

@q.timer
def cg_with_m_dwf_qed(
        Field f_in5d, Field gf1,
        cc.RealD mass, cc.RealD m5, cc.Int ls,
        *,
        t_wick_phase_factor_arr=None,
        cc.Bool is_dagger=False,
        cc.RealD stop_rsd=1e-8, cc.Long max_num_iter=50000,
        ):
    """
    if is_dagger is false, then M^dag M out = in
    if is_dagger is true, then M M^dag out = in
    #
    gf1 = q.mk_left_expanded_field(gf)
    """
    cdef Field f_out5d = Field(dtype=ElemTypeComplexD)
    cdef cc.vector[cc.ComplexD] t_wick_phase_factor_vec = cc.vector[cc.ComplexD]()
    cdef cc.Int t_size
    cdef cc.Int i
    if t_wick_phase_factor_arr is not None:
        t_size = len(t_wick_phase_factor_arr)
        t_wick_phase_factor_vec.resize(t_size)
        for i in range(t_size):
            t_wick_phase_factor_vec[i] = cc.ccpy_d(t_wick_phase_factor_arr[i])
    cc.cg_with_m_dwf_qed(
        f_out5d.xx, f_in5d.xx, gf1.xx,
        mass, m5, ls, t_wick_phase_factor_vec, is_dagger, stop_rsd, max_num_iter)
    return f_out5d

@q.timer
def multiply_m_dwf_qed(
        Field f_in5d, Field gf1,
        cc.RealD mass, cc.RealD m5, cc.Int ls,
        *,
        t_wick_phase_factor_arr=None,
        cc.Bool is_dagger=False,
        ):
    """
    gf1 = q.mk_left_expanded_field(gf)
    """
    cdef Field f_out5d = Field(dtype=ElemTypeComplexD)
    cdef cc.vector[cc.ComplexD] t_wick_phase_factor_vec = cc.vector[cc.ComplexD]()
    cdef cc.Int t_size
    cdef cc.Int i
    if t_wick_phase_factor_arr is not None:
        t_size = len(t_wick_phase_factor_arr)
        t_wick_phase_factor_vec.resize(t_size)
        for i in range(t_size):
            t_wick_phase_factor_vec[i] = cc.ccpy_d(t_wick_phase_factor_arr[i])
    cc.multiply_m_dwf_qed(f_out5d.xx, f_in5d.xx, gf1.xx, mass, m5, ls, t_wick_phase_factor_vec, is_dagger)
    return f_out5d

### -------------------------------------------------------------------

# Imported at the end of the module: ``qcd_utils`` needs the gauge field
# helpers defined above, while ``GaugeField.show_info`` calls it back.
from .qcd_utils import (
        gf_show_info,
        gf_wilson_lines_no_comm,
        mk_left_expanded_field,
        )
