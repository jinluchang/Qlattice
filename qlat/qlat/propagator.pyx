# cython: binding=True, embedsignature=True

"""
Module ``qlat.propagator``
===========================\n
Lattice propagator types and utilities for domain-wall fermion QCD
simulations.  Defines the core propagator containers (`Prop`, `SelProp`,
`PselProp`, `SpinProp`, `FermionField4d`) together with functions for
constructing point, wall, and random-U1 sources, performing free and
conjugate-gradient inversions, converting between Wilson-matrix and
spin-color layouts, and splitting/reassembling propagators into
individual fermion fields.\n
Documentation: ``docs/qlat/qlat_propagator.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .geometry cimport Geometry
from .field_types cimport Field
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

cdef class Prop(Field):

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeWilsonMatrix:
            raise ValueError(f"Prop: dtype must be ElemTypeWilsonMatrix, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"Prop: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 1
        if multiplicity != 1:
            raise ValueError(f"Prop: multiplicity must be 1, got {multiplicity}")
        super().__init__(dtype=ElemTypeWilsonMatrix, geo=geo, multiplicity=1)

    def get_elem_wm(self, cc.Long index, int m=0):
        cdef WilsonMatrix wm = WilsonMatrix()
        np.asarray(wm)[:] = self[index, m]
        return wm

    def __getstate__(self):
        """
        Only work when single node (or if all nodes has the same data).
        """
        return super().__getstate__()

    def __setstate__(self, state):
        """
        Only work when single node (or if all nodes has the same data).
        """
        super().__setstate__(state)

    def glb_sum_tslice(self, *, cc.Int t_dir=3):
        cdef SelectedPoints sp = <SelectedPoints>super().glb_sum_tslice(t_dir=t_dir)
        cdef PselProp sp_prop = PselProp(sp.psel)
        sp_prop @= sp
        return sp_prop

###

cdef class SelProp(SelectedField):

    def __init__(self, *args, dtype=None, fsel=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeWilsonMatrix:
            raise ValueError(f"SelProp: dtype must be ElemTypeWilsonMatrix, got {dtype}")
        if fsel is None and len(rest) > 0:
            fsel = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"SelProp: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 1
        if multiplicity != 1:
            raise ValueError(f"SelProp: multiplicity must be 1, got {multiplicity}")
        super().__init__(dtype=ElemTypeWilsonMatrix, fsel=fsel, multiplicity=1)

    def get_elem_wm(self, cc.Long idx, int m=0):
        cdef WilsonMatrix wm = WilsonMatrix()
        np.asarray(wm)[:] = self[idx, m]
        return wm

    def __getstate__(self):
        """
        Only work when single node (or if all nodes has the same data).
        """
        return super().__getstate__()

    def __setstate__(self, state):
        """
        Only work when single node (or if all nodes has the same data).
        """
        super().__setstate__(state)

###

cdef class PselProp(SelectedPoints):

    def __init__(self, *args, dtype=None, **kwargs):
        if dtype is not None and dtype is not ElemTypeWilsonMatrix:
            raise ValueError(f"PselProp: dtype must be ElemTypeWilsonMatrix, got {dtype}")
        has_psel_arg = len(args) > 0 and isinstance(args[0], PointsSelection)
        has_psel_kw = "psel" in kwargs and isinstance(kwargs["psel"], PointsSelection)
        if (has_psel_arg and len(args) == 1) or (len(args) == 0 and has_psel_kw):
            if "multiplicity" in kwargs:
                if kwargs["multiplicity"] != 1:
                    raise ValueError(
                        f"PselProp: multiplicity must be 1, got {kwargs['multiplicity']}"
                    )
            else:
                kwargs["multiplicity"] = 1
        elif len(args) == 2 and has_psel_arg and args[1] != 1:
            raise ValueError(f"PselProp: multiplicity must be 1, got {args[1]}")
        super().__init__(*args, dtype=ElemTypeWilsonMatrix, **kwargs)

    def get_elem_wm(self, cc.Long idx, int m=0):
        cdef WilsonMatrix wm = WilsonMatrix()
        np.asarray(wm)[:] = self[idx, m]
        return wm

    def __getstate__(self):
        """
        Only work when single node (or if all nodes has the same data).
        """
        return super().__getstate__()

    def __setstate__(self, state):
        """
        Only work when single node (or if all nodes has the same data).
        """
        super().__setstate__(state)

###

cdef class SpinProp(Field):

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeSpinMatrix:
            raise ValueError(f"SpinProp: dtype must be ElemTypeSpinMatrix, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"SpinProp: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 1
        if multiplicity != 1:
            raise ValueError(f"SpinProp: multiplicity must be 1, got {multiplicity}")
        super().__init__(dtype=ElemTypeSpinMatrix, geo=geo, multiplicity=1)

    def get_elem_sm(self, cc.Long index, int m=0):
        cdef SpinMatrix sm = SpinMatrix()
        np.asarray(sm)[:] = self[index, m]
        return sm

    def __getstate__(self):
        """
        Only work when single node (or if all nodes has the same data).
        """
        return super().__getstate__()

    def __setstate__(self, state):
        """
        Only work when single node (or if all nodes has the same data).
        """
        super().__setstate__(state)

    def glb_sum_tslice(self, *, cc.Int t_dir=3):
        cdef SelectedPoints sp = <SelectedPoints>super().glb_sum_tslice(t_dir=t_dir)
        return sp

###

def set_point_src(Prop prop_src not None, Geometry geo not None, Coordinate xg not None, cc.PyComplexD value=1.0):
    cc.set_point_src(prop_src.xx, geo.xx, xg.xx, cc.ccpy_d(value))

def set_wall_src(Prop prop_src not None, Geometry geo not None, int tslice, CoordinateD lmom=None):
    if lmom is None:
        lmom = CoordinateD()
    cc.set_wall_src(prop_src.xx, geo.xx, tslice, lmom.xx)

def set_rand_vol_u1(
        Field fu1 not None,
        Geometry geo not None,
        cc.Int multiplicity,
        RngState rs not None,
        ):
    cc.set_rand_vol_u1(fu1.xx, geo.xx, multiplicity, rs.xx)

def set_rand_vol_u1_src(
        Prop prop_src not None,
        Field fu1 not None,
        ):
    """
    prop_src ~ fu1
    """
    cc.set_rand_vol_u1_src(prop_src.xx, fu1.xx)

@q.timer
def mk_point_src(Geometry geo not None, Coordinate xg not None, cc.PyComplexD value=1.0):
    cdef Prop prop_src = Prop(geo)
    set_point_src(prop_src, geo, xg, value)
    return prop_src

@q.timer
def mk_wall_src(Geometry geo not None, int tslice, CoordinateD lmom=None):
    cdef Prop prop_src = Prop(geo)
    set_wall_src(prop_src, geo, tslice, lmom)
    return prop_src

@q.timer
def mk_rand_vol_u1(
        Geometry geo not None,
        cc.Int multiplicity,
        RngState rs not None,
        ):
    """
    return prop_src, fu1
    prop_src ~ fu1
    """
    cdef Field fu1 = Field(dtype=ElemTypeComplexD, geo=geo, multiplicity=multiplicity)
    set_rand_vol_u1(fu1, geo, multiplicity, rs)
    return fu1

@q.timer
def mk_rand_vol_u1_src(
        Field fu1 not None,
        ):
    """
    return prop_src
    prop_src ~ fu1
    """
    cdef Prop prop_src = Prop(fu1.geo)
    set_rand_vol_u1_src(prop_src, fu1)
    return prop_src

@q.timer
def mk_rand_u1_src(sel, rs):
    """
    return (prop_src, fu1,) where prop_src = Prop() and fu1 = FieldComplex
    fu1 stores the random u1 numbers (fu1.multiplicity == 1)
    sel can be psel or fsel
    """
    cdef Prop prop_src = Prop()
    cdef Field fu1 = Field(dtype=ElemTypeComplexD)
    cdef FieldSelection fsel
    cdef PointsSelection psel
    cdef Geometry geo
    cdef RngState rs_c = <RngState>rs
    if isinstance(sel, FieldSelection):
        fsel = <FieldSelection>sel
        cc.py_set_rand_u1_src_fsel(
            prop_src.xx, fu1.xx, fsel.xx, rs_c.xx)
    elif isinstance(sel, PointsSelection):
        psel = <PointsSelection>sel
        geo = psel.geo
        assert isinstance(geo, Geometry)
        cc.py_set_rand_u1_src_psel(
            prop_src.xx, fu1.xx, psel.xx, geo.xx, rs_c.xx)
    else:
        raise Exception(f"mk_rand_u1_src {type(sel)}")
    return (prop_src, fu1,)

@q.timer
def get_rand_u1_sol(Prop prop_sol, Field fu1, sel):
    assert isinstance(prop_sol, Prop)
    assert isinstance(fu1, Field) and fu1.ctype is ElemTypeComplexD
    cdef SelProp s_prop
    cdef PselProp sp_prop
    cdef FieldSelection fsel
    cdef PointsSelection psel
    if isinstance(sel, FieldSelection):
        fsel = <FieldSelection>sel
        s_prop = SelProp(fsel)
        cc.py_set_rand_u1_sol_fsel(
            s_prop.xx, prop_sol.xx, fu1.xx, fsel.xx)
        return s_prop
    elif isinstance(sel, PointsSelection):
        psel = <PointsSelection>sel
        sp_prop = PselProp(psel)
        cc.py_set_rand_u1_sol_psel(
            sp_prop.xx, prop_sol.xx, fu1.xx, psel.xx)
        return sp_prop
    else:
        raise Exception(f"get_rand_u1_sol {type(sel)}")

@q.timer
def free_invert(prop_src, cc.RealD mass, cc.RealD m5=1.0, CoordinateD momtwist=None):
    """
    Compute the free (gauge-field-independent) inverse of a propagator source.\n
    The source is transformed to momentum space, multiplied by the analytic
    free DWF propagator, and transformed back.  Supports both `Prop` and
    `SpinProp` input; returns the same type.
    """
    cdef Prop qcd_prop_src
    cdef Prop qcd_prop_sol
    cdef SpinProp spin_prop_src
    cdef SpinProp spin_prop_sol
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    if isinstance(prop_src, Prop):
        qcd_prop_src = prop_src
        qcd_prop_sol = Prop()
        cc.free_invert(qcd_prop_sol.xx, qcd_prop_src.xx, mass, m5, momtwist.xx)
        return qcd_prop_sol
    elif isinstance(prop_src, SpinProp):
        spin_prop_src = prop_src
        spin_prop_sol = SpinProp()
        cc.free_invert(spin_prop_sol.xx, spin_prop_src.xx, mass, m5, momtwist.xx)
        return spin_prop_sol
    else:
        assert False

@q.timer
def free_mom_invert(prop_src, cc.RealD mass, cc.RealD m5=1.0, CoordinateD momtwist=None):
    """
    Apply the free DWF inverse in momentum space.\n
    Unlike `free_invert`, no Fourier transform is performed: `prop_src` is
    assumed to already be in momentum space (e.g. the output of a normalizing
    forward FFT).  Supports both `Prop` and `SpinProp` input; returns the same
    type.  All parameters of the C++ `free_mom_invert` kernel are exposed.
    """
    cdef Prop qcd_prop_src
    cdef Prop qcd_prop_sol
    cdef SpinProp spin_prop_src
    cdef SpinProp spin_prop_sol
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    if isinstance(prop_src, Prop):
        qcd_prop_src = prop_src
        qcd_prop_sol = Prop()
        cc.free_mom_invert(qcd_prop_sol.xx, qcd_prop_src.xx, mass, m5, momtwist.xx)
        return qcd_prop_sol
    elif isinstance(prop_src, SpinProp):
        spin_prop_src = prop_src
        spin_prop_sol = SpinProp()
        cc.free_mom_invert(spin_prop_sol.xx, spin_prop_src.xx, mass, m5, momtwist.xx)
        return spin_prop_sol
    else:
        assert False

@q.timer
def invert_qed(
        SpinProp sp_src, Field gf1,
        cc.RealD mass, cc.RealD m5, cc.Int ls,
        *,
        t_wick_phase_factor_arr=None,
        cc.Bool is_dagger=False,
        cc.RealD stop_rsd=1e-8, cc.Long max_num_iter=50000,
        ):
    """
    gf1 = q.mk_left_expanded_field(gf)
    """
    cdef SpinProp sp_sol = SpinProp()
    cdef cc.vector[cc.ComplexD] t_wick_phase_factor_vec = cc.vector[cc.ComplexD]()
    cdef cc.Int t_size
    cdef cc.Int i
    if t_wick_phase_factor_arr is not None:
        t_size = len(t_wick_phase_factor_arr)
        t_wick_phase_factor_vec.resize(t_size)
        for i in range(t_size):
            t_wick_phase_factor_vec[i] = cc.ccpy_d(t_wick_phase_factor_arr[i])
    cc.invert_qed(
        sp_sol.xx, sp_src.xx, gf1.xx,
        mass, m5, ls, t_wick_phase_factor_vec,
        is_dagger, stop_rsd, max_num_iter)
    return sp_sol

def convert_mspincolor_from_wm(prop_wm):
    prop_msc = prop_wm.copy(False)
    if isinstance(prop_wm, Prop):
        cc.convert_mspincolor_from_wm((<Prop>prop_msc).xx, (<Prop>prop_wm).xx)
    elif isinstance(prop_wm, SelProp):
        cc.convert_mspincolor_from_wm((<SelProp>prop_msc).xx, (<SelProp>prop_wm).xx)
    elif isinstance(prop_wm, PselProp):
        cc.convert_mspincolor_from_wm((<PselProp>prop_msc).xx, (<PselProp>prop_wm).xx)
    else:
        raise Exception("prop type match failed")
    return prop_msc

def convert_wm_from_mspincolor(prop_msc):
    prop_wm = prop_msc.copy(False)
    if isinstance(prop_msc, Prop):
        cc.convert_wm_from_mspincolor((<Prop>prop_wm).xx, (<Prop>prop_msc).xx)
    elif isinstance(prop_msc, SelProp):
        cc.convert_wm_from_mspincolor((<SelProp>prop_wm).xx, (<SelProp>prop_msc).xx)
    elif isinstance(prop_msc, PselProp):
        cc.convert_wm_from_mspincolor((<PselProp>prop_wm).xx, (<PselProp>prop_msc).xx)
    else:
        raise Exception("prop type match failed")
    return prop_wm

@q.timer
def mk_ff_list_from_prop(Prop prop):
    """
    return ff_list
    isinstance(ff_list, list)
    len(ff_list) == 12
    """
    cdef cc.Int num_field = 12
    cdef list ff_list = []
    cdef FermionField4d ff
    cdef cc.std_vector[cc.Field] ff_vec
    cc.set_ff_vec_from_prop_vec(ff_vec, prop.xx)
    assert <cc.Int>ff_vec.size() == num_field
    for i in range(num_field):
        ff = FermionField4d()
        cc.qswap(ff_vec[i], ff.xx)
        ff_list.append(ff)
    return ff_list

@q.timer
def mk_prop_from_ff_list(list ff_list):
    """
    return prop
    isinstance(prop, Prop)
    """
    cdef cc.Int num_field = 12
    assert len(ff_list) == num_field
    cdef Prop prop = Prop()
    cdef FermionField4d ff
    cdef cc.std_vector[cc.Field] ff_vec
    ff_vec.resize(num_field)
    for i in range(num_field):
        ff_vec[i] = cc.Field(cc.dtype_from_name(as_bytes("WilsonVector")))
        ff = ff_list[i]
        cc.qswap(ff_vec[i], ff.xx)
    cc.set_prop_from_ff_vec_vec(prop.xx, ff_vec)
    for i in range(num_field):
        ff = ff_list[i]
        cc.qswap(ff_vec[i], ff.xx)
    return prop

@q.timer
def flip_tpbc_with_tslice(prop, tslice_flip_tpbc):
    cdef PselProp ps
    cdef Geometry geo
    if isinstance(prop, SelProp):
        (<SelProp>prop)._sync_fsel()
        cc.flip_tpbc_with_tslice((<SelProp>prop).xx,
                                 (<SelProp>prop).fsel.xx,
                                 tslice_flip_tpbc)
    elif isinstance(prop, PselProp):
        ps = <PselProp>prop
        ps._sync_psel()
        geo = ps.psel.geo
        cc.flip_tpbc_with_tslice(ps.xx, ps.psel.xx,
                                 tslice_flip_tpbc, geo.total_site[3])
    else:
        print(type(prop))
        assert False

### -------------------------------------------------------------------
### cqlat-compatible entry points

def set_rand_u1_src_psel(Prop prop, Field fu1, PointsSelection psel,
                         Geometry geo, RngState rs):
    cc.py_set_rand_u1_src_psel(prop.xx, fu1.xx, psel.xx, geo.xx,
                               rs.xx)

def set_rand_u1_sol_psel(PselProp sp_prop, Prop prop, Field fu1,
                         PointsSelection psel):
    cc.py_set_rand_u1_sol_psel(sp_prop.xx, prop.xx, fu1.xx,
                               psel.xx)

def set_rand_u1_src_fsel(Prop prop, Field fu1, FieldSelection fsel,
                         RngState rs):
    cc.py_set_rand_u1_src_fsel(prop.xx, fu1.xx, fsel.xx, rs.xx)

def set_rand_u1_sol_fsel(SelProp sf_prop, Prop prop, Field fu1,
                         FieldSelection fsel):
    cc.py_set_rand_u1_sol_fsel(sf_prop.xx, prop.xx, fu1.xx,
                               fsel.xx)

def flip_tpbc_with_tslice_sp_prop(PselProp sp_prop,
                                  cc.Int tslice_flip_tpbc):
    cdef Geometry geo = sp_prop.psel.geo
    sp_prop._sync_psel()
    cc.flip_tpbc_with_tslice(sp_prop.xx, sp_prop.psel.xx,
                             tslice_flip_tpbc, geo.total_site[3])

def flip_tpbc_with_tslice_s_prop(SelProp s_prop, cc.Int tslice_flip_tpbc):
    s_prop._sync_fsel()
    cc.flip_tpbc_with_tslice(s_prop.xx, s_prop.fsel.xx,
                             tslice_flip_tpbc)

@q.timer
def free_scalar_mom_invert(Field f, mass, CoordinateD momtwist=None):
    """
    Apply the free scalar inverse in momentum space, in-place.\n
    `f` is assumed to already be in momentum space (e.g. the output of a
    normalizing forward FFT).  `momtwist` is exposed and passed through to the
    C++ kernel; when None it defaults to zero.
    """
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    cc.free_scalar_mom_invert(f.xx, mass, momtwist.xx)

@q.timer
def free_scalar_deriv_mom(Field f, deriv, CoordinateD momtwist=None, *, even_deriv_kernel=None):
    """
    Apply a lattice derivative in momentum space, in-place.\n
    `f` is assumed to already be in momentum space (e.g. the output of a
    normalizing forward FFT).  `deriv` gives the derivative order for each
    direction `x, y, z, t`, `deriv[mu] = 2 m + e` with `e` in `{0, 1}`, and the
    field is multiplied by\n
        prod_mu [ d_even(k_mu)^m ( i sin(k_mu) )^e ]\n
    with `k_mu = 2 pi ( smod(n_mu, L_mu) + momtwist_mu ) / L_mu`.\n
    The leftover odd factor `i sin(k_mu)` is the symmetric (central) difference
    factor.  `even_deriv_kernel` selects the even kernel `d_even`:\n
    - `"central"` (the default, also `None`): `d_even = ( i sin(k_mu) )^2 =
      -sin^2(k_mu)`, the square of the odd kernel, so every order is a power of
      `i sin(k_mu)`;\n
    - `"half"`: `d_even = ( 2 i sin(k_mu / 2) )^2 = -4 sin^2(k_mu / 2)`, which
      is minus the `mu` term of the `D(k)` used by `free_scalar_mom_invert`, so
      even derivative orders are the laplacian powers (in particular
      `deriv[mu] = 2` is exactly minus the `mu` term of the laplacian).\n
    This is the bare derivative factor: it contains no mass and no `1 / D(k)`.
    Compose it with `free_scalar_mom_invert` to differentiate the free scalar
    inverse; the two factors commute.\n
    At the self-conjugate momentum `k_mu = pi` the odd factor `i sin(k_mu)`
    vanishes; it is set to exactly `0` there, so that mode is dropped for an
    odd `deriv[mu]`.  With `even_deriv_kernel="central"` the even kernel is its
    square, so the mode is dropped for an even `deriv[mu]` as well; with
    `"half"` the mode is kept.\n
    `deriv=None` is equivalent to `[0, 0, 0, 0]` and leaves `f` unchanged.
    """
    cdef cc.vector[cc.Int] deriv_vec = cc.vector[cc.Int]()
    cdef cc.Int i
    cdef cc.Int n
    cdef bint is_even_deriv_central
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    if deriv is None:
        deriv = [ 0, 0, 0, 0 ]
    else:
        deriv = list(deriv)
    if even_deriv_kernel is None:
        even_deriv_kernel = "central"
    if even_deriv_kernel not in ("half", "central"):
        raise Exception(
            f"free_scalar_deriv_mom: even_deriv_kernel={even_deriv_kernel} must be 'half' or 'central'"
        )
    is_even_deriv_central = even_deriv_kernel == "central"
    if len(deriv) != 4:
        raise Exception(f"free_scalar_deriv_mom: deriv={deriv} must have length 4")
    deriv_vec.resize(4)
    for i in range(4):
        n = int(deriv[i])
        if n < 0:
            raise Exception(f"free_scalar_deriv_mom: deriv={deriv} must be non-negative")
        deriv_vec[i] = n
    cc.free_scalar_deriv_mom(f.xx, deriv_vec, momtwist.xx, is_even_deriv_central)

cdef class FermionField4d(Field):

    def __init__(self, *args, dtype=None, geo=None, multiplicity=None):
        cdef object rest = list(args)
        if dtype is not None and dtype is not ElemTypeWilsonVector:
            raise ValueError(f"FermionField4d: dtype must be ElemTypeWilsonVector, got {dtype}")
        if geo is None and len(rest) > 0:
            geo = rest.pop(0)
        if multiplicity is None and len(rest) > 0:
            multiplicity = rest.pop(0)
        if len(rest) > 0:
            raise TypeError(f"FermionField4d: too many arguments {args}")
        if multiplicity is None:
            multiplicity = 1
        if multiplicity != 1:
            raise ValueError(f"FermionField4d: multiplicity must be 1, got {multiplicity}")
        super().__init__(dtype=ElemTypeWilsonVector, geo=geo, multiplicity=1)
