# cython: binding=True, embedsignature=True

"""
Module ``qlat.propagator_core``
================================\n
Private Cython leaf for clean propagator field operations.  Public classes and
functions live in pure Python ``qlat.propagator``.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .geometry cimport Geometry
from .field_core cimport (
        FieldCore as CleanFieldCore,
        SelectedFieldCore as CleanSelectedFieldCore,
        SelectedPointsCore as CleanSelectedPointsCore,
        )
from .field_selection_core cimport (
        FieldSelectionCore as CleanFieldSelectionCore,
        PointsSelectionCore as CleanPointsSelectionCore,
        )

class q:
    from qlat_utils import (
        timer,
    )

from qlat_utils import DataType as DataTypePy

cdef inline cc.ComplexD _ccpy_d(cc.PyComplexD x):
    return (<cc.ComplexD*>(&x))[0]

cdef cc.Field* _fptr(object obj) except NULL:
    if isinstance(obj, CleanFieldCore):
        return <cc.Field*>&((<CleanFieldCore>obj).xx)
    raise TypeError(f"expected a Field, got {type(obj).__name__}")

cdef cc.FieldSelection* _fsel_ptr(object obj) except NULL:
    if isinstance(obj, CleanFieldSelectionCore):
        return <cc.FieldSelection*>&((<CleanFieldSelectionCore>obj).xx)
    raise TypeError(f"expected a FieldSelection, got {type(obj).__name__}")

cdef cc.PointsSelection* _psel_ptr(object obj) except NULL:
    if isinstance(obj, CleanPointsSelectionCore):
        return <cc.PointsSelection*>&((<CleanPointsSelectionCore>obj).xx)
    raise TypeError(f"expected a PointsSelection, got {type(obj).__name__}")

cdef cc.SelectedField* _sfptr(object obj) except NULL:
    if isinstance(obj, CleanSelectedFieldCore):
        return <cc.SelectedField*>&((<CleanSelectedFieldCore>obj).xx)
    raise TypeError(f"expected a SelectedField, got {type(obj).__name__}")

cdef cc.SelectedPoints* _spptr(object obj) except NULL:
    if isinstance(obj, CleanSelectedPointsCore):
        return <cc.SelectedPoints*>&((<CleanSelectedPointsCore>obj).xx)
    raise TypeError(f"expected a SelectedPoints, got {type(obj).__name__}")

def set_point_src(object prop_src, Geometry geo, Coordinate xg, cc.PyComplexD value=1.0):
    cdef cc.Field* pp = _fptr(prop_src)
    cc.set_point_src(pp[0], geo.xx, xg.xx, _ccpy_d(value))

def set_wall_src(object prop_src, Geometry geo, int tslice, CoordinateD lmom=None):
    cdef cc.Field* pp = _fptr(prop_src)
    if lmom is None:
        lmom = CoordinateD()
    cc.set_wall_src(pp[0], geo.xx, tslice, lmom.xx)

def set_rand_vol_u1(object fu1, Geometry geo, cc.Int multiplicity, RngState rs):
    cdef cc.Field* fp = _fptr(fu1)
    cc.set_rand_vol_u1(fp[0], geo.xx, multiplicity, rs.xx)

def set_rand_vol_u1_src(object prop_src, object fu1):
    """
    prop_src ~ fu1
    """
    cdef cc.Field* pp = _fptr(prop_src)
    cdef cc.Field* fp = _fptr(fu1)
    cc.set_rand_vol_u1_src(pp[0], fp[0])

@q.timer
def mk_point_src(Geometry geo not None, Coordinate xg not None, cc.PyComplexD value=1.0):
    from .propagator import Prop as CleanProp
    cdef object prop_src = CleanProp(geo)
    set_point_src(prop_src, geo, xg, value)
    return prop_src

@q.timer
def mk_wall_src(Geometry geo not None, int tslice, CoordinateD lmom=None):
    from .propagator import Prop as CleanProp
    cdef object prop_src = CleanProp(geo)
    set_wall_src(prop_src, geo, tslice, lmom)
    return prop_src

@q.timer
def mk_rand_vol_u1(Geometry geo not None, cc.Int multiplicity, RngState rs not None):
    """
    return fu1
    """
    from .field import Field as CleanField
    cdef object fu1 = CleanField(DataTypePy.ComplexD, geo, multiplicity)
    set_rand_vol_u1(fu1, geo, multiplicity, rs)
    return fu1

@q.timer
def mk_rand_vol_u1_src(object fu1):
    """
    return prop_src
    prop_src ~ fu1
    """
    from .propagator import Prop as CleanProp
    cdef object prop_src = CleanProp(fu1.geo)
    set_rand_vol_u1_src(prop_src, fu1)
    return prop_src

@q.timer
def mk_rand_u1_src(sel, rs):
    """
    return (prop_src, fu1,) where prop_src = Prop() and fu1 = FieldComplex
    fu1 stores the random u1 numbers (fu1.multiplicity == 1)
    sel can be psel or fsel
    """
    cdef object prop_src
    cdef object fu1
    cdef cc.Field* pp
    cdef cc.Field* fp
    cdef cc.FieldSelection* fsp
    cdef cc.PointsSelection* psp
    cdef Geometry geo_c
    cdef RngState rs_c = <RngState>rs
    from .propagator import Prop as CleanProp
    from .field import Field as CleanField
    prop_src = CleanProp()
    fu1 = CleanField(DataTypePy.ComplexD)
    pp = _fptr(prop_src)
    fp = _fptr(fu1)
    if isinstance(sel, CleanFieldSelectionCore):
        fsp = _fsel_ptr(sel)
        cc.py_set_rand_u1_src_fsel(pp[0], fp[0], fsp[0], rs_c.xx)
    elif isinstance(sel, CleanPointsSelectionCore):
        psp = _psel_ptr(sel)
        geo_c = sel.geo
        cc.py_set_rand_u1_src_psel(pp[0], fp[0], psp[0], geo_c.xx, rs_c.xx)
    else:
        raise Exception(f"mk_rand_u1_src {type(sel)}")
    return (prop_src, fu1,)

@q.timer
def get_rand_u1_sol(prop_sol, fu1, sel):
    cdef cc.Field* prop_ptr = _fptr(prop_sol)
    cdef cc.Field* fu1p = _fptr(fu1)
    cdef object s_prop
    cdef object sp_prop
    cdef cc.FieldSelection* fsp
    cdef cc.PointsSelection* psp
    cdef cc.SelectedField* sfp
    cdef cc.SelectedPoints* spp
    assert isinstance(prop_sol, CleanFieldCore)
    assert isinstance(fu1, CleanFieldCore)
    assert fu1._get_dtype() is DataTypePy.ComplexD
    if isinstance(sel, CleanFieldSelectionCore):
        fsp = _fsel_ptr(sel)
        from .propagator import SelProp as CleanSelProp
        s_prop = CleanSelProp(sel)
        sfp = _sfptr(s_prop)
        cc.py_set_rand_u1_sol_fsel(sfp[0], prop_ptr[0], fu1p[0], fsp[0])
        return s_prop
    elif isinstance(sel, CleanPointsSelectionCore):
        psp = _psel_ptr(sel)
        from .propagator import PselProp as CleanPselProp
        sp_prop = CleanPselProp(sel)
        spp = _spptr(sp_prop)
        cc.py_set_rand_u1_sol_psel(spp[0], prop_ptr[0], fu1p[0], psp[0])
        return sp_prop
    else:
        raise Exception(f"get_rand_u1_sol {type(sel)}")

@q.timer
def free_invert(prop_src, cc.RealD mass, cc.RealD m5=1.0, CoordinateD momtwist=None):
    """
    Compute the free (gauge-field-independent) inverse of a propagator source.
    Supports `Prop` and `SpinProp` input; returns the same type.
    """
    cdef object sol
    cdef cc.Field* sp
    cdef cc.Field* op
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    from .propagator import Prop as CleanProp, SpinProp as CleanSpinProp
    if isinstance(prop_src, CleanProp):
        sol = CleanProp()
    elif isinstance(prop_src, CleanSpinProp):
        sol = CleanSpinProp()
    else:
        assert False
    sp = _fptr(prop_src)
    op = _fptr(sol)
    cc.free_invert(op[0], sp[0], mass, m5, momtwist.xx)
    return sol

@q.timer
def free_mom_invert(prop_src, cc.RealD mass, cc.RealD m5=1.0, CoordinateD momtwist=None):
    """
    Apply the free DWF inverse in momentum space.
    Supports `Prop` and `SpinProp` input; returns the same type.
    """
    cdef object sol
    cdef cc.Field* sp
    cdef cc.Field* op
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    from .propagator import Prop as CleanProp, SpinProp as CleanSpinProp
    if isinstance(prop_src, CleanProp):
        sol = CleanProp()
    elif isinstance(prop_src, CleanSpinProp):
        sol = CleanSpinProp()
    else:
        assert False
    sp = _fptr(prop_src)
    op = _fptr(sol)
    cc.free_mom_invert(op[0], sp[0], mass, m5, momtwist.xx)
    return sol

@q.timer
def invert_qed(
        sp_src, gf1,
        cc.RealD mass, cc.RealD m5, cc.Int ls,
        *,
        t_wick_phase_factor_arr=None,
        cc.Bool is_dagger=False,
        cc.RealD stop_rsd=1e-8, cc.Long max_num_iter=50000,
        ):
    """
    gf1 = q.mk_left_expanded_field(gf)
    """
    cdef object sp_sol
    cdef cc.Field* ssp
    cdef cc.Field* spp
    cdef cc.Field* gfp = _fptr(gf1)
    cdef cc.vector[cc.ComplexD] t_wick_phase_factor_vec = cc.vector[cc.ComplexD]()
    cdef cc.Int t_size
    cdef cc.Int i
    from .propagator import SpinProp as CleanSpinProp
    sp_sol = CleanSpinProp()
    ssp = _fptr(sp_src)
    spp = _fptr(sp_sol)
    if t_wick_phase_factor_arr is not None:
        t_size = len(t_wick_phase_factor_arr)
        t_wick_phase_factor_vec.resize(t_size)
        for i in range(t_size):
            t_wick_phase_factor_vec[i] = _ccpy_d(t_wick_phase_factor_arr[i])
    cc.invert_qed(
        spp[0], ssp[0], gfp[0],
        mass, m5, ls, t_wick_phase_factor_vec,
        is_dagger, stop_rsd, max_num_iter)
    return sp_sol

def convert_mspincolor_from_wm(prop_wm):
    cdef object prop_msc
    cdef cc.Field* op
    cdef cc.Field* ip
    cdef cc.SelectedField* osf
    cdef cc.SelectedField* isf
    cdef cc.SelectedPoints* osp
    cdef cc.SelectedPoints* isp
    if isinstance(prop_wm, CleanSelectedFieldCore):
        prop_msc = prop_wm.copy()
        osf = _sfptr(prop_msc); isf = _sfptr(prop_wm)
        cc.convert_mspincolor_from_wm(osf[0], isf[0])
    elif isinstance(prop_wm, CleanSelectedPointsCore):
        prop_msc = prop_wm.copy()
        osp = _spptr(prop_msc); isp = _spptr(prop_wm)
        cc.convert_mspincolor_from_wm(osp[0], isp[0])
    elif isinstance(prop_wm, CleanFieldCore):
        prop_msc = prop_wm.copy()
        op = _fptr(prop_msc); ip = _fptr(prop_wm)
        cc.convert_mspincolor_from_wm(op[0], ip[0])
    else:
        raise Exception("prop type match failed")
    return prop_msc

def convert_wm_from_mspincolor(prop_msc):
    cdef object prop_wm
    cdef cc.Field* op
    cdef cc.Field* ip
    cdef cc.SelectedField* osf
    cdef cc.SelectedField* isf
    cdef cc.SelectedPoints* osp
    cdef cc.SelectedPoints* isp
    if isinstance(prop_msc, CleanSelectedFieldCore):
        prop_wm = prop_msc.copy()
        osf = _sfptr(prop_wm); isf = _sfptr(prop_msc)
        cc.convert_wm_from_mspincolor(osf[0], isf[0])
    elif isinstance(prop_msc, CleanSelectedPointsCore):
        prop_wm = prop_msc.copy()
        osp = _spptr(prop_wm); isp = _spptr(prop_msc)
        cc.convert_wm_from_mspincolor(osp[0], isp[0])
    elif isinstance(prop_msc, CleanFieldCore):
        prop_wm = prop_msc.copy()
        op = _fptr(prop_wm); ip = _fptr(prop_msc)
        cc.convert_wm_from_mspincolor(op[0], ip[0])
    else:
        raise Exception("prop type match failed")
    return prop_wm

@q.timer
def mk_ff_list_from_prop(object prop):
    """
    return ff_list
    isinstance(ff_list, list)
    len(ff_list) == 12
    """
    cdef cc.Int num_field = 12
    cdef list ff_list = []
    cdef object ff
    cdef cc.std_vector[cc.Field] ff_vec
    cdef cc.Field* pp = _fptr(prop)
    cdef cc.Field* fp
    cc.set_ff_vec_from_prop_vec(ff_vec, pp[0])
    assert <cc.Int>ff_vec.size() == num_field
    from .propagator import FermionField4d as CleanFermionField4d
    for i in range(num_field):
        ff = CleanFermionField4d()
        fp = _fptr(ff)
        cc.qswap(ff_vec[i], fp[0])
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
    cdef object prop
    cdef object ff
    cdef cc.std_vector[cc.Field] ff_vec
    cdef cc.Field* fp
    cdef cc.Field* pp
    from .propagator import Prop as CleanProp
    prop = CleanProp()
    ff_vec.resize(num_field)
    for i in range(num_field):
        ff_vec[i] = cc.Field(cc.dtype_from_name(as_bytes("WilsonVector")))
        ff = ff_list[i]
        fp = _fptr(ff)
        cc.qswap(ff_vec[i], fp[0])
    pp = _fptr(prop)
    cc.set_prop_from_ff_vec_vec(pp[0], ff_vec)
    for i in range(num_field):
        ff = ff_list[i]
        fp = _fptr(ff)
        cc.qswap(ff_vec[i], fp[0])
    return prop

@q.timer
def flip_tpbc_with_tslice(prop, tslice_flip_tpbc):
    cdef Geometry geo
    cdef cc.SelectedField* sfp
    cdef cc.SelectedPoints* spp
    cdef cc.FieldSelection* fsp
    cdef cc.PointsSelection* psp
    cdef object fsel_c
    cdef object psel_c
    if isinstance(prop, CleanSelectedFieldCore):
        fsel_c = prop._get_fsel_core()
        fsp = _fsel_ptr(fsel_c)
        sfp = _sfptr(prop)
        cc.flip_tpbc_with_tslice(sfp[0], fsp[0], tslice_flip_tpbc)
    elif isinstance(prop, CleanSelectedPointsCore):
        psel_c = prop._get_psel_core()
        psp = _psel_ptr(psel_c)
        spp = _spptr(prop)
        geo = prop.geo
        cc.flip_tpbc_with_tslice(spp[0], psp[0],
                                 tslice_flip_tpbc, geo.total_site[3])
    else:
        raise TypeError(
            f"flip_tpbc_with_tslice: unsupported type {type(prop).__name__}"
        )

@q.timer
def free_scalar_mom_invert(object f, mass, CoordinateD momtwist=None):
    """
    Apply the free scalar inverse in momentum space, in-place.\n
    `f` is assumed to already be in momentum space (e.g. the output of a
    normalizing forward FFT).  `momtwist` is exposed and passed through to the
    C++ kernel; when None it defaults to zero.
    """
    cdef cc.Field* fp = _fptr(f)
    if momtwist is None:
        momtwist = CoordinateD([ 0.0, 0.0, 0.0, 0.0, ])
    cc.free_scalar_mom_invert(fp[0], mass, momtwist.xx)

@q.timer
def free_scalar_deriv_mom(object f, deriv, CoordinateD momtwist=None, *, even_deriv_kernel=None):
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
    cdef cc.Field* fp = _fptr(f)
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
    cc.free_scalar_deriv_mom(fp[0], deriv_vec, momtwist.xx, is_even_deriv_central)

