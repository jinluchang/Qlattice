# cython: binding=True, embedsignature=True

"""
Module ``qlat.hmc_core``
========================\n
Hybrid Monte Carlo (HMC) machinery for pure-gauge simulations.\n
Provides:\n
- ``GaugeMomentum`` — conjugate momentum field (``Field`` with ColorMatrix
  multiplicity 4, one anti-Hermitian matrix per lattice direction).
- Force computation (``set_gm_force``, ``set_gm_force_dual``).
- Molecular-dynamics evolution (``gf_evolve``, ``gf_evolve_dual``, and
  real-valued ``Field``-weighted variants).
- Hamiltonian helpers (``gm_hamilton_node``, ``gf_hamilton_node``).
- Metropolis accept/reject (``metropolis_accept``).
- A complete pure-gauge HMC driver (``run_hmc_pure_gauge``).
- Utility functions for anti-Hermitian matrix basis conversions and
  gauge-transformation momentum projection.\n
Documentation: ``docs/qlat/qlat_hmc.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .geometry cimport Geometry
from .gauge_action cimport GaugeAction
from .field_core cimport FieldCore as CleanFieldCore
from qlat_utils import DataType as DataTypePy

import numpy as np

cdef inline cc.ComplexD _ccpy_d(cc.PyComplexD x):
    return (<cc.ComplexD*>(&x))[0]

cdef cc.Field* _fptr(object obj) except NULL:
    if isinstance(obj, CleanFieldCore):
        return <cc.Field*>&((<CleanFieldCore>obj).xx)
    raise TypeError(f"expected a Field, got {type(obj).__name__}")

cdef cc.Field* _fptr_real_d(object obj) except NULL:
    cdef cc.Field* p = _fptr(obj)
    if obj._get_dtype() is not DataTypePy.RealD:
        raise TypeError(
            f"expected a RealD Field, got {type(obj).__name__} with dtype "
            f"{obj._get_dtype()}"
        )
    return p

###

def set_rand_gauge_momentum(object gm, cc.RealD sigma, RngState rng):
    cdef cc.Field* gp = _fptr(gm)
    return cc.set_rand_gauge_momentum(gp[0], sigma, rng.xx)

def set_rand_gauge_momentum_fa(object gm, object mf, RngState rng):
    cdef cc.Field* gp = _fptr(gm)
    cdef cc.Field* mp = _fptr_real_d(mf)
    return cc.set_rand_gauge_momentum(gp[0], mp[0], rng.xx)

def gm_hamilton_node(object gm):
    cdef cc.Field* gp = _fptr(gm)
    return cc.gm_hamilton_node(gp[0])

def gm_hamilton_node_fa(object gm, object mf):
    cdef cc.Field* gp = _fptr(gm)
    cdef cc.Field* mp = _fptr_real_d(mf)
    return cc.gm_hamilton_node(gp[0], mp[0])

def gf_hamilton_node(object gf, GaugeAction ga):
    cdef cc.Field* gp = _fptr(gf)
    return cc.gf_hamilton_node(gp[0], ga.xx)

def gf_evolve(object gf, object gm, cc.RealD step_size):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* mp = _fptr(gm)
    return cc.gf_evolve(gp[0], mp[0], step_size)

def gf_evolve_dual(object gf, object gm_dual, cc.RealD step_size):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* mp = _fptr(gm_dual)
    return cc.gf_evolve_dual(gp[0], mp[0], step_size)

def gf_evolve_fa(object gf, object gm, object mf, cc.RealD step_size):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* mp = _fptr(gm)
    cdef cc.Field* mfp = _fptr_real_d(mf)
    return cc.gf_evolve(gp[0], mp[0], mfp[0], step_size)

def gf_evolve_fa_dual(object gf, object gm_dual, object mf_dual, cc.RealD step_size):
    cdef cc.Field* gp = _fptr(gf)
    cdef cc.Field* mp = _fptr(gm_dual)
    cdef cc.Field* mfp = _fptr_real_d(mf_dual)
    return cc.gf_evolve_dual(gp[0], mp[0], mfp[0], step_size)

def field_color_matrix_exp(object fc1, cc.PyComplexD coef):
    cdef object fc
    cdef cc.Field* fc1p = _fptr(fc1)
    cdef cc.ComplexD cc_coef = _ccpy_d(coef)
    from .field import Field as CleanField
    fc = CleanField(DataTypePy.ColorMatrix)
    cdef cc.Field* fcp = _fptr(fc)
    cc.field_color_matrix_exp(fcp[0], fc1p[0], cc_coef)
    return fc

def field_color_matrix_mul(object fc1, object fc2):
    cdef object fc
    cdef cc.Field* fc1p = _fptr(fc1)
    cdef cc.Field* fc2p = _fptr(fc2)
    from .field import Field as CleanField
    fc = CleanField(DataTypePy.ColorMatrix)
    cdef cc.Field* fcp = _fptr(fc)
    cc.field_color_matrix_mul(fcp[0], fc1p[0], fc2p[0])
    return fc

def set_gm_force(object gm_force, object gf, GaugeAction ga):
    cdef cc.Field* gmp = _fptr(gm_force)
    cdef cc.Field* gfp = _fptr(gf)
    return cc.set_gm_force(gmp[0], gfp[0], ga.xx)

def gm_apply_gauge_transformation(object gm, object gt, cc.Bool is_dagger=False):
    """
    Return a new ``GaugeMomentum`` equal to ``gm`` transformed by ``gt``; the
    input ``gm`` is not modified.\n
    The adjoint action is at the same site for all four directions::\n
        gm'_mu(x) = gt(x) * gm_mu(x) * gt(x)^dagger      (is_dagger=False)
        gm'_mu(x) = gt(x)^dagger * gm_mu(x) * gt(x)      (is_dagger=True)\n
    ``is_dagger=True`` is the inverse of the default action (``gt`` is
    unitary), not a second independent transform; it conjugates the left
    factor and leaves the right one alone.\n
    There is no ``x + mu`` shift and no communication: ``gf_evolve``
    left-multiplies ``exp(step_size * gm)`` at the same site, so gauge
    covariance requires the momentum to conjugate at ``x``.  The result keeps
    the anti-Hermitian and traceless properties of ``gm`` for unitary ``gt``.\n
    Requires an initialised ``gm``.  Do NOT use this on a ``_dual`` momentum
    (``gf_evolve_dual`` right-multiplies and the dual momentum lives at
    ``x + mu``, so its covariant law is different).\n
    Sugar: ``gt * gm`` calls this with ``is_dagger=False``.
    """
    cdef cc.Field* gmp = _fptr(gm)
    cdef cc.Field* gtp = _fptr(gt)
    cdef object gm1 = type(gm)(gm.geo)
    cdef cc.Field* gm1p = _fptr(gm1)
    cc.gm_apply_gauge_transformation(gm1p[0], gmp[0], gtp[0], is_dagger)
    return gm1

def set_gm_force_dual(object gm_force_dual, object gf, object gm_force):
    cdef cc.Field* gmp = _fptr(gm_force_dual)
    cdef cc.Field* gfp = _fptr(gf)
    cdef cc.Field* gfmp = _fptr(gm_force)
    return cc.set_gm_force_dual(gmp[0], gfp[0], gfmp[0])

def project_gauge_transform(object gm, object gm_dual, mf, mf_dual):
    """
    Project out the pure gauge transformation movement.
    """
    cdef cc.Field* gmp = _fptr(gm)
    cdef cc.Field* gmdualp = _fptr(gm_dual)
    cdef cc.Field* mfp = _fptr_real_d(mf)
    cdef cc.Field* mfdualp = _fptr_real_d(mf_dual)
    return cc.project_gauge_transform(gmp[0], gmdualp[0], mfp[0], mfdualp[0])

def set_gauge_transform_momentum(object gm, object gm_dual, object gtm):
    """
    Set `gm` and `gm_dual` with `gtm`.
    The overall effects of `gm` and `gm_dual` with `gf_evolve` and `gf_evolve_dual` is a pure gauge transformation from `gtm`.
    The name `gtm` stands for gauge tranformation momentum.
    """
    cdef cc.Field* gmp = _fptr(gm)
    cdef cc.Field* gmdualp = _fptr(gm_dual)
    cdef cc.Field* gtfp = _fptr(gtm)
    return cc.set_gauge_transform_momentum(gmp[0], gmdualp[0], gtfp[0])

def dot_gauge_momentum(object gm1, object gm2):
    """
    return RealD dot field with multiplicity = 4
    """
    cdef object f
    cdef cc.Field* gm1p = _fptr(gm1)
    cdef cc.Field* gm2p = _fptr(gm2)
    from .field import Field as CleanField
    f = CleanField(DataTypePy.RealD)
    cdef cc.Field* fp = _fptr(f)
    cc.dot_gauge_momentum(fp[0], gm1p[0], gm2p[0])
    return f

def set_anti_hermitian_matrix_from_basis(object fc, object basis):
    r"""
    fc[x, m] = \sum_a T_a * basis[x, m * 8 + a]
    T_a^dagger = -T_a
    Tr[T_a T_b] = -2 \delta_{a,b}
    """
    cdef cc.Field* fcp = _fptr(fc)
    cdef cc.Field* bp = _fptr(basis)
    cc.set_anti_hermitian_matrix_from_basis(fcp[0], bp[0])

def set_basis_from_anti_hermitian_matrix(object basis, object fc):
    r"""
    fc[x, m] = \sum_a T_a * basis[x, m * 8 + a]
    T_a^dagger = -T_a
    Tr[T_a T_b] = -2 \delta_{a,b}
    """
    cdef cc.Field* bp = _fptr(basis)
    cdef cc.Field* fcp = _fptr(fc)
    cc.set_basis_from_anti_hermitian_matrix(bp[0], fcp[0])
