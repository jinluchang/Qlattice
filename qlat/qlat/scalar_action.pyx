# cython: binding=True, embedsignature=True

"""
Module ``qlat.scalar_action``
==============================\n
Scalar field action for lattice HMC simulations, providing force evaluation,
field evolution, and Hamiltonian routines used by the molecular-dynamics
integrator.  ``ScalarAction`` is a ``cdef class`` that owns its C++ object by
value, like ``GaugeAction``.  The pure-Python ``ScalarAction`` entry points
``hmc_estimate_mass_scalar_action`` and ``to_mass_factor_scalar_action`` live
in ``qlat.scalar_action_utils``.\n
Documentation: ``docs/qlat/qlat_scalar_action.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_base cimport FieldBase
from .field_types cimport Field

class q:
    from . import (
        field_double,
    )

cdef class ScalarAction:

    cdef cc.ScalarAction xx

    def __cinit__(self):
        self.xx = cc.ScalarAction()

    def __init__(self, cc.RealD m_sq, cc.RealD lmbd, cc.RealD alpha):
        self.xx = cc.ScalarAction(m_sq, lmbd, alpha)

    def __imatmul__(self, ScalarAction v1):
        cc.assign_direct(self.xx, v1.xx)
        return self

    def m_sq(self):
        return self.xx.m_sq

    def lmbd(self):
        return self.xx.lmbd

    def alpha(self):
        return self.xx.alpha

    def action_node(self, Field sf):
        return cc.scalar_action_action_node(self.xx, sf.xx)

    def hmc_estimate_mass(self, masses, field_ft, force_ft, phi0):
        assert isinstance(masses, FieldBase)
        assert isinstance(field_ft, FieldBase)
        assert isinstance(force_ft, FieldBase)
        cdef cc.RealD phi0_ = phi0
        cc.scalar_action_hmc_estimate_mass(
            self.xx, (<Field>masses).xx,
            (<Field>field_ft).xx, (<Field>force_ft).xx, phi0_)

    def to_mass_factor(self, sin_domega):
        assert isinstance(sin_domega, FieldBase)
        cc.scalar_action_to_mass_factor(self.xx, (<Field>sin_domega).xx)

    def set_complex_from_double(self, cf, sf):
        assert isinstance(cf, FieldBase)
        assert isinstance(sf, FieldBase)
        return q.field_double.set_complex_from_double(cf, sf)

    def set_double_from_complex(self, sf, cf):
        assert isinstance(cf, FieldBase)
        assert isinstance(sf, FieldBase)
        return q.field_double.set_double_from_complex(sf, cf)

    def sum_sq(self, Field sf):
        return cc.scalar_action_sum_sq(self.xx, sf.xx)

    def hmc_m_hamilton_node(self, Field sf, Field masses):
        return cc.scalar_action_hmc_m_hamilton_node(self.xx, sf.xx, masses.xx)

    def hmc_set_force(self, Field sm_force, Field sf):
        return cc.scalar_action_hmc_set_force(self.xx, sm_force.xx, sf.xx)

    def hmc_field_evolve(self, Field sf_ft, Field sm_ft,
                         Field masses, cc.RealD step_size):
        cdef cc.RealD step_size_ = step_size
        cc.scalar_action_hmc_field_evolve(
            self.xx, sf_ft.xx, sm_ft.xx, masses.xx, step_size_)

    def axial_current_node(self, Field axial_current, Field sf):
        return cc.scalar_action_axial_current_node(
            self.xx, axial_current.xx, sf.xx)

    def hmc_set_rand_momentum(self, Field sm_complex,
                              Field masses, RngState rs):
        return cc.scalar_action_hmc_set_rand_momentum(
            self.xx, sm_complex.xx, masses.xx, rs.xx)

    def hmc_predict_field(self, Field field_ft,
                          Field momentum_ft, Field masses,
                          cc.RealD vev_sigma):
        cdef cc.RealD vev_sigma_ = vev_sigma
        return cc.scalar_action_hmc_predict_field(
            self.xx, field_ft.xx, momentum_ft.xx, masses.xx, vev_sigma_)

    def get_polar_field(self, Field polar_field, Field field):
        return cc.scalar_action_get_polar_field(
            self.xx, polar_field.xx, field.xx)

### -------------------------------------------------------------------
### cqlat-compatible entry points

def set_scalar_action(ScalarAction sa_new, ScalarAction sa):
    sa_new.xx = sa.xx

def get_m_sq_scalar_action(ScalarAction sa):
    return sa.xx.m_sq

def get_lmbd_scalar_action(ScalarAction sa):
    return sa.xx.lmbd

def get_alpha_scalar_action(ScalarAction sa):
    return sa.xx.alpha
