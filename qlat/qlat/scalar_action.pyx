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
from .field_core cimport Field, FieldCore
from qlat_utils.everything cimport qlat_latdata_handler

cdef extern from "qlat/field-ops.h" namespace "qlat":
    cc.RealD _sa_action_node "scalar_action_action_node" (cc.ScalarAction& a, const Field& f) except +qlat_latdata_handler
    cc.RealD _sa_hmc_m_hamilton_node "scalar_action_hmc_m_hamilton_node" (cc.ScalarAction& a, const Field& sm_complex, const Field& masses) except +qlat_latdata_handler
    void _sa_hmc_set_force "scalar_action_hmc_set_force" (cc.ScalarAction& a, Field& sm_force, const Field& sf) except +qlat_latdata_handler
    void _sa_hmc_field_evolve "scalar_action_hmc_field_evolve" (cc.ScalarAction& a, Field& sf_complex, const Field& sm_complex, const Field& masses, const cc.RealD step_size) except +qlat_latdata_handler
    cc.RealD _sa_sum_sq "scalar_action_sum_sq" (cc.ScalarAction& a, const Field& f) except +qlat_latdata_handler
    void _sa_axial_current_node "scalar_action_axial_current_node" (cc.ScalarAction& a, Field& axial_current, const Field& sf) except +qlat_latdata_handler
    void _sa_hmc_set_rand_momentum "scalar_action_hmc_set_rand_momentum" (cc.ScalarAction& a, Field& sm_complex, const Field& masses, const cc.RngState& rs) except +qlat_latdata_handler
    void _sa_hmc_predict_field "scalar_action_hmc_predict_field" (cc.ScalarAction& a, Field& field_ft, const Field& momentum_ft, const Field& masses, const cc.RealD vev_sigma) except +qlat_latdata_handler
    void _sa_get_polar_field "scalar_action_get_polar_field" (cc.ScalarAction& a, Field& polar_fields, const Field& sf) except +qlat_latdata_handler
    void _sa_hmc_estimate_mass "scalar_action_hmc_estimate_mass" (cc.ScalarAction& a, Field& masses, const Field& field_ft, const Field& force_ft, const cc.RealD phi0) except +qlat_latdata_handler
    void _sa_to_mass_factor "scalar_action_to_mass_factor" (cc.ScalarAction& a, Field& sin_domega) except +qlat_latdata_handler

cdef class ScalarAction:

    cdef cc.ScalarAction xx

    def __cinit__(self):
        self.xx = cc.ScalarAction()

    def __init__(self, cc.RealD m_sq, cc.RealD lmbd, cc.RealD alpha):
        self.xx = cc.ScalarAction(m_sq, lmbd, alpha)

    def assign(self, ScalarAction v1):
        cc.assign_direct(self.xx, v1.xx)

    def m_sq(self):
        return self.xx.m_sq

    def lmbd(self):
        return self.xx.lmbd

    def alpha(self):
        return self.xx.alpha

    def action_node(self, FieldCore sf):
        return _sa_action_node(self.xx, sf.xx)

    def hmc_estimate_mass(self, masses, field_ft, force_ft, phi0):
        assert isinstance(masses, FieldCore)
        assert isinstance(field_ft, FieldCore)
        assert isinstance(force_ft, FieldCore)
        cdef cc.RealD phi0_ = phi0
        _sa_hmc_estimate_mass(
            self.xx, (<FieldCore>masses).xx,
            (<FieldCore>field_ft).xx, (<FieldCore>force_ft).xx, phi0_)

    def to_mass_factor(self, sin_domega):
        assert isinstance(sin_domega, FieldCore)
        _sa_to_mass_factor(self.xx, (<FieldCore>sin_domega).xx)

    def set_complex_from_double(self, cf, sf):
        assert isinstance(cf, FieldCore)
        assert isinstance(sf, FieldCore)
        return (<FieldCore>cf)._set_complex_from_double_core(<FieldCore>sf)

    def set_double_from_complex(self, sf, cf):
        assert isinstance(cf, FieldCore)
        assert isinstance(sf, FieldCore)
        return (<FieldCore>sf)._set_double_from_complex_core(<FieldCore>cf)

    def sum_sq(self, FieldCore sf):
        return _sa_sum_sq(self.xx, sf.xx)

    def hmc_m_hamilton_node(self, FieldCore sf, FieldCore masses):
        return _sa_hmc_m_hamilton_node(self.xx, sf.xx, masses.xx)

    def hmc_set_force(self, FieldCore sm_force, FieldCore sf):
        return _sa_hmc_set_force(self.xx, sm_force.xx, sf.xx)

    def hmc_field_evolve(self, FieldCore sf_ft, FieldCore sm_ft,
                         FieldCore masses, cc.RealD step_size):
        cdef cc.RealD step_size_ = step_size
        _sa_hmc_field_evolve(
            self.xx, sf_ft.xx, sm_ft.xx, masses.xx, step_size_)

    def axial_current_node(self, FieldCore axial_current, FieldCore sf):
        return _sa_axial_current_node(
            self.xx, axial_current.xx, sf.xx)

    def hmc_set_rand_momentum(self, FieldCore sm_complex,
                              FieldCore masses, RngState rs):
        return _sa_hmc_set_rand_momentum(
            self.xx, sm_complex.xx, masses.xx, rs.xx)

    def hmc_predict_field(self, FieldCore field_ft,
                          FieldCore momentum_ft, FieldCore masses,
                          cc.RealD vev_sigma):
        cdef cc.RealD vev_sigma_ = vev_sigma
        return _sa_hmc_predict_field(
            self.xx, field_ft.xx, momentum_ft.xx, masses.xx, vev_sigma_)

    def get_polar_field(self, FieldCore polar_field, FieldCore field):
        return _sa_get_polar_field(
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
