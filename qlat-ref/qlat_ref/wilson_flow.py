"""
Module ``qlat_ref.wilson_flow``
===============================\n
Wilson flow and stout smearing building blocks for gauge fields: the flow
step (Euler and Runge-Kutta), the energy density and its per-site field, and
global stout smearing.\n
Documentation: ``docs/qlat-ref/qlat_wilson_flow.md``\n
.. note:: Update the documentation when updating this source file.\n
Mutation semantics
------------------\n
:func:`gf_stout_smear`, :func:`gf_wilson_flow_step`, :func:`gf_energy_density`
and :func:`gf_energy_density_field` do not modify their input and return a new
field or a scalar.  The in-place driver is
:func:`qlat_ref.wilson_flow_utils.gf_wilson_flow`.\n
Input types
-----------\n
``gf`` may be a :class:`qlat_ref.field.GaugeField` **or** a plain NumPy link
field of shape ``(4, L0, L1, L2, L3, NC, NC)``; the two are equivalent through
the documented array bridge.  This is an input-type extension over qlat, whose
Python bindings require a ``GaugeField``; field-returning functions always
return a :class:`qlat_ref.field.GaugeField`.  Component ``3`` is time.
"""

import numpy as np

from .base import Coordinate, Geometry
from .field import FieldRealD, GaugeField, get_field_from_array
from .hmc import _get_plaq_staple, _get_rect_staple, _get_wilson_line
from .mat import (
    get_matrix_adjoint,
    get_su3_exp,
    get_traceless_antihermitian_part,
    get_unitarized,
)
from .observables import get_link_array

### -------------------------------------------------------------------
### Flow force (qlat's set_wilson_flow_z with GaugeAction(3.0, c1))
### -------------------------------------------------------------------

def _get_flow_force(U, c1):
    """
    Return the Wilson-flow force field of the link array ``U`` (helper).\n
    For every direction ``mu`` this is qlat's ``set_wilson_flow_z`` with the
    gauge action ``GaugeAction(3.0, c1)``:
    ``trless_antiherm(-U_mu S_mu^dag)`` with ``S_mu`` the ``c1``-weighted
    plaquette/rectangle staple sum.  The ``c1 == 0`` branch is the pure
    Wilson case (and never touches the rectangle staple).
    """
    force = np.empty_like(U)
    for mu in range(4):
        staple = (1.0 - 8.0 * c1) * _get_plaq_staple(U, mu)
        if c1 != 0.0:
            staple = staple + c1 * _get_rect_staple(U, mu)
        force[mu] = get_traceless_antihermitian_part(
            -(U[mu] @ get_matrix_adjoint(staple))
        )
    return force

def _get_evolved(U, gm, step_size):
    """
    Return ``U`` evolved by one matrix-exponential step (helper).\n
    This is qlat's ``gf_evolve``: ``U_mu <- unitarize(exp(step_size * gm_mu)
    U_mu)``, with the same truncated Taylor exponential and Gram-Schmidt
    unitarization as :func:`qlat_ref.hmc.gf_evolve`.
    """
    evolved = np.empty_like(U)
    for mu in range(4):
        evolved[mu] = get_unitarized(get_su3_exp(step_size * gm[mu]) @ U[mu])
    return evolved

### -------------------------------------------------------------------
### Integrator selection
### -------------------------------------------------------------------

def _check_integrator_type(wilson_flow_integrator_type, fname):
    """
    Validate an integrator name and return the normalized string (helper).\n
    ``None`` means ``"runge-kutta"``; ``"runge-kutta"`` and ``"euler"`` are
    accepted; anything else raises ``ValueError`` with qlat's wording.
    """
    if wilson_flow_integrator_type is None:
        return "runge-kutta"
    if wilson_flow_integrator_type in ("runge-kutta", "euler"):
        return wilson_flow_integrator_type
    raise ValueError(
        f"{fname}: unknown wilson_flow_integrator_type ="
        f" {wilson_flow_integrator_type!r}; accepted values are"
        " None, 'runge-kutta', and 'euler'"
    )

def _get_flow_step_array(U, epsilon, c1, integrator_type):
    """
    Return one Wilson flow step of the link array ``U`` (helper).\n
    ``integrator_type`` must already be normalized to ``"euler"`` or
    ``"runge-kutta"``.  The Runge-Kutta step is qlat's three-stage scheme;
    both leave the input array untouched.
    """
    if integrator_type == "euler":
        return _get_evolved(U, _get_flow_force(U, c1), epsilon)
    force_0 = _get_flow_force(U, c1)
    w = _get_evolved(U, force_0 * (1.0 / 4.0), epsilon)
    force_1 = _get_flow_force(w, c1)
    z_17_36 = (force_0 * (1.0 / 4.0)) * (17.0 / 9.0)
    z = force_1 * (8.0 / 9.0) - z_17_36
    w = _get_evolved(w, z, epsilon)
    force_2 = _get_flow_force(w, c1)
    z = force_2 * (3.0 / 4.0) - z
    return _get_evolved(w, z, epsilon)

### -------------------------------------------------------------------
### Energy density (qlat's qcd-acc.h clover leaf and wilson-flow.cpp)
### -------------------------------------------------------------------

def _get_clover_leaf(U, mu, nu):
    """Return qlat's ``gf_clover_leaf_no_comm(U, mu, nu)`` (helper)."""
    m = _get_wilson_line(U, (mu, nu, -mu - 1, -nu - 1))
    m = m + _get_wilson_line(U, (-mu - 1, -nu - 1, mu, nu))
    m = m + _get_wilson_line(U, (nu, -mu - 1, -nu - 1, mu))
    m = m + _get_wilson_line(U, (-nu - 1, mu, nu, -mu - 1))
    return 0.25 * m

def _get_energy_density_site(U):
    """
    Return qlat's per-site energy density ``E(x)`` (helper).\n
    For every ``0 <= mu < nu < 4`` it forms
    ``g_mu_nu = trless_antiherm(clover_leaf(x, mu, nu))`` and adds
    ``-Re Tr(g_mu_nu g_mu_nu)``.  The clover leaf is the average of the four
    signed Wilson-line plaquettes around the site.
    """
    site_shape = U.shape[1:5]
    energy = np.zeros(site_shape, dtype=np.float64)
    for mu in range(3):
        for nu in range(mu + 1, 4):
            g = get_traceless_antihermitian_part(_get_clover_leaf(U, mu, nu))
            energy = energy - np.trace(g @ g, axis1=-2, axis2=-1).real
    return energy

def _get_energy_density(U):
    """Return the volume-averaged energy density of the link array ``U`` (helper)."""
    energy = _get_energy_density_site(U)
    volume = int(np.prod(U.shape[1:5]))
    return float(np.sum(energy) / volume)

def _get_output_geo(gf, U):
    """Return the geometry of the input field, or one built from ``U`` (helper)."""
    if isinstance(gf, GaugeField):
        return gf.geo
    shape = tuple(int(n) for n in U.shape[1:5])
    return Geometry(Coordinate(shape))

def _get_output_field(gf, U):
    """Return a new ``GaugeField`` holding ``U`` on the input geometry (helper)."""
    return get_field_from_array(U, _get_output_geo(gf, U))

### -------------------------------------------------------------------
### Public functions
### -------------------------------------------------------------------

def gf_stout_smear(gf, step_size, num_step=1):
    """
    Return globally stout-smeared gauge links.\n
    One stout step computes the force
    ``F_mu(x) = -U_mu(x) S_mu(x)^dag`` from qlat's six-staple sum ``S_mu``,
    takes its anti-Hermitian traceless part, and evolves
    ``U_mu <- unitarize(exp(step_size * trless_antiherm(F_mu)) U_mu)``.
    The step is repeated ``num_step`` times; ``num_step <= 0`` returns an
    unchanged copy.  Repeated Stout steps with ``step_size = epsilon`` are
    exactly repeated Euler Wilson-flow steps with ``c1 = 0``.\n
    Returns a new field; ``gf`` is not modified.  ``gf`` may also be a plain
    ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    for _ in range(int(num_step)):
        gm = np.empty_like(U)
        for mu in range(4):
            force = -(U[mu] @ get_matrix_adjoint(_get_plaq_staple(U, mu)))
            gm[mu] = get_traceless_antihermitian_part(force)
        U = _get_evolved(U, gm, step_size)
    return _get_output_field(gf, U)

def gf_wilson_flow_step(
    gf,
    epsilon,
    *,
    c1=0.0,
    wilson_flow_integrator_type=None,
):
    """
    Return a new gauge field obtained by one Wilson flow step of ``gf``.\n
    The input ``gf`` is **not** modified (qlat's Cython API copies first; the
    C++ primitive may alias its input, but this Python entry point does not).
    ``wilson_flow_integrator_type`` accepts ``None`` (the default, meaning
    ``"runge-kutta"``), ``"runge-kutta"`` and ``"euler"``; any other value
    raises ``ValueError``.  ``c1`` is the rectangle coefficient of the
    ``GaugeAction(3.0, c1)`` used for the flow force.\n
    The Runge-Kutta step is qlat's three-stage scheme
    (``10.1103/PhysRevD.69.054501`` / ``arXiv:1006.4518``); the Euler step is
    the single ``gf_evolve`` step.  ``gf`` may also be a plain
    ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    integrator_type = _check_integrator_type(
        wilson_flow_integrator_type, "gf_wilson_flow_step"
    )
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    U = _get_flow_step_array(U, epsilon, c1, integrator_type)
    return _get_output_field(gf, U)

def gf_energy_density(gf):
    """
    Return the volume-averaged gauge-field energy density.\n
    This is qlat's ``gf_energy_density``: with the per-site energy ``E(x)`` of
    :func:`gf_energy_density_field`,\n
        ``E = sum_x E(x) / V``,\n
    where ``V`` is the total number of lattice sites.  The normalization by
    the volume is the source behavior; note that an older qlat doc sentence
    claiming it is *not* normalized is stale.\n
    ``gf`` may be a :class:`qlat_ref.field.GaugeField` or a plain
    ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = get_link_array(gf)
    return _get_energy_density(U)

def gf_energy_density_field(gf):
    """
    Return the per-site energy density as a new ``FieldRealD``.\n
    The buffer is ``(local_volume, 1)`` ``float64`` with the flat local site
    index on axis 0 (the first coordinate varying fastest), matching qlat's
    ``FieldRealD`` layout; ``np.asarray(fd)`` is the zero-copy view of it.
    The returned field lives on the input geometry (or on the geometry built
    from a plain array's shape).  ``gf`` is not modified.\n
    ``gf`` may be a :class:`qlat_ref.field.GaugeField` or a plain
    ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = get_link_array(gf)
    energy = _get_energy_density_site(U)
    geo = _get_output_geo(gf, U)
    fd = FieldRealD(geo, 1)
    fd._arr[...] = energy.reshape((geo.local_volume, 1), order="F")
    return fd
