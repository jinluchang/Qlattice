"""
Module ``qlat_ref.smear``
=========================\n
Gauge-field smearing and the SU(3) projection used by it: the APE
trace-maximizing projection, full APE, spatial APE and HYP smearing.\n
Documentation: ``docs/qlat-ref/qlat_smear.md``\n
.. note:: Update the documentation when updating this source file.\n
Mutation semantics
------------------\n
Every function here returns a **new** :class:`qlat_ref.field.GaugeField` and
never modifies its input (qlat's Cython wrappers copy first as well).  The
only in-place entry point is :meth:`qlat_ref.field.GaugeField.su_projection`.\n
Input types
-----------\n
``gf`` may be a :class:`qlat_ref.field.GaugeField` **or** a plain NumPy link
field of shape ``(4, L0, L1, L2, L3, NC, NC)``; the two are equivalent through
the documented array bridge.  This is an input-type extension over qlat, whose
Python bindings require a ``GaugeField``; the output is always a
:class:`qlat_ref.field.GaugeField`.  Component ``3`` is time, so the spatial
directions are ``(0, 1, 2)``.
"""

import numpy as np

from .base import NC
from .field import GaugeField, get_field_from_array
from .mat import get_matrix_adjoint, get_unitarized
from .observables import get_link_array

### -------------------------------------------------------------------
### Batch SU(3) projection (qlat's smear.cpp color_matrix_su_projection)
### -------------------------------------------------------------------

# qlat's `su2_index` table: the row/column pair of the SU(2) subgroup that
# `color_matrix_sub_invert` inverts for `j = 0, 1, 2`.
_SU2_INDEX = ((0, 1), (0, 2), (1, 2))

def _get_identity_matrices(shape):
    """Return identity matrices broadcast to ``shape + (NC, NC)`` (helper)."""
    return np.broadcast_to(
        np.eye(NC, dtype=np.complex128), tuple(shape) + (NC, NC)
    ).copy()

def _color_matrix_sub_invert(x, ind):
    """
    Return the SU(3) matrix holding the inverse SU(2) block ``ind`` (helper).\n
    This is qlat's ``color_matrix_sub_invert``: the selected ``2 x 2`` block of
    ``x`` is projected onto an SU(2) matrix and inverted, while the third row
    and column are the identity.  A vanishing projected norm returns the
    identity (qlat's branch), so the sweep makes no move for that link.
    """
    i1, i2 = _SU2_INDEX[ind]
    p0 = x[..., i1, i1].real + x[..., i2, i2].real
    p1 = x[..., i1, i2].imag + x[..., i2, i1].imag
    p2 = x[..., i1, i2].real - x[..., i2, i1].real
    p3 = x[..., i1, i1].imag - x[..., i2, i2].imag
    psqr = np.sqrt(p0 * p0 + p1 * p1 + p2 * p2 + p3 * p3)
    inv = _get_identity_matrices(x.shape[:-2])
    nonzero = psqr != 0.0
    if np.any(nonzero):
        ipsqr = np.zeros_like(psqr)
        ipsqr[nonzero] = 1.0 / psqr[nonzero]
        q0 = p0 * ipsqr
        q1 = p1 * ipsqr
        q2 = p2 * ipsqr
        q3 = p3 * ipsqr
        inv[nonzero, i1, i1] = q0[nonzero] - 1j * q3[nonzero]
        inv[nonzero, i2, i2] = q0[nonzero] + 1j * q3[nonzero]
        inv[nonzero, i1, i2] = -q2[nonzero] - 1j * q1[nonzero]
        inv[nonzero, i2, i1] = q2[nonzero] - 1j * q1[nonzero]
    return inv

def _su_projection_matrices(x, tolerance=1.0e-8):
    """
    Project the last two axes of ``x`` onto SU(3) (helper).\n
    This is qlat's ``color_matrix_su_projection`` vectorized over all leading
    axes.  It sweeps the three SU(2) subgroups, keeping the inverse that
    maximizes the trace, until the largest per-link trace gain falls below
    ``tolerance`` (the iteration cap is ``10000``), then unitarizes the result
    with the Gram-Schmidt step.  Non-convergence raises ``RuntimeError``;
    qlat's C++ implementation asserts instead.
    """
    x = np.asarray(x, dtype=np.complex128)
    if x.shape[-2:] != (NC, NC):
        raise ValueError(f"qlat_ref: not a colour-matrix field: shape={x.shape}")
    shape = x.shape
    n_matrix = int(np.prod(shape[:-2]))
    mat = x.reshape((n_matrix, NC, NC))
    xdag = get_matrix_adjoint(mat)
    tmp = xdag.copy()
    y = _get_identity_matrices((n_matrix,))
    old_tr = np.trace(xdag, axis1=1, axis2=2).real.copy()
    active = np.ones(n_matrix, dtype=bool)
    max_iter = 10000
    for iteration in range(max_iter):
        index = np.nonzero(active)[0]
        old_active = old_tr[index].copy()
        tmp_active = tmp[index]
        y_active = y[index]
        xdag_active = xdag[index]
        diff = np.zeros(index.size, dtype=np.float64)
        for j in range(3):
            inv = _color_matrix_sub_invert(tmp_active, j)
            y_active = inv @ y_active
            tmp_active = y_active @ xdag_active
            tr = np.trace(tmp_active, axis1=1, axis2=2).real
            dtr = tr - old_active
            diff = np.where(dtr > diff, dtr, diff)
            old_active = tr
        y[index] = y_active
        tmp[index] = tmp_active
        old_tr[index] = old_active
        newly_converged = np.zeros(n_matrix, dtype=bool)
        newly_converged[index] = diff < tolerance
        newly_converged &= active
        active &= ~newly_converged
        if not np.any(active):
            break
    else:
        raise RuntimeError(
            "qlat_ref: gf_su_projection did not converge within"
            f" {max_iter} SU(2) sweeps (tolerance={tolerance:g})"
        )
    result = get_unitarized(y)
    return result.reshape(shape)

### -------------------------------------------------------------------
### Staple sums (qlat's qcd-acc.h gf_staple_no_comm / gf_spatial_staple_no_comm)
### -------------------------------------------------------------------

def _get_unit_offset(mu, sign=1):
    """Return the four-component offset ``sign * e_mu`` (helper)."""
    offset = [0, 0, 0, 0]
    offset[mu] = sign
    return offset

def _get_shift(a, offset):
    """Return the site field ``a`` translated by ``offset`` (helper)."""
    ret = a
    for axis, n in enumerate(offset):
        if n != 0:
            ret = np.roll(ret, -n, axis=axis)
    return ret

def _get_ape_staple(U, mu):
    """
    Return qlat's ``gf_staple_no_comm(U, mu)`` (helper).\n
    It is the sum over ``m != mu`` of the two three-link paths
    ``U_m(x) U_mu(x+m) U_m^dag(x+mu)`` and
    ``U_m(x-m)^dag U_mu(x-m) U_m(x-m+mu)``, in qlat's ``m = 0 .. 3`` order.
    """
    e_mu = _get_unit_offset(mu)
    ret = np.zeros_like(U[mu])
    for m in range(4):
        if m == mu:
            continue
        e_m = _get_unit_offset(m)
        minus_e_m = _get_unit_offset(m, -1)
        term = (
            U[m] @ _get_shift(U[mu], e_m) @ get_matrix_adjoint(_get_shift(U[m], e_mu))
        )
        ret = ret + term
        term = (
            get_matrix_adjoint(_get_shift(U[m], minus_e_m))
            @ _get_shift(U[mu], minus_e_m)
            @ _get_shift(U[m], [e_mu[i] + minus_e_m[i] for i in range(4)])
        )
        ret = ret + term
    return ret

def _get_spatial_staple(U, mu):
    """
    Return qlat's ``gf_spatial_staple_no_comm(U, mu)`` (helper).\n
    The same two paths as :func:`_get_ape_staple`, but the sum runs only over
    the spatial directions ``m = 0, 1, 2``.
    """
    e_mu = _get_unit_offset(mu)
    ret = np.zeros_like(U[mu])
    for m in range(3):
        if m == mu:
            continue
        e_m = _get_unit_offset(m)
        minus_e_m = _get_unit_offset(m, -1)
        term = (
            U[m] @ _get_shift(U[mu], e_m) @ get_matrix_adjoint(_get_shift(U[m], e_mu))
        )
        ret = ret + term
        term = (
            get_matrix_adjoint(_get_shift(U[m], minus_e_m))
            @ _get_shift(U[mu], minus_e_m)
            @ _get_shift(U[m], [e_mu[i] + minus_e_m[i] for i in range(4)])
        )
        ret = ret + term
    return ret

### -------------------------------------------------------------------
### Output helper
### -------------------------------------------------------------------

def _get_output_field(gf, U):
    """Return a new ``GaugeField`` holding ``U`` on the input geometry (helper)."""
    if isinstance(gf, GaugeField):
        return get_field_from_array(U, gf.geo)
    return get_field_from_array(U)

### -------------------------------------------------------------------
### Public smearing functions
### -------------------------------------------------------------------

def gf_su_projection(gf, tolerance=1.0e-8):
    """
    Project every gauge link onto SU(3) with the APE trace-maximizing
    algorithm.\n
    The three SU(2) subgroups are swept, each time taking the SU(2) inverse
    that maximizes the trace of ``U'^dag U``; the sweep stops when the largest
    per-link trace gain is below ``tolerance`` (default ``1e-8``), and the
    result is then unitarized (Gram-Schmidt).  ``tolerance`` is therefore a
    *trace-gain* threshold, not a matrix-element accuracy.  Per link this is
    the projection of ``gf_ape_smear(gf, 0.0, 1)``, so the two agree up to
    rounding; ``GaugeField.unitarize()`` is a different (Gram-Schmidt) map and
    can differ on a non-unitary field.\n
    Returns a new field; ``gf`` is not modified.  If a link does not converge
    within the 10000-sweep cap, qlat's C++ implementation asserts and this
    reference raises ``RuntimeError``.\n
    ``gf`` may also be a plain ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    U = _su_projection_matrices(U, tolerance)
    return _get_output_field(gf, U)

def gf_ape_smear(gf, alpha, num_step=1):
    """
    Return APE-smeared gauge links.\n
    One step is, with the six-staple sum ``S_mu(x)`` of qlat's
    ``gf_staple_no_comm``,\n
        ``U'_mu(x) = P_SU3[(1 - alpha) U_mu(x) + (alpha / 6) S_mu(x)]``,\n
    and the step is repeated ``num_step`` times.  ``P_SU3`` is the
    trace-maximizing projection of :func:`gf_su_projection`.
    ``num_step <= 0`` returns an unchanged copy.  Returns a new field; ``gf``
    is not modified.\n
    ``gf`` may also be a plain ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    for _ in range(int(num_step)):
        U_new = np.empty_like(U)
        for mu in range(4):
            U_new[mu] = _su_projection_matrices(
                (1.0 - alpha) * U[mu] + (alpha / 6.0) * _get_ape_staple(U, mu)
            )
        U = U_new
    return _get_output_field(gf, U)

def gf_ape_smear_spatial(gf, alpha, num_step=1):
    """
    Return spatially APE-smeared gauge links.\n
    Only the spatial links ``mu = 0, 1, 2`` are updated; the staple sum runs
    over the spatial directions ``m = 0, 1, 2, m != mu`` and the coefficient is
    ``alpha / 4`` instead of ``alpha / 6``.  The temporal links ``U[3]`` are
    left **exactly** unchanged (bit for bit), including no projection.  The
    step is repeated ``num_step`` times; ``num_step <= 0`` returns an
    unchanged copy.  Returns a new field; ``gf`` is not modified.\n
    ``gf`` may also be a plain ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    for _ in range(int(num_step)):
        U_new = U.copy()
        for mu in range(3):
            U_new[mu] = _su_projection_matrices(
                (1.0 - alpha) * U[mu] + (alpha / 4.0) * _get_spatial_staple(U, mu)
            )
        U = U_new
    return _get_output_field(gf, U)

def _get_hyp_level_3(U, alpha3):
    """Return every H3 field of one HYP step, keyed by ``(link, staple)`` (helper).\n
    There is exactly one direction ``r`` outside the excluded set of the H3
    sum, so the key is the smeared link direction and that ``r``.
    """
    h3 = {}
    for link in range(4):
        e_link = _get_unit_offset(link)
        for r in range(4):
            if r == link:
                continue
            e_r = _get_unit_offset(r)
            minus_e_r = _get_unit_offset(r, -1)
            term = (
                U[r]
                @ _get_shift(U[link], e_r)
                @ get_matrix_adjoint(_get_shift(U[r], e_link))
            )
            term = term + (
                get_matrix_adjoint(_get_shift(U[r], minus_e_r))
                @ _get_shift(U[link], minus_e_r)
                @ _get_shift(U[r], [e_link[i] + minus_e_r[i] for i in range(4)])
            )
            value = (1.0 - alpha3) * U[link] + (alpha3 / 2.0) * term
            h3[(link, r)] = _su_projection_matrices(value)
    return h3

def _get_hyp_level_2(U, alpha2, alpha3):
    """Return every H2 field of one HYP step, keyed by ``(mu, nu)`` (helper)."""
    h3 = _get_hyp_level_3(U, alpha3)
    h2 = {}
    for mu in range(4):
        e_mu = _get_unit_offset(mu)
        for nu in range(4):
            if nu == mu:
                continue
            ret = np.zeros_like(U[mu])
            for m in range(4):
                if m == mu or m == nu:
                    continue
                r = next(d for d in range(4) if d not in (mu, nu, m))
                e_m = _get_unit_offset(m)
                minus_e_m = _get_unit_offset(m, -1)
                h3_m = h3[(m, r)]
                h3_mu = h3[(mu, r)]
                term = (
                    h3_m
                    @ _get_shift(h3_mu, e_m)
                    @ get_matrix_adjoint(_get_shift(h3_m, e_mu))
                )
                ret = ret + term
                term = (
                    get_matrix_adjoint(_get_shift(h3_m, minus_e_m))
                    @ _get_shift(h3_mu, minus_e_m)
                    @ _get_shift(h3_m, [e_mu[i] + minus_e_m[i] for i in range(4)])
                )
                ret = ret + term
            value = (1.0 - alpha2) * U[mu] + (alpha2 / 4.0) * ret
            h2[(mu, nu)] = _su_projection_matrices(value)
    return h2

def _get_hyp_level_1(U, alpha1, alpha2, alpha3):
    """Return the H1 (final) fields of one HYP step, keyed by ``mu`` (helper)."""
    h2 = _get_hyp_level_2(U, alpha2, alpha3)
    h1 = {}
    for mu in range(4):
        e_mu = _get_unit_offset(mu)
        ret = np.zeros_like(U[mu])
        for m in range(4):
            if m == mu:
                continue
            e_m = _get_unit_offset(m)
            minus_e_m = _get_unit_offset(m, -1)
            h2_m_mu = h2[(m, mu)]
            h2_mu_m = h2[(mu, m)]
            term = (
                h2_m_mu
                @ _get_shift(h2_mu_m, e_m)
                @ get_matrix_adjoint(_get_shift(h2_m_mu, e_mu))
            )
            ret = ret + term
            term = (
                get_matrix_adjoint(_get_shift(h2_m_mu, minus_e_m))
                @ _get_shift(h2_mu_m, minus_e_m)
                @ _get_shift(h2_m_mu, [e_mu[i] + minus_e_m[i] for i in range(4)])
            )
            ret = ret + term
        value = (1.0 - alpha1) * U[mu] + (alpha1 / 6.0) * ret
        h1[mu] = _su_projection_matrices(value)
    return h1

def _get_hyp_step(U, alpha1, alpha2, alpha3):
    """Return one HYP step of the link array ``U`` (helper)."""
    h1 = _get_hyp_level_1(U, alpha1, alpha2, alpha3)
    return np.stack([h1[mu] for mu in range(4)])

def gf_hyp_smear(gf, alpha1, alpha2, alpha3, num_step=1):
    """
    Return HYP-smeared gauge links.\n
    One step applies the three nested levels H3, H2 and H1 of
    Hasenfratz-Knechtli (``10.1103/PhysRevD.64.034504`` Eq. (4)), each ending
    in the trace-maximizing SU(3) projection with tolerance ``1e-8``:\n
    - H3 uses ``(1 - a3) U_mu + (a3 / 2)`` times the one allowed three-link
      staple (the sum has a single direction);
    - H2 uses ``(1 - a2) U_mu + (a2 / 4)`` times the two four-direction
      staple paths over the two directions outside ``{mu, nu}``;
    - H1 uses ``(1 - a1) U_mu + (a1 / 6)`` times the six-staple sum.\n
    The values in the paper are ``alpha1 = 0.75``, ``alpha2 = 0.6`` and
    ``alpha3 = 0.3``.  The step is repeated ``num_step`` times; ``num_step <=
    0`` returns an unchanged copy.  Returns a new field; ``gf`` is not
    modified.\n
    ``gf`` may also be a plain ``(4, L0, L1, L2, L3, NC, NC)`` array.
    """
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    for _ in range(int(num_step)):
        U = _get_hyp_step(U, alpha1, alpha2, alpha3)
    return _get_output_field(gf, U)
