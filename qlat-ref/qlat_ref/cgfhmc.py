"""
Module ``qlat_ref.cgfhmc``
==========================\n
Canonical Gauge-Fixed HMC (CGFHMC): canonical pure-gauge HMC with a Landau
gauge-fixing projection after every molecular-dynamics step and a
Fourier-mode-dependent partial momentum refresh.\n
This mirrors ``qlat.cgfhmc`` (same names, argument order, defaults and mutation
semantics).  The uniform refresh it generalises is the one of the validated
pure-gauge pilot; see :mod:`qlat_ref.hmc_utils` for the plain driver it wraps.\n
Algorithm
---------\n
One trajectory is :func:`qlat_ref.hmc_utils.run_hmc_pure_gauge` with two
insertions per MD step:\n
1. **Landau gauge fixing** of both ``gf`` and ``gm``, strictly *after* the
   step's last integrator sub-update and *before* the next step's first one --
   the same symmetric phase point on every step.  The fixing is a projection:
   ``gt, info = fix_landau_gauge(gf0, ...)`` does not mutate ``gf0``, and the
   canonical update is ``gf0 @= gt * gf0`` together with ``gm @= gt * gm``
   (the same-site adjoint action, no shift).
2. **Partial momentum refresh**, per Fourier mode,
       ``P_k <- sqrt(1 - c(k)^2) * P_k + c(k) * xi_k``,
   with ``c`` the fresh-NOISE weight, not the correlation: ``c(k) = 0`` freezes
   the mode, ``c(k) = 1`` fully resamples it, and the retained autocorrelation
   is ``sqrt(1 - c^2)``.  See :func:`partial_refresh_momentum_mode`.\n
The refresh deliberately changes the kinetic energy, so that change is **not**
charged to the Metropolis test: the driver accepts on
``delta_h_accept = delta_h - dK_sum``, the sum of the per-step kinetic changes
returned by :func:`partial_refresh_momentum_mode`.  The **returned** ``delta_h``
is nevertheless the raw trajectory value ``H(final) - H(initial)``, exactly as
:func:`qlat_ref.hmc_utils.run_hmc_pure_gauge` defines it, so the two drivers
stay comparable; ``delta_h_accept`` is algorithm-internal and only reported
through ``info_out``.\n
Why the c(k) field must be real, even and bounded
------------------------------------------------\n
``P_mu(x) = i sum_a phi_a(x) T_a`` with ``phi_a`` real, and the eight real
component fields are transformed independently.  A real spectrum obeys
``X_{-k} = conj(X_k)``, so the mix preserves that Hermitian symmetry only for
even coefficients ``c(-k) = c(k)``; otherwise the inverse transform is complex
and the momentum leaves the anti-Hermitian traceless subspace.  The range
``0 <= c <= 1`` keeps ``sqrt(1 - c^2)`` real for the same reason.  Both
conditions are enforced by :func:`regularize_c_field`, and every generator and
consumer re-checks them rather than silently repairing an input.\n
Compact ``c(shell, t)`` schedule (the delta-comb)
--------------------------------------------------\n
The refresh weight may also be given as a **schedule** ``c_schedule``: a small
specification of how the weight depends on the MD step, *not* a stored matrix of
``(n_shells, n_step)`` weights.  At each step the per-shell weights are
regenerated from that spec (:func:`schedule_step_weights`), expanded through the
analysis shell mask (:func:`get_shell_mask`,
:func:`c_field_from_schedule`) into a per-mode ``c(k)`` field, and handed to the
unchanged :func:`partial_refresh_momentum_mode`.  The schedule is the only new
state, and it is tiny: a period per shell, or a short list of firing steps per
shell.  The kernel, the RNG labels and the Metropolis accounting are untouched,
so ``c_schedule=None`` (the default) is the historical ``c_field`` path
exactly.\n
There are two spec kinds (:func:`validate_schedule`):\n
* ``{"kind": "periods", ...}`` -- a fixed period per shell, from
  :func:`schedule_from_periods`.  Shell ``s`` refreshes on every ``t > 0`` with
  ``t % period[s] == 0``; ``period <= 0`` freezes the shell.  This is the
  campaign's **delta comb**: shell ``s`` is fully refreshed (``c = 1``) at
  integer multiples of its own ``t_k`` and frozen (``c = 0``) elsewhere, from
  :func:`schedule_from_tk`.  ``t_k`` is now the first ``+ -> -`` zero crossing
  of the ensemble-mean **force** shell autocorrelation of the ``c = 0``
  ensemble, interpolated on the ``dt = 0.125`` lag grid; the earlier default
  rounded the corresponding **momentum** crossing instead and is superseded.
  **Shells ``0`` and ``1`` are frozen** (:data:`SHELLS_FROZEN`): their refresh
  intervals are infinity, so they are never refreshed, the same *choice* made
  for the ``k = 0`` mode.  Their modes are perfectly **dynamical**
  fluctuations -- real momentum modes that evolve under HMC like every other
  mode -- and the freeze says only that we do not refresh them: ``c = 0`` is
  the strict no-op, so they keep their momentum bit for bit.  The reason is
  statistical, not dynamical: shell ``0`` has only 2 modes, and neither shell
  ``0`` nor shell ``1`` has a resolved crossing inside the 64-step (8 MD)
  measurement window, so a period for them is not measured by the data, and
  the freeze removes the guess instead of hiding it in a rounding choice.
  (Shell ``1``'s crossing is bounded below by 65 steps; a completeness variant
  with period 65 is recorded next to the source artifact and is not the
  default.)
* ``{"kind": "steps", ...}`` -- explicit firing steps per shell, from
  :func:`schedule_from_steps`.  Needed when the schedule has no fixed period,
  notably the per-event ("banked") rounding of ``t_k``.  Still compact (386
  integers on ``n_step = 128`` for the current ``t_k``) and still no
  ``n_step``-length matrix.  An explicit empty list (or an explicit period
  ``0``) freezes a shell and is honoured exactly: no firing step, no RNG draw,
  bit-identical momentum.\n
Two consequences must be stated explicitly:\n
* Each individual refresh is **exactly** Gaussian-preserving, mode by mode, for
  **any** deterministic ``c(k)`` -- including the 0/1 comb -- because
  ``keep^2 + c^2 = 1`` with both terms carrying the same per-mode variance.
  There is no ``c``-dependent Jacobian, and the driver's ``applied``-gated
  ``dK_sum`` already accounts for a step whose weight jumps ``0 <-> 1``.  A step
  whose weights are all zero is the existing strict no-op: **no RNG draw**,
  bit-identical momentum.  A step whose weights are all equal fills every mode,
  including ``k = 0``, so a constant schedule reproduces a constant ``c_field``
  exactly; a non-uniform step leaves ``k = 0`` frozen, since the analysis
  partition has no shell for it.\n
* The **composite** algorithm is still exact HMC **only for a uniform** ``c``.
  A comb is the most mode-dependent member of the family, so it inherits the
  adopted ``delta_h - dK_refresh_sum`` convention in full: it is supported
  empirically, not proven.  **Do not call the comb exact HMC.**  Correctness
  does not depend on ``t_k`` at all -- a wrong period changes only the
  decorrelation rate -- and a configuration-dependent or stochastic ``c`` is
  structurally excluded, since a schedule is a constant specification.\n
With a schedule the within-trajectory process is **time-inhomogeneous**: the
per-step kernel alternates between "no refresh" and "rewrite these shells with
fresh noise", and the forcing is periodic **per shell** with shell-dependent
periods.  The combined period is ``lcm(t_k) = 180`` steps, more than a
128-step trajectory, so the schedule never repeats inside one trajectory.
The momentum **marginal** stays stationary (each refresh preserves it), but a
two-point function is a function of ``(t, tau)``, not of ``tau`` alone.  A naive
``C(tau)`` from such a chain is a legitimate **comparative** statistic -- same
estimator, same starts, same seeds -- but it is **not** an equilibrium
autocorrelation and must never be quoted as ``tau_int``.  Report it
phase-resolved (modulo each shell's ``t_k``).  A step that mixes frozen and
refreshed modes also still pays one full Fourier round trip, so the comb costs
more wall time than the uniform refresh it replaces (76 of 128 steps mix a
non-uniform step; measured ``0.42 s`` against ``0.17 s`` per such step on
``16^3 x 32``, i.e. a few percent of a trajectory).\n
.. note:: Single process.  ``numpy.fft`` is a global transform, so this
   implementation requires the whole lattice on one node; qlat's ``mk_fft``
   is distributed and runs under MPI.  The names, signatures and defaults are
   qlat's regardless; only the parallel decomposition differs.\n
.. note:: ``is_reverse_test`` is **not supported**: the gauge-fixing projection
   destroys time reversibility (measured: a forward-then-backward trajectory
   returns to ``|dU| = O(0.4)`` with the fixing on versus ``1e-15`` with it
   off).  The keyword is kept so the signature matches
   :func:`qlat_ref.hmc_utils.run_hmc_pure_gauge`, and passing ``True`` raises
   ``NotImplementedError`` rather than returning a meaningless verdict.\n
Documentation: ``docs/qlat-ref/qlat_cgfhmc.md``\n
.. note:: Update the documentation when updating this source file.
"""

import hashlib
import math
import os

import numpy as np

from .base import Geometry

from .field import GaugeField
from .field import GaugeMomentum

from .gauge_fixing import fix_landau_gauge

from .hmc import _get_lattice
from .hmc import _set_lattice
from .hmc import gf_evolve
from .hmc import gf_hamilton_node
from .hmc import gm_hamilton_node

from .hmc_utils import _displayln_info
from .hmc_utils import gm_evolve_fg_pure_gauge
from .hmc_utils import metropolis_accept

### -------------------------------------------------------------------

# Tolerance of the input validation: what counts as "even" (and as
# anti-Hermitian in the component decomposition).  It is the experimental
# implementation's, 64 ulp of the coefficient, i.e. it refuses a field that
# still needs regularizing while accepting one that has only been round-tripped
# through arithmetic.  Every comparison that uses it is a *scaled* one (against
# the magnitude of the values involved), never an absolute epsilon on a
# near-zero quantity.
_EPS_EVEN = 64.0 * np.finfo(np.float64).eps

# ``P_mu(x) = i sum_a phi_a(x) T_a`` with ``T_a = lambda_a / 2`` the su(3)
# generators normalised by ``Tr(T_a T_b) = delta_ab / 2``.  The eight component
# fields are real, and the same basis is used for the decomposition and the
# reconstruction so that a round trip is exact to round-off.
def _get_gell_mann_half():
    """Return the eight Hermitian traceless generators ``T_a = lambda_a / 2`` (helper)."""
    lam = np.zeros((8, 3, 3), dtype=np.complex128)
    lam[0] = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    lam[1] = [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]]
    lam[2] = [[1, 0, 0], [0, -1, 0], [0, 0, 0]]
    lam[3] = [[0, 0, 1], [0, 0, 0], [1, 0, 0]]
    lam[4] = [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]]
    lam[5] = [[0, 0, 0], [0, 0, 1], [0, 1, 0]]
    lam[6] = [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]]
    lam[7] = np.array(
        [[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.complex128
    ) / math.sqrt(3.0)
    return lam / 2.0

_T_A = _get_gell_mann_half()

### -------------------------------------------------------------------

def _require_geometry(geo):
    """
    Accept ONLY a :class:`qlat_ref.base.Geometry`, with an actionable error (helper).\n
    qlat raises the same way: a bare shape or a 4-tuple is refused, so the
    momentum grid is always guaranteed to match the gauge field the ``c(k)``
    field is applied to.
    """
    if not isinstance(geo, Geometry):
        raise TypeError(
            "expected a Geometry as the first argument (e.g."
            " Geometry(Coordinate([16, 16, 16, 32]))); got"
            f" {type(geo).__name__}.  Pass a Geometry so the momentum grid"
            " matches the gauge field exactly - 4-tuples/shapes are not accepted"
        )
    #
    return geo

def _get_total_site(geo):
    """Return the lattice extents as a tuple of four ``int`` (helper)."""
    return tuple(int(x) for x in geo.total_site)

def _get_folded_pmomenta(total_site):
    """
    Return the folded physical momentum along each axis (helper).\n
    Axis ``i`` holds ``(2*pi/L_i) * (n_i`` if ``n_i <= L_i/2``, else
    ``n_i - L_i)`` for ``n_i = 0, 1, ..., L_i - 1``.  Index and index-minus-``L``
    label the same momentum in a discrete Fourier transform, so without folding a
    profile in ``k^2`` would be applied to the wrong modes on the upper half of
    each axis.  The Nyquist index ``L_i/2`` is included by the same formula.
    """
    k_axes = []
    for length in total_site:
        n = np.arange(length, dtype=np.float64)
        k = 2.0 * math.pi * np.where(n <= length / 2.0, n, n - length) / float(length)
        k_axes.append(k)
    #
    return k_axes

### -------------------------------------------------------------------

def k_vectors(geo):
    """
    Return the four momentum components on the mode grid (qlat's ``k_vectors``).\n
    Shape ``(4, Lx, Ly, Lz, Lt)``, ``dtype`` ``float64``.  Component ``i`` is the
    physical momentum along lattice axis ``i`` -- the axes are qlat's
    ``total_site`` order, ``(Lx, Ly, Lz, Lt)``, *not* the ``(Nt, Nx, Ny, Nz)``
    site order of the field buffer -- varying along its own axis and covering
    ``[-pi, pi)`` in the FFT convention,
        ``k_i(n) = (2*pi/L_i) * (n`` if ``n <= L_i/2``, else ``n - L_i)``.\n
    The folded (signed) index is used because index ``n`` and index ``n - L``
    denote the same physical momentum in a discrete Fourier transform; without
    folding a profile in ``k^2`` would be misapplied at the upper half of each
    axis.  The Nyquist index ``n = L_i/2`` is included by the same formula.
    Use ``np.sum(k_vectors(geo)**2, axis=0)``, or :func:`k_squared`, for ``k^2``.
    """
    shape = _get_total_site(_require_geometry(geo))
    k_axes = _get_folded_pmomenta(shape)
    k_vec = np.empty((4,) + shape, dtype=np.float64)
    for i in range(4):
        # Broadcast the 1-D component i along its own axis and a constant along
        # the other three: the result is a plane whose value is k_i on every mode.
        broadcast = [1, 1, 1, 1]
        broadcast[i] = shape[i]
        k_vec[i] = k_axes[i].reshape(broadcast)
    #
    return k_vec

def k_squared(geo):
    """Return ``k^2 = sum_i k_i^2`` on the mode grid, shaped ``(Lx, Ly, Lz, Lt)``."""
    return np.sum(k_vectors(geo) ** 2, axis=0)

def resolve_k_cut(geo, units):
    """
    Return a momentum threshold expressed in units of ``2*pi/Lx`` (qlat's ``resolve_k_cut``).\n
    ``resolve_k_cut(geo, 2)`` on an ``Lx = 16`` lattice gives ``2*pi/8``, i.e.
    "the second non-trivial momentum".  Convenience helper for writing ``c(k)``
    prescriptions.  The parameter is ``units``, qlat's name: it is part of the
    interface (keyword calls and error messages depend on it).
    """
    shape = _get_total_site(_require_geometry(geo))
    return float(units) * 2.0 * math.pi / float(shape[0])

### -------------------------------------------------------------------

def _get_central_inversion_partner(c):
    """
    Return the even projection ``(c + c[(-n) % L]) / 2``, a NEW array (helper).\n
    ``(-n) % L`` is the index of ``-k``.  For one axis the partner is
    ``c[L - 1 - n]`` reversed and then rolled by one, i.e. index ``0`` stays
    put and the rest reverse, so the order is **flip then roll**.\n
    Averaging with the partner is the least-squares projector onto the even
    fields.  Both the regularizer and the consumer's "is this field even?"
    check are expressed through this one function, so the two cannot disagree.
    """
    partner = c
    for axis in range(4):
        partner = np.roll(np.flip(partner, axis=axis), 1, axis=axis)
    #
    return 0.5 * (c + partner)

def regularize_c_field(c, *, in_place=False, allow_nan="raise"):
    """
    Make a ``c(k)`` field usable by the refresh (qlat's ``regularize_c_field``).\n
    Two conditions are enforced, both required by the physics of
    :func:`partial_refresh_momentum_mode`:\n
    * **Range** ``[0, 1]``, because ``sqrt(1 - c^2)`` must be real: a complex
      scale factor would mix the component fields and the refreshed momentum
      would leave the anti-Hermitian traceless subspace.  Values are **clipped**
      rather than rescaled, so an out-of-range prescription is visibly
      saturated instead of silently distorted in shape.
    * **Evenness** ``c(-k) = c(k)`` under the 4D central inversion
      ``c[(-n) % L]``, which is what keeps the inverse transform real.  It is
      enforced by **averaging** with the partner, the least-squares projector
      onto even fields.\n
    Parameters
    ----------
    c : array_like
        Real 4-D array shaped like ``total_site``.  Complex input is rejected
        (a complex coefficient has no meaning here) unless its imaginary part is
        exactly zero.
    in_place : bool
        Write into ``c`` when it is already a ``float64`` ndarray; otherwise a
        new array is returned.
    allow_nan : {"raise", "zero"}
        ``"raise"`` (default) refuses NaN/inf with an actionable message rather
        than passing them through.  ``"zero"`` maps non-finite entries to
        ``0.0`` -- a frozen mode, i.e. no fresh noise -- and records the count.\n
    Returns
    -------
    numpy.ndarray
        The regularized ``float64`` field (a new array unless ``in_place``).\n
    The diagnostics of the last call are available in
    ``regularize_c_field.last_report``: ``n_nonfinite_zeroed``,
    ``n_clipped_low``, ``n_clipped_high``, ``max_asymmetry_removed``,
    ``c_min``, ``c_max``, ``c_mean`` and ``is_even``.
    """
    arr = np.asarray(c)
    if np.iscomplexobj(arr):
        if np.max(np.abs(arr.imag)) > 0.0:
            raise ValueError(
                "qlat_ref: c(k) must be real - a complex coefficient would make"
                " the inverse transform complex and break the anti-Hermiticity"
                " and tracelessness of the refreshed momentum"
            )
        arr = arr.real
    #
    if arr.ndim != 4:
        raise ValueError(
            f"qlat_ref: the c(k) field must be 4-D shaped (Lx, Ly, Lz, Lt),"
            f" got shape {arr.shape}"
        )
    #
    work = arr.astype(np.float64, copy=not in_place)
    nonfinite = ~np.isfinite(work)
    n_nonfinite = int(np.count_nonzero(nonfinite))
    if n_nonfinite:
        if allow_nan == "raise":
            raise ValueError(
                f"qlat_ref: the c(k) field has {n_nonfinite} non-finite entries"
                " (NaN/inf); fix the generator or pass allow_nan='zero' to map"
                " them to 0.0 explicitly"
            )
        #
        if allow_nan != "zero":
            raise ValueError(
                f"qlat_ref: allow_nan must be 'raise' or 'zero', got {allow_nan!r}"
            )
        #
        work[nonfinite] = 0.0
    #
    n_clipped_low = int(np.count_nonzero(work < 0.0))
    n_clipped_high = int(np.count_nonzero(work > 1.0))
    np.clip(work, 0.0, 1.0, out=work)
    evened = _get_central_inversion_partner(work)
    if work.size:
        max_asymmetry_removed = float(np.max(np.abs(work - evened)))
    else:
        max_asymmetry_removed = 0.0
    #
    work[...] = evened
    regularize_c_field.last_report = {
        "n_nonfinite_zeroed": n_nonfinite,
        "n_clipped_low": n_clipped_low,
        "n_clipped_high": n_clipped_high,
        "max_asymmetry_removed": max_asymmetry_removed,
        "c_min": float(work.min()) if work.size else 0.0,
        "c_max": float(work.max()) if work.size else 0.0,
        "c_mean": float(work.mean()) if work.size else 0.0,
        # Always True by construction: the projection is applied unconditionally
        # just above.  Recorded so a caller can assert it rather than assume it.
        "is_even": True,
    }
    return work

def generate_c_field(geo, func):
    """
    Build a regularized ``c(k)`` field from a prescription (qlat's ``generate_c_field``).\n
    The ``c(k)`` field controls the mode-dependent partial momentum refresh of
    :func:`partial_refresh_momentum_mode`.  This is the supported way to build
    one from a prescription: pass a function of the lattice momentum vector and
    it returns a ready-to-use field.  Any prescription -- analytic, numerically
    tabulated, fitted, or loaded from a file -- enters through the same single
    code path.\n
    Parameters
    ----------
    geo : Geometry
        The lattice geometry.  It is REQUIRED to be a
        :class:`qlat_ref.base.Geometry` (a 4-tuple or a bare shape is rejected
        with ``TypeError``) so that the mode grid is guaranteed to match the
        gauge field the refresh is applied to.
    func : callable
        Called ONCE as ``func(k_vec)``, where ``k_vec`` is the real array of
        shape ``(4, Lx, Ly, Lz, Lt)`` returned by :func:`k_vectors` -- the four
        momentum components in ``total_site`` axis order, each covering
        ``[-pi, pi)``.  The return value must be real and broadcastable to
        ``(Lx, Ly, Lz, Lt)``; complex or non-real output is rejected.\n
        Example -- a two-zone profile (stiff low modes, hard high modes)::
            tc = resolve_k_cut(geo, 1)            # threshold momentum
            c = generate_c_field(geo, lambda kv: np.where(
                    np.sum(kv**2, axis=0) <= tc**2, 0.6, 0.95))\n
        Example -- a Gaussian::
            sigma = resolve_k_cut(geo, 1)
            c = generate_c_field(geo, lambda kv: 0.95 - 0.35 * np.exp(
                    -np.sum(kv**2, axis=0) / (2 * sigma**2)))\n
    Returns
    -------
    numpy.ndarray
        ``float64``, C-contiguous, shaped ``(Lx, Ly, Lz, Lt)``, every entry in
        ``[0, 1]`` and exactly symmetric under the central inversion
        ``c(-k) = c(k)``.\n
    Regularization is always applied (there is no opt-out): the raw callable
    output goes through :func:`regularize_c_field`, which clips it into
    ``[0, 1]`` and averages it with its central-inversion partner.  NaN/inf in
    the callable output raises ``ValueError``; call
    :func:`regularize_c_field` explicitly with ``allow_nan="zero"`` if
    discarding them is intended.  The diagnostics of the last call are in
    ``generate_c_field.last_report`` (the field's, see
    :func:`regularize_c_field`).
    """
    geo = _require_geometry(geo)
    if not callable(func):
        raise TypeError(
            f"qlat_ref: func must be callable, got {type(func).__name__}; use"
            " e.g. lambda kv: np.where(np.sum(kv**2, axis=0) <= tc**2, 0.6, 0.95)"
        )
    #
    shape = _get_total_site(geo)
    raw = np.asarray(func(k_vectors(geo)))
    if np.iscomplexobj(raw):
        if np.max(np.abs(raw.imag)) > 0.0:
            raise ValueError(
                "qlat_ref: func returned a complex c(k) field; it must be real"
            )
        #
        raw = raw.real
    #
    raw = np.asarray(raw, dtype=np.float64)
    try:
        raw = np.array(np.broadcast_to(raw, shape), dtype=np.float64)
    except ValueError as exc:
        raise ValueError(
            f"qlat_ref: func returned shape {raw.shape}, which does not"
            f" broadcast to the lattice shape {shape}"
        ) from exc
    #
    c = regularize_c_field(raw)
    # qlat records the geometry next to the regularization diagnostics, so the
    # report is self-contained; mirror that key for parity.
    generate_c_field.last_report = dict(
        regularize_c_field.last_report, total_site=list(shape)
    )
    # The consumer requires a C-contiguous array and a plain reshape, so the
    # layout is pinned here rather than left to whatever the callable built.
    return np.ascontiguousarray(c)

def c_field_from_file(path):
    """
    Load a ``c(k)`` field from a ``.npy`` file and regularize it (qlat's ``c_field_from_file``).\n
    The stored array must be 4-D and shape-compatible with the target lattice;
    shape checking against a specific :class:`qlat_ref.base.Geometry` is the
    caller's job, because a tabulated field is not tied to one geometry.  Use
    ``np.save`` to write one, and :func:`regularize_c_field` if the stored data
    needs clipping or evenness enforced -- this function applies exactly that
    regularization, so a saved field round-trips.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"c_field file not found: {path}")
    #
    c = np.load(path)
    return regularize_c_field(c)

### -------------------------------------------------------------------
### Compact c(shell, t) refresh schedule
### -------------------------------------------------------------------

#: Number of ``|k|`` shells of the analysis partition: shells ``0``-``12`` plus
#: the merged high-momentum tail ``13``.  The campaign's ``t_k`` table has one
#: entry per shell, so every schedule helper defaults to this value.
N_SHELLS_DEFAULT = 14

#: Literal description of the shell partition, recorded in provenance so an old
#: run stays interpretable if the convention is ever revisited.
SHELL_DEFINITION = (
    "floor(abs(k)/D); D=2*pi/Lx; clamp=n_shells-1; k=0 in no shell (weight 0,"
    " never refreshed; still dynamical)"
)

def get_shell_mask(geo, n_shells=N_SHELLS_DEFAULT, d_shell=None):
    """Return the ``|k|`` shell index of every Fourier mode.\n
    The label of a mode is
    ``min(floor(|k| / D + 1e-9), n_shells - 1)`` with ``D = 2*pi/Lx``
    (``d_shell`` overrides ``D``), computed on the folded momentum grid of
    :func:`k_vectors`, and the zero-momentum mode is labelled ``-1``: it belongs
    to no ``|k|`` bin, so the shell decomposition covers the 131071 non-zero
    modes and leaves that single mode out.  ``k = 0`` is nonetheless a perfectly
    **dynamical** momentum mode -- it is just not part of the ``|k|`` shell
    decomposition, so a *per-shell* refresh period has no meaning for it.  It is
    therefore excluded from the schedule by choice (weight ``0``, the strict
    no-op), not because it is frozen physics.\n
    Parameters
    ----------
    geo : Geometry
        The lattice whose momentum grid is labelled.
    n_shells : int, optional
        Number of shells, where ``n_shells - 1`` is the merged tail that absorbs
        every mode above ``(n_shells - 1) * D``.  Defaults to the campaign's 14.
    d_shell : float, optional
        Shell width in lattice momentum units.  Defaults to ``2*pi/Lx``, i.e.
        one unit of the smallest momentum on the lattice, which is the campaign's
        definition.\n
    Returns
    -------
    numpy.ndarray
        ``int64`` array shaped like the lattice with entries in
        ``[-1, n_shells - 1]``.  Exactly one entry is ``-1`` (the zero mode), and
        the array is even under ``k -> -k``.
    """
    shape = tuple(int(x) for x in _require_geometry(geo).total_site)
    k_vec = k_vectors(geo)
    k_sq = np.sum(k_vec**2, axis=0)
    k_abs = np.sqrt(k_sq)
    d = 2.0 * math.pi / float(shape[0]) if d_shell is None else float(d_shell)
    if not math.isfinite(d) or d <= 0.0:
        raise ValueError(f"qlat_ref: d_shell must be a positive number, got {d!r}")
    n_shells = int(n_shells)
    if n_shells < 1:
        raise ValueError(f"qlat_ref: n_shells must be >= 1, got {n_shells}")
    shell = np.floor(k_abs / d + 1e-9).astype(np.int64)
    shell = np.minimum(shell, n_shells - 1)
    shell[k_sq == 0.0] = -1
    return shell

def _get_shell_mask_cached(geo, n_shells):
    """Return ``(shell_mask, counts)`` on ``geo``, caching by geometry.\n
    ``counts[s]`` is the number of modes in shell ``s`` (the ``-1`` zero mode is
    not counted), so ``counts.sum() == V - 1``.  The cache is keyed on the
    geometry's node decomposition and the shell count, and holds the mask itself:
    the expensive part is :func:`k_vectors`, which is why an uncached shell mask
    must not be recomputed inside the MD loop.
    """
    key = (tuple(int(x) for x in geo.total_site), int(n_shells))
    cache = _get_shell_mask_cached.cache
    if key not in cache:
        mask = get_shell_mask(geo, n_shells)
        counts = np.bincount(mask[mask >= 0].reshape(-1), minlength=int(n_shells))
        cache[key] = (mask, counts.astype(np.int64))
    return cache[key]

_get_shell_mask_cached.cache = {}

def schedule_from_periods(periods, n_shells=None):
    """Build the compact delta-comb schedule from one period per shell.\n
    The schedule is *specification*, not data: shell ``s`` refreshes on every MD
    step ``t`` with ``t > 0`` and ``t % periods[s] == 0``, and nothing of length
    ``n_step`` is ever materialized -- :func:`c_field_from_schedule` recomputes
    the weight of step ``t`` from these periods whenever it is needed.\n
    ``periods`` is a sequence or a (possibly sparse) dict; ``period <= 0``
    freezes that shell, i.e. its refresh interval is infinite and it is never
    refreshed.  That is how the campaign freezes shell ``0``
    (:data:`SHELLS_FROZEN`), and an explicit ``0`` for a shell is honoured
    exactly: no firing steps, no RNG draw, bit-identical momentum.\n
    Parameters
    ----------
    periods : sequence of int or dict
        Refresh period in MD steps per shell; ``0`` or negative freezes a shell.
        A dict may omit shells (they are frozen).
    n_shells : int, optional
        Number of shells.  Defaults to ``len(periods)``, or to
        :data:`N_SHELLS_DEFAULT` when that is 14 as well; a dict is padded to
        this width.\n
    Returns
    -------
    dict
        ``{"kind": "periods", "n_shells": int, "periods": tuple[int, ...]}``.\n
    Examples
    --------
    >>> schedule_from_periods([0, 0, 9, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3])
    {'kind': 'periods', 'n_shells': 14, 'periods': (0, 0, 9, ...)}
    """
    if isinstance(periods, dict):
        per = {int(k): int(v) for k, v in periods.items()}
        width = int(n_shells) if n_shells is not None else N_SHELLS_DEFAULT
    else:
        seq = [int(v) for v in periods]
        per = {i: v for i, v in enumerate(seq)}
        width = int(n_shells) if n_shells is not None else max(len(seq), 1)
    if width < 1:
        raise ValueError(f"qlat_ref: n_shells must be >= 1, got {n_shells!r}")
    bad = sorted(s for s in per if s < 0 or s >= width)
    if bad:
        raise ValueError(
            f"periods name shells {bad}, outside the schedule's [0, {width})"
        )
    return {
        "kind": "periods",
        "n_shells": width,
        "periods": tuple(per.get(s, 0) for s in range(width)),
    }

def schedule_from_steps(steps, n_shells=None):
    """Build the compact schedule from explicit per-shell refresh step lists.\n
    Use this when the schedule is **not** a fixed-period comb: a shell refreshes
    exactly on the MD steps listed for it.  This is how the "banked" per-event
    rounding of ``t_k`` is represented, and how any hand-picked sequence is --
    still compact (one short list per shell, ~386 entries for the campaign
    alternative) and still no ``n_step``-length matrix.\n
    Parameters
    ----------
    steps : sequence of sequences of int or dict
        ``steps[s]`` lists the MD steps at which shell ``s`` refreshes.  An
        explicit list is honoured **exactly**, step ``0`` included (step ``0`` is
        a live step: the refresh after MD step 0 runs), and duplicates are
        removed so the spec is canonical and its hash is stable.  Negative steps
        are rejected by :func:`validate_schedule`.
    n_shells : int, optional
        Number of shells; defaults to ``len(steps)``.\n
    Returns
    -------
    dict
        ``{"kind": "steps", "n_shells": int, "steps": tuple[tuple[int, ...], ...]}``
        with each inner tuple sorted ascending.
    """
    if isinstance(steps, dict):
        src = {int(k): v for k, v in steps.items()}
        width = int(n_shells) if n_shells is not None else N_SHELLS_DEFAULT
    else:
        seq = list(steps)
        src = {i: v for i, v in enumerate(seq)}
        width = int(n_shells) if n_shells is not None else max(len(seq), 1)
    if width < 1:
        raise ValueError(f"qlat_ref: n_shells must be >= 1, got {n_shells!r}")
    bad = sorted(s for s in src if s < 0 or s >= width)
    if bad:
        raise ValueError(
            f"steps name shells {bad}, outside the schedule's [0, {width})"
        )
    out = []
    for s in range(width):
        vals = sorted({int(t) for t in src.get(s, ()) if int(t) >= 0})
        out.append(tuple(vals))
    return {"kind": "steps", "n_shells": width, "steps": tuple(out)}

def schedule_from_tk(*, n_shells=None, rounding="nearest", n_step=None):
    """Build the campaign schedule from the measured ``t_k`` vector.\n
    ``t_k`` is the first ``+ -> -`` zero crossing of the ensemble-mean
    **force** shell autocorrelation ``C(tau)`` of the ``c = 0`` ensemble.  The
    earlier default used the corresponding **momentum** crossing and is
    superseded; the force curves cross earlier, so the current periods are much
    shorter (and 1.43x the refresh operations of the old comb).\n
    ``rounding="nearest"`` is the approved schedule: each shell's crossing is
    rounded **once** to a fixed integer period (:data:`TK_MD_DEFAULT` ->
    :data:`TK_PERIODS_DEFAULT`).  It is a :func:`schedule_from_periods` spec.
    Every shell in :data:`SHELLS_FROZEN` (shells ``0`` and ``1``: neither has a
    resolved crossing inside the measurement window) is an exception: it gets
    period ``0`` and is **never** refreshed, exactly like the ``k = 0`` mode,
    which has no shell at all.\n
    ``rounding="banked"`` is the rejected alternative that rounds **per event**,
    ``t_n = floor(n * t_k / dt + 0.5)``.  It has no fixed period, so it is
    represented as :func:`schedule_from_steps` -- still compact (386 integers
    on ``n_step = 128``), never a matrix.  It changes every non-frozen shell, so
    it is a genuinely different schedule, which is why it is a comparison arm
    and not the default.  The frozen shells of :data:`SHELLS_FROZEN` get an
    empty step list here too, so both roundings agree that shells ``0`` and
    ``1`` are never refreshed.\n
    ``n_step`` is **required** for the banked rounding: a step list carries no
    length of its own and the per-event train is unbounded, so it has to be
    truncated at the trajectory length.  The fixed-period comb needs no such
    truncation (a period is a rule, not a list), so ``n_step`` is ignored there.
    """
    n_shells = N_SHELLS_DEFAULT if n_shells is None else int(n_shells)
    if rounding == "nearest":
        schedule = schedule_from_periods(TK_PERIODS_DEFAULT, n_shells)
        # The frozen-shell rule is a hard invariant of the campaign schedule, so
        # assert it here rather than trusting the constant to stay in step.
        bad = [s for s in SHELLS_FROZEN if s < n_shells and schedule["periods"][s] > 0]
        if bad:
            raise ValueError(
                f"frozen shells {bad} must have period 0 in the campaign"
                " schedule, got"
                f" {[schedule['periods'][s] for s in bad]}"
            )
        return schedule
    if rounding != "banked":
        raise ValueError(
            f"qlat_ref: rounding must be 'nearest' or 'banked', got {rounding!r}"
        )
    if n_step is None:
        raise ValueError(
            "schedule_from_tk(rounding='banked') needs n_step: the per-event "
            "rounding has no fixed period, so its step lists must be truncated "
            "at the trajectory length"
        )
    return _schedule_from_tk_banked(n_shells=n_shells, n_step=n_step)

def _schedule_from_tk_banked(*, n_shells=None, n_step=None):
    """The per-event ("banked") rounding as a compact step-list schedule.\n
    Kept as a private helper so :func:`schedule_from_tk` has one public shape;
    the truncation length is ``n_step`` when given (a step list never has a
    length of its own, so this is what makes the spec match a trajectory).
    """
    n_shells = N_SHELLS_DEFAULT if n_shells is None else int(n_shells)
    if n_shells != len(TK_MD_DEFAULT):
        raise ValueError(
            "banked rounding needs the full t_k vector; n_shells must be "
            f"{len(TK_MD_DEFAULT)}, got {n_shells}"
        )
    limit = int(n_step)
    if limit < 1:
        raise ValueError(f"qlat_ref: n_step must be >= 1, got {n_step!r}")
    per_shell = []
    for s, tk in enumerate(TK_MD_DEFAULT):
        if s in SHELLS_FROZEN:
            # Frozen shells get an empty step list -- honoured exactly, and the
            # reason the spec stays uniform in shape across both roundings.
            per_shell.append(())
            continue
        steps = []
        n = 1
        while True:
            t = int(math.floor(n * tk / TK_DT + 0.5))
            if t >= limit:
                break
            steps.append(t)
            n += 1
        per_shell.append(tuple(steps))
    schedule = schedule_from_steps(per_shell, n_shells)
    bad = [s for s in SHELLS_FROZEN if s < n_shells and schedule["steps"][s]]
    if bad:
        raise ValueError(
            f"frozen shells {bad} must have no firing steps in the banked"
            " schedule, got"
            f" {[schedule['steps'][s] for s in bad]}"
        )
    return schedule

def validate_schedule(schedule, n_shells=None):
    """Validate a compact schedule spec and return a canonical copy.\n
    Accepts the dicts produced by :func:`schedule_from_periods` /
    :func:`schedule_from_steps` / :func:`schedule_from_tk`; raises ``ValueError``
    on an unknown ``kind``, a malformed field or a wrong shell count.  A schedule
    is validated, never silently repaired -- a repaired schedule is a different
    algorithm.  Note what is *not* checked: there is no ``n_step`` axis to
    validate, because the schedule has no step axis; the trajectory length
    enters only through the step index that :func:`c_field_from_schedule` is
    given.
    """
    if not isinstance(schedule, dict):
        raise ValueError(
            f"qlat_ref: schedule must be a dict (from schedule_from_periods/steps/tk), got"
            f" {type(schedule).__name__}"
        )
    kind = schedule.get("kind")
    if kind not in ("periods", "steps"):
        raise ValueError(
            f"qlat_ref: schedule['kind'] must be 'periods' or 'steps', got {kind!r}"
        )
    width = schedule.get("n_shells", N_SHELLS_DEFAULT)
    try:
        width = int(width)
    except (TypeError, ValueError):
        raise ValueError(
            f"qlat_ref: schedule['n_shells'] must be an int, got {width!r}"
        )
    if width < 1:
        raise ValueError(f"qlat_ref: schedule['n_shells'] must be >= 1, got {width}")
    if n_shells is not None and width != int(n_shells):
        raise ValueError(f"schedule has {width} shells but n_shells={int(n_shells)}")
    if kind == "periods":
        per = tuple(int(v) for v in schedule.get("periods", ()))
        if len(per) != width:
            raise ValueError(
                f"schedule['periods'] has {len(per)} entries but n_shells={width}"
            )
        return {"kind": "periods", "n_shells": width, "periods": per}
    raw = schedule.get("steps", ())
    lists = tuple(tuple(int(t) for t in (vals or ())) for vals in raw)
    if len(lists) != width:
        raise ValueError(
            f"schedule['steps'] has {len(lists)} entries but n_shells={width}"
        )
    for s, vals in enumerate(lists):
        if any(t < 0 for t in vals):
            raise ValueError(f"schedule['steps'][{s}] has a negative MD step")
        if list(vals) != sorted(set(vals)):
            raise ValueError(f"schedule['steps'][{s}] must be sorted and unique")
    return {"kind": "steps", "n_shells": width, "steps": lists}

def schedule_sha256(schedule):
    """Return a stable sha256 of a compact schedule spec.\n
    The digest is over the canonical **specification** (not an expanded table),
    so it is small, order-independent and build-independent: two runs with the
    same schedule agree, and a run with a different schedule cannot collide by
    accident.  It is the reproducibility handle recorded in provenance.
    """
    spec = validate_schedule(schedule)
    if spec["kind"] == "periods":
        payload = f"periods:{spec['n_shells']}:" + ",".join(
            str(v) for v in spec["periods"]
        )
    else:
        payload = f"steps:{spec['n_shells']}:" + ";".join(
            ",".join(str(t) for t in vals) for vals in spec["steps"]
        )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()

def schedule_n_step_hint(schedule):
    """Return the longest MD step the schedule fires at (a lower bound on length).\n
    A compact schedule has no step axis, so this is the one piece of ``n_step``
    information it carries implicitly: a trajectory shorter than ``hint + 1``
    would silently drop the last events.  The driver compares it with ``n_step``
    and refuses to run a schedule whose events fall outside the trajectory.
    """
    spec = validate_schedule(schedule)
    if spec["kind"] == "periods":
        best = 0
        for period in spec["periods"]:
            if period > 0:
                best = max(best, period)
        return best
    return max((vals[-1] for vals in spec["steps"] if vals), default=0)

def schedule_fire_steps(schedule, n_step):
    """Return, per shell, the MD steps at which it refreshes inside ``n_step``.\n
    This is where the compact spec becomes explicit, and it is on purpose a
    *computed* list rather than stored state: nothing of length ``n_step`` is
    cached, and the answer is a pure function of the spec and the trajectory
    length.  Steps are ``1 <= t < n_step`` (column ``0`` is a live column the
    campaign schedules never use).
    """
    spec = validate_schedule(schedule)
    n_step = int(n_step)
    if n_step < 1:
        raise ValueError(f"qlat_ref: n_step must be >= 1, got {n_step}")
    out = []
    if spec["kind"] == "periods":
        for period in spec["periods"]:
            if period <= 0:
                out.append(())
                continue
            vals = list(range(period, n_step, period))
            out.append(tuple(vals))
    else:
        for vals in spec["steps"]:
            out.append(tuple(t for t in vals if t < n_step))
    return tuple(out)

def schedule_step_weights(schedule, step, n_shells=None):
    """Return the per-shell weight of one MD step, recomputed from the spec.\n
    ``weights[s]`` is ``1.0`` when shell ``s`` refreshes at this step and ``0.0``
    otherwise.  This is the function the MD loop calls once per step, and it
    touches only the compact spec (a period modulo, or a membership test in a
    short list): no table of ``n_step`` columns exists anywhere.
    """
    spec = validate_schedule(schedule, n_shells=n_shells)
    step = int(step)
    if step < 0:
        raise ValueError(f"qlat_ref: step must be >= 0, got {step}")
    if spec["kind"] == "periods":
        if step == 0:
            return np.zeros(spec["n_shells"], dtype=np.float64)
        return np.array(
            [
                1.0 if (period > 0 and step % period == 0) else 0.0
                for period in spec["periods"]
            ],
            dtype=np.float64,
        )
    return np.array(
        [1.0 if step in vals else 0.0 for vals in spec["steps"]], dtype=np.float64
    )

def c_field_from_schedule(schedule, geo, step, n_shells=None):
    """Regenerate the per-mode ``c(k)`` field of step ``step`` from the spec.\n
    This is the one place a schedule becomes a refresh weight, and it is called
    **inside** the MD loop: the per-shell weights are recomputed from the compact
    spec (:func:`schedule_step_weights`) and expanded through the campaign's
    ``|k|`` shell partition (:func:`get_shell_mask`) every time, so no
    ``n_step``-length row is stored or cached.\n
    The returned array is shaped like the lattice, so it always **has** a
    ``k = 0`` entry: the shell mask covers the 131071 non-zero modes and the
    remaining entry is written ``0.0`` for every non-uniform step, because the
    ``|k|`` partition has no shell for it.  ``k = 0`` is a dynamical momentum
    mode all the same; ``c = 0`` only means we choose not to refresh it.  A
    **uniform** step instead fills the whole lattice, including ``k = 0``, so a
    constant schedule reproduces a constant ``c_field`` exactly (both then take
    the kernel's real-space fast path).\n
    Parameters
    ----------
    schedule : dict
        A compact schedule from :func:`schedule_from_periods` /
        :func:`schedule_from_steps` / :func:`schedule_from_tk`, or the bare
        sequence of periods taken from it.
    geo : Geometry
        The lattice the field is built on (it defines the shell mask).
    step : int
        MD step index, ``>= 0``.  Step ``t`` is applied after MD step ``t``
        completes, i.e. at MD time ``(t + 1) * dt``; every step index is live.
    n_shells : int, optional
        Cross-check for the schedule's own shell count.\n
    Returns
    -------
    numpy.ndarray
        ``float64``, C-contiguous, shaped like the lattice, in ``[0, 1]`` and
        exactly even under ``k -> -k``.  A step with no event at all comes back
        as an all-zero field, which the refresh kernel short-circuits to its
        strict no-op (no RNG draw, bit-identical momentum).
    """
    spec = validate_schedule(schedule, n_shells=n_shells)
    geo = _require_geometry(geo)
    weights = schedule_step_weights(spec, step)
    shape = tuple(int(x) for x in geo.total_site)
    if float(weights.min()) == float(weights.max()):
        c = np.full(shape, float(weights[0]), dtype=np.float64)
    else:
        shell, _counts = _get_shell_mask_cached(geo, spec["n_shells"])
        c = np.zeros(shape, dtype=np.float64)
        keep = shell >= 0
        c[keep] = weights[shell[keep]]
    return np.ascontiguousarray(regularize_c_field(c), dtype=np.float64)

def get_schedule_summary(schedule, geo=None, *, n_step=None, tk_source=None):
    """Return the provenance / cost-model dict of a compact schedule.\n
    Every field is JSON-serializable and every one is derived from the **spec**
    (plus, optionally, a lattice and a trajectory length) rather than from a
    stored matrix: the record says what schedule was run, not a copy of it.\n
    Always: ``schedule_present``, ``schedule_kind``, ``schedule_n_shells``,
    ``schedule_sha256``, ``schedule_shell_definition``, ``schedule_periods`` (or
    ``schedule_steps``), ``schedule_frozen_shells`` (the shells with an infinite
    refresh interval, i.e. never refreshed -- shell ``0`` by default) and
    ``schedule_max_step_hint``.  Given ``n_step``: the
    firing steps, ``n_refresh_ops``, ``n_steps_with_refresh``,
    ``first_refresh_step``, ``last_refresh_step``, ``max_shells_per_step`` and
    ``n_modes_refreshed_per_step``.  Given ``geo`` too: the per-shell mode counts
    and ``frac_mode_steps_refreshed``.
    """
    spec = validate_schedule(schedule)
    out = {
        "schedule_present": True,
        "schedule_kind": spec["kind"],
        "schedule_n_shells": spec["n_shells"],
        "schedule_sha256": schedule_sha256(spec),
        "schedule_shell_definition": SHELL_DEFINITION,
        "schedule_max_step_hint": schedule_n_step_hint(spec),
    }
    if spec["kind"] == "periods":
        out["schedule_periods"] = [int(v) for v in spec["periods"]]
        # Record WHICH shells are frozen, so a reader does not have to infer it
        # from a zero: "interval infinity" is a decision, not a missing value.
        out["schedule_frozen_shells"] = [
            s for s, period in enumerate(spec["periods"]) if period <= 0
        ]
    else:
        out["schedule_steps"] = [[int(t) for t in vals] for vals in spec["steps"]]
        out["schedule_frozen_shells"] = [
            s for s, vals in enumerate(spec["steps"]) if not vals
        ]
    if tk_source is not None:
        out["t_k_source"] = tk_source
    if n_step is not None:
        fire = schedule_fire_steps(spec, n_step)
        n_step = int(n_step)
        per_step = np.zeros(n_step, dtype=np.int64)
        for vals in fire:
            for t in vals:
                per_step[t] += 1
        active = np.nonzero(per_step > 0)[0]
        out.update(
            {
                "schedule_n_step": n_step,
                "schedule_fire_steps": [[int(t) for t in vals] for vals in fire],
                "n_refresh_ops": int(per_step.sum()),
                "n_steps_with_refresh": int(active.size),
                "first_refresh_step": int(active[0]) if active.size else None,
                "last_refresh_step": int(active[-1]) if active.size else None,
                "max_shells_per_step": int(per_step.max()) if active.size else 0,
                "n_modes_refreshed_per_step": [int(x) for x in per_step],
            }
        )
        if geo is not None:
            _shell, counts = _get_shell_mask_cached(
                _require_geometry(geo), spec["n_shells"]
            )
            n_modes = int(np.prod(tuple(int(x) for x in geo.total_site)))
            out["schedule_n_modes_per_shell"] = [int(x) for x in counts]
            out["n_modes_total"] = n_modes
            refreshed = 0.0
            for s, vals in enumerate(fire):
                refreshed += float(counts[s]) * len(vals)
            out["frac_mode_steps_refreshed"] = refreshed / float(n_modes * n_step)
    return out

#: ``t_k`` in **MD time** for shells ``0``-``13``: the first ``+ -> -`` crossing
#: of the ensemble-mean **force** shell autocorrelation ``C(tau)`` in the
#: 11-trajectory ``c = 0`` ensemble (``16^3 x 32``, ``beta = 6.0``), measured
#: with the ``t = 0`` global-ratio estimator, interpolated on the ``dt = 0.125``
#: lag grid and rounded to a fixed integer period by :func:`schedule_from_tk`.
#: Shells ``0`` and ``1`` have no resolved crossing inside the 64-step (8 MD)
#: measurement window and are stored as ``math.inf``; they are frozen by
#: :data:`SHELLS_FROZEN`, so the infinite entry is never rounded or used.
TK_MD_DEFAULT = (
    math.inf,
    math.inf,
    1.0669070533559113,
    0.7163907022785191,
    0.6318480245841991,
    0.5762154071567409,
    0.5292262265444082,
    0.49045600024275904,
    0.4621449254779272,
    0.4343021920530961,
    0.41095599879381145,
    0.3889912317326074,
    0.3698529323047929,
    0.35260691655847615,
)

#: Shells ``0`` and ``1`` are **frozen**: their refresh intervals are infinity,
#: so they are never refreshed (period ``0``, no firing steps).  Their modes are
#: perfectly **dynamical** fluctuations -- real momentum modes that evolve under
#: HMC like every other mode -- and freezing the shells says only that we CHOOSE
#: not to refresh them (``c = 0`` is the strict no-op, so they keep their
#: momentum bit for bit).  The reason is statistical, not dynamical: shell ``0``
#: has only 2 modes, and neither shell resolves a ``+ -> -`` crossing inside the
#: 64-step (8 MD) window (shell ``0`` stays positive with minimum ``+0.604568``
#: at ``tau = 63`` steps; shell ``1`` is ``+0.203183`` at ``tau = 64``), so a
#: period for them is not measured by the data.  This is a deliberate,
#: user-approved rule, not a rounding accident -- the same *choice* made for the
#: ``k = 0`` mode.  A completeness variant with shell ``1`` at the first possible
#: firing (period 65) is recorded next to the source artifact and is not the
#: default.
SHELLS_FROZEN = (0, 1)

#: The approved integer periods, ``(0, 0, 9, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3,
#: 3)``: :data:`TK_MD_DEFAULT` rounded once per shell to the nearest number of
#: MD steps, except that every shell in :data:`SHELLS_FROZEN` gets period ``0``
#: (never refreshed).  This is the campaign comb.
TK_PERIODS_DEFAULT = tuple(
    0 if s in SHELLS_FROZEN else int(math.floor(v / 0.125 + 0.5))
    for s, v in enumerate(TK_MD_DEFAULT)
)

#: MD step of the campaign trajectory (``md_time = 16``, ``n_step = 128``).
TK_DT = 0.125

#: Where :data:`TK_MD_DEFAULT` comes from; recorded verbatim in provenance.
TK_SOURCE = (
    "tmp/hmc-test/results/t8-t3/refresh-intervals-from-force-zero/"
    "periods.json + table.md + notes.md; c=0 ensemble, 11 trajectories;"
    " force; first +->- zero crossing; t=0 global-ratio estimator;"
    " linear interpolant on the dt=0.125 grid; nearest MD step;"
    " data: results/t8-t3/ensemble/curves_avg_t0.json /arms/c=0/curves/force"
)

### -------------------------------------------------------------------

def _get_components(gm):
    """
    Decompose a momentum into its eight real components (helper).\n
    Return ``phi`` of shape ``(8, 4, Lx, Ly, Lz, Lt)`` -- (component, direction,
    mode) -- from
        ``phi_a = -2i Tr(P_mu(x) T_a)``,\n
    real because ``P`` is anti-Hermitian and ``T_a`` Hermitian.  Works on the
    ``(4, Lx, Ly, Lz, Lt, NC, NC)`` array of
    :func:`qlat_ref.field.get_array_from_field`, whose site axes are already
    qlat's x0-fastest order, so no transpose is needed.
    """
    arr = _get_lattice(gm)
    # (4, S..., 3, 3) x (8, 3, 3) -> (8, 4, S...)
    tr = np.einsum("m...ij,aji->am...", arr, _T_A, optimize=True)
    phi = -2.0j * tr
    #
    if phi.size:
        residue = float(np.max(np.abs(phi.imag)))
        scale = float(np.max(np.abs(phi.real)))
        assert residue <= _EPS_EVEN * max(1.0, scale), (
            f"qlat_ref: the momentum is not anti-Hermitian (imaginary residue"
            f" {residue:.3e} against scale {scale:.3e})"
        )
    #
    return np.ascontiguousarray(phi.real)

def _set_components(gm, phi):
    """
    Rebuild a momentum from its eight real components, in place (helper).\n
    Inverse of :func:`_get_components`: writes
    ``P_mu(x) = i sum_a phi_a T_a``, which is anti-Hermitian and traceless by
    construction, so the reconstruction imposes both conditions exactly.
    """
    arr = 1.0j * np.einsum(
        "am...,aij->m...ij", phi.astype(np.complex128), _T_A, optimize=True
    )
    _set_lattice(gm, arr)

### -------------------------------------------------------------------

def partial_refresh_momentum_mode(gm, rng, c_field):
    """
    Apply the mode-dependent partial momentum refresh, in place on ``gm``
    (qlat's ``partial_refresh_momentum_mode``).\n
    Per Fourier mode ``k``, direction ``mu`` and component ``a``,
        ``P_k <- sqrt(1 - c(k)^2) * P_k + c(k) * xi_k``,\n
    where ``xi`` is a Gaussian momentum of the same ensemble drawn from
    ``rng`` via :meth:`qlat_ref.field.GaugeMomentum.set_rand`.  ``c`` is the
    fresh-NOISE weight: ``c(k) = 0`` freezes the mode (no refresh at all) and
    ``c(k) = 1`` fully resamples it; the retained autocorrelation is
    ``sqrt(1 - c^2)``.  Because both terms carry the same per-mode variance the
    Gaussian momentum ensemble is invariant *mode by mode*, so the map is
    stationary and the decorrelation rate is the only thing ``c`` changes.\n
    The physical regime this generalises is the uniform (Ornstein-Uhlenbeck)
    refresh ``P <- sqrt(1 - c^2) P + c xi`` applied in real space; a constant
    ``c(k)`` reproduces it exactly.\n
    Parameters
    ----------
    gm : GaugeMomentum
        The momentum, refreshed **in place**.
    rng : RngState
        The stream for the fresh noise.  Drawn exactly once, and only when the
        refresh actually happens: with ``c`` identically zero **no draw is
        taken** and ``gm`` is left bit-identical, so a frozen mode costs
        nothing and does not disturb the stream.
    c_field : array_like
        Real 4-D ``float64`` array shaped like ``total_site``, in qlat's
        ``(Lx, Ly, Lz, Lt)`` axis order.  It must already satisfy
        ``0 <= c <= 1`` and ``c(-k) = c(k)``; violations raise ``ValueError``
        rather than being repaired -- run :func:`regularize_c_field` first.\n
    Returns
    -------
    (applied, dK, info)
        ``applied`` is whether a refresh happened (``False`` only for the
        frozen field); ``dK`` is ``K(after) - K(before)`` with
        ``K = gm_hamilton_node(gm)``, the kinetic-energy change the driver must
        **exclude** from the Metropolis test; ``info`` is a diagnostics
        dictionary with ``c_min``, ``c_max``, ``c_mean``, ``n_modes``,
        ``n_modes_refreshed``, ``n_modes_frozen``, ``is_even``,
        ``max_asymmetry``, ``n_site``, ``no_op`` and ``path``.\n
    Two code paths, mathematically identical.  For a **constant** ``c`` the
    mixing commutes with the (linear, orthonormal) Fourier transform, so
    applying it directly in real space gives exactly the same result and avoids
    the transform entirely; ``info["path"]`` records which route was taken
    (``"real-space (uniform c)"`` or ``"fourier (mode-dependent c)"``).  Every
    other field is mixed mode by mode in Fourier space.\n
    The transform uses ``norm="ortho"`` (unitary, ``1/sqrt(N)`` each way), the
    only convention under which multiplying per mode by ``sqrt(1 - c^2)`` and
    ``c`` is variance-preserving; with any other normalisation the noise and the
    momentum would carry different factors and the invariance would break.\n
    .. note:: Single process.  The transform is global over the lattice, so this
       requires the whole lattice on one node; qlat uses a distributed FFT.
    """
    geo = gm.geo
    total_site = _get_total_site(geo)
    c = np.asarray(c_field)
    if np.iscomplexobj(c):
        if np.max(np.abs(c.imag)) > 0.0:
            raise ValueError("qlat_ref: c_field must be real")
        #
        c = c.real
    #
    c = np.ascontiguousarray(c, dtype=np.float64)
    if c.size != int(np.prod(total_site)):
        raise ValueError(
            f"qlat_ref: c_field has {c.size} entries but the lattice has"
            f" {int(np.prod(total_site))}; it must be shaped (Lx, Ly, Lz, Lt)"
            f" = {total_site}"
        )
    #
    c = c.reshape(total_site)
    if not np.all(np.isfinite(c)):
        raise ValueError(
            "qlat_ref: c_field has non-finite entries; run regularize_c_field"
            " on it (with allow_nan='zero' if discarding them is intended)"
        )
    #
    if float(c.min()) < 0.0 or float(c.max()) > 1.0:
        raise ValueError(
            f"qlat_ref: c_field must satisfy 0 <= c <= 1 (got"
            f" [{float(c.min())}, {float(c.max())}]); run regularize_c_field on it"
        )
    #
    c_even = _get_central_inversion_partner(c)
    max_asymmetry = float(np.max(np.abs(c - c_even))) if c.size else 0.0
    if max_asymmetry > _EPS_EVEN:
        raise ValueError(
            f"qlat_ref: c_field is not even under k -> -k (max asymmetry"
            f" {max_asymmetry:.3e}); run regularize_c_field on it, which"
            " averages with c[(-n) % L]"
        )
    #
    n_modes = int(c.size)
    info = {
        "c_min": float(c.min()) if c.size else 0.0,
        "c_max": float(c.max()) if c.size else 0.0,
        "c_mean": float(c.mean()) if c.size else 0.0,
        "n_modes": n_modes,
        # Under the noise-weight convention a mode is "refreshed" iff it
        # receives fresh noise, i.e. iff c(k) > 0; c(k) == 0 freezes it.
        "n_modes_refreshed": int(np.count_nonzero(c > 0.0)),
        "n_modes_frozen": int(np.count_nonzero(c <= 0.0)),
        # qlat's key, computed the same way: the uniform fast path is taken iff
        # every mode carries the same coefficient.
        "is_uniform": bool(float(c.min()) == float(c.max())),
        "is_even": True,
        "max_asymmetry": max_asymmetry,
        "n_site": int(np.prod(total_site)),
    }
    if float(c.max()) <= 0.0:
        # Strict no-op: no fresh noise anywhere, so do not consume a draw and
        # leave the momentum bit-identical.  ``info["path"]`` names the route,
        # exactly as qlat does, so a caller can log one value unconditionally.
        info["no_op"] = True
        info["path"] = "no-op (c == 0)"
        return False, 0.0, info
    #
    info["no_op"] = False
    k_before = float(gm_hamilton_node(gm))
    if float(c.min()) == float(c.max()):
        c_uniform = float(c.min())
        info["path"] = "real-space (uniform c)"
        keep = math.sqrt(max(0.0, 1.0 - c_uniform * c_uniform))
        xi = GaugeMomentum(geo)
        xi.set_rand(rng, 1.0)
        _set_lattice(gm, keep * _get_lattice(gm) + c_uniform * _get_lattice(xi))
    else:
        info["path"] = "fourier (mode-dependent c)"
        keep = np.sqrt(np.maximum(0.0, 1.0 - c * c))
        phi = _get_components(gm)
        xi = GaugeMomentum(geo)
        xi.set_rand(rng, 1.0)
        xi_phi = _get_components(xi)
        # The last four axes of (8, 4, Lx, Ly, Lz, Lt) are the lattice axes.
        phi_k = np.fft.fftn(phi, axes=(-4, -3, -2, -1), norm="ortho")
        xi_k = np.fft.fftn(xi_phi, axes=(-4, -3, -2, -1), norm="ortho")
        mixed_k = keep * phi_k + c * xi_k
        phi_new = np.fft.ifftn(mixed_k, axes=(-4, -3, -2, -1), norm="ortho")
        _set_components(gm, np.ascontiguousarray(phi_new.real))
    #
    k_after = float(gm_hamilton_node(gm))
    return True, k_after - k_before, info

### -------------------------------------------------------------------

def _get_fix_stats(fix_records):
    """Summarize the per-step gauge-fixing records into ``info_out`` keys (helper)."""
    if not fix_records:
        return {
            "n_fix": 0,
            "fix_n_iter_total": 0,
            "fix_n_iter_max": 0,
            "fix_n_converged": 0,
            "fix_divergence_max": 0.0,
        }
    #
    n_iter_list = [int(rec["n_iter"]) for rec in fix_records]
    divergence_list = [float(rec["divergence"]) for rec in fix_records]
    n_converged = sum(1 for rec in fix_records if rec["converged"])
    return {
        "n_fix": len(fix_records),
        "fix_n_iter_total": int(sum(n_iter_list)),
        "fix_n_iter_max": int(max(n_iter_list)),
        "fix_n_converged": int(n_converged),
        "fix_divergence_max": float(max(divergence_list)),
    }

def run_hmc_cgfhmc_pure_gauge(
    gf,
    ga,
    traj,
    rs,
    *,
    c_field=None,
    c_schedule=None,
    is_reverse_test=False,
    n_step=6,
    md_time=1.0,
    is_always_accept=False,
    gauge_fix_max_iter=25,
    gauge_fix_eps=1.0e-10,
    gauge_fix_alpha=0.1,
    gauge_fix_check_every=25,
    info_out=None,
):
    """
    Run one Canonical Gauge-Fixed HMC trajectory (qlat's
    ``run_hmc_cgfhmc_pure_gauge``).\n
    Identical to :func:`qlat_ref.hmc_utils.run_hmc_pure_gauge` except that every
    MD step is followed by a Landau gauge-fixing projection of **both** ``gf``
    and ``gm`` and by a mode-dependent partial momentum refresh.  Draw a Gaussian
    momentum, run the force-gradient MD evolution with those two insertions, and
    apply the Metropolis step on ``delta_h_accept = delta_h - dK_sum``.  Return
    ``(flag, delta_h)``.  On accept ``gf`` is updated **in place** (qlat's
    convention ``gf @= gf0``); the trial field is an internal copy, so a
    rejected trajectory leaves ``gf`` bit-unchanged.  Take ``gf.copy()``
    **before** the call when the pre-trajectory configuration is needed.\n
    The argument order and defaults are those of
    :func:`qlat_ref.hmc_utils.run_hmc_pure_gauge` -- positional
    ``(gf, ga, traj, rs)``, then the keyword-only ``is_reverse_test``,
    ``n_step``, ``md_time`` and ``is_always_accept`` -- with the CGFHMC-specific
    keyword-only parameters after them, so the two drivers are interchangeable.\n
    Parameters
    ----------
    gf : GaugeField
        Input/output gauge field, mutated in place on accept.
    ga : GaugeAction
        The gauge action (``beta``, ``c1``).
    traj : int
        Trajectory number; the driver splits the RNG with ``str(traj)``.
    rs : RngState
        Driver-level seed on top of which the trajectory and consumer splits
        are taken.
    c_field : array_like, optional
        The mode-dependent fresh-noise weight, real 4-D shaped like
        ``total_site`` in ``(Lx, Ly, Lz, Lt)`` order, with ``0 <= c <= 1`` and
        ``c(-k) = c(k)``, applied unchanged on **every** MD step.  Build it with
        :func:`generate_c_field` (or :func:`regularize_c_field` around a
        tabulated array).  Exactly one of ``c_field`` / ``c_schedule`` must be
        given; the historical call style ``c_field=...`` is unchanged, and
        ``c_schedule=None`` is that path exactly.
    c_schedule : dict, optional
        A **compact** step-dependent schedule, the sibling of ``c_field``.  It
        is a specification, not a stored table: at each step the per-shell
        weights are regenerated from it by :func:`schedule_step_weights` and
        expanded through the analysis shell mask by
        :func:`c_field_from_schedule`; the refresh kernel, the RNG labels and the
        Metropolis accounting are unchanged.  A step with all-zero weights is
        the strict no-op (no RNG draw, bit-identical momentum); a step with
        all-equal weights takes the real-space fast path.  Build it with
        :func:`schedule_from_periods`, :func:`schedule_from_steps` or
        :func:`schedule_from_tk`.  There is no ``n_step`` axis to match, so a
        schedule cannot be silently mis-aligned with the trajectory; only one
        whose events all fall beyond ``n_step`` is refused.  See the module
        docstring for the exactness caveat that applies to any mode-dependent
        schedule.
    is_reverse_test : bool
        **Not supported.**  The gauge-fixing projection discards the phase-space
        information a reverse test relies on, so a CGFHMC trajectory is not
        time reversible; passing ``True`` raises ``NotImplementedError``.  The
        keyword is kept so the signature matches ``run_hmc_pure_gauge``.
    n_step : int
        Number of MD steps per trajectory (qlat's default ``6``).
    md_time : float
        Total MD time (qlat's default ``1.0``); negative reverses the
        evolution.
    is_always_accept : bool
        Update ``gf`` even when the Metropolis test rejects.
    gauge_fix_max_iter : int
        Cap on the gauge-fixing sweeps **per MD step**.  Much smaller than the
        ``fix_landau_gauge`` default, because the field is re-fixed every step
        and starts already near Landau gauge; the first step of a cold chain is
        the expensive one.
    gauge_fix_eps : float
        Gauge-fixing convergence threshold on the RMS divergence.
    gauge_fix_alpha : float
        Gauge-fixing step size.
    gauge_fix_check_every : int
        Cadence of the checked gauge-fixing sweeps, passed to
        :func:`qlat_ref.gauge_fixing.fix_landau_gauge` (whose own default is
        ``10``).  It defaults to **25**, i.e. to ``gauge_fix_max_iter``, so a
        run of at most 25 sweeps performs only its final check: one global
        reduction per MD step instead of one per sweep, with a bit-identical
        fixed field because the gauge updates are never skipped.
    info_out : dict, optional
        Filled in place with the diagnostics of the trajectory when given:
        ``dK_sum``, ``n_refresh_applied``, ``n_step``, ``n_fix``,
        ``fix_n_iter_total``, ``fix_n_iter_max``, ``fix_n_converged``,
        ``fix_divergence_max``, ``delta_h_raw`` and ``delta_h_accept``.\n
    Returns
    -------
    (flag, delta_h)
        ``flag`` is whether the Metropolis test accepted; ``delta_h`` is the
        **raw** energy violation of the trajectory
        (``gm_hamilton_node(gm) + gf_hamilton_node(gf, ga)`` at the end minus
        at the start), always the trajectory's own even when
        ``is_always_accept`` forces the update.  It is *not* the
        ``delta_h - dK_sum`` the Metropolis test used.\n
    .. note:: The RNG tree is qlat's, with one extra consumer:
       ``rs.split(str(traj))`` splits into ``"set_rand_gauge_momentum"`` for the
       momentum, ``"partial_refresh_momentum_base"`` for the refresh (which is
       itself split per MD step by ``f"partial_refresh_momentum.{i}"``) and
       ``"metropolis_accept"`` for the accept draw.  The streams are
       independent on purpose, so a rejected trajectory does not disturb the
       momentum or refresh streams.
    """
    if is_reverse_test:
        # Byte-identical to qlat's message: the wording is part of the parity
        # contract (a live-qlat test compares the two strings), so it carries no
        # ``qlat_ref:`` prefix even though the other errors here do.
        raise NotImplementedError(
            "CGFHMC applies a gauge-fixing projection each MD step and is not "
            "time-reversible; is_reverse_test is not supported"
        )
    #
    if c_schedule is None and c_field is None:
        raise ValueError(
            "qlat_ref: run_hmc_cgfhmc_pure_gauge needs a refresh prescription:"
            " pass c_field=<(Lx,Ly,Lz,Lt) float array> for a step-independent"
            " c(k), or c_schedule=<compact schedule from schedule_from_periods"
            " / schedule_from_steps / schedule_from_tk> for a step-dependent"
            " c(shell, t) (and an all-zero c_field for no refresh at all)"
        )
    #
    if c_schedule is not None and c_field is not None:
        raise ValueError(
            "qlat_ref: c_field and c_schedule are mutually exclusive: the"
            " schedule already supplies the per-step weight (step i regenerates"
            " its own per-mode field), so passing both would silently ignore"
            " one of them"
        )
    #
    if c_schedule is not None:
        c_schedule = validate_schedule(c_schedule)
        _n_step_hint = schedule_n_step_hint(c_schedule)
        if _n_step_hint >= int(n_step):
            raise ValueError(
                f"qlat_ref: the refresh schedule's events reach MD step"
                f" {_n_step_hint}, beyond n_step={int(n_step)}: no refresh would"
                " be applied inside this trajectory"
            )
    #
    rs = rs.split(f"{traj}")
    geo = gf.geo
    gf0 = GaugeField(geo)
    gf0 @= gf
    gm = GaugeMomentum(geo)
    gm.set_rand(rs.split("set_rand_gauge_momentum"), 1.0)
    refresh_rs = rs.split("partial_refresh_momentum_base")
    # With a schedule, c_field_from_schedule() is evaluated per step; otherwise
    # the SAME c(k) array is reused for every step, exactly as before, and its
    # validation (range, evenness) happens in the refresh on the first use.
    c = np.asarray(c_field) if c_schedule is None else None
    energy = gm_hamilton_node(gm) + gf_hamilton_node(gf0, ga)
    dt = md_time / n_step
    lam = 0.5 * (1.0 - 1.0 / math.sqrt(3.0))
    theta = (2.0 - math.sqrt(3.0)) / 48.0
    ttheta = theta * dt * dt * dt
    dk_sum = 0.0
    n_refresh_applied = 0
    fix_records = []
    steps_applied = []
    n_modes_refreshed_per_step = []
    # Each step is the symmetric ``lam, (1-2*lam), lam`` drift sandwich, so the
    # step boundaries fall exactly on multiples of ``dt`` and the fixing below
    # sits at the same phase point (``drift so far = (i+1)*dt``) on every step.
    for i in range(n_step):
        gf_evolve(gf0, gm, lam * dt)
        gm_evolve_fg_pure_gauge(gm, gf0, ga, 4.0 * ttheta / dt, 0.5 * dt)
        gf_evolve(gf0, gm, (1.0 - 2.0 * lam) * dt)
        gm_evolve_fg_pure_gauge(gm, gf0, ga, 4.0 * ttheta / dt, 0.5 * dt)
        gf_evolve(gf0, gm, lam * dt)
        #
        # End of MD step i, after its last sub-update and before the next
        # step's first: project both the links and the momentum onto Landau
        # gauge.  ``fix_landau_gauge`` does not mutate gf0; ``gt * gf0`` is the
        # fixed field and ``gt * gm`` the corresponding same-site rotation.
        gt, fix_info = fix_landau_gauge(
            gf0,
            max_iter=gauge_fix_max_iter,
            eps=gauge_fix_eps,
            alpha=gauge_fix_alpha,
            check_every=gauge_fix_check_every,
        )
        gf0 @= gt * gf0
        gm @= gt * gm
        fix_records.append(fix_info)
        if c_schedule is None:
            c_i = c
        else:
            # REGENERATE the per-mode weight from the compact spec at this step
            # (after the fixing: the schedule does not depend on the
            # configuration, so the order is irrelevant to the result).
            c_i = c_field_from_schedule(c_schedule, geo, i)
        #
        applied, dk_step, _refresh_info = partial_refresh_momentum_mode(
            gm, refresh_rs.split(f"partial_refresh_momentum.{i}"), c_i
        )
        if applied:
            n_refresh_applied += 1
            dk_sum += dk_step
            steps_applied.append(i)
        #
        n_modes_refreshed_per_step.append(
            int(_refresh_info["n_modes_refreshed"]) if applied else 0
        )
    #
    gf0.unitarize()
    delta_h = gm_hamilton_node(gm) + gf_hamilton_node(gf0, ga) - energy
    # The refresh replaces momentum by design, so its kinetic change is not
    # charged to the Metropolis test.
    delta_h_accept = delta_h - dk_sum
    flag, accept_prob = metropolis_accept(
        delta_h_accept, traj, rs.split("metropolis_accept")
    )
    if flag or is_always_accept:
        _displayln_info(f"run_hmc_cgfhmc_pure_gauge: update gf (traj={traj})")
        gf @= gf0
    #
    if info_out is not None:
        info_out.update(
            {
                "dK_sum": float(dk_sum),
                "n_refresh_applied": int(n_refresh_applied),
                "n_step": int(n_step),
                **_get_fix_stats(fix_records),
                "delta_h_raw": float(delta_h),
                "delta_h_accept": float(delta_h_accept),
                "steps_applied": [int(x) for x in steps_applied],
                "n_modes_refreshed_per_step": [
                    int(x) for x in n_modes_refreshed_per_step
                ],
                # ---- the compact schedule: SPEC, not a matrix ----
                "c_schedule_present": c_schedule is not None,
                "c_schedule_kind": (None if c_schedule is None else c_schedule["kind"]),
                "c_schedule_n_shells": (
                    None if c_schedule is None else int(c_schedule["n_shells"])
                ),
                "c_schedule_sha256": (
                    None if c_schedule is None else schedule_sha256(c_schedule)
                ),
                "c_schedule_shell_definition": (
                    None if c_schedule is None else SHELL_DEFINITION
                ),
                "c_schedule_periods": (
                    None
                    if c_schedule is None or c_schedule["kind"] != "periods"
                    else [int(v) for v in c_schedule["periods"]]
                ),
            }
        )
    #
    _displayln_info(
        f"run_hmc_cgfhmc_pure_gauge: traj={traj}"
        f" delta_h={delta_h:.16f} delta_h_accept={delta_h_accept:.16f}"
        f" dK_sum={dk_sum:.16f} n_refresh={n_refresh_applied:d}"
        f" accept_prob={accept_prob * 100.0:.1f}%"
    )
    return flag, delta_h
