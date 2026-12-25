"""
Module ``qlat.cgfhmc``
========================\n
Canonical Gauge-Fixed HMC (CGFHMC) for pure-gauge theory, with a Fourier
mode-dependent partial momentum refresh.\n
The algorithm
=============\n
**Canonical Gauge-Fixed HMC (CGFHMC)** is the canonical-form HMC of a
gauge-fixed lattice.  One trajectory is a standard force-gradient HMC
trajectory with two extra ingredients:\n
1. **Landau gauge fixing after every complete MD step**, applied canonically —
   the same transform ``gt`` is applied to the gauge field AND to the gauge
   momentum, so the pair ``(gf, gm)`` stays a canonical pair and the kinetic
   energy is invariant under the fixing::\n
       (gt, info) = fix_landau_gauge(gf, ...)
       gf.assign(gt * gf        # field)
       gm.assign(gt * gm        # momentum (same transform, adjoint action)\n)
2. **Partial momentum refresh** after every complete MD step, with a
   mode-dependent Fourier coefficient ``c(k)``::\n
       P_k <- sqrt(1 - c(k)^2) * P_k + c(k) * xi_k\n
   where ``xi`` is a fresh Gaussian gauge momentum.  Here ``c`` is the
   **fresh-noise weight**, not the correlation: ``c = 0`` is a strict no-op
   that draws no random number, ``c = 1`` fully resamples the mode, and the
   retained-momentum autocorrelation is ``sqrt(1 - c(k)^2)``.  The older
   convention stored the correlation ``c_corr``; the conversion is
   ``c = sqrt(1 - c_corr^2)`` (e.g. ``c_corr = 0.9`` <-> ``c = 0.4358...``).\n
The refresh preserves the Gaussian momentum ensemble mode by mode: with
``E|P_k|^2 = sigma_m^2``,\n
    E|P'_k|^2 = (1 - c(k)^2) * sigma_m^2 + c(k)^2 * sigma_m^2 = sigma_m^2\n
so ``c(k)`` sets only the mode-dependent decorrelation rate.  Both ``P_k`` and
``xi_k`` carry qlat's native per-component variance, so no rescaling is
needed and a constant ``c`` reduces to the usual Ornstein-Uhlenbeck refresh.\n
3. **Metropolis on the corrected energy**.  The stochastic kinetic change
   injected by the refresh is removed from the Metropolis variable::\n
       delta_h        = H_final - H_initial                 (raw, returned)
       dK_refresh_sum = sum over steps of (K_after - K_before)
       delta_h_accept = delta_h - dK_refresh_sum            (Metropolis input)\n
``metropolis_accept`` is called with ``delta_h_accept``; the returned
``delta_h`` is the raw trajectory value, matching
:func:`qlat.hmc_utils.run_hmc_pure_gauge`.\n
Compact ``c(shell, t)`` schedule (the delta-comb)
==============================================\n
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
bit-for-bit.\n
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
  notably the per-event ("banked") rounding of ``t_k``: ``t_n = floor(n * t_k /
  dt + 0.5)``.  Still compact (386 integers on ``n_step = 128`` for the current
  ``t_k``) and still no ``n_step``-length matrix.  An explicit empty list (or
  an explicit period ``0``) freezes a shell and is honoured exactly: no firing
  step, no RNG draw, bit-identical momentum.\n
Two consequences must be stated explicitly:\n
* Each individual refresh is **exactly** Gaussian-preserving, mode by mode,
  for **any** deterministic ``c(k)`` -- including the 0/1 comb -- because
  ``keep^2 + c^2 = 1`` with both terms carrying the same per-mode variance.
  There is no ``c``-dependent Jacobian, and the ``applied``-gated ``dk_sum``
  already accounts for a step whose weight jumps ``0 <-> 1``.  A step whose
  weights are all zero is the existing strict no-op: **no RNG draw** and a
  bit-identical momentum.  A step whose weights are all equal fills every mode,
  including ``k = 0``, so a constant schedule reproduces a constant ``c_field``
  bit-for-bit; a non-uniform step leaves ``k = 0`` frozen, because the analysis
  partition has no shell for it.\n
* The **composite** algorithm is still exact HMC **only for a uniform** ``c``.
  A comb is the most mode-dependent member of the family, so it inherits the
  adopted ``delta_h - dK_refresh_sum`` convention in full: it is supported
  empirically, not proven.  **Do not call the comb exact HMC.**  Correctness
  does not depend on ``t_k`` at all -- a wrong period changes only the
  decorrelation rate -- and a configuration-dependent or stochastic ``c`` is
  structurally excluded, since a schedule is a constant specification.\n
Exactness caveat
================\n
For a **uniform** ``c`` this is the standard exact Ornstein-Uhlenbeck partial
momentum refresh and the algorithm is exact HMC.  For a **mode-dependent**
``c(k)`` the refresh is a global (Fourier-space) operation and is not a
standard partial refresh, so removing ``dK_refresh_sum`` from the Metropolis
variable is an adopted convention supported by empirical sampling checks, not a
formal generalized-HMC proof.  Do not present mode-dependent CGFHMC as an exact
HMC.  This covers a compact ``c(shell, t)`` schedule unchanged: the schedule is
a particular mode-dependent (and now also step-dependent) prescription, not a
new algorithm.\n
Time-inhomogeneity caveat
=========================\n
With a schedule the within-trajectory process is **time-inhomogeneous**: the
per-step kernel alternates between "no refresh" and "rewrite these shells with
fresh noise", and the forcing is periodic **per shell** with shell-dependent
periods.  The combined period is ``lcm(t_k) = 180`` steps, more than a
128-step trajectory, so the schedule never repeats inside one trajectory.
The momentum **marginal** stays stationary (each refresh preserves it), but a
two-point function is a function of ``(t, tau)``, not of ``tau`` alone.  A
naive ``C(tau)`` from such a chain is a legitimate **comparative** statistic --
compare schedules with the same estimator, same starts, same seeds -- but it is
**not** an equilibrium autocorrelation and must never be quoted as
``tau_int``.  Report it phase-resolved (modulo each shell's ``t_k``).\n
Reversibility caveat
====================\n
CGFHMC is **not time-reversible**: ``fix_landau_gauge`` is a projection onto one
representative per gauge orbit, which discards the phase-space information a
reverse test relies on.  ``run_hmc_cgfhmc_pure_gauge`` therefore accepts
``is_reverse_test`` for signature compatibility with
:func:`qlat.hmc_utils.run_hmc_pure_gauge` but raises ``NotImplementedError``
when it is ``True`` rather than returning a meaningless verdict.\n
API
===\n
- :func:`k_vectors`, :func:`k_squared`, :func:`resolve_k_cut` — the momentum
  grid in ``total_site`` axis order ``(Lx, Ly, Lz, Lt)``.
- :func:`regularize_c_field`, :func:`generate_c_field`,
  :func:`c_field_from_file` — build a usable ``c(k)`` field.
- :func:`get_shell_mask`, :func:`schedule_from_periods`,
  :func:`schedule_from_steps`, :func:`schedule_from_tk`,
  :func:`validate_schedule`, :func:`schedule_sha256`,
  :func:`schedule_fire_steps`, :func:`schedule_step_weights`,
  :func:`schedule_n_step_hint`, :func:`c_field_from_schedule`,
  :func:`get_schedule_summary` — the compact ``c(shell, t)`` schedule.
- :func:`partial_refresh_momentum_mode` — the refresh itself.
- :func:`run_hmc_cgfhmc_pure_gauge` — one complete CGFHMC trajectory.\n
The ``c(k)`` field is a plain 4-D ``float64`` numpy array shaped like the
lattice (``total_site`` order).  It is small (2 KiB at ``4^4``) and must be
identical on every node; it carries no profile logic, so any prescription —
analytic, tabulated or loaded from a file — enters through the same path.  A
``c_schedule`` is smaller still (14 integers for a fixed-period comb) and must be
identical on every node.\n
Cost of a sparse schedule step
==============================\n
A step that mixes frozen and refreshed modes is **not** free: the kernel still
pays one full FFT round trip, because it transforms the whole lattice however
few modes it mixes.  Measured on ``16^3 x 32`` with the busiest comb steps
(``t = 60`` and ``t = 120``, 11 shells): ``0.42 s`` against ``0.17 s`` for the
uniform fast path with two ranks (``2.5x``); ``0.55 s`` vs ``0.31 s`` on one
rank and ``0.22 s`` vs ``0.09 s`` on four.  The campaign comb refreshes on 76
of 128 steps, so the extra work is ``~19 s`` per trajectory at two ranks -- a
few percent, and a *decreasing* fraction as the trajectory lengthens (the
refresh is not the dominant cost).  Steps with all-zero weights (the strict
no-op) and all-equal weights (the real-space fast path) stay at their old
cost.  Regenerating the weights from the compact spec costs a modulo or a short
list membership per shell per step, i.e. nothing measurable against one MD
step.\n
Documentation: ``docs/qlat/qlat_cgfhmc.md``\n
.. note:: Update the documentation when updating this source file.
"""

import hashlib
import math
import os

import numpy as np

class q:
    from qlat_utils import (
        displayln_info,
        get_fname,
        timer,
    )

    from .field_utils import (
        mk_fft,
    )
    from .field_utils_core import (
        field_sync_to_acc_core,
    )
    from .gauge_fixing import (
        fix_landau_gauge,
    )
    from .geometry import (
        Geometry,
    )
    from .hmc import (
        GaugeMomentum,
        gf_evolve,
        gf_hamilton_node,
        gm_hamilton_node,
    )
    from .hmc_utils import (
        gm_evolve_fg_pure_gauge,
        metropolis_accept,
    )
    from .mpi import (
        glb_sum_double,
    )

###
### momentum grid
###

def _require_geometry(geo):
    """Accept ONLY a ``qlat.Geometry``; reject tuples/shapes with a clear error."""
    if not isinstance(geo, q.Geometry):
        raise TypeError(
            "expected a qlat.Geometry as the first argument (e.g. "
            "q.Geometry(q.Coordinate([16, 16, 16, 32]))); got "
            f"{type(geo).__name__}.  Pass a Geometry so the momentum grid "
            "matches the gauge field exactly - 4-tuples/shapes are not accepted"
        )
    return geo

def k_vectors(geo):
    """Return the 4 momentum components on the mode grid.\n
    Shape ``(4, Lx, Ly, Lz, Lt)`` in ``total_site`` axis order.  Component
    ``i`` is the physical momentum along lattice axis ``i``, varying along its
    own axis, and covers ``[-pi, pi)`` in FFT convention::\n
        k_i[n] = (2*pi/L_i) * ( n          if n <= L_i/2
                                n - L_i    otherwise ).\n
    The folded (signed) index is used because index ``n`` and ``n - L`` label
    the same physical momentum in a discrete Fourier transform; without
    folding a profile in ``k^2`` would be misapplied at the upper half of each
    axis.  The Nyquist index ``n = L_i/2`` is included.\n
    Use ``np.sum(k_vectors(geo)**2, axis=0)`` (or :func:`k_squared`) for
    ``k^2``.
    """
    geo = _require_geometry(geo)
    shape = tuple(int(x) for x in geo.total_site)
    k_vec = np.empty((4,) + shape, dtype=np.float64)
    for i, L in enumerate(shape):
        n = np.arange(L, dtype=np.float64)
        comp = 2.0 * math.pi * np.where(n <= L / 2.0, n, n - L) / float(L)
        bc = [1, 1, 1, 1]
        bc[i] = L
        k_vec[i] = comp.reshape(bc)
    return k_vec

def k_squared(geo):
    """``k^2 = sum_i k_i^2`` on the mode grid, shaped ``(Lx, Ly, Lz, Lt)``."""
    return np.sum(k_vectors(geo) ** 2, axis=0)

def resolve_k_cut(geo, units):
    """Convert a threshold in units of ``2*pi/Lx`` to an absolute momentum.\n
    ``resolve_k_cut(geo, 2)`` on an ``Lx = 16`` lattice gives ``2*pi/8``, i.e.
    "the second non-trivial momentum".  Convenience helper for writing
    ``c(k)`` prescriptions.
    """
    geo = _require_geometry(geo)
    return float(units) * 2.0 * math.pi / float(geo.total_site[0])

###
### c(k) field
###

def _get_central_inversion_partner(c):
    """Average ``c`` with its 4D central-inversion partner ``c[(-n) % L]``.\n
    ``(-n) % L`` is the index of ``-k``.  Returns a NEW array.
    """
    c = np.asarray(c)
    if c.ndim != 4:
        raise ValueError(f"c field must be 4-D, got shape {c.shape}")
    partner = c
    for ax in range(4):
        # Reversing an axis gives c[L-1-n]; rolling by +1 gives c[(L-n) % L]
        # = c[(-n) % L], so index 0 stays put and the rest reverse.
        partner = np.roll(np.flip(partner, axis=ax), 1, axis=ax)
    return 0.5 * (c + partner)

def regularize_c_field(c, *, in_place=False, allow_nan="raise"):
    """Make a ``c(k)`` field usable by the refresh: ``0 <= c <= 1`` and
    ``c(-k) = c(k)``.\n
    Both conditions are required.  Range: ``sqrt(1 - c^2)`` must be real, and
    values are CLIPPED (not rescaled) so an out-of-range prescription is
    visibly saturated rather than silently distorted in shape.  Evenness is
    enforced by AVERAGING with the 4D central-inversion partner ``c[(-n) % L]``
    (the least-squares projector onto even fields) — the su(3) component fields
    are real, so their spectra obey ``X_{-k} = conj(X_k)`` and only even
    coefficients keep the refreshed momentum real and anti-Hermitian.\n
    ``allow_nan`` is ``"raise"`` (default) to refuse NaN/inf with an actionable
    message, or ``"zero"`` to map non-finite entries to ``0.0`` (a full refresh
    of the affected modes).  Diagnostics from the last call are available in
    ``regularize_c_field.last_report``.\n
    Returns the regularized ``float64`` field (a new array unless
    ``in_place=True`` and the input is already a ``float64`` ndarray).
    """
    arr = np.asarray(c)
    if np.iscomplexobj(arr):
        if np.max(np.abs(arr.imag)) > 0.0:
            raise ValueError(
                "c(k) must be REAL: a complex coefficient would make the "
                "inverse transform complex and break anti-Hermiticity/"
                "tracelessness of the refreshed momentum"
            )
        arr = arr.real
    if arr.ndim != 4:
        raise ValueError(
            f"c(k) field must be 4-D shaped like total_site, got shape {arr.shape}"
        )
    work = arr.astype(np.float64, copy=not in_place)
    nonfinite = ~np.isfinite(work)
    n_nonfinite = int(np.count_nonzero(nonfinite))
    if n_nonfinite:
        if allow_nan == "raise":
            raise ValueError(
                f"c(k) field contains {n_nonfinite} non-finite entries "
                "(NaN/inf); fix the generator or pass allow_nan='zero' to map "
                "them to 0.0 explicitly"
            )
        if allow_nan != "zero":
            raise ValueError(f"allow_nan must be 'raise' or 'zero', got {allow_nan!r}")
        work[nonfinite] = 0.0
    n_low = int(np.count_nonzero(work < 0.0))
    n_high = int(np.count_nonzero(work > 1.0))
    np.clip(work, 0.0, 1.0, out=work)
    evened = _get_central_inversion_partner(work)
    max_asym = float(np.max(np.abs(work - evened))) if work.size else 0.0
    work[...] = evened
    regularize_c_field.last_report = {
        "n_nonfinite_zeroed": n_nonfinite,
        "n_clipped_low": n_low,
        "n_clipped_high": n_high,
        "max_asymmetry_removed": max_asym,
        "c_min": float(work.min()) if work.size else 0.0,
        "c_max": float(work.max()) if work.size else 0.0,
        "c_mean": float(work.mean()) if work.size else 0.0,
    }
    return work

def generate_c_field(geo, func):
    """Build a regularized ``c(k)`` field by evaluating a user callable.\n
    ``func`` is called ONCE as ``func(k_vec)`` where ``k_vec`` is a real array
    of shape ``(4, Lx, Ly, Lz, Lt)`` holding the four momentum components in
    ``total_site`` axis order, each covering ``[-pi, pi)`` (see
    :func:`k_vectors`).  The return value must be real and broadcastable to the
    lattice shape; complex or genuinely non-real output is rejected.\n
    Example — a two-zone profile (stiff low modes, hard high modes)::\n
        tc = resolve_k_cut(geo, 2)
        func = lambda kv: np.where(np.sum(kv**2, axis=0) <= tc**2, 0.6, 0.95)\n
    Example — a gaussian::\n
        sigma = resolve_k_cut(geo, 2)
        func = lambda kv: 0.95 - 0.35 * np.exp(
            -np.sum(kv**2, axis=0) / (2 * sigma**2))\n
    Regularization is ALWAYS applied (no opt-out): the raw output goes through
    :func:`regularize_c_field`, so the result is clipped into ``[0, 1]`` and
    exactly even under ``k -> -k``.  NaN/inf raises ``ValueError``; use
    ``regularize_c_field(raw, allow_nan="zero")`` explicitly if discarding them
    is intended.  Diagnostics: ``generate_c_field.last_report``.\n
    Returns ``float64``, C-contiguous, shaped ``(Lx, Ly, Lz, Lt)``.
    """
    geo = _require_geometry(geo)
    if not callable(func):
        raise TypeError(
            f"func must be callable, got {type(func).__name__}; use e.g. "
            "lambda kv: np.where(np.sum(kv**2, axis=0) <= tc**2, 0.6, 0.95)"
        )
    shape = tuple(int(x) for x in geo.total_site)
    k_vec = k_vectors(geo)
    arr = np.asarray(func(k_vec))
    if np.iscomplexobj(arr):
        if np.max(np.abs(arr.imag)) > 0.0:
            raise ValueError(
                "func returned a genuinely COMPLEX c(k) field; it must be "
                "real-valued (a complex coefficient would break "
                "anti-Hermiticity/tracelessness of the refreshed momentum)"
            )
        arr = arr.real
    arr = np.asarray(arr, dtype=np.float64)
    try:
        arr = np.broadcast_to(arr, shape).copy()
    except ValueError:
        raise ValueError(
            f"func returned an array of shape {arr.shape} that is not "
            f"broadcastable to the lattice shape {shape}"
        )
    c = regularize_c_field(arr)
    generate_c_field.last_report = dict(
        regularize_c_field.last_report, total_site=list(shape)
    )
    return np.ascontiguousarray(c)

def c_field_from_file(path):
    """Load a real ``c(k)`` field from a ``.npy`` file and regularize it.\n
    The loaded array must be 4-D and shaped like the lattice; it is passed
    through :func:`regularize_c_field` (clip to ``[0, 1]``, enforce
    ``c(-k) = c(k)``, reject NaN/inf), exactly like a callable's output.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"c-field file not found: {path}")
    return regularize_c_field(np.load(path))

###
### compact c(shell, t) refresh schedule
###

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
        raise ValueError(f"d_shell must be a positive number, got {d!r}")
    n_shells = int(n_shells)
    if n_shells < 1:
        raise ValueError(f"n_shells must be >= 1, got {n_shells}")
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
        raise ValueError(f"n_shells must be >= 1, got {n_shells!r}")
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
        raise ValueError(f"n_shells must be >= 1, got {n_shells!r}")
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
        raise ValueError(f"rounding must be 'nearest' or 'banked', got {rounding!r}")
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
        raise ValueError(f"n_step must be >= 1, got {n_step!r}")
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
            t = math.floor(n * tk / TK_DT + 0.5)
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
            f"schedule must be a dict (from schedule_from_periods/steps/tk), got"
            f" {type(schedule).__name__}"
        )
    kind = schedule.get("kind")
    if kind not in ("periods", "steps"):
        raise ValueError(f"schedule['kind'] must be 'periods' or 'steps', got {kind!r}")
    width = schedule.get("n_shells", N_SHELLS_DEFAULT)
    try:
        width = int(width)
    except (TypeError, ValueError):
        raise ValueError(f"schedule['n_shells'] must be an int, got {width!r}")
    if width < 1:
        raise ValueError(f"schedule['n_shells'] must be >= 1, got {width}")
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
        raise ValueError(f"n_step must be >= 1, got {n_step}")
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
        raise ValueError(f"step must be >= 0, got {step}")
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
    0 if s in SHELLS_FROZEN else math.floor(v / 0.125 + 0.5)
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
###
### partial momentum refresh
###

def _get_c_field_local(c_field, geo):
    """Return the local ``c(k)`` values and the per-mode refresh weights.\n
    ``xg_arr()`` labels each local site with the coordinate whose index it
    occupies, and (verified under MPI) that labelling still holds in k-space
    after a forward FFT, so ``c_field[xg]`` gives each local mode its own
    coefficient.  Returns ``(c_loc, keep, is_uniform)`` where ``keep`` is
    ``sqrt(1 - c_loc**2)``.
    """
    shape = tuple(int(x) for x in geo.total_site)
    c = regularize_c_field(c_field)
    if c.shape != shape:
        raise ValueError(f"c_field shape {c.shape} does not match the lattice {shape}")
    xg_arr = geo.xg_arr()
    c_loc = c[xg_arr[:, 0], xg_arr[:, 1], xg_arr[:, 2], xg_arr[:, 3]]
    c_loc = np.ascontiguousarray(c_loc, dtype=np.float64)
    keep = np.sqrt(np.maximum(0.0, 1.0 - c_loc * c_loc))
    is_uniform = bool(float(c_loc.min()) == float(c_loc.max()))
    return c_loc, keep, is_uniform

@q.timer
def partial_refresh_momentum_mode(gm, rng, c_field):
    """Mode-dependent partial momentum refresh of a ``GaugeMomentum``.\n
    Applies, independently for every Fourier mode ``k``, Lorentz index and
    su(3) component::\n
        P_k <- sqrt(1 - c(k)^2) * P_k + c(k) * xi_k\n
    so each mode's variance is preserved and ``c(k)`` sets only the
    mode-dependent refresh strength.  ``c`` is the FRESH-NOISE weight:
    ``c(k) = 0`` freezes the mode (bit-identical, no random number drawn for
    it) and ``c(k) = 1`` fully resamples it; the autocorrelation of the
    retained part is ``sqrt(1 - c(k)^2)``.\n
    Parameters
    ----------
    gm : GaugeMomentum
        Refreshed **in place**.
    rng : RngState
        RNG stream for this call.
    c_field : numpy.ndarray
        RealD (float64) array shaped like the lattice giving ``c(k)`` on the
        mode grid.
        It is passed through :func:`regularize_c_field`, so the ``[0, 1]`` and
        ``c(-k) = c(k)`` preconditions are guaranteed rather than silently
        repaired elsewhere.\n
    Returns
    -------
    (applied, dK, info)
        ``applied`` — ``False`` iff ``c(k) == 0`` everywhere: a strict no-op
        that draws **no** random number and leaves ``gm`` untouched, so runs
        with the refresh disabled are bit-identical to runs without it.
        ``dK`` — ``K_after - K_before`` (MPI-reduced); the caller EXCLUDES this
        from the Metropolis variable (see the module docstring's exactness
        caveat).  ``info`` — diagnostics: ``c_min``/``c_max``/``c_mean``,
        ``n_modes``, ``n_modes_refreshed``, ``n_modes_frozen``,
        ``is_uniform`` and ``path``.\n
    Notes
    -----
    A **constant** ``c`` is applied directly in real space: the unitary
    transform commutes with a scalar mixing, so the result is mathematically
    identical and much cheaper.  ``info["path"]`` records which route ran.
    The Fourier route uses qlat's distributed FFT with ``is_normalizing=True``
    and works on any node decomposition.
    """
    geo = gm.geo
    c_loc, keep, is_uniform = _get_c_field_local(c_field, geo)
    n_modes = int(c_loc.size)
    info = {
        "c_min": float(c_loc.min()) if n_modes else 0.0,
        "c_max": float(c_loc.max()) if n_modes else 0.0,
        "c_mean": float(c_loc.mean()) if n_modes else 0.0,
        "n_modes": n_modes,
        # under the noise-weight convention a mode is refreshed iff it
        # receives fresh noise, i.e. c(k) > 0; c(k) == 0 freezes it.
        "n_modes_refreshed": int(np.count_nonzero(c_loc > 0.0)),
        "n_modes_frozen": int(np.count_nonzero(c_loc <= 0.0)),
        "is_uniform": is_uniform,
    }
    # ---- strict no-op: c == 0 everywhere (no fresh noise) -> draw nothing ----
    if float(c_loc.max()) <= 0.0:
        info["no_op"] = True
        info["path"] = "no-op (c == 0)"
        return False, 0.0, info
    info["no_op"] = False
    k_before = float(q.gm_hamilton_node(gm))
    # ---- FAST PATH: a constant c(k) needs no Fourier transform at all ----
    if is_uniform:
        c_uni = float(c_loc.min())
        info["path"] = "real-space (uniform c)"
        xi = q.GaugeMomentum(geo)
        xi.set_rand(rng, 1.0)
        gm_arr = np.asarray(gm)
        xi_arr = np.asarray(xi)
        gm_arr[...] = float(keep.flat[0]) * gm_arr + c_uni * xi_arr
        # Release the host views before the C++ compute below: a live numpy
        # view pins the C++ slot (view_count), and gm_hamilton_node() calls
        # ensure_acc(gm), which relocates a Cpu field to Acc and is rejected
        # with BufferError while a view is pinned.
        del xi_arr, gm_arr
        q.field_sync_to_acc_core(gm)
    else:
        info["path"] = "fourier (mode-dependent c)"
        xi = q.GaugeMomentum(geo)
        xi.set_rand(rng, 1.0)
        fft_f = q.mk_fft(True, is_normalizing=True)
        fft_b = q.mk_fft(False, is_normalizing=True)
        p_k = fft_f * gm
        x_k = fft_f * xi
        p_k_arr = np.asarray(p_k)
        x_k_arr = np.asarray(x_k)
        # broadcast the per-mode scalars over the (mu, 3, 3) block of a site
        p_k_arr[...] = (
            keep.reshape((-1,) + (1,) * (p_k_arr.ndim - 1)) * p_k_arr
            + c_loc.reshape((-1,) + (1,) * (p_k_arr.ndim - 1)) * x_k_arr
        )
        # Release the host views before the C++ compute below: fft_b * p_k
        # calls ensure_acc(p_k), which relocates a Cpu p_k to Acc and is
        # rejected with BufferError while a host view pins its slot.
        del p_k_arr, x_k_arr
        q.field_sync_to_acc_core(p_k)
        gm.assign(fft_b * p_k)
    k_after = float(q.gm_hamilton_node(gm))
    dk = float(q.glb_sum_double(k_after - k_before))
    return True, dk, info

###
### the CGFHMC driver
###

@q.timer
def _cgfhmc_evolve_pure_gauge(
    gm,
    gf,
    ga,
    n_step,
    md_time,
    c_field,
    refresh_rng_base,
    gauge_fix_max_iter,
    gauge_fix_eps,
    gauge_fix_alpha,
    gauge_fix_check_every,
    fix_records,
    refresh_stats,
    c_schedule=None,
):
    """Run the CGFHMC MD evolution of ``(gm, gf)`` in place.\n
    Same uniform symmetric 4th-order force-gradient integrator as
    :func:`qlat.hmc_utils.run_hmc_evolve_pure_gauge`, with the CGFHMC insertion
    (Landau fixing of ``gf`` and ``gm``, then the partial momentum refresh)
    after every COMPLETE MD step.  Returns the raw energy violation
    ``delta_h`` (already MPI-summed).\n
    The refresh weight for step ``i`` is ``c_field`` when ``c_schedule`` is
    ``None`` (the historical path, bit-for-bit) and
    ``c_field_from_schedule(c_schedule, geo, i)`` otherwise: the per-mode weight
    is REGENERATED from the compact spec at every step, so nothing of length
    ``n_step`` is ever held.  The field is built AFTER the fixing: the schedule
    does not depend on the configuration, so the order is irrelevant to the
    result, but a no-event step can then go straight into the kernel's own zero
    short-circuit.
    """
    energy = float(q.gm_hamilton_node(gm)) + float(q.gf_hamilton_node(gf, ga))
    dt = md_time / n_step
    lam = 0.5 * (1.0 - 1.0 / math.sqrt(3.0))
    theta = (2.0 - math.sqrt(3.0)) / 48.0
    ttheta = theta * dt * dt * dt
    drift_total = 0.0
    # Each step is the SELF-CONTAINED symmetric ``lam, (1 - 2*lam), lam`` drift
    # sandwich, exactly like :func:`qlat_ref.cgfhmc.run_hmc_cgfhmc_pure_gauge`.
    # Do NOT hoist the leading ``lam*dt`` out of the loop the way
    # :func:`qlat.hmc_utils.run_hmc_evolve_pure_gauge` does: there the hoist is
    # algebraically invisible, but here the fixing + refresh sit at the step
    # boundary, so a hoisted drift would place them at ``(i+1)*dt + lam*dt``
    # instead of ``(i+1)*dt`` and change the algorithm (this was a real bug -
    # the two drivers disagreed by O(10) in ``delta_h`` for ``n_step >= 2``).
    for i in range(n_step):
        # ---- one COMPLETE MD step: the 5 sub-updates below ----
        q.gf_evolve(gf, gm, lam * dt)
        drift_total += lam * dt
        q.gm_evolve_fg_pure_gauge(gm, gf, ga, 4.0 * ttheta / dt, 0.5 * dt)
        q.gf_evolve(gf, gm, (1.0 - 2.0 * lam) * dt)
        drift_total += (1.0 - 2.0 * lam) * dt
        q.gm_evolve_fg_pure_gauge(gm, gf, ga, 4.0 * ttheta / dt, 0.5 * dt)
        q.gf_evolve(gf, gm, lam * dt)
        drift_total += lam * dt
        # ---- end of complete MD step i; drift so far = (i+1)*dt ----
        # The insertion is strictly after the step's last integrator
        # sub-update and before the next step's first one: the same symmetric
        # phase point on every step.
        gt, info = q.fix_landau_gauge(
            gf,
            max_iter=gauge_fix_max_iter,
            eps=gauge_fix_eps,
            alpha=gauge_fix_alpha,
            check_every=gauge_fix_check_every,
        )
        # fix_landau_gauge does NOT mutate gf: it returns (gt, info) with
        # gt * gf the fixed field, copied into the existing buffer so the
        # caller's proposal object sees the update.
        gf.assign(gt * gf)
        # Canonical: rotate the momentum with the SAME gt (adjoint action).
        gm.assign(gt * gm)
        if fix_records is not None:
            fix_records.append(
                {
                    "step": i,
                    "n_iter": int(info["n_iter"]),
                    "converged": bool(info["converged"]),
                    "functional": float(info["functional"]),
                    "divergence": float(info["divergence"]),
                }
            )
        # ---- partial momentum refresh, same boundary as the gt insertion ----
        # The RNG label is unchanged by the table: a constant table therefore
        # consumes exactly the draws a uniform c_field would, step for step.
        if c_schedule is None:
            c_i = c_field
        else:
            c_i = c_field_from_schedule(c_schedule, gf.geo, i)
        applied, dk_step, rinfo = partial_refresh_momentum_mode(
            gm, refresh_rng_base.split(f"partial_refresh_momentum.{i}"), c_i
        )
        if applied:
            refresh_stats["n_applied"] += 1
            refresh_stats["dk_sum"] += dk_step
            refresh_stats["last_info"] = rinfo
            if refresh_stats.get("steps_applied") is not None:
                refresh_stats["steps_applied"].append(i)
        if refresh_stats.get("n_modes_refreshed_per_step") is not None:
            refresh_stats["n_modes_refreshed_per_step"].append(
                int(rinfo["n_modes_refreshed"]) if applied else 0
            )
    gf.unitarize()
    drift_expected = n_step * dt
    drift_tol = max(
        8.0 * abs(drift_expected) * 2.3e-16,
        3.0 * n_step * 2.3e-16 * abs(drift_expected),
    )
    assert abs(drift_total - drift_expected) <= drift_tol, (
        f"total drift {drift_total!r} != md_time {drift_expected!r}"
        f" (tol={drift_tol!r}); the integrator budget is inconsistent"
    )
    delta_h = float(q.gm_hamilton_node(gm)) + float(q.gf_hamilton_node(gf, ga)) - energy
    delta_h = float(q.glb_sum_double(delta_h))
    return delta_h

@q.timer(is_timer_fork=True)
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
    """Run a single CGFHMC trajectory for pure gauge theory.\n
    Generates a random momentum, runs the CGFHMC MD evolution (force-gradient
    integrator, Landau gauge fixing of ``gf`` and ``gm`` after every complete
    MD step, then a partial mode-dependent momentum refresh), and applies the
    Metropolis accept/reject step on ``delta_h - dK_refresh_sum``.  On accept
    the input ``gf`` is updated in-place.\n
    Parameters
    ----------
    gf : GaugeField
        Input/output gauge field.
    ga : GaugeAction
    traj : int
        Trajectory number (used to split the RNG).
    rs : RngState
    c_field : numpy.ndarray, optional
        RealD ``c(k)`` field shaped like the lattice (``total_site`` order),
        the fresh-noise weight of the partial momentum refresh, applied
        unchanged on **every** MD step.  Build it with
        :func:`generate_c_field` (or :func:`regularize_c_field`).  Exactly one
        of ``c_field`` / ``c_schedule`` must be given; either alone is enough
        (the historical call style ``c_field=...`` is unchanged, and
        ``c_schedule=None`` is that path bit-for-bit).
    c_schedule : dict, optional
        A **compact** step-dependent schedule, the sibling of ``c_field``.  It
        is a specification, not a stored table: at each step the per-shell
        weights are regenerated from it by :func:`schedule_step_weights` and
        expanded through the analysis shell mask by
        :func:`c_field_from_schedule`; the kernel, the RNG labels and the
        Metropolis accounting are unchanged.  A step with all-zero weights is
        the existing strict no-op (no RNG draw, bit-identical momentum); a step
        with all-equal weights takes the real-space fast path.  Build it with
        :func:`schedule_from_periods` (a fixed period per shell),
        :func:`schedule_from_steps` (explicit firing steps, needed for a
        schedule with no fixed period) or :func:`schedule_from_tk` (the campaign
        comb from the measured ``t_k``).  There is no ``n_step`` axis to match,
        so a schedule cannot be silently mis-aligned with the trajectory; only
        a schedule whose events all fall beyond ``n_step`` is refused.  See the
        module docstring for the exactness caveat that applies to any
        mode-dependent schedule -- do not present a comb as exact HMC.
    is_reverse_test : bool
        Present for signature compatibility with
        :func:`qlat.hmc_utils.run_hmc_pure_gauge`, but **not supported**:
        CGFHMC is not time-reversible (the per-step gauge fixing is a
        projection), so ``True`` raises ``NotImplementedError``.
    n_step : int
        Number of MD steps per trajectory (default 6).
    md_time : float
        Total molecular dynamics time (default 1.0).
    is_always_accept : bool
        If True, skip the Metropolis test and always update.
    gauge_fix_max_iter, gauge_fix_eps, gauge_fix_alpha, gauge_fix_check_every
        Passed to :func:`qlat.gauge_fixing.fix_landau_gauge` for the per-step
        Landau fixing.  ``max_iter`` is deliberately small (25): the field is
        re-fixed every MD step and starts already near Landau gauge, so only
        the first step after a cold start needs many sweeps.\n
        ``gauge_fix_check_every`` defaults to **25**, i.e. to ``max_iter``, so
        a fixing run of at most ``max_iter = 25`` sweeps performs only its final
        check: one global reduction per MD step instead of one per sweep.  The
        per-sweep gauge updates -- and therefore the fixed field -- do not
        depend on it, and the reported metrics of the fixing (``functional``,
        ``divergence``) are the final-field values either way.  Note that with
        ``check_every == max_iter`` a non-converged run cannot stop early: the
        first check is already the last sweep, so ``converged`` is only True
        when the 25th sweep itself reaches ``eps``.  Use a smaller
        ``gauge_fix_check_every`` if the call should be able to stop early.
    info_out : dict, optional
        Filled in place with diagnostics: ``dK_sum``,
        ``n_refresh_applied``, ``n_step``, ``n_fix``, ``fix_n_iter_total``,
        ``fix_n_iter_max``, ``fix_n_converged``, ``fix_divergence_max``,
        ``delta_h_raw`` and ``delta_h_accept``.  The return arity is unchanged.\n
    Returns
    -------
    (flag, delta_h)
        ``flag`` is True if the trajectory was accepted.  ``delta_h`` is the
        RAW trajectory energy violation ``H_final - H_initial`` (matching
        :func:`qlat.hmc_utils.run_hmc_pure_gauge`); the Metropolis test uses
        ``delta_h - dK_sum`` internally.
    """
    if is_reverse_test:
        raise NotImplementedError(
            "CGFHMC applies a gauge-fixing projection each MD step and is not "
            "time-reversible; is_reverse_test is not supported"
        )
    fname = q.get_fname()
    if c_schedule is None and c_field is None:
        raise ValueError(
            "run_hmc_cgfhmc_pure_gauge needs a refresh prescription: pass "
            "c_field=<(Lx,Ly,Lz,Lt) float array> for a step-independent c(k), "
            "or c_schedule=<compact schedule from schedule_from_periods / "
            "schedule_from_steps / schedule_from_tk> for a step-dependent "
            "c(shell, t) (and c_field=an all-zero field for no refresh at all)"
        )
    if c_schedule is not None and c_field is not None:
        raise ValueError(
            "c_field and c_schedule are mutually exclusive: the schedule "
            "already supplies the per-step weight (step i regenerates its own "
            "per-mode field), so passing both would silently ignore one of them"
        )
    if c_schedule is not None:
        c_schedule = validate_schedule(c_schedule)
        hint = schedule_n_step_hint(c_schedule)
        if hint >= int(n_step):
            raise ValueError(
                f"the refresh schedule's events reach MD step {hint}, beyond "
                f"n_step={int(n_step)}: no refresh would be applied inside this "
                "trajectory.  Use a schedule whose periods/steps fit the "
                "trajectory, or a longer n_step"
            )
    rs = rs.split(f"{traj}")
    geo = gf.geo
    gf0 = type(gf)(geo)
    gf0.assign(gf)
    gm = q.GaugeMomentum(geo)
    gm.set_rand(rs.split("set_rand_gauge_momentum"), 1.0)
    fix_records = []
    refresh_stats = {
        "n_applied": 0,
        "dk_sum": 0.0,
        "last_info": None,
        "steps_applied": [],
        "n_modes_refreshed_per_step": [],
    }
    delta_h = _cgfhmc_evolve_pure_gauge(
        gm,
        gf0,
        ga,
        n_step,
        md_time,
        c_field,
        rs.split("partial_refresh_momentum_base"),
        gauge_fix_max_iter,
        gauge_fix_eps,
        gauge_fix_alpha,
        gauge_fix_check_every,
        fix_records,
        refresh_stats,
        c_schedule=c_schedule,
    )
    dk_sum = float(refresh_stats["dk_sum"])
    delta_h_accept = delta_h - dk_sum
    flag, _accept_prob = q.metropolis_accept(
        delta_h_accept, traj, rs.split("metropolis_accept")
    )
    if flag or is_always_accept:
        q.displayln_info(f"{fname}: update gf (traj={traj})")
        gf.assign(gf0)
    if info_out is not None:
        n_iters = [r["n_iter"] for r in fix_records]
        divs = [r["divergence"] for r in fix_records]
        info_out.update(
            {
                "dK_sum": dk_sum,
                "n_refresh_applied": int(refresh_stats["n_applied"]),
                "n_step": int(n_step),
                "n_fix": len(fix_records),
                "fix_n_iter_total": int(sum(n_iters)) if n_iters else 0,
                "fix_n_iter_max": int(max(n_iters)) if n_iters else 0,
                "fix_n_converged": int(sum(1 for r in fix_records if r["converged"])),
                "fix_divergence_max": float(max(divs)) if divs else 0.0,
                "delta_h_raw": delta_h,
                "delta_h_accept": delta_h_accept,
                "steps_applied": [int(x) for x in refresh_stats["steps_applied"]],
                "n_modes_refreshed_per_step": [
                    int(x) for x in refresh_stats["n_modes_refreshed_per_step"]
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
    return flag, delta_h
