# `qlat.cgfhmc` — Canonical Gauge-Fixed HMC (CGFHMC)

Source: `qlat/qlat/cgfhmc.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [The Algorithm](#the-algorithm)
   - [Gauge Fixing Inside the Trajectory](#gauge-fixing-inside-the-trajectory)
   - [Partial Momentum Refresh](#partial-momentum-refresh)
   - [Metropolis on the Corrected Energy](#metropolis-on-the-corrected-energy)
3. [Caveats](#caveats)
4. [The `c(k)` Field](#the-ck-field)
5. [The Compact `c(shell, t)` Schedule](#the-compact-cshell-t-schedule)
   - [The Shell Partition](#the-shell-partition)
   - [The Delta Comb](#the-delta-comb)
   - [Step Dependence and Its Cost](#step-dependence-and-its-cost)
6. [API Reference](#api-reference)
   - [Momentum Grid](#momentum-grid)
   - [Building a `c(k)` Field](#building-a-ck-field)
   - [Building a `c(shell, t)` Schedule](#building-a-cshell-t-schedule)
   - [The Refresh](#the-refresh)
   - [The Driver](#the-driver)
7. [Example](#example)
   - [Choosing `md_time` and `n_step`](#choosing-md_time-and-n_step)
   - [What the Example Records](#what-the-example-records)

---

## Overview

`cgfhmc` implements **Canonical Gauge-Fixed HMC (CGFHMC)** for pure SU(3)
lattice gauge theory. It is the canonical-form HMC of a gauge-fixed lattice:
a standard force-gradient HMC trajectory with gauge fixing **inside** the
molecular-dynamics evolution, plus a Fourier mode-dependent partial momentum
refresh.

The module is pure Python. Every primitive it uses is already exposed by
`qlat.hmc`, `qlat.hmc_utils`, `qlat.gauge_fixing` and `qlat.field_utils_utils`,
so it adds no compiled code.

In one line:

> CGFHMC = canonical HMC + Landau gauge fixing after every MD step (applied to
> both `gf` and `gm`) + partial momentum refresh, with Metropolis on the energy
> violation corrected by the refresh-induced kinetic change.

## The Algorithm

One trajectory is a standard force-gradient HMC trajectory (the same uniform
symmetric 4th-order Omelyan integrator as
`qlat.hmc_utils.run_hmc_evolve_pure_gauge`) with two insertions after every
**complete** MD step, at the same symmetric phase point.

### Gauge Fixing Inside the Trajectory

After each complete MD step the gauge field is Landau-gauge-fixed and the
**same** transform is applied to the gauge field and to the gauge momentum:

```python
(gt, info) = q.fix_landau_gauge(gf, max_iter, eps, alpha, check_every)
gf @= gt * gf        # field
gm @= gt * gm        # momentum (same transform, adjoint action)
```

Applying the transform to `gm` as well is what makes the algorithm
*canonical*: the momentum is rotated with the field rather than left in the old
gauge, so `(gf, gm)` stays a canonical pair and the kinetic energy is invariant
under the fixing. `qlat.gauge_fixing.fix_landau_gauge` does not mutate `gf`; it
returns `(gt, info)` with `gt * gf` the fixed field.

The momentum transform is the adjoint action at the **same site**, with no
`x + mu` shift — `gf_evolve` left-multiplies, so gauge covariance requires it.
See `q.gm_apply_gauge_transformation` and the `gt * gm` sugar.

### Partial Momentum Refresh

After the fixing, the momentum is partially refreshed with a mode-dependent
Fourier coefficient `c(k)`:

$$
P_k \leftarrow \sqrt{1 - c(k)^2}\, P_k + c(k)\, \xi_k
\tag{1}
$$

where `xi` is a fresh Gaussian gauge momentum. Here `c` is the **fresh-noise
weight**, not the correlation:

- `c = 0` — strict no-op: draws no random number and leaves the momentum
  bit-identical;
- `c = 1` — complete resampling of that mode;
- the retained-momentum autocorrelation is `sqrt(1 - c(k)^2)`.

The older convention stored the correlation `c_corr`; the conversion is
`c = sqrt(1 - c_corr^2)` (so `c_corr = 0.9` corresponds to `c = 0.4359`).

The refresh preserves the Gaussian momentum ensemble **mode by mode**. With
`E|P_k|^2 = sigma_m^2`,

$$
E|P'_k|^2 = (1 - c(k)^2)\, \sigma_m^2 + c(k)^2\, \sigma_m^2 = \sigma_m^2
\tag{2}
$$

so `c(k)` sets only the mode-dependent decorrelation rate. Both `P_k` and
`xi_k` carry qlat's native per-component variance, so no rescaling is needed.
A constant `c` reduces to the usual Ornstein-Uhlenbeck refresh.

A **constant** `c` is applied directly in real space: the unitary Fourier
transform commutes with a scalar mixing, so the result is mathematically
identical and much cheaper. This is the fast path; `info["path"]` reports which
route ran.

### Metropolis on the Corrected Energy

The stochastic kinetic change injected by the refresh is removed from the
Metropolis variable:

- `delta_h = H_final - H_initial` — the raw trajectory value, which is what the
  driver returns;
- `dK_refresh_sum = sum over steps of (K_after - K_before)`;
- `delta_h_accept = delta_h - dK_refresh_sum` — the value passed to
  `q.metropolis_accept`.

Returning the raw `delta_h` keeps the meaning identical to
`run_hmc_pure_gauge`, so the two drivers' values stay comparable.

## Caveats

**Exactness.** For a **uniform** `c` this is the standard exact
Ornstein-Uhlenbeck partial momentum refresh and the algorithm is exact HMC. For
a **mode-dependent** `c(k)` the refresh is a global Fourier-space operation and
is not a standard partial refresh, so removing `dK_refresh_sum` from the
Metropolis variable is an adopted convention supported by empirical sampling
checks, not a formal generalized-HMC proof. Do not present mode-dependent
CGFHMC as an exact HMC.

**Tables are still mode-dependent.** A `(n_shells, n_step)` table
([below](#the-compact-cshell-t-schedule)) is a *particular mode-dependent
prescription*, not a new algorithm, so it inherits the caveat above unchanged.
Two points are easy to get wrong and are stated here deliberately:

- Each individual refresh is **exactly** Gaussian-preserving mode by mode for
  **any** deterministic `c(k)` -- 0/1 included -- because both terms of
  Equation (1) carry the same per-mode variance. There is no `c`-dependent
  Jacobian, and the `applied`-gated `dK_refresh_sum` already accounts for a step
  whose weight jumps `0 <-> 1`.
- The **composite** algorithm is exact HMC **only for a uniform `c`**. A comb
  table is the most mode-dependent member of the family; do **not** call it an
  exact HMC algorithm. `t_k` is a *tuning* input, never a correctness input: a
  wrong period changes only the decorrelation rate, which is why the schedule is
  robust to the uncertainty in its extraction.

A configuration-dependent or stochastic `c` remains structurally impossible: a
table is a constant array.

**Time inhomogeneity.** With a table the within-trajectory process is **not
time-homogeneous**. The per-step kernel alternates between "no refresh" and
"rewrite these shells with fresh noise", and the forcing is periodic *per shell*
with shell-dependent periods. The combined period is
`lcm(9, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3) = 180` steps, more than a 128-step
trajectory, so the schedule never repeats inside one trajectory. The momentum **marginal** stays stationary (every refresh preserves
it), but a two-point function is a function of `(t, tau)`, not of `tau` alone.

Consequently a naive `C(tau)` measured on a comb chain is a legitimate
**comparative** statistic -- compare schedules with the same estimator, the same
starts, the same seeds -- but it is **not** an equilibrium autocorrelation and
must never be quoted as an integrated autocorrelation time or `tau_int`. Report
it **phase-resolved**, i.e. binned modulo each shell's `t_k`, or at least
separate the lags at and between refresh boundaries.

**Reversibility.** CGFHMC is **not time-reversible**: `fix_landau_gauge` is a
projection onto one representative per gauge orbit, which discards the
phase-space information a reverse test relies on. Measured on a `2^4` lattice
with 8 MD steps, forward then `md_time = -1`, the reverse residual is of order
`1e-15` without the per-step fixing and of order `1e-1` with it.

`run_hmc_cgfhmc_pure_gauge` therefore accepts `is_reverse_test` for signature
compatibility with `qlat.hmc_utils.run_hmc_pure_gauge`, but raises
`NotImplementedError` when it is `True` rather than returning a meaningless
verdict.

## The `c(k)` Field

`c(k)` is a plain 4-D `float64` numpy array shaped like the lattice in
`total_site` axis order `(Lx, Ly, Lz, Lt)` — the order
`q.Geometry(...).total_site` uses, not the t-first order used for qlat-ref link
arrays.

It must satisfy `0 <= c <= 1` and be even under the 4D central inversion
`c(-k) = c(k)`. Both are required: `sqrt(1 - c^2)` must be real, and the su(3)
component fields are real so their spectra obey `X_{-k} = conj(X_k)` — only
even coefficients keep the refreshed momentum real and anti-Hermitian.
`regularize_c_field` enforces both (it clips and averages with the
central-inversion partner), and every field-building helper applies it.

The field is small (2 KiB at `4^4`, 131 KiB at `16^3 x 32`) and must be
identical on every node; it carries no profile logic, so any prescription —
analytic, tabulated or loaded from a file — enters through the same path.

## The Compact `c(shell, t)` Schedule

`c_field` is one field for the whole trajectory. Its sibling **`c_schedule`** is
a *specification* of how the weight depends on the MD step -- **not** a stored
`(n_shells, n_step)` matrix. At each step the per-shell weights are regenerated
from that spec, expanded through the shell mask into a per-mode `c(k)` field, and
handed to the **unchanged** refresh.

```python
schedule = q.schedule_from_tk()        # the campaign comb (14 integers)
q.run_hmc_cgfhmc_pure_gauge(gf, ga, traj, rs, c_schedule=schedule,
                            n_step=128, md_time=16.0)
```

Nothing of length `n_step` is ever built, cached or written: the schedule stays
14 integers (or a few hundred for a non-periodic one), the per-mode field is
recomputed once per MD step, and the provenance records the *spec*. That keeps
the run description small, makes the same spec valid for any trajectory length,
and removes any possibility of a stored matrix disagreeing with the code that
would have generated it.

`c_field` and `c_schedule` are mutually exclusive, and one of them is required:
the driver raises `ValueError` rather than guessing a prescription.
`c_schedule=None` (the default) is the historical path **bit for bit** -- same
`c_field` object, same RNG labels, same draw points, same Metropolis variable.

### The two spec kinds

A schedule is a dict with a `kind` (see `validate_schedule`):

- **`{"kind": "periods", "n_shells": 14, "periods": (...)}`** — a fixed period
  per shell, from `schedule_from_periods`. Shell `s` refreshes on every step `t`
  with `t > 0` and `t % period[s] == 0`; `period <= 0` freezes that shell, i.e.
  gives it an infinite refresh interval, so it is never refreshed. This is the
  campaign's delta comb, and it freezes shells 0 and 1.
- **`{"kind": "steps", "n_shells": 14, "steps": (...)}`** — explicit firing steps
  per shell, from `schedule_from_steps`. Needed when the schedule has **no fixed
  period**, notably the per-event ("banked") rounding of `t_k`. An explicit list
  is honoured exactly, step `0` included; still 386 integers, still no matrix.

### The Shell Partition

A shell is a bin of `|k|`, built on the folded momentum grid of `k_vectors`:

$$
s(k) = \min\left(\left\lfloor |k| / D + 10^{-9} \right\rfloor,\ n_{\text{shells}} - 1\right),
\qquad D = 2\pi / L_x
\tag{3}
$$

This is the **analysis** partition of the campaign
(`tmp/hmc-test/analysis/autocorr_core.py`), not a library invention, and
`get_shell_mask` pins it: on `16^3 x 32` the per-shell mode counts are
`[2, 130, 574, 1758, 3406, 6702, 10558, 17090, 21456, 23816, 20848, 14438,
7200, 3093]`, summing to `V - 1 = 131071`. Shell 13 is the merged tail.

The **zero-momentum mode belongs to no shell**, so the decomposition covers the
131071 non-zero modes and leaves that one mode out. `get_shell_mask` labels it
`-1` and `c_field_from_schedule` sets its weight to `0` for every **non-uniform**
step. To be precise about what that means: `k = 0` is a perfectly **dynamical**
momentum mode, carrying a full `(mu, 3, 3)` block in the Fourier momentum array,
and it evolves under HMC exactly like every other mode. What we choose is only
**not to refresh it**: `c(k = 0, t) = 0` is the strict no-op (no RNG draw, the
mode keeps its momentum bit for bit). It is excluded from the *schedule* by
choice -- a per-shell period has no meaning for a mode in no shell -- not because
it is non-dynamical or physically frozen.

A **uniform** step is the one exception that fills every mode including `k = 0`;
that is exactly what makes a constant schedule reproduce a constant `c_field` bit
for bit, which is the compatibility guarantee that pins the whole mechanism.

The `c(k)` array always has a `k = 0` slot: it is shaped like the lattice
(`131072` entries on `16^3 x 32`), the shell mask covers `131071` of them, and
the remaining entry is written `0.0` by the expansion. The refresh kernel
iterates over **all** modes (uniformly over its local sites), so it sees `k = 0`
too -- with weight `0`, which is what makes it a no-op for that mode.

Because the partition is built from `|k|` it is closed under `k -> -k`, so the
expanded field is **bitwise** even and needs no regularizing (the
`regularize_c_field` call in the expansion is a no-op that makes the
precondition explicit rather than assumed).

### The Delta Comb

The campaign schedule is a **delta comb**: shell `s` is fully refreshed
(`c = 1`) at integer multiples of its own first `+ -> -` zero-crossing time
`t_k`, and frozen (`c = 0`) everywhere else:

$$
c(s, t) = \sum_{n \geq 1} \delta\!\left(t - n\, t_k(s)\right),
\qquad t = 0, 1, \ldots, n_{\text{step}} - 1
\tag{4}
$$

in MD-step units, built by `schedule_from_periods` (and `schedule_from_tk` from
the measured `t_k`).

Step `t` of a trajectory is applied **after MD step `t` completes**, i.e. at MD
time `(t+1) dt`. Step `0` is a live step, but the period rule above starts each
shell's event train at the first period multiple (`t >= 1`), which is the
approved convention: the campaign schedule counts `t_k` from the first `C(tau)`
crossing. Any step index a schedule does fire at is honoured, and
`schedule_from_steps` can target step `0` explicitly if that is ever wanted.

`t_k` is the first `+ -> -` zero crossing of the ensemble-mean **force** shell
autocorrelation `C(tau)` of the 11-trajectory `c = 0` ensemble on `16^3 x 32`,
`beta = 6.0`, measured with the `t = 0` global-ratio estimator, interpolated on
the `dt = 0.125` lag grid and rounded to an integer number of MD steps. The
source artifact is
`tmp/hmc-test/results/t8-t3/refresh-intervals-from-force-zero/`
(`periods.json`, `table.md`, `notes.md`); the earlier default comb rounded the
corresponding **momentum** crossing instead and is superseded -- the force curves
cross earlier, so the current schedule has 1.43x the refresh operations and
1.48x the mode-weighted work of the old one. **Shells 0 and 1 are frozen**:
neither has a resolved crossing inside the 64-step (8 MD) measurement window
(shell 0 keeps `mean_C > 0` with minimum `+0.604568` at `tau = 63`; shell 1 is
`+0.203183` at `tau = 64`), so their refresh interval is infinity, written as
period `0`, and they are never refreshed.

| shell | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `t_k` (steps) | -- | -- | 9 | 6 | 5 | 5 | 4 | 4 | 4 | 3 | 3 | 3 | 3 | 3 |
| period used | **0** | **0** | 9 | 6 | 5 | 5 | 4 | 4 | 4 | 3 | 3 | 3 | 3 | 3 |

Shell 0's `t_k` is stored as infinity and shell 1's crossing is only bounded
below by 65 steps; `TK_MD_DEFAULT` records both as `math.inf`. A completeness
variant with shell 1 at period 65 (the first possible firing beyond the window)
is recorded with the artifact and is **not** the default.

The freeze is a deliberate rule, not a rounding accident, and it is applied at
every layer: `SHELLS_FROZEN = (0, 1)`, `TK_PERIODS_DEFAULT[:2] == (0, 0)`,
`schedule_from_tk()['periods'][:2] == (0, 0)`, an empty firing list for both
shells, and no shell-0 or shell-1 mode ever receives a non-zero weight. Their
modes are perfectly **dynamical** fluctuations -- real momentum modes that evolve
under HMC like every other mode -- and the freeze is only a *choice not to
refresh them*: `c = 0` is the strict no-op, so they keep their momentum bit for
bit. This is the same choice made for `k = 0`, which belongs to no shell at all:
neither shell's crossing is resolved by the data, so freezing removes the guess
rather than hiding it inside a rounding choice.

On `n_step = 128` the frozen shells give **388 `(shell, step)` refreshes over 76
of the 128 steps** -- the first at `t = 3`, the last at `t = 126`, at most 11
shells firing together (at `t = 60` and `t = 120`), touching 28.2 % of the
mode-steps. Shell 9 is the closest to a rounding boundary (`t_k = 3.474` steps, just
below the 3.5 cut, so it rounds down to 3), followed by shell 2
(`8.535` steps, just above the 8.5 cut, rounding up to 9).

`schedule_from_tk(rounding="banked", n_step=128)` builds the alternative per-event
rounding -- `t_n = floor(n * t_k / dt + 0.5)` -- for a comparison arm. It is a
*different* schedule (386 instead of 388 operations, every non-frozen shell
changed), not a refinement, which is why it is a knob and not the default; it
freezes shells 0 and 1 as well, so both roundings agree on the shells that the
data cannot resolve. Because it has no fixed period it is a **step-list** spec
(`kind == "steps"`), and it needs `n_step` to truncate the lists -- a period is a
rule that needs no length, a list does.

### Step Dependence and Its Cost

The schedule is the only new state. Everything that made the uniform and
mode-dependent paths work still applies, and three properties are worth knowing
before running anything:

- **A step with no events draws no random number.** Its weights are all zero, so
  it reaches the existing strict no-op inside the refresh: the momentum is
  bit-identical and the RNG stream is untouched. A schedule that never fires
  reproduces the `c = 0` run exactly, including the accepted field and every
  reported scalar.
- **A step with equal weights is free.** It takes the existing real-space fast
  path, so a constant schedule reproduces the corresponding uniform-`c` run
  exactly. This is the strongest single compatibility test, and it is an
  equality test.
- **A sparse step is not free.** The kernel transforms the whole lattice however
  few modes it mixes, so any non-uniform step pays a full Fourier round trip.
  Measured on `16^3 x 32` with the busiest comb steps (`t = 60` and `t = 120`,
  11 shells): `0.42 s` against `0.17 s` for the uniform fast path (2 ranks;
  ratio `2.5x`), `0.55 s` vs `0.31 s` on 1 rank (`1.8x`) and `0.22 s` vs
  `0.09 s` on 4 ranks (`2.4x`) -- the ratio improves as the lattice is split,
  because the transform parallelizes while the local real-space law is already
  cheap. The comb fires on 76 of 128 steps, so the extra work is
  `76 x (0.42 - 0.17) = 19 s` per trajectory at 2 ranks, i.e. only a few percent
  of a real trajectory (it is a per-step constant, so the *fraction* falls as
  the trajectory lengthens: `+6.3 %` of a `300 s` run, `+3.4 %` of `560 s`).
  Regenerating the weights from
  the spec costs a modulo or a short list membership per shell per step, i.e.
  nothing measurable against one MD step -- the compact design is not paying for
  itself in CPU time.

  Expect an **acceptance penalty** as well. The recorded `md_time = 16`
  single-trajectory runs span the whole range of `accept_prob`, from `1.000` at
  `c = 0` down to `0.086` at `c = 0.9`, with non-monotone scatter in between
  (`0.84` at `c = 0.2`, `0.26` at `c = 0.5`, `1.000` at `c = 0.4`). Those are
  **single draws**, not acceptance *rates*, so quote them only as evidence that
  the penalty is real and large-ish at `c` near 1 -- measuring it needs an
  ensemble of trajectories. Monitor it rather than "fixing" it: it is a
  property of the adopted `delta_h - dK_refresh_sum` convention, not a bug.

The RNG labels are unchanged (`partial_refresh_momentum.{i}` per step), so a
schedule variant is a **paired** change: the same starts and the same seed
differ only in the schedule, which is what makes a comparison run interpretable.
Distinct labels also mean refreshing a later step cannot perturb an earlier one.

## API Reference

### Momentum Grid

- **`k_vectors(geo)`** → `(4, Lx, Ly, Lz, Lt)` `float64`. Component `i` is the
  physical momentum along lattice axis `i`, varying along its own axis, with
  the folded (signed) index covering `[-pi, pi)` in FFT convention:
  `k_i[n] = (2*pi/L_i) * n` for `n <= L_i/2`, else `(2*pi/L_i) * (n - L_i)`.
- **`k_squared(geo)`** → `(Lx, Ly, Lz, Lt)`, equal to
  `np.sum(k_vectors(geo)**2, axis=0)`.
- **`resolve_k_cut(geo, units)`** → `float`, `units * 2*pi/Lx`. A convenience
  for writing prescriptions: `resolve_k_cut(geo, 2)` on `Lx = 16` is
  `2*pi/8`.

`geo` must be a `qlat.Geometry`; a tuple or bare shape is rejected with
`TypeError` so the mode grid is guaranteed to match the gauge field.

### Building a `c(k)` Field

- **`generate_c_field(geo, func)`** — calls `func(k_vec)` once with the
  `(4, Lx, Ly, Lz, Lt)` momentum array and returns a regularized, C-contiguous
  `float64` field. Regularization is always applied; the output must be real
  and broadcastable to the lattice shape.
- **`regularize_c_field(c, *, in_place=False, allow_nan="raise")`** — clip to
  `[0, 1]` and enforce `c(-k) = c(k)`. `allow_nan` is `"raise"` (default) or
  `"zero"` (map non-finite entries to `0.0`, a full refresh of those modes).
  Diagnostics go to `regularize_c_field.last_report`.
- **`c_field_from_file(path)`** — load a `.npy` field and regularize it.

### Building a `c(shell, t)` Schedule

A schedule is a small dict (`{"kind": ...}`), never a weight matrix.

- **`get_shell_mask(geo, n_shells=14, d_shell=None)`** → integer array shaped
  like the lattice, entries in `[-1, n_shells-1]`. Equation (3)'s partition;
  `-1` marks the zero-momentum mode. `n_shells` counts the merged tail.
- **`schedule_from_periods(periods, n_shells=None)`** → the delta-comb spec:
  shell `s` fires at `t > 0` with `t % periods[s] == 0`; `period <= 0` freezes
  that shell (refresh interval infinity, never refreshed). The campaign uses
  `0` for shells 0 and 1 (`SHELLS_FROZEN`); an explicit `0` for any shell is honoured
  exactly — no firing step, no RNG draw, bit-identical momentum.
- **`schedule_from_steps(steps, n_shells=None)`** → the explicit-firing spec,
  `steps[s]` = the MD steps shell `s` refreshes at. An explicit list is honoured
  exactly (step `0` included), sorted and de-duplicated. This is how a schedule
  with no fixed period is represented.
- **`schedule_from_tk(*, n_shells=None, rounding="nearest", n_step=None)`** —
  the campaign comb from the measured `t_k` vector (`TK_MD_DEFAULT`,
  `TK_PERIODS_DEFAULT`, `TK_DT`, `TK_SOURCE`). Every shell in `SHELLS_FROZEN`
  (shells 0 and 1) gets period `0`, i.e. is never refreshed, and both roundings
  enforce that. `rounding="banked"` gives the rejected per-event variant as a
  step-list spec, and then **requires** `n_step` to truncate it.
- **`validate_schedule(schedule, n_shells=None)`** → a canonical copy. Raises
  `ValueError` on a non-dict, an unknown `kind`, a malformed or wrong-length
  field, a negative step, or an unsorted/duplicated step list. A schedule is
  validated, never silently repaired: a repaired schedule is a different
  algorithm. Note what is *not* checked: there is no `n_step` axis to validate,
  because the schedule has no step axis.
- **`schedule_sha256(schedule)`** → a stable sha256 over the canonical **spec**
  (not an expanded matrix). Order-independent across dict construction, so two
  equal schedules always agree. The reproducibility handle recorded in
  provenance.
- **`schedule_fire_steps(schedule, n_step)`** → per shell, the computed list of
  MD steps it refreshes at inside `n_step`. Derived, never stored.
- **`schedule_step_weights(schedule, step, n_shells=None)`** → the per-shell
  weight of one step (`1.0` / `0.0`), recomputed from the spec. This is what the
  MD loop calls once per step.
- **`schedule_n_step_hint(schedule)`** → the longest step the spec fires at, a
  lower bound on the trajectory length. The driver refuses a schedule whose
  events all fall beyond `n_step` rather than running silently unrefreshed.
- **`c_field_from_schedule(schedule, geo, step, n_shells=None)`** → the
  `float64` `c(k)` field of that step, C-contiguous and in `[0, 1]`, regenerated
  from the spec every time it is called. The one place the shell convention is
  applied: a non-uniform step freezes `k = 0`, a uniform step fills every mode.
- **`get_schedule_summary(schedule, geo=None, *, n_step=None, tk_source=None)`**
  → a JSON-serializable provenance dict: the spec (`schedule_kind`,
  `schedule_periods` / `schedule_steps`, `schedule_frozen_shells` (the shells
  with an infinite refresh interval -- shells 0 and 1 by default -- so a reader need
  not infer "never refreshed" from a zero), `schedule_sha256`, shell definition,
  `schedule_max_step_hint`), and, given `n_step`/`geo`, the schedule statistics
  (`n_refresh_ops`, `n_steps_with_refresh`, `first_refresh_step`,
  `last_refresh_step`, `max_shells_per_step`, the computed
  `schedule_fire_steps`, the per-shell mode counts and
  `frac_mode_steps_refreshed`). It records the specification and its derived
  statistics -- never an expanded matrix.

### The Refresh

**`partial_refresh_momentum_mode(gm, rng, c_field)`** → `(applied, dK, info)`.

Applies the refresh to `gm` **in place**. `applied` is `False` iff `c(k) == 0`
everywhere, in which case no random number is drawn and `gm` is bit-identical,
so runs with the refresh disabled match runs without it exactly. `dK` is
`K_after - K_before`, MPI-reduced; the caller excludes it from the Metropolis
variable. `info` holds `c_min`/`c_max`/`c_mean`, `n_modes`,
`n_modes_refreshed`, `n_modes_frozen`, `is_uniform`, `no_op` and `path`.

The Fourier route uses qlat's **distributed** FFT with `is_normalizing=True`
(the unitary convention, `norm="ortho"` in numpy terms) and works on any node
decomposition; after the transform the momentum-space modes are indexed through
`geo.xg_arr()`. The real-space fast path handles a constant `c`.

### The Driver

```python
run_hmc_cgfhmc_pure_gauge(
    gf, ga, traj, rs,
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
) -> (flag, delta_h)
```

The positional and shared keyword-only parameters mirror
`qlat.hmc_utils.run_hmc_pure_gauge` exactly, in the same order with the same
defaults; the CGFHMC-specific parameters follow.

- `gf` is updated in place on acceptance (or always with
  `is_always_accept=True`).
- Exactly one of `c_field` / `c_schedule` must be given. A schedule has no
  `n_step` axis, so it cannot be mis-aligned with the trajectory; the one refusal
  is a schedule whose events all fall beyond `n_step`, which would run without
  ever refreshing.
- `delta_h` is the **raw** trajectory value `H_final - H_initial`.
- `gauge_fix_max_iter=25` is deliberately much smaller than
  `fix_landau_gauge`'s own default of 10000: the field is re-fixed every MD
  step and starts already near Landau gauge, so only the first step after a
  cold start needs many sweeps.
- `gauge_fix_check_every=25` matches that sweep cap, so the per-step fixing
  performs **one** global reduction (on its 25th sweep) instead of 25.  The
  gauge-fixing API's own default is `10`; the driver overrides it because its
  runs are fixed-length and never converge inside 25 sweeps, which makes the
  final check free.  The per-sweep gauge updates, and therefore the fixed field,
  are bit-identical to a `check_every=1` run, since only the check is throttled
  (see `docs/qlat/qlat_gauge_fixing.md`, "Check cadence").  With
  `check_every >= max_iter` an early exit is impossible: the only check is the
  last sweep.
- `info_out`, when a dict is passed, is filled in place with `dK_sum`,
  `n_refresh_applied`, `n_step`, `n_fix`, `fix_n_iter_total`,
  `fix_n_iter_max`, `fix_n_converged`, `fix_divergence_max`, `delta_h_raw` and
  `delta_h_accept`, plus the refresh provenance `steps_applied` (the MD indices
  where the refresh ran), `n_modes_refreshed_per_step`, and -- when a table is
  used -- `c_schedule_present`, `c_schedule_kind`, `c_schedule_n_shells`,
  `c_schedule_sha256`, `c_schedule_shell_definition` and
  `c_schedule_periods` (`None` on the legacy path). The return arity stays 2.
- `is_reverse_test=True` raises `NotImplementedError` (see
  [Caveats](#caveats)).

## Example

The canonical, tested example is
[`examples-py/cgfhmc.py`](https://github.com/jinluchang/Qlattice/blob/master/examples-py/cgfhmc.py);
its test target is `cgfhmc.log`.  It runs two short thermalized chains (a
uniform `c` and a mode-dependent `c(k)`) plus the helper and
refresh-limit checks, in about 7 s under `mpiexec -n 2`.

The scheduled path has its own example,
[`examples-py/cgfhmc-shell-table.py`](https://github.com/jinluchang/Qlattice/blob/master/examples-py/cgfhmc-shell-table.py)
(target `cgfhmc-shell-table.log`), which is kept **separate** so that the
`cgfhmc` reference log stays byte-identical. It checks the shell partition
against the analysis counts, the comb statistics (388 ops on 76 of 128 steps),
the per-step field regeneration, the validation rules, the provenance record, and
-- the two that matter -- that a schedule with no events is bit-identical to the
`c = 0` run and a full-refresh schedule is bit-identical to the uniform-`c` run,
then runs a short comb chain to show the scheduled path produces a healthy
chain.

The essentials, with the parameter values that give a meaningful (mixed, neither
0 % nor 100 %) Metropolis acceptance on a small lattice:

```python
import numpy as np
import qlat as q

size_node_list = [[1, 1, 1, 1], [2, 1, 1, 1]]
q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 4])
geo = q.Geometry(total_site)
beta = 6.0
ga = q.GaugeAction(beta, 0.0)
rs = q.RngState(f"cgfhmc-{total_site.to_list()}")

# A two-zone profile: stiff low modes, hard high modes.  A CONSTANT c would
# take the real-space fast path instead.
k_cut = q.resolve_k_cut(geo, 1)
c_field = q.generate_c_field(
    geo, lambda kv: np.where(np.sum(kv ** 2, axis=0) <= k_cut ** 2, 0.2, 0.436)
)

gf = q.GaugeField(geo)
gf.set_rand(rs.split("init"), 0.3, 2)
gf.unitarize()

# Thermalize with real Metropolis (is_always_accept would drive the action
# uphill and the field would never equilibrate).
traj = 0
for _ in range(8):
    traj += 1
    q.run_hmc_cgfhmc_pure_gauge(
        gf, ga, traj, rs.split("run_hmc_cgfhmc_pure_gauge"),
        c_field=c_field, n_step=3, md_time=1.0,
    )

info = {}
flag, delta_h = q.run_hmc_cgfhmc_pure_gauge(
    gf, ga, traj + 1, rs.split("run_hmc_cgfhmc_pure_gauge"),
    c_field=c_field,
    n_step=3,
    md_time=1.0,
    info_out=info,
)
q.displayln_info(
    f"flag={flag} delta_h={delta_h:.6f} "
    f"dK={info['dK_sum']:.3f} accept={info['delta_h_accept']:.3f} "
    f"fix iterations={info['fix_n_iter_total']}"
)

q.end_with_mpi()
```

### Choosing `md_time` and `n_step`

On a small lattice the raw `delta_h` is dominated by the kinetic-energy
fluctuation: `E[K] = 16 V` and `std(K) = 8 sqrt(V)`, so on `4^4` the kinetic
term alone has a spread of order 64.  A long trajectory with a coarse step size
therefore accumulates a large energy violation and every proposal is rejected.

The example uses `md_time = 1.0` with `n_step = 3` (i.e. `dt = 1/3`), which
keeps `|delta_h_accept|` of order 1–2 and the acceptance mixed (measured
roughly 40 %–50 % depending on the chain and the `c` profile) instead of
always-reject or always-accept.  Note that the raw `|delta_h|` is much larger
(order 45–90), because the refresh injects a kinetic change that the Metropolis
variable removes: what governs acceptance is `|delta_h_accept|`, not
`|delta_h|`.

The step size is deliberately **coarse**.  The 4th-order force-gradient
integrator conserves energy so well that a small `dt` drives the Metropolis
variable itself to machine-noise territory: with the insertion point at the
step boundary, `|delta_h_accept|` scales as `dt^4` (measured on `4^4`,
`beta = 6.0`, `md_time = 0.25`: `3.8e-2` at `dt = 0.125`, `2.4e-3` at
`0.0625`, `1.4e-4` at `0.03125`, `3.6e-7` at `0.0078`).  A recorded
`|delta_h_accept|` of order `1e-5` would be a difference of two `O(50)` numbers,
so a *relative* comparison against a committed reference would be mostly
round-off.  `dt = 1/3` is therefore chosen so that every recorded float stays
well away from zero, matching the "no near-zero quantity with a relative
epsilon" rule.

Two related points from the example's measured behaviour:

- Thermalize with a **real Metropolis** chain.  Using `is_always_accept=True`
  for the thermalization drives the gauge action monotonically uphill, and the
  field never reaches equilibrium (the plaquette stays at its unit-start
  value).  With a random start and Metropolis thermalization the chain
  equilibrates and the acceptance is meaningful.
- The per-step fixing is called with `gauge_fix_max_iter=25` and
  `gauge_fix_check_every=25` (one reduction per step), both far below the
  `fix_landau_gauge` defaults of 10000 and 10.  On a cold field it will
  report `converged=False` (a fully converged Landau fix needs ~150 sweeps on
  `4^4`); this is expected and matches the validated experimental runs, which
  also used `fix_iter=25` and recorded no converged step.  The divergence still
  drops by several orders of magnitude per step, and the fixing is a
  re-projection of an already nearly-fixed field.

### What the example records

`examples-py/cgfhmc.py` is a log-comparison test: every entry below is compared
against the committed `examples-py/cgfhmc.log.json` by
`q.check_log_json(__file__, check_eps=1e-8)`, and the pass/fail marker is the
single final `CHECK: finished successfully.` line.

- **Floats** (`q.json_results_append(name, value, eps)`): `mean |delta_h|`,
  `mean |delta_h_accept|`, `dK_sum mean abs`, `plaq mean`, and the applied
  `c_min`/`c_max`/`c_mean`.  Absolute values only — a signed mean of `delta_h`
  can land near zero, where a *relative* epsilon is meaningless.
- **c-field / refresh diagnostics**: `c is uniform = ...` names the route the
  refresh actually took (real-space fast path vs Fourier), taken from
  `partial_refresh_momentum_mode`'s own `info` on a throwaway probe momentum, so
  it is the driver's report rather than a re-derivation.  The probe uses its own
  `RngState`, so the chain's random stream is untouched.
- **Counters and flags as strings**, never as fabricated floats: the accept
  count (`accepted = n/10`), `gauge fixations`, `fix steps converged`, whether
  the refresh ran on every MD step, and the `is_reverse_test` guard.
- `OMP_NUM_THREADS=1` / `OMP_DYNAMIC=false` are pinned at the very top, before
  `import qlat`, so the distributed FFT used by the mode-dependent refresh is
  deterministic across runs and machines of the same build.

The example deliberately exercises two chains — a constant `c` (the fast path)
and a two-zone `c(k)` (the Fourier path) — both from a random start with a real
Metropolis warm-up, so `is_always_accept` never hides a broken acceptance.  The
run is deterministic: repeated invocations produce a byte-identical `.log.json`.
