# Canonical Gauge-Fixed HMC (`qlat_ref.cgfhmc`)

Canonical pure-gauge HMC with a **Landau gauge-fixing projection after every
molecular-dynamics step** and a **Fourier-mode-dependent partial momentum
refresh**.  It mirrors `qlat.cgfhmc`, so the names, argument order, defaults and
mutation semantics are `qlat`'s.

The plain trajectory driver it builds on is documented in
[`qlat_hmc.md`](qlat_hmc.md); this page covers only what CGFHMC adds.

## Algorithm

One trajectory is `run_hmc_pure_gauge` with two insertions per MD step, both at
the **same symmetric phase point** — strictly after the step's last integrator
sub-update and before the next step's first one:

1. **Landau gauge fixing** of both the links and the momentum.  The fixing does
   not mutate the field: `gt, info = fix_landau_gauge(gf0, ...)` returns a
   transformation with `gt * gf0` the fixed field, and the canonical update is

   $$
   U \leftarrow g\,U, \qquad P \leftarrow g\,P,
   \tag{1}
   $$

   where the second is the same-site adjoint action (no shift), so the momentum
   stays in the same gauge slice as the links.

2. **Partial momentum refresh**, per Fourier mode,

   $$
   P_k \leftarrow \sqrt{1-c(k)^2}\,P_k + c(k)\,\xi_k ,
   \tag{2}
   $$

   with $\xi$ a Gaussian momentum of the same ensemble.  See
   [below](#the-refresh).

The refresh deliberately replaces momentum, so its kinetic change must **not** be
charged to the Metropolis test.  With

$$
dK_{\text{sum}} = \sum_{\text{steps}} \bigl[ K_{\text{after}} - K_{\text{before}} \bigr],
\qquad K = \texttt{gm\_hamilton\_node}(P),
\tag{3}
$$

the accept variable is

$$
\Delta H_{\text{accept}} = \Delta H - dK_{\text{sum}} .
\tag{4}
$$

The **returned** `delta_h` is nevertheless the raw trajectory value
$H_{\text{final}} - H_{\text{initial}}$, exactly as `run_hmc_pure_gauge` defines
it, so the two drivers stay comparable.  `delta_h_accept` is
algorithm-internal and is reported only through `info_out`.

## The refresh

`c` is the **fresh-noise weight**, not the correlation:

| `c(k)` | meaning |
| --- | --- |
| `0` | the mode is frozen — no refresh at all |
| `1` | the mode is completely resampled |
| in between | retained autocorrelation $\sqrt{1-c^2}$ |

The design is a consequence of `c` being the *noise* fraction: both terms carry
the same per-mode variance, so each mode keeps it,

$$
E\lvert P'_k\rvert^2 = (1-c(k)^2)\sigma_m^2 + c(k)^2\sigma_m^2 = \sigma_m^2 ,
\tag{5}
$$

and the map is stationary for the Gaussian momentum ensemble.  Differing from
the uniform refresh only in the **mode-dependent decorrelation rate**, it lets
the ultraviolet modes — which dominate the force and the integrator error — be
decorrelated differently from the infrared ones.

A constant $c(k) = c$ reduces exactly to the uniform
(Ornstein–Uhlenbeck) law applied in real space, and that case is detected and
handled there directly: the mixing commutes with the (linear, orthonormal)
Fourier transform, so the result is mathematically identical and no transform is
performed.  Every other field is mixed mode by mode in Fourier space.
`info["path"]` records which route was taken.

The transform uses `numpy.fft` with `norm="ortho"` (unitary, a factor
$1/\sqrt{N}$ each way).  That is the only convention under which multiplying per
mode by $\sqrt{1-c^2}$ and $c$ preserves the variance; with any other
normalisation the noise and the momentum would carry different factors.

### The strict no-op

With $c(k) = 0$ everywhere the refresh **draws no random number** and leaves the
momentum bit-identical.  A frozen mode therefore costs nothing and cannot
disturb any stream.  This is a contract, not an optimisation:
`partial_refresh_momentum_mode` returns `(False, 0.0, info)` with
`info["no_op"] = True`, and the test suite compares the `RngState` before and
after to pin it.

## The c(k) field

`c` is a plain real `numpy` array of `float64`, shaped `(Lx, Ly, Lz, Lt)`, one
entry per Fourier mode.  There is no field type for it: it lives in Fourier
space, which no `qlat` field does.

!!! note "Two different axis orders in this package"
    The site axes of a field array are `(Nt, Nx, Ny, Nz)` — time first, as
    [`qlat_gauge.md`](qlat_gauge.md) documents for `U[mu, t, x, y, z, ...]`.  The
    `c(k)` field instead follows `Geometry::total_site`, which is
    `(Lx, Ly, Lz, Lt)`.  Do not "fix" one into the other: the mode grid must
    match `qlat`'s FFT mode indexing, and the site axes must match the field
    buffer.

### Mode grid and folding

Mode *indices* run over $n_i \in [0, L_i)$, but the *physical momentum*
attached to index $n$ is the folded (signed) one,

$$
k_i(n) = \frac{2\pi}{L_i} \times
\begin{array}{ll}
n_i & n_i \le L_i/2 \cr
n_i - L_i & \text{otherwise}
\end{array}
\tag{6}
$$

covering $[-\pi, \pi)$ in the FFT convention, with the Nyquist index $L_i/2$
included.

Folding is what makes a profile in $k^2$ physically meaningful: in a discrete
Fourier transform index $n$ and index $n - L$ denote the same momentum, so
without it a two-zone prescription would be applied to the wrong half of each
axis.  `k_vectors(geo)` returns the four components on this grid and
`k_squared(geo)` their sum of squares.

The *central-inversion partner* of index $n$ is $(-n) \bmod L$.  For one axis
that is `c[L-1-n]` reversed and then rolled by one — index `0` stays put and the
rest reverse — so the order is **flip then roll**.

### Why c must be real, even and bounded

$P_\mu(x) = i \sum_a \phi_a(x) T_a$ with the eight $\phi_a$ **real**, and the
component fields are transformed independently.  A real spectrum obeys
$X_{-k} = \overline{X_k}$, and mixing preserves that Hermitian symmetry only for
**even** coefficients,

$$
X'_{-k} = c(-k)X_{-k} + s(-k)\xi_{-k} = c(k)\overline{X_k} + s(k)\overline{\xi_k}
= \overline{X'_k}
\quad\text{iff } c(-k) = c(k),
\tag{7}
$$

with $s(k) = \sqrt{1-c(k)^2}$, which is even whenever $c$ is.  Odd coefficients
would make the inverse transform complex and break both anti-Hermiticity and
tracelessness.  For the same reason the scale factor must not be complex, so
$0 \le c \le 1$.

`regularize_c_field` enforces both conditions — **clipping** (not rescaling)
into $[0,1]$ so an out-of-range prescription is visibly saturated, and
**averaging** with the central-inversion partner, the least-squares projector
onto even fields.  NaN and infinity are refused by default rather than passed
through; `allow_nan="zero"` maps them to `0.0`, i.e. to a frozen mode, and
counts them.

Every consumer re-checks the invariants and raises rather than silently
repairing its input, so a hand-built field cannot be misapplied.

## The compact `c(shell, t)` schedule

`c_field` is one field for the whole trajectory.  Its sibling **`c_schedule`** is
a *specification* of how the weight depends on the MD step -- **not** a stored
`(n_shells, n_step)` matrix.  At each step the per-shell weights are regenerated
from that spec, expanded through the shell mask into a per-mode `c(k)` field, and
handed to the **unchanged** refresh.

```python
schedule = qr.schedule_from_tk()            # the campaign comb (14 integers)
cgfhmc.run_hmc_cgfhmc_pure_gauge(
    gf, ga, traj, rs, c_schedule=schedule, n_step=128, md_time=16.0,
)
```

Nothing of length `n_step` is ever built, cached or written: the schedule stays
14 integers (or a few hundred for a non-periodic one), the per-mode field is
recomputed once per MD step, and the provenance records the *spec*.  The
description of a run therefore stays small, one spec serves any trajectory
length, and a stored matrix cannot drift from the code that would have generated
it.

`c_field` and `c_schedule` are mutually exclusive and one of them is required:
the driver raises `ValueError` rather than guessing.  `c_schedule=None` (the
default) is the historical path **exactly**.

A schedule is a dict with a `kind` (see `validate_schedule`):

- **`kind == "periods"`** -- a fixed period per shell (`schedule_from_periods`).
  Shell `s` refreshes on every `t > 0` with `t % period[s] == 0`; `period <= 0`
  freezes the shell (infinite refresh interval, never refreshed).  This is the
  campaign comb, and it freezes shells 0 and 1.
- **`kind == "steps"`** -- explicit firing steps per shell
  (`schedule_from_steps`), honoured exactly (step `0` included).  Needed when the
  schedule has no fixed period, notably the per-event ("banked") rounding of
  `t_k`.  Still 386 integers, still no matrix.

### The shell partition

A shell is a bin of `|k|` on the folded momentum grid,

$$
s(k) = \min\left(\left\lfloor |k| / D + 10^{-9} \right\rfloor,\ n_{\text{shells}} - 1\right),
\qquad D = 2\pi / L_x ,
\tag{8}
$$

which is the **analysis** partition of the campaign
(`tmp/hmc-test/analysis/autocorr_core.py`), not a library invention.  On
`16^3 x 32` the per-shell mode counts are
`[2, 130, 574, 1758, 3406, 6702, 10558, 17090, 21456, 23816, 20848, 14438,
7200, 3093]`, summing to `V - 1 = 131071`; shell 13 is the merged tail.

The **zero-momentum mode belongs to no shell**, so the decomposition covers the
131071 non-zero modes and leaves that one mode out.  `get_shell_mask` labels it
`-1`, and `c_field_from_schedule` sets its weight to `0` for every **non-uniform**
step.  To be precise about what that means: `k = 0` is a perfectly **dynamical**
momentum mode, carrying a full `(mu, 3, 3)` block in the Fourier momentum array,
and it evolves under HMC exactly like every other mode.  What we choose is only
**not to refresh it**: `c(k = 0, t) = 0` is the strict no-op (no RNG draw, the
mode keeps its momentum bit for bit).  It is excluded from the *schedule* by
choice -- a per-shell period has no meaning for a mode in no shell -- not because
it is non-dynamical or physically frozen.

A **uniform** step is the one exception that fills every mode including `k = 0`;
that is what makes a constant schedule reproduce a constant `c_field` exactly
(both then take the real-space fast path), which is the compatibility guarantee
that pins the mechanism.

The `c(k)` array always has a `k = 0` slot: it is shaped like the lattice
(`131072` entries on `16^3 x 32`), the shell mask covers `131071` of them, and the
remaining entry is written `0.0` by the expansion.  The refresh kernel iterates
over **all** modes (uniformly over its local sites), so it sees `k = 0` too --
with weight `0`, which is what makes it a no-op for that mode.

Because the partition is built from `|k|` it is closed under `k -> -k`, so the
expanded field is **bitwise** even and needs no regularizing.

### The delta comb

The campaign schedule fully refreshes shell `s` at integer multiples of its own
first `+ -> -` zero-crossing time `t_k` and freezes it elsewhere,

$$
c(s, t) = \sum_{n \geq 1} \delta\!\left(t - n\, t_k(s)\right),
\qquad t = 0, 1, \ldots, n_{\text{step}} - 1 ,
\tag{9}
$$

in MD-step units.

Step `t` is applied **after MD step `t` completes**, i.e. at MD time
`(t+1) dt`.  Step `0` is a live step, but the period rule above starts each
shell's event train at the first period multiple (`t >= 1`), the approved
convention -- the campaign schedule counts `t_k` from the first `C(tau)`
crossing, so its first refresh lands at `t = t_k`, not at `t = 0`.  Any step a
schedule does fire at is honoured, and `schedule_from_steps` can target step `0`
explicitly if that is ever wanted.

`t_k` is the first `+ -> -` zero crossing of the ensemble-mean **force** shell
autocorrelation `C(tau)` of the 11-trajectory `c = 0` ensemble (`16^3 x 32`,
`beta = 6.0`), measured with the `t = 0` global-ratio estimator, interpolated on
the `dt = 0.125` grid and rounded to integer MD steps.  The source artifact is
`tmp/hmc-test/results/t8-t3/refresh-intervals-from-force-zero/`; the earlier
default comb rounded the corresponding **momentum** crossing instead and is
superseded -- the force curves cross earlier, so the current schedule has 1.43x
the refresh operations and 1.48x the mode-weighted work of the old one.
**Shells 0 and 1 are frozen**: neither has a resolved crossing inside the
64-step (8 MD) measurement window (shell 0 keeps `mean_C > 0` with minimum
`+0.604568` at `tau = 63`; shell 1 is `+0.203183` at `tau = 64`), so their
refresh interval is infinity, written as period `0`, and they are never
refreshed.

| shell | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `t_k` (steps) | -- | -- | 9 | 6 | 5 | 5 | 4 | 4 | 4 | 3 | 3 | 3 | 3 | 3 |
| period used | **0** | **0** | 9 | 6 | 5 | 5 | 4 | 4 | 4 | 3 | 3 | 3 | 3 | 3 |

Shell 0's `t_k` is stored as infinity and shell 1's crossing is only bounded
below by 65 steps; `TK_MD_DEFAULT` records both as `math.inf`.  A completeness
variant with shell 1 at period 65 (the first possible firing beyond the window)
is recorded with the artifact and is **not** the default.

The freeze is a deliberate rule and is applied at every layer:
`SHELLS_FROZEN = (0, 1)`, `TK_PERIODS_DEFAULT[:2] == (0, 0)`,
`schedule_from_tk()['periods'][:2] == (0, 0)`, an empty firing list for both
shells, and no shell-0 or shell-1 mode ever receives a non-zero weight.  Their
modes are perfectly **dynamical** fluctuations -- real momentum modes that evolve
under HMC like every other mode -- and the freeze is only a *choice not to
refresh them*: `c = 0` is the strict no-op, so they keep their momentum bit for
bit.  This is the same choice made for `k = 0`, which belongs to no shell at all:
neither shell's crossing is resolved by the data, so freezing removes the guess
rather than hiding it in a rounding choice.

On `n_step = 128` that gives **388 `(shell, step)` refreshes over 76 of the 128
steps**, the first at `t = 3`, the last at `t = 126`, at most 11 shells together
(at `t = 60` and `t = 120`), touching 28.2 % of the mode-steps.  Shell 9 is the
closest to a rounding boundary (`t_k = 3.474` steps, just below the 3.5 cut, so
it rounds down to 3), followed by shell 2 (`8.535` steps, just above the
8.5 cut, rounding up to 9).
`schedule_from_tk(rounding="banked", n_step=128)` builds the rejected per-event
rounding (386 operations, every non-frozen shell different) for one comparison
arm; it freezes shells 0 and 1 as well, so both roundings agree on the shells the
data cannot resolve.  With no fixed period it is a **step-list** spec, and it
needs `n_step` to truncate the lists.

### Step dependence, its cost, and its meaning

- **A step with no events draws no random number**: its weights are all zero, so
  it reaches the existing strict no-op, the momentum stays bit-identical and the
  stream is untouched.  A schedule that never fires reproduces the `c = 0` run
  exactly.
- **A uniform row is free**: it takes the real-space fast path, so a constant
  table reproduces the uniform-`c` run exactly.  This is the strongest single
  compatibility test and it is an equality test.
- **A sparse row is not free**: the transform covers the whole lattice however
  few modes are mixed, so a non-uniform row costs a full Fourier round trip.
  Measured on `16^3 x 32` with the busiest comb rows (`t = 60` and `t = 120`,
  11 shells): `0.42 s` against `0.17 s` for the uniform fast path (2 ranks,
  `2.5x`), `0.55 s` vs `0.31 s` on 1 rank and `0.22 s` vs `0.09 s` on 4 ranks.
  The comb fires on 76 of 128 steps, so the extra work is ~`19 s` per trajectory
  at 2 ranks -- a few percent, and a *decreasing* fraction as the trajectory
  lengthens (the refresh is not the dominant cost; the Landau fixing and the
  force are).  An **acceptance penalty** is expected: the recorded
  single-trajectory `md_time = 16` runs span `accept_prob` from `1.000` at
  `c = 0` down to `0.086` at `c = 0.9`, with non-monotone scatter in between --
  single draws, not rates.  Monitor it; it is a property of the adopted
  `delta_h - dK_refresh_sum` convention, not a bug.

The RNG labels are unchanged (`partial_refresh_momentum.{i}` per step), so a
schedule variant is a **paired** change and refreshing a later step cannot
perturb an earlier one.

### Exactness: what a table does and does not preserve

Every individual refresh is **exactly** Gaussian-preserving, mode by mode, for
**any** deterministic `c(k)` -- 0/1 included -- because both terms carry the same
per-mode variance (Equation 5).  There is no `c`-dependent Jacobian, and the
`applied`-gated `dK_sum` already accounts for a step whose weight jumps
`0 <-> 1`.

The **composite** algorithm is exact HMC **only for a uniform `c`**.  A comb is
the most mode-dependent member of the family and inherits the adopted
`delta_h - dK_refresh_sum` convention in full: it is supported empirically, not
proven.  **Do not call the comb an exact HMC algorithm.**  `t_k` is a *tuning*
input, never a correctness input -- a wrong period changes only the decorrelation
rate -- which is why the schedule is robust to the uncertainty in its extraction.

With a schedule the within-trajectory process is **time-inhomogeneous**: the
per-step kernel alternates between "no refresh" and "rewrite these shells with
fresh noise", and the forcing is periodic *per shell*.  The combined period is
`lcm(t_k) = 180` steps, more than a 128-step trajectory, so the schedule never
repeats inside one trajectory.  The momentum **marginal** stays
stationary, but a two-point function depends on `(t, tau)`, not on `tau` alone.
A naive `C(tau)` is therefore a legitimate **comparative** statistic -- same
estimator, same starts, same seeds -- but it is **not** an equilibrium
autocorrelation and must never be quoted as `tau_int`.  Report it
phase-resolved, binned modulo each shell's `t_k`.

## API

```python
k_vectors(geo)                     # (4, Lx, Ly, Lz, Lt) float64 mode grid
k_squared(geo)                     # (Lx, Ly, Lz, Lt) float64, == sum(k_vectors**2, axis=0)
resolve_k_cut(geo, units)          # momentum threshold in units of 2*pi/Lx
regularize_c_field(c, *, in_place=False, allow_nan="raise")
generate_c_field(geo, func)        # call func(k_vectors(geo)) once and regularize
c_field_from_file(path)            # load a .npy field and regularize it
get_shell_mask(geo, n_shells=14, d_shell=None)      # |k| shell index per mode
schedule_from_periods(periods, n_shells=None)       # fixed period per shell (0 = frozen)
schedule_from_steps(steps, n_shells=None)           # explicit firing steps
schedule_from_tk(*, n_shells=None, rounding="nearest", n_step=None)  # shells 0,1 frozen
validate_schedule(schedule, n_shells=None)          # never repairs
schedule_sha256(schedule)          # reproducibility handle (over the SPEC)
schedule_fire_steps(schedule, n_step)               # computed per-shell steps
schedule_step_weights(schedule, step, n_shells=None)  # per-shell 0/1 weights
schedule_n_step_hint(schedule)     # longest firing step (a length lower bound)
c_field_from_schedule(schedule, geo, step, n_shells=None)  # REGENERATED field
get_schedule_summary(schedule, geo=None, *, n_step=None, tk_source=None)
partial_refresh_momentum_mode(gm, rng, c_field)     # -> (applied, dK, info)
run_hmc_cgfhmc_pure_gauge(gf, ga, traj, rs, *, c_field=None, c_schedule=None,
                          is_reverse_test=False, n_step=6, md_time=1.0,
                          is_always_accept=False, gauge_fix_max_iter=25,
                          gauge_fix_eps=1.0e-10, gauge_fix_alpha=0.1,
                          gauge_fix_check_every=25,
                          info_out=None)            # -> (flag, delta_h)
```

The driver's first four parameters and the next four keyword-only ones are
`run_hmc_pure_gauge`'s, in the same order and with the same defaults, so the two
are interchangeable; the CGFHMC-specific parameters come after them.

`c_field` and `c_schedule` both default to `None`, and exactly one must be given:
the driver raises `ValueError` rather than assuming a prescription.  A schedule has
no `n_step` axis, so it cannot be mis-aligned with the trajectory; the one refusal
is a schedule whose events all fall beyond `n_step`, which would run without ever
refreshing.

`gauge_fix_max_iter=25` is deliberately much smaller than
`fix_landau_gauge`'s own default.  The field is re-fixed every MD step and
starts already near Landau gauge, so only the first step of a cold chain is
expensive.

`gauge_fix_check_every` defaults to `25`, i.e. to `gauge_fix_max_iter`, while
the gauge-fixing API's own default is `10`.  The reason is the fixed sweep cap:
the per-step fixing is a projection, it is not supposed to converge, and the
convergence test therefore never fires within 25 sweeps.  Checking only the last
of the 25 sweeps turns the 25 global reductions of a step into **one**, and the
fixed field is bit-identical because no gauge update is skipped.  A side effect
is that an early exit is impossible while `check_every >= gauge_fix_max_iter`:
the unique check is already the last sweep, so `converged` is true only if that
sweep reaches `eps`.  Set a smaller `gauge_fix_check_every` if the per-step
fixing should be able to stop early (it never does in practice for a
near-fixed field followed by a drift).

`info_out`, when given, is filled in place with `dK_sum`,
`n_refresh_applied`, `n_step`, `n_fix`, `fix_n_iter_total`, `fix_n_iter_max`,
`fix_n_converged`, `fix_divergence_max`, `delta_h_raw` and `delta_h_accept`, plus
the refresh provenance `steps_applied` and `n_modes_refreshed_per_step`, and --
when a schedule is used -- `c_schedule_present`, `c_schedule_kind`,
`c_schedule_n_shells`, `c_schedule_sha256`, `c_schedule_shell_definition` and
`c_schedule_periods` (`None` on the legacy path).  The return arity stays two.

### Example

```python
import numpy as np
import qlat_ref as qr
from qlat_ref import cgfhmc

geo = qr.Geometry(qr.Coordinate([16, 16, 16, 32]))
# Stiff infrared modes, aggressively refreshed ultraviolet ones.
threshold = cgfhmc.resolve_k_cut(geo, 1)
c = cgfhmc.generate_c_field(
    geo, lambda kv: np.where(np.sum(kv**2, axis=0) <= threshold**2, 0.3, 0.95)
)

gf = qr.GaugeField(geo)
gf.set_rand(qr.RngState("start"), 0.1, 2)
rs = qr.RngState("chain")
for traj in range(1, 11):
    info_out = {}
    flag, delta_h = cgfhmc.run_hmc_cgfhmc_pure_gauge(
        gf, qr.GaugeAction(6.0, 0.0), traj,
        rs.split("run_hmc_cgfhmc_pure_gauge"),
        c_field=c, n_step=64, md_time=4.0, info_out=info_out,
    )
    print(traj, flag, gf.plaq(), info_out["delta_h_accept"])
```

## RNG tree

The tree is `run_hmc_pure_gauge`'s with one extra consumer:

```
rs.split(str(traj))
├── .split("set_rand_gauge_momentum")             the momentum
├── .split("partial_refresh_momentum_base")       the refresh
│     └── .split(f"partial_refresh_momentum.{i}") per MD step i
└── .split("metropolis_accept")                   the accept draw
```

The streams are independent on purpose: a rejected trajectory does not disturb
the momentum or the refresh stream.

## Limitations

### Single process

`numpy.fft` is a global transform, so the refresh requires the whole lattice on
one node.  `qlat`'s `mk_fft` is a distributed FFT and runs under MPI, and its
example runs at `-n 2`.  The signatures and defaults are identical regardless;
only the parallel decomposition differs.

### `is_reverse_test` is not supported

The gauge-fixing projection is not part of the Hamiltonian flow, and it discards
the phase-space information a reverse test relies on: two gauge copies of the
same configuration fix to fields that are gauge-equivalent but *different*
representatives, because `gt` is not unique.  A CGFHMC trajectory is therefore
**not time reversible**.  Measured in this package, one trajectory forward with
`md_time = +1` and backward with `md_time = -1` returns to

| fixing | reverse $\lvert \Delta U \rvert$ | reverse $\lvert \Delta P \rvert$ |
| --- | --- | --- |
| off | `1.2e-15` | `2.9e-15` |
| on | `4.2e-01` | `7.8e-01` |

The keyword is kept so the signature matches `run_hmc_pure_gauge`, but passing
`True` raises `NotImplementedError` rather than returning a meaningless verdict.

## Tests

`tests/test_cgfhmc.py` pins every function — the mode grid and its folding, the
regularizer, the refresh laws and the driver — against independently computed
values and against the golden chains in `tests/data/cgfhmc-vectors.json`, which
was generated from a live `qlat` build.  Tolerances are absolute where a
quantity can legitimately be zero.

`tests/test_cgfhmc_slow.py` covers what only statistics or a larger lattice can
show: ensemble stationarity, chain health, that the mode dependence really
changes the trajectory, a lattice whose four extents all differ, and the
field/refresh invariants repeated on `4^4`.  It runs in the default suite with
reduced trajectory/sample counts.

```bash
cd qlat-ref
python3 -m pytest tests/test_cgfhmc.py
python3 -m pytest tests/test_cgfhmc_slow.py
```

`qlat/tests/test_ref_parity.py` additionally compares the two implementations
value for value — the `c(k)` grid and its folding, the regularizer, both refresh
paths — and asserts that the `is_reverse_test` message is byte-identical.  That
module is part of `qlat`'s suite and treats `qlat_ref` as an unconditional
check-time dependency; a missing `qlat_ref`, or an installed `qlat` that
predates the CGFHMC module, fails the check rather than skipping, so this
package stays testable with `numpy` alone.

The `c(k)` grid, the regularizer and the refresh are also pinned against the
committed golden chains, so an implementation error is caught without a live
`qlat`.
