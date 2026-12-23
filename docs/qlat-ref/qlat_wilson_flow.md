# `qlat_ref.wilson_flow` — Wilson Flow, Stout Smearing and Energy Density (NumPy Reference)

Source: `qlat-ref/qlat_ref/wilson_flow.py` and
`qlat-ref/qlat_ref/wilson_flow_utils.py`

> **Note:** Update this document when updating the source files.

## Outline

1. [Overview](#overview)
2. [Input Types and Conventions](#input-types-and-conventions)
3. [Stout Smearing](#stout-smearing)
4. [Wilson Flow Step](#wilson-flow-step)
5. [Energy Density](#energy-density)
6. [`FieldRealD` Layout](#fieldreald-layout)
7. [The Flow Driver](#the-flow-driver)
8. [Mutation Semantics and Deviations](#mutation-semantics-and-deviations)
9. [Self-Checks](#self-checks)

---

## Overview

`qlat_ref.wilson_flow` and `qlat_ref.wilson_flow_utils` are the pure-NumPy
reference for the Wilson flow and global stout smearing of `qlat`, mirroring
qlat's module split.  The force, the matrix exponential, the Gram-Schmidt
unitarization and the clover leaf are the same routines the HMC uses
(`qlat_ref.hmc`, `qlat_ref.mat`).

| Function | Module | Signature |
|---|---|---|
| `gf_stout_smear` | `wilson_flow` | `(gf, step_size, num_step=1)` |
| `gf_wilson_flow_step` | `wilson_flow` | `(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None)` |
| `gf_energy_density` | `wilson_flow` | `(gf)` |
| `gf_energy_density_field` | `wilson_flow` | `(gf)` |
| `gf_wilson_flow` | `wilson_flow_utils` | `(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0, wilson_flow_integrator_type=None)` |

`gf_wilson_flow_step` returns a **new** `GaugeField` and does not modify its
input.  `gf_wilson_flow` mutates its input **in place** and returns the list of
energy densities recorded after each sub-step, exactly like qlat.

## Input Types and Conventions

A link field is the array `U` of shape `(4, L0, L1, L2, L3, NC, NC)` with
`NC = 3`; `U[mu]` is the site field of links in direction `mu`, and component 3
is **time**.  Every function accepts a `GaugeField` or a plain NumPy link array
of that shape (the documented array bridge).  The field-returning functions
always return a `GaugeField`; accepting a plain array is an **input-type
extension** over qlat.

The plaquette and rectangle staple sums (`_get_plaq_staple`,
`_get_rect_staple`) and the Wilson-line path helper (`_get_wilson_line`) are
the same ones the HMC force uses, so the flow force and the HMC force agree.
Shifts are periodic.

## Stout Smearing

From the six-staple sum `S_mu(x) = _get_plaq_staple(U, mu)`, one stout step
forms

$$
F_\mu(x) = -U_\mu(x)\, S_\mu(x)^\dagger
\tag{1}
$$

and takes its anti-Hermitian traceless part.  Write `ah(M)` for
`get_traceless_antihermitian_part(M)`, as in the HMC page; then

$$
G_\mu(x) = \operatorname{ah}\bigl(F_\mu(x)\bigr),
\tag{2}
$$

then evolves every link by

$$
U'_\mu(x) = \operatorname{unitarize}\left(
    \exp(\varepsilon\, G_\mu(x))\, U_\mu(x)\right).
\tag{3}
$$

The step is repeated `num_step` times (`num_step <= 0` returns an unchanged
copy).  Repeated stout steps with step size `epsilon` are exactly repeated
Euler Wilson-flow steps with `c1 = 0` (verified to machine precision), because
both use the same force projection and matrix-exponential evolution.

## Wilson Flow Step

The flow force is qlat's `set_wilson_flow_z` with the gauge action
`GaugeAction(3.0, c1)`: for each direction,

$$
Z_\mu(x) = \operatorname{ah}\left(
    -U_\mu(x)\, S_\mu^{c1}(x)^\dagger\right),
\tag{4}
$$

where `S_mu^{c1} = (1 - 8 c1) S^P_mu + c1 S^R_mu` is the weighted plaquette
plus `1 x 2` rectangle staple sum (`S^R_mu` is omitted when `c1 == 0`).  The
single-link evolution is qlat's `gf_evolve`:

$$
\operatorname{evolve}(U, Z, \varepsilon)_\mu(x)
= \operatorname{unitarize}\left(
    \exp(\varepsilon\, Z_\mu(x))\, U_\mu(x)\right).
\tag{5}
$$

`wilson_flow_integrator_type=None` and `"runge-kutta"` use qlat's three-stage
scheme, with `Z_0 = Z(U)`:

$$
W_1 = \operatorname{evolve}\left(U, \tfrac{1}{4} Z_0, \varepsilon\right)
\tag{6}
$$

$$
W_2 = \operatorname{evolve}\left(
    W_1, \tfrac{8}{9} Z_1 - \tfrac{17}{36} Z_0, \varepsilon\right)
\tag{7}
$$

$$
U' = \operatorname{evolve}\left(
    W_2, \tfrac{3}{4} Z_2 - \tfrac{8}{9} Z_1 + \tfrac{17}{36} Z_0,
    \varepsilon\right)
\tag{8}
$$

where `Z_1 = Z(W_1)` and `Z_2 = Z(W_2)`.  `"euler"` uses the single Euler
step `evolve(U, Z_0, epsilon)`.  The arithmetic order of the coefficients
matches qlat's C++ implementation (`(1/4)*Z_0`, then `*(17/9)` for the stored
term, etc.), so the two agree to rounding.

An unknown `wilson_flow_integrator_type` raises `ValueError` (both packages
raise identically; accepted values are `None`, `"runge-kutta"` and
`"euler"`).  The input field is never modified by `gf_wilson_flow_step`; the
returned field is new and the input buffer is untouched.

## Energy Density

For each pair `0 <= mu < nu < 4`, the clover leaf is the average of the four
signed Wilson-line plaquettes around the site:

$$
C_{\mu\nu}(x) = \frac{1}{4}\Big(
    W(\mu,\nu,-\mu-1,-\nu-1) + W(-\mu-1,-\nu-1,\mu,\nu)
    + W(\nu,-\mu-1,-\nu-1,\mu) + W(-\nu-1,\mu,\nu,-\mu-1)\Big),
\tag{9}
$$

where `W` is qlat's `_get_wilson_line` path product.  The per-site energy
density is

$$
g_{\mu\nu}(x) = \operatorname{ah}\bigl(C_{\mu\nu}(x)\bigr)
\tag{10}
$$

$$
E(x) = -\sum_{0 \le \mu < \nu < 4} \operatorname{Re}
       \operatorname{Tr}\left(g_{\mu\nu}(x)\, g_{\mu\nu}(x)\right).
\tag{11}
$$

`gf_energy_density_field(gf)` returns `E(x)` as a `FieldRealD` (multiplicity
1), and `gf_energy_density(gf)` returns the **volume average**

$$
E = \frac{1}{V} \sum_x E(x),
\tag{12}
$$

with `V` the total number of sites.  The normalization by `V` is the source
behavior; an older qlat documentation sentence claiming that the scalar is
*not* normalized by the volume is stale.  The unit field has `E(x) = 0`.

## `FieldRealD` Layout

`qlat_ref.FieldRealD` mirrors the generic qlat `Field` surface used by the
parity checks.  Its buffer is a C-contiguous NumPy array

```
(local_volume, multiplicity)        dtype = float64
```

with the flat local site index on axis 0 (the first coordinate varying
fastest, same as the colour-matrix fields) and default multiplicity 1.
`np.asarray(field)` is a zero-copy view.  The members are `geo`, `total_site`,
`n_sites`, `multiplicity`, `sizeof_m` (`8`), `copy(is_copying_data=True)`,
`init_from_geo(geo=None, multiplicity=0)`, `set_zero()`,
`set_unit(coef=1.0)`, `qnorm()`, `glb_sum()` and `@=` assignment.

`glb_sum()` returns a plain `(multiplicity,)` NumPy array (the sum over sites,
single process).  qlat's generic `Field(dtype=DataType.RealD).glb_sum()` returns
a one-point generic `qlat.SelectedPoints` with `DataType.RealD` instead; the
reference has no selected-points types.  This is a declared deviation.
Reference field `copy(is_copying_data=False)` allocates a fresh independent
zeroed array with the same geometry/multiplicity (no shared memory).

## The Flow Driver

`gf_wilson_flow(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0,
wilson_flow_integrator_type=None)` divides `flow_time` into `steps` equal
sub-steps (`epsilon = flow_time / steps`), applies one
`gf_wilson_flow_step` per sub-step **in place** on `gf` (a `GaugeField` or a
plain link array), and after each sub-step appends
`gf_energy_density(gf)` to the returned `list[float]`.  The time label of
sub-step `i` is `(i + 1) * epsilon + existing_flow_time`; `existing_flow_time`
only shifts that label and never changes the field or the energies.

The integrator type is validated at entry, even when `steps == 0`; an unknown
value raises `ValueError` (both packages), and `steps == 0` with a valid
integrator raises `ZeroDivisionError` from `flow_time / steps` as in qlat.
`gf_wilson_flow` mutates its input and returns the energy list; the step
function itself is non-mutating.

qlat's driver prints one line per sub-step through `displayln_info`:

```
gf_wilson_flow: t=<time> ; E=<energy> ; t^2 E=<time^2 * energy>
```

The reference is **silent by default**; setting the private logging switch
`qlat_ref.hmc_utils._VERBOSE = True` prints the same lines.  It is a logging
switch only: no numerical value, no field update and no error depends on it.

## Mutation Semantics and Deviations

| Function | Input | Result | Mutates input |
|---|---|---|---|
| `gf_stout_smear` | `GaugeField` or link array | new `GaugeField` | no |
| `gf_wilson_flow_step` | `GaugeField` or link array | new `GaugeField` | no |
| `gf_energy_density` | `GaugeField` or link array | `float` | no |
| `gf_energy_density_field` | `GaugeField` or link array | new `FieldRealD` | no |
| `gf_wilson_flow` | `GaugeField` or link array | `list[float]` | yes, in place |

Deviations from qlat (declared in `qlat-ref/tests/test_interface_parity.py`
and `qlat/tests/test_ref_interface_parity.py`):

1. **Plain-array input.**  Every function also accepts a plain link array;
   qlat's bindings require a `GaugeField` (the driver mutates the plain array
   in place).  Values agree to machine precision.
2. **Logging switch.**  The per-sub-step lines are behind
   `qlat_ref.hmc_utils._VERBOSE`; the values and the in-place mutation are the
   same.
3. **`FieldRealD.glb_sum` type.**  It returns the `(multiplicity,)` NumPy sum;
   qlat returns a one-point generic `qlat.SelectedPoints` with `DataType.RealD`
   (no generated concrete selected-points class).  The buffer layout and
   `np.asarray` bridge are the same.
4. **Single process.**  There is no MPI; energy sums and the flow are computed
   globally on the one process.

The `ValueError` for an unknown integrator is **not** a deviation: both
packages validate the accepted values `None`, `"runge-kutta"` and `"euler"`
and raise the same class with the same accepted-values wording.

## Self-Checks

```bash
cd qlat-ref
python3 -m unittest tests.test_wilson_flow -v
```

`tests/test_wilson_flow.py` pins the Stout = repeated Euler equivalence, the
non-mutating step and new-field return, Euler/RK3 and `c1` dependence, the
`ValueError` for unknown integrators, the unit-field zero energy and the
volume normalization, the first-coordinate-fastest `FieldRealD` buffer order,
in-place `gf_wilson_flow` with its energy list, plain-array mutation and the
logging switch.  `qlat/tests/test_ref_parity.py::TestWilsonFlowParity` compares
all five functions, the non-mutating step return, the in-place driver, both
integrators and `c1` against a live `qlat`; the interface parity modules check
the names, signatures, `FieldRealD` members and deviation declarations.
