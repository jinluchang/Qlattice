# `qlat_ref.smear` — SU(3) Projection and Gauge Smearing (NumPy Reference)

Source: `qlat-ref/qlat_ref/smear.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Input Types and Conventions](#input-types-and-conventions)
3. [SU(3) Projection](#su3-projection)
4. [APE Smearing](#ape-smearing)
5. [Spatial APE Smearing](#spatial-ape-smearing)
6. [HYP Smearing](#hyp-smearing)
7. [Mutation Semantics and Deviations](#mutation-semantics-and-deviations)
8. [Self-Checks](#self-checks)

---

## Overview

`qlat_ref.smear` is the pure-NumPy reference for the gauge-field smearing
functions of `qlat.smear`: the APE trace-maximizing SU(3) projection, full APE
smearing, spatially APE smearing and HYP smearing.  It is a direct translation
of `qlat/qlat/lib/smear.cpp` and `qlat/qlat/include/qlat/qcd-acc.h`, with the
same names, positional arguments and defaults.

| Function | Signature | Result |
|---|---|---|
| `gf_su_projection` | `(gf, tolerance=1.0e-8)` | new `GaugeField` |
| `gf_ape_smear` | `(gf, alpha, num_step=1)` | new `GaugeField` |
| `gf_ape_smear_spatial` | `(gf, alpha, num_step=1)` | new `GaugeField` |
| `gf_hyp_smear` | `(gf, alpha1, alpha2, alpha3, num_step=1)` | new `GaugeField` |

`GaugeField.su_projection(tolerance=1.0e-8)` is the in-place method form of
`gf_su_projection` (see [`qlat_types`](qlat_types.md)).

## Input Types and Conventions

A link field is the array `U` of shape `(4, L0, L1, L2, L3, NC, NC)` with
`NC = 3`; `U[mu]` is the site field of links in direction `mu`.  Component 3
is **time**, so the spatial directions are `(0, 1, 2)`, and the lattice is
periodic: a hop by one site in direction `mu` is `numpy.roll(..., 1, axis=mu)`
on a site field.

Every function accepts either a `qlat_ref.field.GaugeField` or a plain NumPy
link array of that shape (the documented array bridge), and always returns a
new `GaugeField`; the input is never modified.  Accepting a plain array is an
**input-type extension** over qlat, whose Python bindings require a
`GaugeField`; the numerical values are identical.

The staple sums follow qlat's `gf_staple_no_comm` and
`gf_spatial_staple_no_comm` exactly: for a link direction `mu`, each allowed
`m` contributes the two three-link paths `U_m(x) U_mu(x+m) U_m^dag(x+mu)` and
`U_m(x-m)^dag U_mu(x-m) U_m(x-m+mu)`, in qlat's direction order.

## SU(3) Projection

`gf_su_projection` is qlat's `color_matrix_su_projection`: the matrix is swept
through the three SU(2) subgroups, each time multiplying by the inverse SU(2)
subgroup element that maximizes the traced overlap, until the largest trace
gain of a sweep is below `tolerance`.  The cap is `10000` sweeps and the final
result is unitarized with the Gram-Schmidt step (`get_unitarized`).
`tolerance` is therefore a **trace-gain threshold**, not a matrix-element
accuracy; a looser tolerance stops the sweep earlier and produces a different
projection (the result is still unitary after the Gram-Schmidt step).

Per link, `gf_ape_smear(gf, 0.0, 1)` applies exactly this projection, so the
two agree up to rounding.  `GaugeField.unitarize()` is the Gram-Schmidt step
alone and can differ from the projection on a non-unitary field.

On non-convergence within the 10000-sweep cap, qlat's C++ implementation fires
a `qassert`; the reference raises `RuntimeError`, with the tolerance in the
message.  This is the one error-semantics deviation of the projection.

## APE Smearing

With qlat's six-staple sum `S_mu(x)` one APE step is

$$
U'_\mu(x) = P_{SU(3)}\left[(1 - \alpha) U_\mu(x) + \frac{\alpha}{6} S_\mu(x)\right]
\tag{1}
$$

where `P_SU(3)` is `gf_su_projection` with the default tolerance `1e-8`.  The
step is repeated `num_step` times, each time using the field produced by the
previous step.  `num_step <= 0` returns an unchanged copy.

## Spatial APE Smearing

Spatial APE updates only the spatial links `mu = 0, 1, 2`:

$$
U'_\mu(x) = P_{SU(3)}\left[(1 - \alpha) U_\mu(x) + \frac{\alpha}{4} S^{s}_\mu(x)\right],
\quad \mu = 0, 1, 2
\tag{2}
$$

where `S^s_mu` sums the same two three-link paths over the spatial directions
`m = 0, 1, 2` with `m != mu` only (two `m` values, four paths), and the
coefficient is `alpha / 4`.  The temporal links `U[3]` are left **exactly**
unchanged, bit for bit, including no SU(3) projection; this is qlat's behavior
and is pinned by the tests.  The step is repeated `num_step` times;
`num_step <= 0` returns an unchanged copy.

## HYP Smearing

One HYP step applies three nested levels, each ending in the trace-maximizing
SU(3) projection with tolerance `1e-8` (Hasenfratz-Knechtli,
`10.1103/PhysRevD.64.034504` equation (4)):

- H3, for a link direction `mu` and the excluded directions `{mu, nu, rho}`,
  uses `(1 - a3) U_mu + (a3 / 2)` times the two three-link paths of the single
  remaining direction `m`;
- H2, for `{mu, nu}`, uses `(1 - a2) U_mu + (a2 / 4)` times the four-direction
  staple paths built from the H3 fields over the two directions `m` outside
  `{mu, nu}`;
- H1, for `mu`, uses `(1 - a1) U_mu + (a1 / 6)` times the six-staple sum
  built from the H2 fields over the three directions `m != mu`.

All three levels use the field of the current HYP step as their input.  The
paper values are `alpha1 = 0.75`, `alpha2 = 0.6`, `alpha3 = 0.3`.  The step is
repeated `num_step` times; `num_step <= 0` returns an unchanged copy.

## Mutation Semantics and Deviations

| Function | Input | Result | Mutates input |
|---|---|---|---|
| `gf_su_projection` | `GaugeField` or link array | new `GaugeField` | no |
| `gf_ape_smear` | `GaugeField` or link array | new `GaugeField` | no |
| `gf_ape_smear_spatial` | `GaugeField` or link array | new `GaugeField` | no |
| `gf_hyp_smear` | `GaugeField` or link array | new `GaugeField` | no |
| `GaugeField.su_projection` | `GaugeField` | `None` (in place) | yes |

Deviations from qlat on this module (declared in
`qlat-ref/tests/test_interface_parity.py` and
`qlat/tests/test_ref_interface_parity.py`):

1. **Plain-array input.**  Every function also accepts a plain
   `(4, L0, L1, L2, L3, NC, NC)` link array; qlat's bindings require a
   `GaugeField`.  Values agree to machine precision.
2. **Projection error.**  Non-convergence raises `RuntimeError` (qlat asserts
   in C++).  The iteration cap and the tolerance threshold are identical.
3. **Single process.**  `qlat_ref` has no MPI and works on the whole lattice at
   once; the numerical results are qlat's.

## Self-Checks

```bash
cd qlat-ref
python3 -m unittest tests.test_smear -v
```

`tests/test_smear.py` pins the projection/`gf_ape_smear(gf, 0.0, 1)`
equivalence, projection on non-unitary fields, the trace-gain role of the
tolerance, the non-convergence error, non-mutation of inputs, plain-array
input, temporal-link invariance of spatial APE (including non-unitary temporal
links), HYP zero-alpha reduction to the projection, and `num_step == 0`.
`qlat/tests/test_ref_parity.py::TestSmearParity` compares all four functions
numerically against a live `qlat`, and
`qlat/tests/test_ref_interface_parity.py` checks the names, signatures and
plain-array deviation declarations.  Those two modules live in `qlat`'s suite
and need `qlat`; the `qlat-ref` self-check above is qlat-free.
