# `qlat_ref` — Pure-NumPy Reference Package

Source: `qlat-ref/qlat_ref/`

> **Note:** Update this document when updating the source tree.

## Outline

1. [Purpose](#purpose)
2. [Module Layout](#module-layout)
3. [The Array Bridge](#the-array-bridge)
4. [qlat Compatibility Contract](#qlat-compatibility-contract)
5. [Known Deviations from qlat](#known-deviations-from-qlat)
6. [Self-Checks](#self-checks)

---

## Purpose

`qlat_ref` is a pure-NumPy reference implementation of the parts of `qlat`
that need an independent cross-check: the lattice geometry and coordinates,
the colour-matrix algebra, the gauge field types, gauge fixing, the gauge
action, gauge smearing, Wilson flow and the RNG.  It is **not** a performance
target and it is **not**
distributed over MPI: every quantity is computed on the whole lattice in one
process, with NumPy array operations.

The package depends only on `numpy`.  It never imports `qlat`, so it can be
installed and imported without the C++/Cython build, and its own test suite is
strictly qlat-free.  The cross-checks against a live `qlat` are the other
package's job: they live in `qlat/tests/` and depend on `qlat_ref` as a
check-time dependency.  (The `tests/data/make-*.py` scripts do import `qlat`:
they are the developer-only regenerators of the committed C++ reference vectors,
not part of the suite.)

## Module Layout

The implementation is split by topic.  The dependency order is acyclic:

```
base.py          Coordinate, Geometry, NC          (no internal deps)
mat.py           ColorMatrix, matrix helpers       (no internal deps)
rng.py           RngState                          (no internal deps)
field.py         FieldColorMatrix, GaugeField,     (base, mat, rng)
                 GaugeTransform, GaugeMomentum,
                 FieldRealD
observables.py   functionals, divergences          (base, field, mat)
gauge_fixing.py  fix_gauge, fix_landau/coulomb     (base, field, mat, observables)
gauge_action.py  GaugeAction, action value         (mat)
hmc.py           HMC building blocks               (base, field, gauge_action, mat)
hmc_utils.py     the trajectory drivers            (field, hmc)
smear.py         SU(3) projection, APE, HYP        (base, field, mat, observables)
wilson_flow.py   flow step, stout, energy density  (base, field, hmc, mat, observables)
wilson_flow_utils.py  the in-place flow driver     (field, hmc, hmc_utils, observables, wilson_flow)
cgfhmc.py        Canonical Gauge-Fixed HMC         (hmc, hmc_utils, gauge_fixing)
gauge.py         the historical gauge-only facade   (base, mat, field, rng, observables, gauge_fixing, gauge_action)
__init__.py      the public names of every topic module
tests.py         historical shim: `python3 -m qlat_ref.tests`
```

| Module | Contents |
|---|---|
| `qlat_ref.base` | `Coordinate`, `Geometry`, `NC`, `get_dirs`, `get_total_site` |
| `qlat_ref.mat` | `ColorMatrix`, `get_matrix_adjoint`, `get_traceless_antihermitian_part`, `get_su3_exp`, `get_unitarized`, `get_unitarity_error`, `check_unitarity`, `get_random_su3_field` |
| `qlat_ref.field` | `FieldColorMatrix`, `FieldRealD`, `GaugeField`, `GaugeTransform`, `GaugeMomentum`, `get_array_from_field`, `get_field_from_array`, `apply_gauge_transform`, `apply_gauge_transform_to_momentum`, `get_staple_sum`, `get_local_gauge_gradient`, `get_unit_gauge_field`, `get_random_gauge_field`, `get_random_gauge_transform`, `gm_apply_gauge_transformation` |
| `qlat_ref.observables` | `get_link_array`, `get_site_array`, `get_gauge_functional`, `get_gauge_divergence`, `get_coulomb_functional_list`, `get_coulomb_divergence_list`, `get_divergence_from_gradient`, `get_unitarity_error_typed` |
| `qlat_ref.gauge_fixing` | `fix_gauge`, `fix_landau_gauge`, `fix_coulomb_gauge`, `_fix_gauge` |
| `qlat_ref.gauge_action` | `GaugeAction`, `get_gauge_action` |
| `qlat_ref.rng` | `RngState` |
| `qlat_ref.hmc` | `set_rand_gauge_momentum`, `gm_hamilton_node`, `gf_hamilton_node`, `set_gm_force`, `set_gm_force_dual`, `gf_evolve`, `gf_evolve_dual`, `gm_apply_gauge_transformation` |
| `qlat_ref.hmc_utils` | `metropolis_accept`, `gm_evolve_fg_pure_gauge`, `run_hmc_evolve_pure_gauge`, `run_hmc_pure_gauge` |
| `qlat_ref.smear` | `gf_su_projection`, `gf_ape_smear`, `gf_ape_smear_spatial`, `gf_hyp_smear` |
| `qlat_ref.wilson_flow` | `gf_stout_smear`, `gf_wilson_flow_step`, `gf_energy_density`, `gf_energy_density_field` |
| `qlat_ref.wilson_flow_utils` | `gf_wilson_flow` |
| `qlat_ref.cgfhmc` | `k_vectors`, `k_squared`, `resolve_k_cut`, `regularize_c_field`, `generate_c_field`, `c_field_from_file`, `partial_refresh_momentum_mode`, `run_hmc_cgfhmc_pure_gauge` |
| `qlat_ref.gauge` | the historical gauge-only facade: the field types, observable, gauge-fixing and gauge-action names, the RNG, the array helpers and the compatibility wrappers whose `dirs` arguments have defaults (it does not re-export the HMC, smearing or Wilson-flow functions; use the top level or the topic module for those) |

`import qlat_ref` re-exports the names of every topic module, and also binds the
modules themselves, so `qr.GaugeField(...)` and `qr.hmc.set_gm_force(...)` both
work.  `qlat_ref.gauge` remains the gauge-only facade and keeps the historical
one-argument accessor calls, so both
`import qlat_ref as qr; qr.GaugeField(...)` and
`from qlat_ref import gauge as g; g.GaugeField(...)` work.

## The Array Bridge

The colour-matrix field types store their data in one C-contiguous NumPy
array

```
(local_volume, multiplicity, NC, NC)        dtype = complex128
```

with the **flat local site index** on axis 0.  `np.asarray(field)` returns a
**zero-copy view** of that buffer, so

```python
np.asarray(gf)[site, mu] = something      # writes through to the field
```

and a plain array can be handed to any function that accepts a field.  This is
the documented bridge between the types and plain NumPy, and it is what makes
the gauge-fixing reference usable on both.

`FieldRealD` (the real-double field returned by `gf_energy_density_field`)
uses the same site-major convention with a two-axis buffer
`(local_volume, multiplicity)` and `dtype = float64` (default multiplicity
1); `np.asarray(field)` is again a zero-copy view.

The lattice axes are **not** part of the buffer.  To move between the buffer
and the `(Nt, Nx, Ny, Nz, ...)` convention used by the examples,

```python
from qlat_ref.field import get_array_from_field, get_field_from_array

U = get_array_from_field(gf)      # (4, Nt, Nx, Ny, Nz, NC, NC)
gf = get_field_from_array(U, geo)
```

The conversion is `np.moveaxis(arr, 0, -3).reshape(local_volume, 4, NC, NC,
order='F')` and back, i.e. the first coordinate varies fastest and the lattice
directions come *after* the site in the buffer.

## qlat Compatibility Contract

For every shared name the rule is: **same name, same positional arguments,
same defaults, same return convention** as `qlat`.  Two modules of `qlat`'s own
test suite (`qlat/tests/`) assert it mechanically against a live `qlat`, and
they depend on `qlat_ref` as a *check-time* dependency — the run-time direction
is unchanged (`qlat_ref` needs `numpy` only, `qlat` never imports `qlat_ref`):

- `qlat/tests/test_ref_interface_parity.py` is the cheap half: it compares
  names and `inspect.signature` for the functions, checks the type members
  through an explicit table, and enforces the subset rule (every public name is
  either shared with `qlat` or a registered extra with a justification).
- `qlat/tests/test_ref_parity.py` is the numerical half: it compares the
  results of every deterministic operation.

Living on the `qlat` side is what keeps `qlat_ref` qlat-free: the parity
modules treat `qlat_ref` as an unconditional test-time dependency (a missing
package is a collection error, not a skip), instead of `qlat-ref`'s own suite
importing `qlat`.

| Name | Signature (identical to `qlat`) |
|---|---|
| `fix_gauge` | `(gf, dirs, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` |
| `fix_landau_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` |
| `fix_coulomb_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` |
| `get_gauge_functional` | `(gf, dirs)` |
| `get_gauge_divergence` | `(gf, dirs)` |
| `get_unitarity_error` | `(gf)` (array bridge; strict form: `observables.get_unitarity_error_typed(gf)`) |
| `GaugeAction` | `(beta, c1=0.0)`, with **methods** `beta()` and `c1()` |
| `GaugeField` | `(geo=None, multiplicity=4)`, `set_rand(rng, sigma=0.5, n_step=1)` |
| `GaugeTransform` | `(geo=None, multiplicity=1)`, `set_rand(rng, sigma=0.5, n_step=1)` |
| `GaugeMomentum` | `(geo=None)`, `set_rand(rng, sigma=1.0)` |
| `set_rand_gauge_momentum` | `(gm, sigma, rng)` |
| `gm_hamilton_node` | `(gm)` |
| `gf_hamilton_node` | `(gf, ga)` |
| `set_gm_force` | `(gm_force, gf, ga)` |
| `set_gm_force_dual` | `(gm_force_dual, gf, gm_force)` |
| `gf_evolve` | `(gf, gm, step_size)` |
| `gf_evolve_dual` | `(gf, gm_dual, step_size)` |
| `gm_apply_gauge_transformation` | `(gm, gt, is_dagger=False)` |
| `metropolis_accept` | `(delta_h, traj, rs)` |
| `gm_evolve_fg_pure_gauge` | `(gm, gf_init, ga, fg_dt, dt)` |
| `run_hmc_evolve_pure_gauge` | `(gm, gf, ga, n_step, md_time=1.0)` |
| `run_hmc_pure_gauge` | `(gf, ga, traj, rs, *, is_reverse_test=False, n_step=6, md_time=1.0, is_always_accept=False)` |
| `gf_su_projection` | `(gf, tolerance=1.0e-8)` |
| `gf_ape_smear` | `(gf, alpha, num_step=1)` |
| `gf_ape_smear_spatial` | `(gf, alpha, num_step=1)` |
| `gf_hyp_smear` | `(gf, alpha1, alpha2, alpha3, num_step=1)` |
| `gf_stout_smear` | `(gf, step_size, num_step=1)` |
| `gf_wilson_flow_step` | `(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None)` |
| `gf_energy_density` | `(gf)` |
| `gf_energy_density_field` | `(gf)` |
| `gf_wilson_flow` | `(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0, wilson_flow_integrator_type=None)` |

The `*` algebra follows qlat exactly:

- `gt * gf` transforms a gauge field with `U_mu(x) -> gt(x) U_mu(x) gt(x+mu)^dag`;
- `gt * gt` composes as `t = t1 * t0` (the right operand acts first);
- `gt * gm` acts on a momentum at the **same** site, with no `x + mu` shift;
- `gt.inv()` is the site-wise adjoint.

Deterministic operations reproduce the C++ results to machine precision:
`set_rand` for all three field types, `unitarize`, `plaq`, `link_trace`, the
`gt *` products, the gauge-action value, the gauge-fixing fields, and the
NERSC `.lat` files in both directions, as well as the smearing functions,
stout smearing, the Wilson-flow step and driver, and the energy density.

## Known Deviations from qlat

Everything below is deliberate and is listed in `DEVIATIONS` in
`qlat/tests/test_ref_interface_parity.py` (and, where it affects values, in
`qlat/tests/test_ref_parity.py`), so it is checked rather than skipped.
There is **no** Coulomb direction-set deviation: both packages fix the spatial
directions `(0, 1, 2)`.

1. **`info` carries one extra key.**  The fixing dictionary contains every key
   `qlat` provides plus `dirs`, the tuple of link directions that was actually
   used.  This is a superset, never a substitution.
2. **Corrupt files raise instead of warning.**  On a `CHECKSUM`/`CRC32HASH`
   mismatch `qlat` prints a warning and continues; `qlat_ref` raises `IOError`,
   because silently accepting corrupt data defeats the purpose of a reference.
3. **A default `Geometry()` is empty but safe, in both packages.**  It used to
   be a deviation: `q.Geometry().spatial_volume` raised `SIGFPE` (an integer
   divide-by-zero that killed the interpreter) while `qlat_ref` returned `0`.
   qlat now guards its zero-extent divisions (qlat-issue-9, FIXED), so both
   packages give the same empty-but-safe values: `num_node == 0`,
   `is_only_local == False`, `size_node == [0, 0, 0, 0]`, and
   `total_volume`/`spatial_volume`/`local_volume`/`local_volume_expanded` all
   `0`.  `coordinate_from_index`/`g_coordinate_from_index` return the zero
   coordinate and `xg_arr()` has shape `(0, 4)` instead of raising.  This is no
   longer a deviation;
   `qlat/tests/test_ref_parity.py::TestEmptyGeometryParity` pins the agreement
   against a live qlat.
4. **No MPI.**  `qlat_ref` is single-process: `_node` quantities are global,
   `glb_sum` is an identity in the sense that the local sum is the global sum,
   and there is no broadcast.  The types are thin NumPy wrappers, so there is
   no Cython object identity either.
5. **Unimplemented `qlat` methods are absent, not stubbed.**  The reference
   implements a subset and does not pretend otherwise.
6. **Logging is silent by default.**  `qlat` prints one progress line per HMC
   trajectory and one line per Wilson-flow sub-step through `displayln_info`;
   the reference sets the private `qlat_ref.hmc_utils._VERBOSE` switch
   instead.  It is a logging switch only: no value, no RNG draw and no field
   update depends on it.
7. **Plain-array input extension for smearing and Wilson flow.**  The nine
   smearing/Wilson-flow functions also accept a plain
   `(4, L0, L1, L2, L3, NC, NC)` link array in addition to a `GaugeField`
   (qlat's bindings require the field type); the values agree to machine
   precision.  This is the same array bridge the observables and gauge fixing
   use.
8. **Projection non-convergence raises `RuntimeError`.**  `gf_su_projection`
   and `GaugeField.su_projection` raise `RuntimeError` when a link does not
   converge within the 10000-sweep cap; qlat's C++ implementation fires a
   `qassert`.  The tolerance is the trace-gain threshold in both packages.
9. **`FieldRealD.glb_sum` returns a NumPy array.**  It returns the
   `(multiplicity,)` sum over sites, whereas qlat returns a one-point
   generic `qlat.SelectedPoints` with `DataType.RealD` (qlat has no generated
   `SelectedPointsRealD` class);
   `qlat_ref` has no selected-points types.  Reference field
   `copy(is_copying_data=False)` now allocates an independent fresh zeroed
   array like qlat.

The reasoning, the reproductions and the upstream status of every underlying
`qlat` defect are recorded in `tmp/qlat-ref-reorg/qlat-issues.md`.

## Self-Checks

The suite is **444 qlat-free tests in 17 test modules**, all run by default
(**0 skipped, 0 xfailed; 423 subtests**), and needs only `numpy`.  The 18
former slow multi-trajectory tests now run with reduced trajectory counts, and
`TestPackaging` resolves `meson.build` relative to the source tree and fails
hard if it is missing (no skip fallback).  It runs under **pytest +
pytest-xdist**, whose settings live in `qlat-ref/pyproject.toml`
(`[tool.pytest.ini_options]`), so the command needs no flags:

```bash
cd qlat-ref
python3 -m pytest                 # -n auto --maxprocesses=8 --dist loadfile
python3 -m pytest -n 0            # one interpreter (debugging)
```

pytest and pytest-xdist ship in the Nix environments (`qlat-py-pkgs`, hence the
default `qlat-env` and `result-py-local`/`qlat-jhub-env`) and remain a **test
extra** for pip installs (`pip install -e '.[test]'`), never a runtime
dependency: a plain `pip install .` still requires `numpy` only.  `--dist
loadfile` puts each test *file* on one worker — the file-per-worker setting the
other packages use — so a module's tests share one interpreter and the failures
stay grouped by file.  `qlat-ref` has no MPI and no process-global state of its
own.

Without the test extra the identical suite runs on the standard library alone:

```bash
cd qlat-ref
python3 -m unittest discover -s tests -t . -v     # serial
```

The 18 former slow multi-trajectory tests (5 in `tests/test_hmc_slow.py`, 13 in
`tests/test_cgfhmc_slow.py`) run by default with reduced trajectory counts;
there is no opt-in gate.  Run either module explicitly with:

```bash
cd qlat-ref
python3 -m pytest tests/test_hmc_slow.py -v
python3 -m pytest tests/test_cgfhmc_slow.py -v
```

`python -O` is supported as well: no test depends on a bare `assert`, and
`tests/test_rng.py::TestValidationSurvivesOptimization` re-runs the RNG
validation under `-O` to prove the checks survive.

Measured in the final memory-policy build-7 direct suite: the default xdist run
reports **444 passed, 423 subtests** in 40.76 s (default) and 41.15 s
(cudasupport); the earlier fresh task-130 default Nix environment reported
41.74 s; serial mode (`python3 -m pytest -n 0` or `unittest discover`) remains
supported.

Cross-checking against a live `qlat` now happens in `qlat`'s own suite —
`qlat/tests/test_ref_parity.py` and `qlat/tests/test_ref_interface_parity.py`,
which depend on `qlat_ref` at check time — so `qlat-ref` itself needs no `qlat`.

## Where to Read What

| Page | Contents |
|---|---|
| [`qlat_types.md`](qlat_types.md) | `Coordinate`, `Geometry`, `ColorMatrix`, the field types and the array bridge |
| [`qlat_gauge.md`](qlat_gauge.md) | Landau and Coulomb gauge fixing |
| [`qlat_observables.md`](qlat_observables.md) | functionals, divergences, Coulomb slices and unitarity |
| [`qlat_smear.md`](qlat_smear.md) | SU(3) projection, APE, spatial APE and HYP smearing |
| [`qlat_wilson_flow.md`](qlat_wilson_flow.md) | Wilson flow step, stout smearing, energy density, `FieldRealD` and the in-place driver |
| [`qlat_rng.md`](qlat_rng.md) | `RngState` and the reference vectors |
| [`qlat_hmc.md`](qlat_hmc.md) | the pure-gauge HMC: Hamiltonian, force, integrator and drivers |
| [`qlat_cgfhmc.md`](qlat_cgfhmc.md) | Canonical Gauge-Fixed HMC: gauge fixing per MD step and the mode-dependent partial momentum refresh |
