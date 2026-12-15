# Qlattice

`qlat` is the main library of the Qlattice project: a lattice QCD simulation
package written in C++17 and Cython, driven from Python and parallelised with
MPI.

```python
import qlat as q

q.begin_with_mpi()
rs = q.RngState("seed")
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))
gf = q.GaugeField(geo)
gf.set_rand(rs.split("gf"), sigma=0.3, n_step=2)
ga = q.GaugeAction(2.13, -0.331)
for traj in range(10):
  q.run_hmc_pure_gauge(gf, ga, traj, rs.split("hmc"))
q.end_with_mpi()
```

It builds on [`qlat-utils`](../qlat-utils) (coordinates, RNG, timers, the QAR
file format, caches, `LatData`, jackknife and fit utilities) and re-exports all
of it, so `import qlat as q` is the usual single entry point.  The module
groups are:

- **geometry and fields** — `Coordinate`, `Geometry`, `SelectedField` /
  `SelectedPoints`, the gauge / fermion / matrix field types, field selection,
  smearing and truncation (`docs/qlat/qlat_geometry.md`,
  `docs/qlat/qlat_field_base.md`, `docs/qlat/qlat_field_types.md`);
- **HMC** — `GaugeAction`, `run_hmc_pure_gauge`, the force-gradient and
  stout-smeared variants, `cgfhmc` and `fthmc` (`docs/qlat/qlat_hmc.md`,
  `docs/qlat/qlat_cgfhmc.md`, `docs/qlat/qlat_fthmc.md`);
- **propagators and contractions** — inverters, `propagator`, the field
  contractions, and the code generator in
  [`auto_contractor/`](auto_contractor) (`docs/qlat/qlat_inverter.md`,
  `docs/qlat/qlat_propagator.md`, `docs/qlat/qlat_contract_field.md`);
- **gauge fixing, topology and Wilson flow** — `fix_gauge`, the topology
  measurement and the flow / scale setting (`docs/qlat/qlat_gauge_fixing.md`,
  `docs/qlat/qlat_topology.md`, `docs/qlat/qlat_wilson_flow.md`);
- **lattice I/O** — the field read/write layers over the QAR format
  (`docs/qlat/qlat_fields_io.md`, `docs/qlat/qlat_utils_io.md`);
- **MPI and job scripts** — `begin_with_mpi`, the collective helpers and the
  `qlat_scripts/` job/analysis scripts (`docs/qlat/qlat_mpi.md`,
  `docs/qlat/qlat_cli.md`).

The full API documentation is in [`docs/qlat/`](../docs/qlat); the prose guides
(installation, environment variables, command line arguments, analysis
workflow) are in [`docs/contents/`](../docs/contents).

## Installation

`qlat` is built with [meson-python](https://github.com/mesonbuild/meson-python),
either through nix or with plain `pip`.  It needs MPI, FFTW (double and single
precision), GSL and Cuba, plus a C++17 compiler and Cython.

**nix** (the reproducible path used by CI).  The package is the `qlat`
attribute of the package set; `install-py-local-kernel-with-nix.py` builds it
together with the rest of the environment and writes `./result-py-local`:

```bash
./nixpkgs/install-py-local-kernel-with-nix.py
source result-py-local/bin/setenv-qlat.sh
```

**`./scripts` flow** (a plain, non-nix install into `$prefix`):

```bash
./scripts/qlat.sh
source "$prefix"/setenv.sh
```

**pip**, from a checkout or from a release:

```bash
pip install ./qlat          # this checkout (compiles, ~20 min)
pip install qlat            # the released package from PyPI
```

`qlat` is published on PyPI as the `qlat` distribution; the system packages
needed for a pip install are listed in
[`docs/contents/install.md`](../docs/contents/install.md).

## Tests

The tests are a standard-library `unittest` suite in
[`tests/`](tests) — part of the source tree and of the sdist, but deliberately
not installed with the package (meson does not install `tests/`, exactly as for
[`qlat-ref`](../qlat-ref); an installed `qlat` carries no test code).  They run
against the **installed** package.

There are **4 test modules, 101 tests** (45 + 16 + 25 + 15).  All 101 pass with
**0 skipped at both one and two ranks** (**209 subtests** at each rank):

| File | Contents |
|---|---|
| [`tests/test_ref_parity.py`](tests/test_ref_parity.py) | numerical parity against `qlat_ref` (gauge fixing, fields, RNG, HMC); owns the MPI setup: `q.begin_with_mpi([[1, 1, 1, 1]])` once in `setUpModule` |
| [`tests/test_ref_interface_parity.py`](tests/test_ref_interface_parity.py) | names, signatures and type members against `qlat_ref` |
| [`tests/test_mpi.py`](tests/test_mpi.py) | MPI helpers and geometry; all 25 tests run at both one and two ranks, branching on `q.get_num_node()` instead of skipping |
| [`tests/test_path_guard.py`](tests/test_path_guard.py) | the `_path_guard.py` import guard: canonical/realpath normalisation, idempotent per-module re-sweep without entry accumulation, symlink-aware stale-module purge — this is what makes the suite run against the installed package instead of the unbuildable source tree |
| [`tests/helpers.py`](tests/helpers.py) | shared constants and deterministic helpers (not a test module) |
| [`tests/_path_guard.py`](tests/_path_guard.py) | the `sys.path` / `sys.modules` guard itself |
| [`tests/conftest.py`](tests/conftest.py) | pytest hook that keeps the unbuilt source tree from shadowing the installed package |

**pytest (the canonical runner).**  The runner settings live in
`[tool.pytest.ini_options]` of [`pyproject.toml`](pyproject.toml), so the plain
command needs no flags:

```bash
cd qlat
python3 -m pytest                     # -n auto --maxprocesses=4 --dist loadfile
python3 -m pytest -n 0                # sequential, in one interpreter
python3 -m pytest tests/test_mpi.py -v
```

pytest and pytest-xdist ship in the Nix environments (`qlat-py-pkgs`, hence the
default `qlat-env` and `result-py-local`/`qlat-jhub-env`) and remain a **test
extra** for pip installs, never a runtime dependency:

```bash
pip install -e '.[test]'              # pytest, pytest-xdist, qlat-ref
```

A runtime install (`pip install .`) still pulls in only
`qlat-utils`/`sympy`/`mpi4py`.  The extra also installs
[`qlat-ref`](../qlat-ref), the pure-NumPy reference implementation the parity
tests cross-check `qlat` against (`import qlat_ref as qr`); the parity modules
import it unconditionally, so a missing `qlat_ref` is a collection error rather
than a skip.  It is a test-time dependency only.

Why the defaults are what they are:

- `--dist loadfile` sends every test **file** to exactly one worker.  This is a
  correctness requirement, not a tuning choice: the MPI-owning module
  (`tests/test_ref_parity.py`) calls `q.begin_with_mpi([[1, 1, 1, 1]])` once per
  module in `setUpModule` (guarded by `q.is_initialized()`, and deliberately
  with no `q.end_with_mpi()` in `tearDownModule` — a begin → end → begin cycle
  aborts), and the qlat geometry it initialises is a process-global singleton.
  All of a file's tests must therefore share one interpreter; do not switch to
  `--dist load` or `loadscope` without re-checking that hook.
- `--maxprocesses=4` caps the worker count.  The suite is a handful of files,
  so more workers only add interpreter startup.
- The default run is **single rank, in process**: `q.begin_with_mpi([[1, 1, 1,
  1]])` matches mpi4py's singleton `MPI.COMM_WORLD` of size 1, so no `mpiexec`
  is needed.

**Multi-node.**  xdist parallelises files *within one MPI rank*; it never
parallelises the ranks.  A multi-node run spawns one pytest per rank, so the
default `-n auto` has to be switched off.  With the `test` extra installed,
`-n 0` is exactly that (xdist's own "no workers" value):

```bash
mpiexec -n 2 --oversubscribe --bind-to none \
    python3 -m pytest -n 0 tests/test_mpi.py -v
```

A plain pip install without the test extra has no xdist, so `-n` is an
unrecognised argument; use the equivalent override instead:

```bash
mpiexec -n 2 --oversubscribe --bind-to none \
    python3 -m pytest tests/test_mpi.py \
    -o addopts= -o required_plugins= -p no:cacheprovider -v
```

`tests/test_mpi.py` is written to pass at any `num_node >= 1`; its methods
branch on `q.get_num_node()` instead of skipping, so all 25 tests run at one
rank as well as at two.

The suite is rank-aware: `tests/helpers.get_total_site()` is `(2, 2, 2, 2)` at
one rank and `size_node * NODE_SITE` at more, because `q.Geometry` aborts when
an extent is not divisible by the node decomposition.  The parity assertions
therefore hold at both one and two ranks, with **0 skipped**.  At one rank the
suite reports **101 passed + 209 subtests**; under `mpiexec -n 2 ... -n 0 tests`
both ranks report the same **101 passed + 209 subtests**, and
`tests/test_mpi.py` reports **25 passed + 37 subtests** at either rank.

Measured on this checkout in the rebuilt Nix environment (pytest and
pytest-xdist installed):

| Invocation | Result |
|---|---|
| `pytest` at one rank | **101 passed + 209 subtests** |
| `pytest -n 0` at one rank | same 101 tests, one interpreter |
| `unittest discover` at one rank | **Ran 101 tests, OK** in ~2.4 s |
| whole suite under `mpiexec -n 2 ... -n 0 tests` | **101 passed + 209 subtests** on both ranks |
| `mpiexec -n 2 … tests/test_mpi.py` | **25 passed + 37 subtests** |
| `tests/test_mpi.py` at one rank | **25 passed + 37 subtests** |
| `python3 -O -m pytest` | **101 passed + 209 subtests** |

**unittest (no extra dependencies).**  Still fully supported, and the fallback
when pytest is not installed:

```bash
cd qlat
python3 -m unittest discover -s tests -t . -v
```

From the repository root (the trailing `-t qlat` makes `tests/` importable):

```bash
python3 -m unittest discover -s qlat/tests -t qlat -v
```

**nix.**  The derivation runs the same suite as an install check with
`pytestCheckHook` + pytest-xdist, so a failing test fails the nix build;
`./scripts/qlat-tests.sh` runs it in the `./scripts` flow.  The `-pypi`
variants skip the check: the released sdists carry no `tests/`, and pytest would
otherwise exit with code 5 ("no tests collected").

Because the suite runs against the installed package, a stale build shows up as
a failure rather than a false pass — rebuild `./result-py-local` before drawing
conclusions from a local run.
