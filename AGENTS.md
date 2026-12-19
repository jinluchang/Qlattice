# AGENTS.md — Guide for Coding Agents

Operating guide for coding agents working in this repository: project layout,
build and test commands, code style, documentation, lint and commit
conventions.

## Project Overview

Qlattice is a lattice QCD simulation library. The monorepo contains four
Python/C++ packages:

- `qlat-utils` — core utilities (C++17, Cython, Python): parallel-safe RNG
  (`RngState`), timers, coordinates, the QAR chunked file format, caches,
  `LatData`, data analysis (jackknife, fits, gnuplot wrapper); carries its own
  in-package stdlib `unittest` suite in `qlat-utils/tests/` (see "Test
  qlat-utils" below).
- `qlat` — main lattice library (depends on qlat-utils): geometry, gauge and
  fermion fields, HMC, propagators, contractions (`qlat/auto_contractor/`),
  topology, Wilson flow, lattice I/O, job scripts; also has an in-package
  stdlib `unittest` suite in `qlat/tests/`, which owns the cross-checks against
  `qlat_ref` (see "Test qlat" below).
- `qlat-grid` — Grid framework interface.
- `qlat-cps` — CPS framework interface.

A fifth package, `qlat-ref`, holds the pure-NumPy reference implementations
(`qlat_ref`) used to cross-check `qlat`: the lattice types and the array
bridge, Landau/Coulomb gauge fixing, the gauge functionals and divergences, the
gauge action, gauge smearing (SU(3) projection, APE, spatial APE and HYP),
Wilson flow and stout smearing, the energy density (`FieldRealD`), `RngState`,
and a pure-gauge HMC (Hamiltonian, force, Omelyan force-gradient integrator,
trajectory driver).  It shares `qlat`'s names, signatures and defaults where
the functionality overlaps, and documents every remaining deviation.  It is
packaged the same way but has no C/Cython code, and its tests are a stdlib
`unittest` suite instead of the log-comparison examples (see "Test qlat-ref"
below).  It is qlat-free: the tests that compare against a live `qlat` now
live in `qlat/tests/`, and `qlat-ref` is a *check-time* dependency of `qlat`,
never the other way round.

`qlat` also installs the top-level `qlat_gpt` module (GPT interface), and it
re-exports everything from `qlat_utils`, so `import qlat as q` is the usual
entry point. The version is in `./VERSION`.

Primary languages: **C++17**, **Cython**, **Python**, **Bash**.

> **Note**: The `applications/` directory contains old code that may be outdated or no longer correct. Do NOT reference it as a source of truth or as an example to follow.
>
> **Note**: The `examples-*` directories (`examples-py/`, `examples-py-gpt/`, `examples-py-cps/`, `examples-cpp/`, `examples-cpp-grid/`) ARE the canonical reference for current API usage and are safe to reference. Keep them up to date when APIs change, and run their tests routinely to catch regressions.

## Build System

Build system: **Nix** which calls **Meson** to build the packages (via
`meson-python` for pip packaging). No CMake or npm. The same packages build
without Nix through `meson-python` (`pip install qlat-utils`,
`pip install qlat-ref`, `pip install qlat`), and the older `./build.sh` /
`./scripts/*.sh` flow with the `qcore/` compiler wrappers still works —
`docs/contents/install.md` documents both.

## Build and Testing

### Build qlat with nix

Use `nixpkgs/install-py-local-kernel-with-nix.py` to build qlat via nix. It creates a `./result-py-local` symlink to the nix store path. Build variants: `--variant cuda`, `--variant cudasupport`, `--variant cu`, `--variant clang`, `--variant pypi`, or `--all-variants` for every variant nix lists for this machine (`--all-variants` queries `qlat-name-list` with `nix-instantiate --eval`, so the cuda variants are absent without a usable NVIDIA GPU and the query fails with an actionable error rather than guessing; `QLAT_NGPU=<n>` is forwarded as `--argstr ngpu`, and an explicit `--variant` is never filtered). See `--help` for details.
The nixpkgs can be chosen with `--version 26.11` (or `nixos-26.11` / `unstable`, fetched from channels.nixos.org) or with `--nixpkgs /path/to/nixpkgs` for a local or rev-pinned tree; the default is the `<nixpkgs>` of `NIX_PATH`; `--version ""` selects that same default explicitly. 26.11 is the tested release for the kernel environment: 24.11 and 25.11 currently fail to evaluate `qlat-jhub-env` (`nixfmt-tree`/`xvfb` are gone), so use `--nixpkgs` with a patched tree for those.

```bash
./nixpkgs/install-py-local-kernel-with-nix.py
```

A build takes a few minutes when it cannot reuse the nix cache, so run it in
the background while you do other work.

**Rebuild requirement**: nix snapshots the working tree when the build starts,
so any source edit invalidates it — edits made *while* a build runs are not
included. Before running a test, make sure `./result-py-local` exists and was
built from the current tree. To check a pure-Python module without rebuilding
(e.g. after a comment-only edit, or if you suspect a stale build):

```bash
diff qlat-utils/qlat_utils/data.py result-py-local/lib/python3.*/site-packages/qlat_utils/data.py
```

### Run a single test

**REQUIREMENT**: All single tests MUST be run via the `nixpkgs/run-one-example*.py` scripts. Do NOT run tests manually or via `make` directly — these scripts set up the nix environment correctly and delegate to `make`:

```bash
./nixpkgs/run-one-example-py.py utils                   # Python test
./nixpkgs/run-one-example-py-gpt.py qtopo-measure-dwf   # GPT test
./nixpkgs/run-one-example-cpp.py simple-1               # C++ test
./nixpkgs/run-one-example-cpp-grid.py grid-with-qlat    # Grid test
./nixpkgs/run-one-example-py-cps.py cps-qlat-io-test    # CPS test
```

See `--help` for build variant options (`--cuda`, `--cudasupport`, `--cu`, `--clang`, `--pypi`).

Each script copies sources into `./tmp/examples-*/` and runs the test there. After a run, check `./tmp/examples-*/<name>.py.p/` (Python/GPT/CPS) or `./tmp/examples-*/<name>/build/` (C++/Grid) for log files (`log.full.txt`, `log.txt`, `log.check.txt`).

Tests use **log-comparison**: each test prints `CHECK:` lines compared against reference `.log` files. See each `examples-*/Makefile` for the full test-running workflow.

**The runners never modify the original reference files.** They print a
reminder that the regenerated `.log`, `.log.json` and `.log.json.new` files
are only under `./tmp/examples-*/`; copy them into `examples-*/` yourself when
the change is intentional (see below).

### Add or update an example test

A test consists of the script plus two committed reference files. The `%.log`
rule in `examples-*/Makefile` runs the script with `--test`, which makes
`q.check_log_json()` compare every `q.json_results_append()` entry against
`<name>.log.json` (writing `<name>.log.json.new`), and extracts the
`CHECK: `/`INFO: `/`WARNING: ` lines into `<name>.log` (`.log.check.txt` is
just the `CHECK: ` lines and drives the pass/fail `diff`).

1. Write the test (see the Test Script Pattern below) and register it by
   adding `<name>.log` to the `tests = ...` list of `examples-*/Makefile`.
2. Run it once. With no reference yet, `q.check_log_json()` exits before the
   final `CHECK:` line is printed, so `log.txt` is empty and `make` reports
   `passed` vacuously: the first run only produces the reference content.
3. Install the generated reference and re-run, then install the log:

```bash
./nixpkgs/run-one-example-py.py <name>
cp tmp/examples-py/<name>.py.p/<name>.log.json.new examples-py/<name>.log.json
./nixpkgs/run-one-example-py.py <name>          # now runs to completion
cp tmp/examples-py/<name>.log examples-py/<name>.log
./nixpkgs/run-one-example-py.py <name>          # must print "passed"
```

After step 2, always check that
`tmp/examples-*/<name>.py.p/log.check.txt.new` is non-empty and ends with
`CHECK: finished successfully.` — an empty file means the script exited early
(a missing reference, an assertion, or a crash) and the `passed` line is
meaningless.

Reference `.log.json` files are compared relatively with `check_eps` (the
value passed to `q.check_log_json()`, e.g. `1e-10`), so last-bit differences
from a legitimate numerical change are tolerated, but a changed or added entry
name is a mismatch. Regenerate a reference only when the change is intended —
never edit reference logs to make a failing test pass.

### Run all tests

**REQUIREMENT**: All tests MUST be run via the `nixpkgs/build-many-qlat-pkgs.py` script below. Do NOT loop through individual tests manually — the `tests` package set builds the `qlat-tests` package for the default version and name, which runs the whole test suite (Python, GPT, CPS, C++ and Grid examples) and fails when any `log.check.txt` differs:

```bash
./nixpkgs/build-many-qlat-pkgs.py --group tests
```

The script sets up the nix and nom caches (falling back to `<repo>/tmp/` when the user directories are not writable) and writes the test package to `$HOME/qlat-build/nix/tests/result` (`<repo>/tmp/qlat-build/nix/tests/result` when `$HOME` is not writable). `--group` may be repeated and combined with `-j`/`--cores`, and `./nixpkgs/build-many-qlat-pkgs.py --list-groups` shows every package set (`all`, `all-cuda-tests`, `default`, `tests`, `cuda`, `large-cuda`, `large-cuda-tests`, `large`).

The `qlat_utils`, `qlat` and `qlat_ref` derivations now run their own stdlib
`unittest` suites as nix **install checks**, so `--group tests` exercises those
pytest suites as well as the log-comparison examples.

**DO NOT** use shell loops like `for test in ... ; do ./nixpkgs/run-one-example-py.py $test ; done` — this is incorrect and bypasses the proper test orchestration.

### Test qlat-ref (pure-Python reference package)

`qlat-ref/` is a **packaged** pure-Python package (`pname = qlat_ref`, only
`numpy` required, built with `meson-python` like the other packages).  Its
tests are a **standard-library `unittest` suite** in `qlat-ref/tests/`, not
log-comparison tests, so they are not run by `run-one-example-*.py`.  They are
driven by **pytest + pytest-xdist** (which ship in the Nix environments via
`qlat-py-pkgs`, and are a pip *test* extra, never a runtime dependency) for
parallel execution; `unittest discover` remains supported.

Installation:

- **nix**: it is `pkgs-std-ucxless.qlat_ref` (also `pkgs-pypi.qlat_ref`, ...),
  it is part of the `qlat-tests` and `qlat-jhub-env` package sets, and it is
  therefore installed in the `./result-py-local` environment that
  `install-py-local-kernel-with-nix.py` creates.  The derivation runs the
  suite in its install check via `pytestCheckHook` + pytest-xdist — the same
  runner a developer uses, so a pytest-only collection failure cannot hide
  behind a green unittest run — and a non-zero pytest exit fails the nix
  build.  The derivation sets `dontUsePytestXdist = true`, because xdist's nix
  setup hook would otherwise append `--numprocesses=$NIX_BUILD_CORES` (64 on a
  many-core builder) *after* the pyproject defaults; disabling it lets
  `[tool.pytest.ini_options]` govern so the nix check is the same command.
- **`./scripts/` flow**: `./scripts/qlat-ref.sh` installs it into the
  configured prefix (it is called by `build.default*.sh` and `qlat-all.sh`);
  `./scripts/qlat-ref-test.sh` runs the suite.

Run the tests directly (no nix build needed; this is the canonical command):

```bash
cd qlat-ref
python3 -m pytest
```

The runner configuration lives in `[tool.pytest.ini_options]` of
`qlat-ref/pyproject.toml` (`testpaths = ["tests"]`, `addopts = "-n auto
--maxprocesses=8 --dist loadfile"`), so the plain command needs no flags.
pytest/pytest-xdist ship in `qlat-py-pkgs` (the default `qlat-env` and
`result-py-local`/`qlat-jhub-env`); for pip installs they are installed by
`pip install -e '.[test]'`; a plain `pip install .` still pulls in `numpy` only.

- `python3 -m pytest -n 0` runs sequentially in one interpreter (use this to
  debug ordering or to reproduce a nix-check failure).
- `python3 -m pytest -n 8` overrides the worker count.
- `--dist loadfile` sends each test **file** to one worker.  This is a
  file-isolation setting, not an MPI requirement: this package has no MPI and
  no process-global state, so `--dist loadfile` is kept only because it is the
  same file-per-worker setting the other packages use (it keeps the reported
  failures grouped by module).  Never switch to `--dist load`/`loadscope`
  without re-checking that the tests of one file stay in one interpreter.

`unittest discover` still works with no extra install, and is the equivalent
command:

```bash
cd qlat-ref
python3 -m unittest discover -s tests -t . -v
```

From the repository root (the trailing `-t qlat-ref` makes `tests/`
importable):

```bash
python3 -m unittest discover -s qlat-ref/tests -t qlat-ref -v
```

The historical `python3 -m qlat_ref.tests` entry point still works: it is a
thin shim that discovers and runs the same suite.

The suite is **423 qlat-free tests in 16 test modules**, all run by default
(0 skipped, 0 xfailed; 226 subtests), and needs only `numpy`.  The 18 former
slow multi-trajectory tests now run in the default suite with reduced
trajectory counts, and `TestPackaging` fails hard if `meson.build` is missing
next to the tests (source-relative lookup) instead of skipping.  In the fresh
task-130 default Nix environment the default xdist run reports **41.74 s**;
serial mode (`python3 -m pytest -n 0` or `unittest discover`) remains
supported.  `python -O` is also supported.

The live-`qlat` parity tests **moved out of this package**: they are now
`qlat/tests/test_ref_parity.py` (numerical parity) and
`qlat/tests/test_ref_interface_parity.py` (names, signatures and type members),
because `qlat` is the package that depends on `qlat_ref` — as a check-time
dependency.  `qlat-ref` therefore no longer imports `qlat` at all, and its own
suite needs nothing but `numpy`.

The 18 former slow multi-trajectory tests are split 5 in
`tests/test_hmc_slow.py` and 13 in `tests/test_cgfhmc_slow.py`; they now run by
default with reduced trajectory counts.  Run those modules explicitly with:

```bash
cd qlat-ref
python3 -m pytest tests/test_hmc_slow.py tests/test_cgfhmc_slow.py -v
```


The docs are `docs/qlat-ref/*.md` (overview, types, gauge, observables, smear,
wilson_flow, rng, hmc, cgfhmc), registered in `docs/qlat-ref.rst`; every module
docstring names its page.

### Test qlat-utils

`qlat-utils/` is the C++17/Cython core package (`pname = qlat_utils`).  Its
tests are a **standard-library `unittest` suite** in `qlat-utils/tests/` — 21
test modules, **686 tests** (all run by default; 0 skipped, 0 xfailed,
including the multi-chunk `LatData` encoding round trip, the `DataView` C++
public-field/constructor and tagged-error taxonomy tests, the read-only
`get_data_const`/`ConstVector` C++ contract and static guards, the `lat-data-diff`
CLI regression test, the DataType order/underlying-type/string-policy checks,
the LatData header-split/moved-definition/explicit-instantiation/type-traits/
primary-trait/`IsMpiDataType`/class-head static guards, the
`mpi_auto_error` Python/C++ tests, the Cython
preflight tests, the v1 4-tuple pickle tests and the 4096-resample
deterministic randomized-jackknife convergence stress test) —
not
log-comparison tests, so they are not run by `run-one-example-*.py`.  Like
`qlat-ref/tests/`, the suite is part of the source tree and of the sdist but
meson does **not** install it, so an installed `qlat_utils` carries no test
code and the suite always runs against the **installed** package.  It is
driven by pytest + pytest-xdist, which ship in the Nix environments
(`qlat-py-pkgs`, hence the default `qlat-env` and `result-py-local`/
`qlat-jhub-env`) and remain a pip *test* extra; `unittest discover` remains
supported.  The default pytest invocation is serial (`-n 0`); `-n auto` is the
opt-in 4-worker loadfile run.

**The unbuilt source tree is not importable.**  `qlat-utils/qlat_utils/` in a
checkout has no compiled `qlat_utils/lib/libqlat-utils.so`, so importing it
fails in `qlat_utils/c.py`.  Every runner puts that package root on
`sys.path`, so the suite ships `tests/_path_guard.py` + `tests/conftest.py`,
which strip the unbuilt source root from `sys.path` and bind `sys.modules`
to the installed package; `tests/test_import.py` asserts this, so a regression
fails the suite instead of silently testing the wrong tree.  Never remove
those two files, and keep `--dist loadfile` (see below).

Run the tests directly (no nix build needed; this is the canonical command):

```bash
cd qlat-utils
python3 -m pytest
```

The runner configuration lives in `[tool.pytest.ini_options]` of
`qlat-utils/pyproject.toml` (`testpaths = ["tests"]`, `addopts = "-n 0
--maxprocesses=4 --dist loadfile"`, `required_plugins = ["pytest-xdist"]`), so
the plain command runs serially in one process and needs no flags.
pytest/pytest-xdist ship in `qlat-py-pkgs` (both the default `qlat-env` and
`result-py-local`/`qlat-jhub-env`); for pip installs, `pip install -e '.[test]'`
installs them (and `qlat-ref`); a plain `pip install .` still installs `numpy`,
`psutil` and `cython` only.

- `python3 -m pytest` runs serially in one interpreter by default (`-n 0`; use
  this to debug ordering or reproduce a nix-check failure).
- `python3 -m pytest -n auto` opts in to parallel workers (at most 4, one file
  per worker); `python3 -m pytest -n 8` overrides the worker count.
- `--dist loadfile` sends each test **file** to one worker.  This is a
  correctness rule: the suite runs single-process (no `begin_with_mpi`), but it
  runs the `tests/_path_guard.py` import guard once per interpreter and
  `tests/test_cache.py` drives the **process-wide** cache tree (`qu.cache`,
  `mk_cache`/`rm_cache`/`clear_all_caches`, with an `addCleanup` teardown), so
  a file's tests must share one interpreter.  Never switch to `--dist
  load`/`loadscope` without re-checking that guard and those cache tests.
- Without pytest-xdist the default invocation still fails with `Missing required
  plugins: pytest-xdist` (the `-n`/`--dist` options come from xdist); the Nix
  environments include it.  For a pip install without the test extra,
  `-o addopts= -o required_plugins=` plus `-p no:cacheprovider` runs it anyway.

`unittest discover` still works with no extra install, and is the equivalent
command:

```bash
cd qlat-utils
python3 -m unittest discover -s tests -t . -v
```

From the repository root (the trailing `-t qlat-utils` makes `tests/`
importable):

```bash
python3 -m unittest discover -s qlat-utils/tests -t qlat-utils -v
```

`python3 -m pytest qlat-utils/tests` works from the repository root too.

Measured in the fresh final task-210 default Nix environment: the direct
suite (`python3 -m pytest`) reports **686 passed, 3039 subtests passed** in
5.78 s, with 0 skipped; the Nix install check reports **686 passed, 3027
subtests passed** (the 12-subtest difference is environment/condition-dependent;
all 686 tests pass in both).  The static guards
cover the guarded class head, the retained in-class `static_assert`, the
moved definitions and explicit instantiations, `QLAT_ENABLE_IF`/
`QLAT_ENABLE_IF_ND`, the absent `qlat::is_same` wrapper, the absent old element helpers,
the primary type-trait placements and qlat-level `type-traits.h`/`IsMpiDataType`
split, `IsDataContainerType` conditional values and `IsBasicLatDataType`
primary/six-specialization split, `IsDataVectorType` utils=8/vector=2,
`IsBasicDataType` types.h=37 (generic `WilsonVectorT<T>` present, dormant
`ColorMatrixT<RealDD>` absent), the generic-base/public-container guard split,
`IsMatrixVectorElementType` exact-four values, the absent public codec and
`qlat::latdata` namespace, `DataType::None`,
the tagged-error/Cython-handler contract, the read-only
`ConstVector`/`get_data_const` overloads and the `mpi_auto_error` signatures.
The `test_cli.py` CLI regression, `test_data_view_cpp.py` DataView/error
harness, `test_vector_cpp.py`/`test_get_data_const.py` C++ contracts and the
DataType order/uint32/string-policy guards pass in the fresh environment (not
skipped).  The fresh Nix build install checks also run this suite and pass.
All 686 tests run by default; there is no opt-in slow-test gate.

`qlat-ref` is a **test-time** dependency only: the reference-parity checks
compare against its pure-NumPy implementations.  It is not a runtime
dependency and must never become one — and the tests never import `qlat`
(that would be a build cycle).

**nix**: the `qlat_utils` derivation runs this same suite as an install check
via `pytestCheckHook` + pytest + pytest-xdist, so a failing test fails the nix
build.  `qlat_ref` is a check-time input (resolved through `callPackage`, and
acyclic because `qlat_ref` needs only `numpy`).  The derivation sets
`dontUsePytestXdist = true` (otherwise xdist's nix hook appends
`--numprocesses=$NIX_BUILD_CORES` after the pyproject defaults, overriding the
`--maxprocesses=4` cap) and `pytestFlags = ["-p" "no:cacheprovider" "-v"]`, and
`pythonImportsCheck = ["qlat_utils"]`.  The check is enabled only for
working-tree sources — `doCheck = builtins.isPath qlat-src.qlat-utils;` —
because the `-pypi` variants build from released sdists that carry no
`tests/`; there pytest would exit 5 ("no tests ran") and fail the build.
(Spell the switch `doCheck`, not `doInstallCheck`: that nixpkgs discards the
latter and derives the install-check flag from `doCheck` alone.)  In the
`./scripts` flow, `./scripts/qlat-utils-tests.sh` runs the suite in the
configured prefix.

### Test qlat

`qlat/` is the main C++/Cython library package (`pname = qlat`).  Its tests are
a **standard-library `unittest` suite** in `qlat/tests/` — **6 test modules,
170 tests** (45 + 16 + 32 + 15 + 57 + 5); `test_lat_data.py` has 57 tests,
including the static guard tests that pass against the headers, and
`test_constvector_contract.py` has 5 tests. In the fresh final task-214 default Nix
environment the suite reports **170 passed** at one rank with **564 subtests**,
and **170 passed per rank** at two ranks with **566 subtests per rank** (the
extra two are rank-dependent subtests in `test_lat_data.py`); 0 skipped at both
ranks. The modules are: 45 numerical parity tests in `test_ref_parity.py`, 16
interface parity tests in `test_ref_interface_parity.py` (both against
`qlat_ref`), 32 MPI tests in `test_mpi.py` (including 7 `TestMpiAutoError`
tests), 15 tests of the import guard itself in `test_path_guard.py`, 57
LatData tests in `test_lat_data.py` (exports and the `DataType` API,
`bcast`/`glb_sum` collectives, collective load with Cython preflight,
PointsSelection/SelectedPoints adapters, `contract_*` wrappers, and the
Cython/C++ static guards, including enum-order, underlying-type,
v1 4-tuple pickle/string-policy, and the `TestFieldSelectedGuardContract`
Field/Selected class-head and Geometry basic-type checks), and 5 `ConstVector`/
`get_data_const` contract tests in `test_constvector_contract.py`. They are
part of the source tree and of the sdist but
meson does not install them, so the suite runs against the **installed**
package.  They are driven by pytest + pytest-xdist, which ship in the Nix
environments via `qlat-py-pkgs` and remain a pip *test* extra, never a runtime
dependency; `unittest discover` remains supported.  The parity modules are the
ones that moved here out of `qlat-ref/tests/` (see "Test qlat-ref" above).

The same source-tree-shadowing hazard as `qlat-utils` applies — a checkout has
no generated `qlat/c.py` — so `tests/_path_guard.py` + `tests/conftest.py`
strip the unbuilt source root from `sys.path` and bind the installed package.
Because that guard is load-bearing for running against the installed package,
it has its own unit-test module (`tests/test_path_guard.py`): canonical
resolution of every path spelling the runners produce (`''`, `.`, relative,
absolute, trailing slash, symlinked), the unbuilt-source-root predicate, a
per-module re-sweep that does not accumulate entries, and a symlink-aware
purge.

Run the tests directly (no nix build needed; this is the canonical command):

```bash
cd qlat
python3 -m pytest
```

The runner configuration lives in `[tool.pytest.ini_options]` of
`qlat/pyproject.toml` (`testpaths = ["tests"]`, `addopts = "-n auto
--maxprocesses=4 --dist loadfile"`, `required_plugins = ["pytest-xdist"]`), so
the plain command needs no flags.  pytest/pytest-xdist ship in `qlat-py-pkgs`
(the default `qlat-env` and `result-py-local`/`qlat-jhub-env`); for pip installs
they come from `pip install -e '.[test]'` (which also pulls in `qlat-ref`), and
a plain `pip install .` still installs `qlat-utils`, `sympy` and `mpi4py` only.

- `python3 -m pytest -n 0` runs sequentially in one interpreter.
- `python3 -m pytest tests/test_mpi.py -v` runs just the MPI module.
- `--dist loadfile` is a **correctness requirement**, not a tuning choice: the
  MPI-owning module (`tests/test_ref_parity.py`) calls
  `q.begin_with_mpi([[1, 1, 1, 1]])` once per module in `setUpModule`
  (guarded by `q.is_initialized()`, and deliberately with no `q.end_with_mpi()`
  in `tearDownModule` — a begin → end → begin cycle aborts), and the qlat
  geometry it initializes is a process-wide singleton.  Never switch to
  `--dist load`/`loadscope` without re-checking that hook.
- The default run is **single rank, in process**: `begin_with_mpi([[1, 1, 1,
  1]])` matches mpi4py's singleton `MPI.COMM_WORLD` of size 1, so no `mpiexec`
  is needed.

`unittest discover` still works with no extra install, and is the equivalent
command:

```bash
cd qlat
python3 -m unittest discover -s tests -t . -v
```

From the repository root (the trailing `-t qlat` makes `tests/` importable):

```bash
python3 -m unittest discover -s qlat/tests -t qlat -v
```

`python3 -m pytest qlat/tests` works from the repository root too.

**Multi-node.**  xdist parallelizes files *within one MPI rank*, it never
parallelizes the ranks, so the default `-n auto` must be switched off: a
multi-node run spawns one pytest per rank and each rank must be told not to
fork workers.  `-n 0` is exactly that (xdist's own "no workers" value):

```bash
cd qlat
mpiexec -n 2 --oversubscribe --bind-to none python3 -m pytest -n 0 tests/test_mpi.py
```

For a plain pip install without the test extra (no xdist), use the equivalent
override instead: `python3 -m pytest tests/test_mpi.py -o addopts=
-o required_plugins= -p no:cacheprovider`.  The whole suite is **rank-aware**
and runs all tests at both one and two ranks: `q.Geometry` picks a `1x1x1xN`
decomposition at `N` ranks and the suite derives `total_site` from the
decomposition (a `q.Geometry` extent must be divisible by the node
decomposition, which a fixed `total_site` would violate).  `tests/test_mpi.py`
branches on `q.get_num_node()` instead of skipping, so its 32 tests run at one
rank as well as at two.

Measured in the fresh final task-214 default Nix environment: the one-rank run
reports **170 passed, 564 subtests** (0 skipped; 3.20 s); the two-rank run
reports **170 passed per rank** and **566 subtests per rank** (0 skipped at
both ranks; 4.53 s and 4.54 s).
The fresh Nix build install check reports **170 passed, 564 subtests** and passes.
There are no rank-dependent or `qlat_ref`-import skips: every test runs at both
one and two ranks.

`qlat-ref` is an **unconditional test-time** dependency of the two parity
modules (and their extra): both import `qlat_ref` directly, so a missing
reference package is a collection error rather than a skip.  It is not a
runtime dependency; `qlat`'s runtime requirements stay `qlat-utils`, `sympy`
and `mpi4py`.

**nix**: the `qlat` derivation runs this same suite as an install check via
`pytestCheckHook` + pytest + pytest-xdist, with the same
`dontUsePytestXdist = true`, `pytestFlags = ["-p" "no:cacheprovider" "-v"]`,
`pythonImportsCheck = ["qlat"]` and `doCheck = builtins.isPath qlat-src.qlat;`
guard as `qlat_utils` (the `-pypi` sdists carry no `tests/`), plus
`mpiCheckPhaseHook`; `qlat_ref` is a check-time input.  In the `./scripts`
flow, `./scripts/qlat-tests.sh` runs the suite in the configured prefix and
documents the multi-node command (do not confuse it with
`./scripts/qlat-test.sh`, which runs a single example).

### Run a new program with the nix-built environment

Always run new programs under `<project_root>/tmp/` (or a sub-directory) to keep test artifacts out of the source tree.

Source `setenv-qlat.sh` from the nix result to configure PATH, PYTHONPATH, LD_LIBRARY_PATH, etc. (`bind-gpu-qlat.sh` and `mpiexec` are then on `PATH`):

```bash
source result-py-local/bin/setenv-qlat.sh
mkdir -p tmp
cd tmp
mpiexec -n 2 --oversubscribe --bind-to none bash bind-gpu-qlat.sh python3 -m mpi4py ./your-script.py
```

See the `%.log` rule in `examples-py/Makefile` for the full invocation pattern (mpi options, CHECK-line extraction, etc.).

### Fast iteration on pure-Python changes

For a quick edit/run loop, shadow the installed package instead of rebuilding.
Site-packages entries are symlinks into the nix store, so copy with `-L`:

```bash
source result-py-local/bin/setenv-qlat.sh
mkdir -p tmp/pylib
cp -rL "$(python3 -c 'import qlat_utils, os; print(os.path.dirname(qlat_utils.__file__))')" tmp/pylib/qlat_utils
chmod -R u+w tmp/pylib/qlat_utils
cp qlat-utils/qlat_utils/data.py tmp/pylib/qlat_utils/data.py
cd tmp
PYTHONPATH=$PWD/pylib mpiexec -n 2 --oversubscribe --bind-to none python3 -m mpi4py ./script.py
```

The compiled extensions still come from the store build, so this validates
Python logic only. A rebuild plus the official runner is always required for
the final verification. `result-py-local` is just a symlink, so it can also be
repointed at another build temporarily (e.g. to check an earlier commit) as
long as it is restored afterwards.

## Code Style — C++

Configuration: `.clang-format` (Google base, Linux braces, left pointers).

### Formatting
- **Indentation**: 2 spaces (no tabs). Vim modeline: `ts=2 sw=2 expandtab`
- **Braces**: Linux style — opening brace on next line for functions, same line for control flow
- **Pointers**: Left-aligned (`int* p`, not `int *p`)
- **Standard**: C++17 (`cpp_std=c++17` in meson.build)

### Naming
- Structs: `PascalCase` — e.g., `GeometryNode`, `Field`, `SelectedField`
- Functions: `snake_case` — e.g., `get_elem`, `coordinate_from_index`
- Variables: `snake_case`; data members use plain names with no trailing underscore
- Constants: `UPPER_CASE` or `PascalCase` for enum values
- Template params: `PascalCase` — e.g., `template <typename M>`
- Type aliases: `using` with `PascalCase` — e.g., `using GaugeField = GaugeFieldT<>;`

### Structs and Members
- Use `struct` (never `class`) for every qlat C++ record type; members are
  public. Do not write `private:`/`protected:` member labels and do not add
  redundant `public:` labels inside structs. `enum class` remains the
  scoped-enum exception; existing `enum struct` declarations stay as-is.
- Order struct elements as: support declarations required by a non-static data
  field (dependency exceptions), non-static data members (preserve their
  relative order), remaining nested types/enums/aliases/static
  constants/`static_assert`s, constructors/destructor, methods (including
  static methods and operators), and friend functions. Preserve required
  dependency exceptions (for example static constants, aliases or nested types
  before the data that uses them) and `QFileBase`'s virtual-destructor
  position for vtable/ABI; never reorder non-static data members (layout/ABI).
- Do not use trailing-underscore data-member names; use plain `snake_case`
  (for example `data`, `dtype`, `kind`, `status`, `set`, `value`). Use the
  public fields directly rather than trivial accessors.
- Cython `cdef class`/`cdef cppclass` syntax is unchanged and is not part of
  the C++ `struct` rule; embedded C++ template parameters still use
  `typename`.

### Includes & Headers
- `#pragma once` for include guards (no `#ifndef` guards)
- Project headers first, then system headers
- All code in `namespace qlat { ... }`
- LatData C++ headers are split: `<qlat-utils/lat-data.h>` is the minimal type
  header (`LatDim`/`LatInfo`, `LatDataT`, `LatDataPayload`, `LatData`, and
  `DataType` via `data-type.h`; it forward-declares `DataView`/`QFile`,
  includes `<qlat-utils/complex.h>`, `<qlat-utils/data-type.h>` and
  `<qlat-utils/type-traits.h>` directly, declares the public static factory
  `LatData::from_info(const LatInfo&, const DataType)` (defined in
  `lib/lat-data-any.cpp`), and gives `LatDataT` the class-head
  guard), while installed `<qlat-utils/lat-data-func.h>` includes it and holds
  the public declarations plus the 5 open-`VecS` and 3 complex-factor header
  templates (including `get_data`/`get_data_const`, `lat_data_get`/
  `lat_data_get_const`, `glb_sum_in_place`, `bcast`, `glb_sum`, `LatDataT`
  `qnorm`, `check_consistency`, `cast`).
  It has **no public header constants, public status/error enums or
  exception structs**: the four header/glimpse strings are hidden
  constants in private `lib/lat-data-internal.h`/`lib/lat-data-file.cpp`,
  the MPI status/priority protocol is private, and public code uses standard
  tagged exceptions. Closed helper, `LatDataT` member and
  `LatData::as_typed`/`from_typed` definitions live in non-installed
  `lib/lat-data-templates-impl.h` with explicit instantiations in
  `lib/lat-data-templates.cpp`; the 5 non-template `LatDim` helpers are `API`
  functions in `lib/lat-data.cpp`. The header has 0 `inline ` definitions, 0
  `LatDataT<T, B>::` definitions and 0 `QLAT_ENABLE_IF_ND` occurrences;
  `lat_info_size` and `lat_data_size` keep their `= 0` defaults only in the
  header declarations. There is no shim: include `lat-data-func.h` explicitly
  for functions, and `data-view.h`/`qar.h` explicitly for `view()`/QFile
  methods. Internal limits, the MPI descriptor, `qlat::detail::is_valid_utf8`,
  and the hidden private payload codec declarations
  `qlat::detail::encode_payload`/`decode_payload` live in non-installed
  `qlat-utils/qlat_utils/lib/lat-data-internal.h`; the codec definitions
  remain in `lib/lat-data-any.cpp` for the `.lat`/MPI codec and C++ `cast`,
  with no installed-header or `everything.pxd` declaration.
  The raw-byte `get_data(const DataView&)`/`get_data_const(const DataView&)`
  overloads are declared in `utils.h` (which includes `data-view.h`) and
  defined out-of-line in `lib/utils.cpp` next to the string overloads; include
  `utils.h` for them, while `data-view.h` stays standalone with no `get_data`.
  They return `Vector<Char>`/`ConstVector<Char>` and have no element-type
  parameter.
- `qlat-utils/qlat_utils/include/qlat-utils/type-traits.h` is installed and
  self-contained: it includes `<qlat-utils/qacc.h>`, `<cstdint>`, `<string>`
  and `<type_traits>` and defines the generic defaulted `QLAT_ENABLE_IF`
  macro, its no-default `QLAT_ENABLE_IF_ND` companion, and the six generic
  primary trait structs `IsBasicDataType`, `IsDataValueType`,
  `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType` and
  `IsBasicLatDataType` in `namespace qlat`; all specializations remain in
  their original headers. `IsDataContainerType` has primary `value=false`,
  `ElementaryType` and `get_type_name()`; its ten qlat wrapper
  specializations set `value` conditionally from `IsBasicDataType` (the
  `Field`/`SelectedField`/`vector` families use the inner type,
  `GaugeFieldT<D>` uses `ColorMatrixT<D>`, and `Propagator4dT<D>` uses
  `WilsonMatrixT<D>`), so unsupported-inner wrappers are false. The
  `IsBasicLatDataType` primary is `template <typename M>` with
  `value=false`, `is_complex=false`, `dtype=DataType{}` (value-initialized 0,
  equal to `DataType::None` once `data-type.h` defines the enum),
  `ElementaryType = typename IsBasicDataType<M>::ElementaryType`, and
  `get_type_name()=="unknown_type"`; its six full specializations are in
  `data-type.h`. `type-traits.h` forward-declares
  `enum class DataType : std::uint32_t;` and does not include `data-type.h`,
  `complex.h` or `types.h`. The new installed qlat-level
  `qlat/qlat/include/qlat/type-traits.h` includes only `<mpi.h>` and
  `<string>` and defines the `IsMpiDataType` primary; `qlat/mpi.h` includes it
  and retains all five specializations (`int8_t`, `int32_t`, `int64_t`,
  `RealF`, `RealD`) plus its helpers. `qlat::is_same` and `qlat::is_same_v` do not
  exist; use `std::is_same_v` directly with a direct `<type_traits>` include
  (152 direct uses in the source/tests). The `qacc.h` include is retained for
  installed-header compatibility/transitive include contract even though
  `type-traits.h` itself does not use it. On NVCC, `std::is_same_v` is
  value-only (`if constexpr`, static asserts, macro conditions); ODR-use,
  address, reference and function-pointer use in device code is unsupported.
  `data-type.h` is independent of LatData and self-contained; it includes
  `complex.h` for the six tag aliases, `type-traits.h` and `types.h` (so the
  `IsBasicDataType` specializations used by the `ElementaryType` aliases are
  visible) plus `<cstdint>`/`<string>`/`<type_traits>`, defines the six
  full `IsBasicLatDataType` specializations (`ComplexD`/`ComplexF` complex,
  `RealD`/`RealF`/`Long`/`Int` real/integer; `value=true`, matching `dtype`,
  `ElementaryType = typename IsBasicDataType<...>::ElementaryType`, and
  `get_type_name()` equal to the member name), and declares the dtype
  helpers; it can be included directly. The old
  `is_supported_element_by_lat_data<T>()` and `data_type_from_element<T>()`
  helpers are removed (no aliases), and the former `GetBasicDataType` name is
  removed (no alias; use `IsDataContainerType`).

### Error Handling
- Use project macros: `qassert(cond)`, `Qassert(cond)`, `qerr(msg)`, `Qassert_info(cond, {...})`
- Public C++ throws standard exceptions: `std::invalid_argument` for invalid
  argument/precondition errors and `std::runtime_error` for
  runtime/collective/I/O errors, with canonical `what()` prefix
  `"<PythonExceptionName>: <message>"` (`ValueError`, `TypeError`,
  `BufferError`, `FileNotFoundError`, `OSError`, `RuntimeError`).
  `qassert`/`Qassert`/`qassert_info`/`Qassert_info` print the existing
  diagnostic and throw tagged `std::invalid_argument` (`ValueError`); `qerr`/
  `Qerr` print the existing diagnostic and throw tagged `std::runtime_error`
  (`RuntimeError`); `qwarn`/`Qwarn` remain non-throwing. Device/`QLAT_IN_ACC`
  and `SKIP_ASSERT` branches keep abort/assert behavior. `DataView`
  constructor validation and `qerr` sites are tagged; use
  `check_consistency(const LatInfo&, DataType)` (empty string = consistent) for
  metadata checks.
- The Cython handler `qlat_latdata_handler` (in
  `qlat-utils/qlat_utils/everything.pxd`) parses the first `": "` tag, maps it
  to the Python exception, strips the tag, and maps untagged standard
  exceptions by C++ type; all `except +` declarations in qlat-utils/qlat/
  qlat-grid/qlat-cps use it (no private bridge). Remaining intentionally
  untagged C++ families still map by exception type: `get_data(DataView)`/
  `get_data_const(DataView)` (C++-only), `rng-state.cpp` parse errors,
  `mpi-auto.cpp` transport errors, `selected-points` dtype mismatch and some
  vector_utils validation sites.
- Warnings: `warn(msg)` or `displayln_info(ssprintf("WARNING: ..."))`
- Test markers: `displayln_info("CHECK: ...")` for test verification

### Key Macros/Decorators
- `qacc` — accelerator decorator (CPU/GPU portability)
- `TIMER("name")` — scope-based timer
- `API` — DLL export macro
- `QLAT_ENABLE_IF(X)` — defaulted SFINAE guard from `type-traits.h`
  (`std::enable_if_t<(X), bool> = true`) for template/class heads; function
  guards keep a plain return type. `LatDataT` uses it in its class head
  (`template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>`),
  adding a second defaulted bool class parameter; `Field` and `SelectedField`
  use `QLAT_ENABLE_IF(IsDataValueType<M>::value)` in their class heads and
  `SelectedPoints` uses it in its forward declaration (the definition uses
  `QLAT_ENABLE_IF_ND`), likewise adding a second defaulted bool parameter.
  The public data wrappers `Handle`, `ConstHandle`, `Vector`, `ConstVector`,
  `Array`, `ConstArray`, `vector` and `box` use
  `QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a defaulted bool (second
  parameter, or third after `N` for `Array`/`ConstArray`), as do the
  `ConstVector`/`ConstArray` forward declarations; `MatrixT` and `MvectorT`
  use `QLAT_ENABLE_IF(IsMatrixVectorElementType<T>::value)` with a second
  defaulted bool. Existing uses stay unchanged, and the `SprngSha256`
  constructor/seed guards remain template-head guards. Guard conditions
  containing a comma need an extra pair of parentheses.
- `QLAT_ENABLE_IF_ND(X)` — no-default companion from `type-traits.h`
  (`std::enable_if_t<(X), bool>`). Use it for out-of-line definitions instead
  of repeating a defaulted guard: the five out-of-line `LatDataT` member
  definitions and the three complex-factor operator definitions in
  `lib/lat-data-templates-impl.h` write
  `QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B` /
  `QLAT_ENABLE_IF_ND(is_complex<T>()) B` (8 LatDataT-related uses, all in the
  private impl and 0 in the LatData headers). For the qlat classes, the
  `SelectedPoints` definition uses
  `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)` and exactly 15 out-of-line
  member definitions (5 each for `SelectedPoints`, `Field`, and
  `SelectedField`) use `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B` and
  `Class<M, B>` qualified/self types. In `handle.h`, the `ConstVector` and
  `ConstArray` definitions and the out-of-line `Vector::as_const`/
  `Array::as_const` definitions use
  `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B` (4 ND uses; `Vector<M, B>`
  and `Array<M, N, B>` classes). The 29 element helpers and 14 split
  helper definitions are
  unguarded plain template functions; the closed helper definitions (including
  `get_data`/`get_data_const` and `lat_data_get`/`lat_data_get_const`), 5
  `LatDataT` member definitions and 3 `LatData::as_typed`/`from_typed`
  definitions live in the impl with explicit instantiations in
  `lib/lat-data-templates.cpp`, and the 5 non-template `LatDim` helpers are
  `API` definitions in `lib/lat-data.cpp`. The defaulted second bool class
  parameter changes `LatDataT` class arity and mangled names (default uses are
  mangled `LatDataT<T, true>`), requiring a full rebuild; only the default
  `B=true` specialization is explicitly instantiated (`B=false` is an
  implementation-detail default with no use).
- `std::is_same_v` — use the standard trait directly (152 direct uses; no
  `qlat::is_same` or `qlat::is_same_v`). In source code (excluding test
  guards) there are 100 `QLAT_ENABLE_IF` uses and 28 `QLAT_ENABLE_IF_ND` uses:
  8 in the private LatData impl; 16 in qlat `core.h` (1 `SelectedPoints`
  definition plus 15 out-of-line definitions); and 4 in `handle.h` (the
  `ConstVector`/`ConstArray` definitions plus the out-of-line
  `Vector::as_const`/`Array::as_const` definitions). This includes the new
  guard sites: 6 IF uses in `handle.h`, 2 in `vector.h`, 2 in `mat-vec.h`
  (`MatrixT`/`MvectorT`) and 2 data-helper guards in `utils.h`; there are 0
  direct `std::enable_if_t` function guards. On NVCC
  keep use value-only (`if constexpr`, static asserts, macro conditions); no
  ODR-use, address, reference or function-pointer use in device code.

## Code Style — Python

### Imports
```python
import qlat_gpt as qg   # MUST be first if used (initializes GPT environment)
import numpy as np
import qlat as q
import qlat_utils as qu   # if needed
```
`qlat_gpt` must be imported before all other packages when it is used, as it initializes the GPT/Grid runtime environment. After that, standard library, then `qlat` (aliased as `q`). Avoid `import *`; use explicit imports instead.

Inside the packages themselves a module keeps its Python level qlat imports in
a module local `class q` block (as in `qlat_utils/data.py` and
`qlat_utils/jackknife_utils.py`) and refers to them as `q.<name>`, so that a
module does not re-export what it merely imports; non qlat imports
(`import numpy as np`, `import sys`, ...) stay at module level, and the same
holds for `cimport` in a `.pyx`. The exception is a module whose whole purpose
is to re-export — `qlat_utils/c.py`, the `qlat_grid`/`qlat_cps` `c.py`
aggregators and their `init.py`/`prop.py` facades — which keep their
`from .x import *` / re-export list, and imports deliberately placed after the
definitions to break an import cycle, which keep their position. When moving
such an import, keep the package `__init__` and the `__all__` lists in mind:
they must not lose a name.

### Conventions
- Shebang: `#!/usr/bin/env python3` for executable scripts
- `snake_case` for functions/variables, `PascalCase` for classes
- f-strings for formatting
- No type hints in example scripts (but welcomed in library code)
- No blank lines inside function bodies: use an indented `#` separator line
  instead. `lint.py` enforces this (see below).

### MPI conventions
- Start with `q.begin_with_mpi()` / `q.begin_with_gpt()` /
  `q.begin_with_grid()` and finish with the matching `q.end_with_mpi()` /
  `q.end_with_gpt()` / `q.end_with_grid()`.
- Node identity: `q.get_id_node()` / `q.get_num_node()`. For collective
  operations use the communicator from `q.get_comm()`, which satisfies
  `comm.rank == q.get_id_node()` (the qlat node order differs from
  `MPI_COMM_WORLD` for some Grid layouts).
- Every node must call collective operations the same number of times; guard
  node-specific work with `if q.get_id_node() == 0:` only for things like
  printing and single-node file writes.
- Split work over nodes with `q.get_distributed_range(total, id_node,
  num_node)` (contiguous, node-ordered, covers the whole range) and use
  `q.get_collective_comm(tag)` for new collective MPI code.

### Test Script Pattern
```python
# Global function definitions BEFORE q.begin_with_mpi()
def my_helper():
    ...

q.begin_with_mpi(size_node_list)
q.json_results_append("test description")
# ... test logic with assert for correctness ...
q.json_results_append("plaq", plaq_value, 1e-10)  # floating-point result
q.json_results_append(f"n_marks = {n_marks}")     # int/bool -> name only
```
- **Functions first**: Define all helper functions before `q.begin_with_mpi()`.
- **Results**: `q.json_results_append(name, value[, eps])` is only for floating-point results (`float`, `complex`, a numeric `numpy.ndarray`). For any non-float result (boolean/flag, integer count, string, exception outcome, plain marker) pass a single string and encode the outcome in it, e.g. `q.json_results_append(f"match = {ok}")`. Never fabricate a float (`float(ok)`, `float(len(x))`, `1.0` for `True`).
- **No intermediate CHECK lines**: Use `q.json_results_append` to record test results. Do NOT use `q.displayln_info("CHECK: ...")` for intermediate test output — those lines are compared against reference `.log` files and make tests brittle.
- **Only one CHECK line**: Every test must end with `q.displayln_info("CHECK: finished successfully.")` as the final line.
- **Comparisons**: `q.check_log_json(__file__, check_eps=...)` compares the
  recorded floats relatively; when a test also asserts something itself, use a
  tolerance (e.g. a max-relative-difference helper) rather than
  `np.array_equal` unless exact equality is really part of the contract.

### Data analysis
Jackknife and error analysis has a dedicated, documented API: use
`q.g_mk_jk()` / `q.g_jk_avg_err()` / `q.g_jk_size()` with the shared settings
in `q.default_g_jk_kwargs` (or the `q.JkKwargs(...)` context manager) instead
of hand-rolling jackknife code. Collective MPI variants are
`q.g_mk_jk(..., is_sync_node=True)` (same input on every node) and
`q.g_mk_jk_distributed()` (input split between the nodes). See
`docs/qlat-utils/qlat_jackknife_utils.md` and
`docs/contents/how_to_analysis.md`.

## Code Style — Cython

### Directives (top of .pyx files)
```python
# cython: binding=True, embedsignature=True
```
Do **not** add the old implicit string-conversion options
(`c_string_type=unicode`, `c_string_encoding=utf8`) back: conversions are
explicit (below), so UTF-8 decode/encode is visible and deterministic at each
boundary, and those options trigger the Cython 3.3 PEP 263 ambiguity warning
on the first two lines of every module.

### Explicit string conversion
Python-visible text APIs take and return `str` (always UTF-8); genuinely
binary APIs take and return `bytes`. Do not rely on implicit C/C++ string
conversion — convert explicitly at the boundary with the inline helpers in
`qlat-utils/qlat_utils/string_utils.pxd` (`as_bytes`, `as_str_std`,
`as_str_c`; available unprefixed via `from qlat_utils.all cimport *`, or as
`cc.as_bytes(...)` in modules that do `cimport everything as cc`):

- **Text return**: `as_str_std(std_string_expr)` or `as_str_c(char_ptr_expr)`
  (or `.decode('utf-8')`); e.g. `return as_str_std(cc.show(x))`.
- **Text/binary argument**: `as_bytes(pyobj)` at the C++ call; drop the C
  type from the Python signature, and keep a bytes local when a `char*` is
  needed (`cdef bytes b = as_bytes(fn)` — casting a temporary is rejected).
- **`std::vector<std::string>` ↔ Python list**: decode with
  `[as_str_std(v) for v in vec]`, encode with
  `[as_bytes(x) for x in lst]`; the Python-level API is a `list[str]`.
- **Binary data**: keep `bytes` end-to-end — `content_bytes`, `qcat_bytes`,
  `read_data_bytes`, `save_str()`/`load_str()`, the bytes branches of
  `write`/`qtouch`/`qappend` and the buffer protocol are never decoded.
- **Internal round-trips**: when a C++ string is passed to a Python-level
  method, decode at the call site (`self.save_node(as_str_std(path))`) so
  callees keep receiving `str`.

### Conventions
- `cimport` for C++ declarations, `import` for Python
- `snake_case` methods, `PascalCase` classes
- Cython `cdef class`/`cdef cppclass` syntax is unchanged and is not part of
  the C++ `struct` rule; C++ snippets embedded in Cython use `typename`
  template parameters.
- Section separators: `### -------------------------------------------------------------------`
- Error context: `fname = q.get_fname()` for error messages

## Lint and Formatting

`lint.py` is the repository formatter; run it on the files you touch before
committing (the tree is expected to be lint-clean):

```bash
python3 lint.py path/to/file.py        # rewrite in place
python3 lint.py qlat-utils/qlat_utils  # a whole directory
python3 lint.py --check path/to/file.py   # exit 1 if changes are needed
python3 lint.py --diff path/to/file.py    # show the proposed changes
```

It formats `.py` with `ruff`, `.pyx` with a regex-based pass and C/C++
`.c/.cc/.cpp/.cxx/.h/.hpp` with `clang-format`, and it replaces empty lines
inside function/method bodies with indented comment lines (`#` for
Python/Cython, `//` for C/C++). Module-level blank lines and blank lines
between functions are left alone.

## Documentation

Each module's docstring names its documentation file and asks you to update
it:

```
Documentation: ``docs/qlat-utils/qlat_data.md``
.. note:: Update the documentation when updating this source file.
```

86 modules currently follow this convention. The mapping is `docs/<package>/qlat_<module>.md`
(e.g. `qlat-utils/qlat_utils/data.py` → `docs/qlat-utils/qlat_data.md`,
`qlat/qlat/hmc.pyx` → `docs/qlat/qlat_hmc.md`); when in doubt, follow the path
in the docstring. `docs/contents/` holds the prose guides (installation,
environment variables, command line arguments, analysis workflow, ...) and
`docs/*.rst` / `docs/*.md` cover the larger subsystems (jackknife,
auto-contractor, `qlat_gpt`, `qlat-scripts-v1`, ...).

The LatData dtype-system migration guide is
`docs/contents/latdata-migration.md` (registered in `docs/index.rst`): it maps
the old typed `LatData*` names/`is_complex=` inputs/factories/loaders to the
single-class `LatData` plus `DataType` selector, documents the removed Python
shims/alias strings, the `.lat` compatibility and the v1 4-tuple pickle state/
old-pickle rejection policy, the element-tagged C++ `LatDataT<Element>`
container, the type-erased
`LatData` handle and the public-field `DataView`. The per-module references
are `docs/qlat-utils/qlat_lat_data.md` (LatData / C++ LatData APIs),
`docs/qlat-utils/qlat_types.md` (DataType and ElemType), `docs/qlat-utils/qlat_timer.md`
(`mpi_auto_error` and timer/MPI node helpers), `docs/qlat/qlat_mpi.md`
(collectives and preflight) and `docs/contents/qlat-core.md` (Field/Selected
`get_data`/`ConstVector` APIs).

Current consolidated contract (keep these docs in sync with code):

- **C++ type helpers:** `DataType` is `enum class DataType : std::uint32_t` in
  the self-contained, LatData-independent
  `qlat-utils/qlat_utils/include/qlat-utils/data-type.h` (includes
  `complex.h`, `type-traits.h`, `types.h`, `<cstdint>`/`<string>`/`<type_traits>`):
  `None = 0` is the invalid/absent sentinel and the six valid members are
  `ComplexD = 1`, `RealD = 2`, `ComplexF = 3`, `RealF = 4`, `Long = 5`,
  `Int = 6` (`Long` -> `int64`, `Int` -> `int32`). The Cython enum and Python
  `DataType` expose the six valid members only. The element-type predicate and
  mapping is the `IsBasicLatDataType<M>` trait: the primary is in
  `type-traits.h`, the six full specializations are in `data-type.h`
  (`value`, `is_complex`, `dtype`, `ElementaryType`, `get_type_name()`);
  `data-type.h` includes `types.h` for the `IsBasicDataType` mappings and
  `type-traits.h` does not include `types.h`/`data-type.h`/`complex.h`. The
  former `is_supported_element_by_lat_data<T>()` and
  `data_type_from_element<T>()` helpers are removed (no aliases). For
  unsupported types `value=false` and `dtype=DataType::None`;
  `ElementaryType` is `IsBasicDataType<M>::ElementaryType` (so `char` maps to
  `Char`, not literal `char`), and because `DataType::None` is an enum value,
  not a type, `IsBasicLatDataType<DataType::None>` is invalid template
  syntax. The dtype helpers `is_valid_dtype`, `dtype_is_complex`,
  `dtype_is_integer`, `dtype_name`, `dtype_from_name`, `can_cast` live in
  `data-type.h` (namespace `qlat`, definitions in
  `lib/lat-data-metadata.cpp`). `dtype_from_name` returns `DataType` (`None`
  for unknown names, including `"None"`), `is_valid_dtype(None)` is false and
  `dtype_name(None)` rejects with a tagged `ValueError`.
- **Namespace and private codec:** the `qlat::latdata` namespace is removed.
  The nine public functions (`is_valid_dtype`, `dtype_is_complex`,
  `dtype_is_integer`, `dtype_name`, `dtype_from_name`, `can_cast`,
  `check_consistency`, `cast`, `qnorm`) are directly in `namespace qlat` with
  unchanged names/signatures; private helpers (`encode_payload`,
  `decode_payload`, `is_valid_utf8`, existing detail helpers) are in
  `qlat::detail`. The hidden codec declarations live only in non-installed
  `lib/lat-data-internal.h`, definitions in `lib/lat-data-any.cpp`; installed
  headers/`everything.pxd` declare no public codec. The old
  `qlat::latdata::*` symbols disappear, requiring a full rebuild; `.lat`
  bytes, MPI descriptor version 1, Python names and `LatData` layouts are
  unchanged.
- **Traits and headers:** `type-traits.h` owns `QLAT_ENABLE_IF` and
  `QLAT_ENABLE_IF_ND` plus the six generic primary trait structs
  (`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`,
  `IsDataContainerType`, `IsBasicLatDataType`), with specializations in their
  original headers and the retained compatibility `qacc.h` include.
  `IsDataContainerType` has primary `value=false`, `ElementaryType` and
  `get_type_name()`; its ten wrapper specializations have conditional `value`
  from `IsBasicDataType` (the `Field`/`SelectedField`/`vector` families use
  the inner type, `GaugeFieldT<D>` uses `ColorMatrixT<D>`, and
  `Propagator4dT<D>` uses `WilsonMatrixT<D>`), so unsupported-inner wrappers
  are false; the former `GetBasicDataType` name is removed (no alias).
  `IsBasicLatDataType` has the opaque `enum class DataType : std::uint32_t;`
  declaration and `template <typename M>` primary with `value=false`,
  `is_complex=false`, `dtype=DataType{}` (value-initialized 0, equal to
  `DataType::None`), `ElementaryType = typename IsBasicDataType<M>::ElementaryType`
  and `get_type_name()=="unknown_type"`; its six full specializations are in
  `data-type.h`, with `value=true`, the matching `dtype`, `is_complex` true
  only for `ComplexD`/`ComplexF`, `ElementaryType` derived from the concrete
  `IsBasicDataType<...>::ElementaryType`, and `get_type_name()` equal to the
  member name (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`).
  `data-type.h` includes `types.h` for those mappings; `type-traits.h`
  remains free of `data-type.h`/`complex.h`/`types.h`. Unsupported types have
  `value=false`, `dtype=DataType::None`,
  `ElementaryType=IsBasicDataType<M>::ElementaryType` and
  `get_type_name()=="unknown_type"` (`char` maps to `Char`, not literal
  `char`); because `DataType::None` is an enum value, not a type,
  `IsBasicLatDataType<DataType::None>` is invalid template syntax. The
  specialization split is 37 `IsBasicDataType` + 2 `IsDataValueType` in
  qlat-utils `types.h` (net composition: generic `WilsonVectorT<T>` partial
  specialization added and dormant `ColorMatrixT<RealDD>` full specialization
  removed; includes `RngState`), one `IsBasicDataType<Geometry>` in qlat
  `core.h`, 10 `IsDataVectorType` (8 in `utils.h`: `Vector`, `std::vector`,
  `Array`, `ConstVector`, `ConstArray`, `Handle`, `ConstHandle`, `std::string`;
  2 in `vector.h`: `vector`, `box`), 0 `IsGetDataType`, 10
  `IsDataContainerType` in qlat vector-utils, 6 `IsBasicLatDataType` in
  `data-type.h`, and 5 `IsMpiDataType` in `qlat/mpi.h` (71 total). The
  qlat-level `IsBasicDataType<Geometry>`
  specialization is immediately after the `Geometry` class in
  `qlat/qlat/include/qlat/core.h`, like `IsBasicDataType<RngState>` in
  qlat-utils `types.h`: `value=true`, `is_complex=false`,
  `ElementaryType=Char`, `get_type_name()=="Geometry"`; there is no direct
  `IsDataValueType<Geometry>` specialization and
  `IsDataValueType<Geometry>::value` derives `true` automatically;
  `IsDataVectorType<Geometry>` and `IsGetDataType<Geometry>` also derive
  `true` through the generic chain. Because Geometry is defined only in qlat
  `core.h`, this registration is qlat-level and not part of qlat-utils'
  standalone `types.h`.
  `IsMatrixVectorElementType<T>` in `mat-vec.h` is true exactly for `RealD`,
  `RealF`, `ComplexD` and `ComplexF`; `MatrixT` and `MvectorT` class heads
  use it, while their `IsBasicDataType` specializations still derive
  `value`/`ElementaryType` from `IsBasicDataType<T>` (which agrees for those
  four). `IsBasicDataType<WilsonVectorT<T>>` is a constrained generic partial
  specialization (`IsMatrixVectorElementType<ComplexT<T>>::value`):
  `WilsonVectorT<RealD>`/`<RealF>` are data-valued and their public
  `ConstHandle` is valid, while `WilsonVectorT<RealDD>` is excluded. `RealDD`
  remains a scalar double-double type for vector-utils/tests/ldouble, is not
  an allowed `MatrixT`/`MvectorT` raw element, and the dormant
  `IsBasicDataType<ColorMatrixT<RealDD>>` specialization is removed. All 27
  `box<Geometry>` uses remain on public `box`; the 16 concrete non-data
  boxes use `boxGeneric`. `ArrayGeneric` is access-only: a fixed-`N`
  non-owning view (`M* p`, constructors, `operator[]`, `data`, `size`,
  `data_size`, `as_const`, view assignment) with no arithmetic, storage,
  resize, variable-length behavior or `get_data`; public `Array`/`ConstArray`
  add the guard, conversions and `as_const` and are pointer-sized
  standard-layout views preserving `offsetof(..., p)==0`.
  `Field` and `SelectedField` class heads use
  `template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>` and
  `SelectedPoints` has a defaulted `QLAT_ENABLE_IF(IsDataValueType<M>::value)`
  forward declaration and a `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)`
  definition; exactly 15 out-of-line member definitions (5 per class) use
  `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B` and `Class<M, B>` with
  injected self names. Derived templates (`FieldM`, `GaugeFieldT`, etc.) keep
  their heads and inherit the base guard; no derived guards or free-function
  signature changes; Cython/pxd one-argument declarations are unchanged.
  Invalid `M` is SFINAE-rejected for the guarded classes; passing invalid `M`
  through unguarded derived `FieldM<M, ...>` remains a hard base-class error.
  Default uses mangle as `Field<M, true>`, `SelectedField<M, true>` and
  `SelectedPoints<M, true>`; layouts are unchanged, but a full qlat/Cython
  rebuild and dependent C++ example rebuild are required. The new
  installed qlat-level `qlat/qlat/include/qlat/type-traits.h` owns the
  `IsMpiDataType` primary; `qlat/mpi.h` includes it and retains the five
  specializations and helpers.
  `std::is_same_v` is used directly (152 direct uses; `qlat::is_same` and
  `qlat::is_same_v` do not exist). On NVCC use is value-only in
  `if constexpr`/static asserts/macros; ODR-use, address, reference and
  function-pointer use in device code is unsupported. `lat-data.h` is the
  minimal installed header (`LatDim`/`LatInfo`, `LatDataT`, `LatDataPayload`,
  `LatData`, `DataType`; forward-declares `DataView`/`QFile`; declares the
  public static factory `LatData::from_info(const LatInfo&, const DataType)`,
  defined in `lib/lat-data-any.cpp`); installed
  `lat-data-func.h` includes it and holds the 5 open-`VecS` and 3
  complex-factor templates plus declarations (`long` helpers, `get_data`/
  `get_data_const`, `lat_data_get`/`lat_data_get_const`, `glb_sum_in_place`,
  `bcast`, `glb_sum`, `LatDataT` `qnorm`, `check_consistency`, `cast`,
  type-erased `LatData` collectives/qnorm).
  There are no public header constants, public MPI-status/error enums or
  exception structs: the four header/glimpse strings are hidden
  constants in private `lib/lat-data-internal.h`/`lib/lat-data-file.cpp`, the
  MPI status/priority protocol is private, and public code throws standard
  tagged exceptions. Closed helper/member/`as_typed`/`from_typed` definitions
  live in private `lib/lat-data-templates-impl.h` with explicit instantiations
  in `lib/lat-data-templates.cpp`; the 5 non-template `LatDim` helpers are
  `API` definitions in `lib/lat-data.cpp`. `lat-data-func.h` has 0 `inline `
  definitions, 0 `LatDataT<T, B>::` definitions and 0 `QLAT_ENABLE_IF_ND`
  occurrences; `lat_info_size`/`lat_data_size` keep their `= 0` defaults only
  in the header. `LatDataT` keeps its direct class-head
  `QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` guard with a second
  defaulted bool class parameter (mangled as `LatDataT<T, true>`, full rebuild
  required) and in-class `static_assert`; `from_typed` maps through
  `IsBasicLatDataType<T>::dtype`, and the 29 element and 14 split helpers are
  unguarded plain templates.
- **Data containers and read-only views:** `handle.h` provides the unguarded
  generic bases `HandleGeneric`, `ConstHandleGeneric`, `VectorGeneric`,
  `ConstVectorGeneric`, `ArrayGeneric` and `ConstArrayGeneric`; `vector.h`
  provides `vectorGeneric`/`boxGeneric`. Public data wrappers are constrained
  derived classes: `Handle<M, B>`, `ConstHandle<M, B>`, `Vector<M, B>`,
  `ConstVector<M, B>`, `Array<M, N, B>`, `ConstArray<M, N, B>`, `vector<M, B>`
  and `box<M, B>` (B defaulted true; class head
  `QLAT_ENABLE_IF(IsDataValueType<M>::value)`, third parameter after `N` for
  `Array`/`ConstArray`). `Vector`/`Array` are defined before their
  forward-declared `ConstVector`/`ConstArray` partners; the const definitions
  and out-of-line `Vector::as_const()`/`Array::as_const()` use
  `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B` with `Vector<M, B>`/
  `Array<M, N, B>`. Constructors are inherited with `using Base::Base`,
  special members are defaulted, and explicit base conversions are provided.
  `Handle`/`ConstHandle`, `Vector`/`ConstVector` and `Array`/`ConstArray`
  provide one-way non-const to const conversions
  (`ConstHandle(const Handle<M>&)`, `ConstVector(const Vector<M>&)`/assignment,
  `ConstArray(const Array<M, N>&)`/assignment); `Vector::as_const()` returns
  `ConstVector`, `Array::as_const()` returns the new `ConstArray`, and the
  `ConstVector`/`ConstArray` `as_const()` return themselves; there is no reverse
  conversion. `Array` is also constructible from and assignable from
  `Vector<M>` (requiring `N == vec.size()`, like `ArrayGeneric`). Public
  `Vector`/`ConstVector` remain 16-byte views; public
  `Array`/`ConstArray` are pointer-sized standard-layout views (with
  `offsetof(..., p)==0`). Generic bases retain the original storage fields
  and operations; `ArrayGeneric` is access-only. Defaulted bool parameters
  change class arity and mangled names (`Handle<M, true>`,
  `ConstHandle<M, true>`, `Vector<M, true>`, `ConstVector<M, true>`,
  `Array<M, N, true>`, `ConstArray<M, N, true>`, `vector<M, true>`,
  `box<M, true>`), requiring a full qlat/Cython/dependent-example rebuild;
  layouts are unchanged. `handle.h` includes `type-traits.h`, and public data
  wrapper instantiation requires the `IsDataValueType<M>` specializations to
  be visible: include `types.h` (or a header that includes it) before
  instantiating `Vector<T>` and the other public data wrappers; generic bases
  remain usable without data traits. `IsDataVectorType` has 10 specializations
  (8 in `utils.h`: `Vector`, `std::vector`, `Array`, `ConstVector`,
  `ConstArray`, `Handle`, `ConstHandle`, `std::string`; 2 in `vector.h`:
  `vector`, `box`); `IsGetDataType<ConstVector<M>>`/`<ConstArray<M, N>>` derive
  `true` through the generic chain. No new `get_data`/`get_data_const`
  overloads were added; the existing 19 mutable and 19 read-only overloads
  keep their signatures. Read-only accessors return `ConstVector`:
  `Field`/`SelectedField`/`SelectedPoints`
  `get_elems_const`, `LatDataT` `lat_data_get_const`, and the 19
  `get_data_const` overloads (scalar, qlat/std arrays, `std::vector`, `Vector`,
  `Array`, `Handle`, `ConstHandle`, `Vector` + `Long` size, `std::string` ->
  `ConstVector<char>`, `DataView` -> raw-byte `ConstVector<Char>`, qlat
  `vector`, `box`, `LatDataT<T>` element view, `SelectedPoints`, `Field`,
  `SelectedField`, `DistData`, `vector_gpu`). Mutable
  `get_elems` and `get_data` overloads (19) and all write paths remain
  `Vector`; `Field` signatures are unchanged; write callers stay on
  `get_data`. `get_data_size` uses `get_data_const`,
  `qnorm_double(ConstVector,ConstVector)` and `crc32`/`crc32_par` ConstVector
  overloads support read-only callers. `get_data_const` is C++-only (no
  Cython/pxd exposure). Remaining read-only helper-boundary locals and
  pre-existing const leaks (`get_data_char` etc., GPU pointer writes) are
  documented in `tmp/get-data-const-impl-state.md`. Cython/pxd declarations
  keep the public data containers and expose the generic bases for non-data
  uses (`vector[T].v` is `VectorGeneric[T]`, `box[T].v` is
  `HandleGeneric[T]`); callers that pass `.v` to a public `Vector<M>`
  parameter construct `Vector<M>(v.p, v.n)` explicitly (as `qm_action.pyx`
  does).
- **Error model:** the old public error structs/enums/accessors/constructors
  are removed. Public C++ throws `std::invalid_argument` for invalid
  argument/precondition errors and `std::runtime_error` for
  runtime/collective/I/O errors, with canonical `what()` prefix
  `"<PythonExceptionName>: <message>"` (`ValueError`, `TypeError`,
  `BufferError`, `FileNotFoundError`, `OSError`, `RuntimeError`).
  `qassert`/`Qassert`/`qassert_info`/`Qassert_info` throw tagged
  `std::invalid_argument`; `qerr`/`Qerr` throw tagged `std::runtime_error`;
  `qwarn`/`Qwarn` do not throw. Device/`QLAT_IN_ACC` and `SKIP_ASSERT`
  branches keep abort/assert behavior, and diagnostic output is unchanged.
  `DataView` constructor validation and `qerr` sites are tagged.
  `check_consistency(const LatInfo&, DataType)` returns an empty string when
  consistent and the raw first validation reason otherwise (no payload/CRC/
  header-size validation claim); it replaces the old metadata check. The
  Cython handler `qlat_latdata_handler` in
  `qlat-utils/qlat_utils/everything.pxd` parses the first `": "` tag, maps it
  to the Python exception, strips the tag and handles untagged standard
  exceptions by C++ type; all `except +` declarations in qlat-utils/qlat/
  qlat-grid/qlat-cps use it (no private bridge). Remaining intentionally
  untagged families: `get_data(DataView)`/`get_data_const(DataView)`
  (C++-only), `rng-state.cpp` parse errors, `mpi-auto.cpp` transport errors,
  `selected-points` dtype mismatch and some vector_utils validation sites;
  they still map by C++ exception type in Cython.
- **`qnorm`:** approximate-only. The single public type-erased
  `RealD qnorm(const LatData&)` (namespace `qlat`) uses a double
  accumulator for all six dtypes (integers converted to double); `LatDataT<T>`
  `qnorm` is also `RealD`. The old LatData `qnorm_double`/`qnorm_int_limbs`/
  `qnorm_int_decimal` helpers are removed, and Python `qnorm()` always returns
  float for all dtypes (the former exact integer qnorm is a feature loss).
  The `Vector`/`Field` `qnorm_double` helpers remain separate.
- **Preflight and collectives:** `mpi_auto_error(const std::string&
  local_error, const Int priority = 0)` is public in
  `qlat-utils/include/qlat-utils/mpi-auto.h`/`lib/mpi-auto.cpp`, with Python
  `q.mpi_auto_error(local_error="", priority=0)`. All ranks call it together;
  an empty local error is ignored, highest priority wins (ties lowest rank),
  the selected message is returned byte-exact (no tag parsing), the
  single-rank path returns locally, and transport/oversize failures throw.
  Cython preflight runs before public `LatData.bcast` and collective
  `load`/`load_lat_data`: local path/dtype/root errors have priority 4 and a
  receiver live-view `BufferError` priority 3, so local validation errors win
  over a receiver view; ties use lowest rank, and all peers raise the selected
  exception/message. The old local-status helper family
  (`bcast_with_local_status`/`load_with_local_status`) and its plumbing are
  removed. Public C++ `bcast(LatData&, Int)` and `glb_sum_in_place(LatData&)`
  return `Int` transport codes (0 on success) with tagged exceptions and
  semantics preserved; `glb_sum(const LatData&)` returns a new `LatData`.
  Python `LatData.bcast()`/`glb_sum_in_place()` return self,
  `LatData.glb_sum()` returns a copy, and qlat wrappers return
  `LatData`/self/value (ignoring the C++ Int). `bcast(LatDataT<T>&, Int)`
  remains `void`; in-place `glb_sum_in_place(LatDataT<T>&)`/
  `glb_sum_in_place(T&)`/`glb_sum_in_place(Vector<M>)` return `Int`;
  out-of-place `glb_sum` remains.
- **Payload/format:** the canonical little-endian element-byte codec
  (`encode_payload`/`decode_payload`) is now private hidden `qlat::detail`
  code, used only by `.lat`/MPI and C++ `cast`; the old `from_payload` public
  name is gone and installed headers declare no codec.
  The `.lat` file format, golden bytes and MPI descriptor version 1 are
  unchanged; `DataType::None` is C++-only.
- **Pickle v1 and Cython NumPy paths:** new pickles use the exact 4-tuple
  `("v1", dtype_member_name, dims, data)`. `data` is an owning, explicit
  little-endian, C-order `np.ndarray` of shape `tuple(dim sizes)` when
  non-empty (0-d for a scalar) and `None` for every empty/huge-empty shape
  (including `(0, 2147483647, 2147483647)`); there are no payload/CRC, format
  or dict fields and no hidden `re-im`. `__setstate__` requires an exact
  4-tuple, validates version `"v1"` exactly, dtype member name, dims
  names/sizes/labels, and the exact ndarray allowlist (canonical LE dtype,
  shape, C-contiguity; `None` iff empty) atomically before assignment;
  unknown/legacy/unversioned versions raise `ValueError`; non-tuple/old
  dict/list states raise `TypeError`. Old dict/`v1`-bytes, 5-element,
  typed-class, unversioned and canonical-NumPy-string states are rejected.
  `__getstate__` copies the data and is allowed while viewed;
  `__setstate__` is view-guarded; protocols 0-5 and `__reduce__` remain.
  Cython allocates through the public `LatData::from_info` factory (no
  `_any_from_info_and_payload`/`_zero_payload`, no `zlib`/codec calls),
  fills through transient NumPy views with `np.copyto(..., casting="no")`
  and never creates a target view for empty data; never use `to_numpy()` for
  in-place work (it is a copy).

The Sphinx site is built from `docs/` and deployed to
<https://jinluchang.github.io/Qlattice> by CI, so:
- document new public functions, modules and CLI options in the matching file;
- keep the guides consistent with the code when behavior changes;
- use the same reStructuredText-ish style as the surrounding text.

Sphinx does not report LaTeX that MathJax cannot render (for example a display
environment such as `align` or `eqnarray` nested in the `split` wrapper Sphinx
adds around display math that contains a line break): the equation silently
becomes an error box in the html. After changing documentation with equations,
build it (`nix-build nixpkgs/q-pkgs.nix -A pkgs.qlat_docs -o tmp/result-docs`)
and render it with `./nixpkgs/check-qlat-docs-math.py`, which opens every page
that contains math in headless chromium and reports the failing expressions.

- **Equation rules:** every page with math follows
  [`docs/contents/coding-doc-equations.md`](docs/contents/coding-doc-equations.md)
  — inline math is a single token, every other relation is its own `$$`
  display (fences on their own lines), and displays are numbered only by
  `python3 nixpkgs/number-docs-equations.py <page>` (run `--check` before
  hand-off). Keep that page, its rules and the tool in sync.

## Key Directories

| Path | Contents |
|------|----------|
| `qlat-utils/qlat_utils/` | Python modules and Cython sources of `qlat_utils` |
| `qlat-utils/qlat_utils/include/qlat-utils/` | C++ utility headers |
| `qlat/qlat/` | Python/Cython sources of `qlat` |
| `qlat/qlat/include/qlat/` | C++ core library headers |
| `qlat/qlat/lib/` | C++ source files |
| `qlat/qlat_scripts/` | Job and analysis scripts (e.g. `v1/`) |
| `qlat/auto_contractor/` | Automatic contraction code generation |
| `qlat/qlat_gpt.py` | GPT interface, installed as a top-level module |
| `qlat-utils/tests/`, `qlat/tests/` | In-package stdlib `unittest` suites of `qlat_utils` and `qlat` (not installed with the packages); `qlat/tests/` also holds the `qlat_ref` parity tests |
| `qlat-grid/`, `qlat-cps/` | Grid and CPS interface packages |
| `qlat-ref/` | Pure-NumPy reference implementations (`qlat_ref`): types, gauge fixing, observables, smearing, Wilson flow, RNG and pure-gauge HMC; a packaged dependency tested with its own stdlib `unittest` suite in `qlat-ref/tests/` (now qlat-free), documented in `docs/qlat-ref/` |
| `examples-py/` | Python test/example scripts — canonical reference; keep up to date |
| `examples-py-gpt/` | Python examples using the GPT/Grid interface — canonical reference; keep up to date |
| `examples-py-cps/` | Python examples using the CPS interface — canonical reference; keep up to date |
| `examples-cpp/` | C++ test/example programs — canonical reference; keep up to date |
| `examples-cpp-grid/` | C++ examples using the Grid interface — canonical reference; keep up to date |
| `docs/` | Sphinx documentation: guides in `contents/`, per-module docs in `qlat-utils/`, `qlat/`, ... |
| `nixpkgs/` | Nix expressions and the build/test scripts described above |
| `scripts/` | Per-machine build scripts and dependency installers (non-Nix flow) |
| `qcore/` | Compiler wrappers and `setenv.sh` used by `scripts/` |
| `tmp/` | Scratch space for builds and test runs (git-ignored) |
| `distfiles/`, `projects/`, `cmd-*` | Local, git-ignored downloads, project setups and personal shortcuts — do not commit or rely on them |
| `applications/` | **Old, possibly outdated code — do not reference** |

## Important Notes

- Do not commit changes to `.log` / `.log.json` reference files unless intentionally updating test expectations (see "Add or update an example test")
- MPI is required for most tests (`mpi4py`, `mpiexec`)
- CI (`.github/workflows/qlat.yml`) runs on push/PR to `master`: it builds `nixpkgs/q-pkgs.nix` attributes (`pkgs-std-ucxless.qlat-env`/`qlat-tests`, then the GPT/CPS and jhub-env variants), so any change must survive a full nix build and the whole test suite; it also publishes the docs and the PyPI packages
- Nix is available for reproducible builds (`nix-build` in `nixpkgs/`); the result links (`result*`) and `tmp/` are git-ignored
- Custom macros are prefixed `QLAT_` or `qacc_`
- Keep the `examples-*` directories up to date with API changes and run their tests routinely; they are the canonical, trustworthy reference for current usage
- `release.py` performs the release: build the tarballs, tag, push, create the GitHub release, upload to PyPI and bump `VERSION`

## Commits

- Commit in small, topic-grouped commits with a short imperative subject and a
  detailed body explaining *what* changed and *why* (match the existing `git log`
  style); reference the affected modules and mention any intentional reference
  log updates.
- Keep unrelated changes out of the same commit; a large change that spans
  several concerns is easier to review as one commit per concern.
- The working tree must be clean and the tests must pass before committing.
