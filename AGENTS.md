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

The suite is **444 qlat-free tests in 17 test modules**, all run by default
(0 skipped, 0 xfailed; 423 subtests), and needs only `numpy`.  The 18 former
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
tests are a **standard-library `unittest` suite** in `qlat-utils/tests/` —
current test/subtest counts are **25 test
modules, 709 tests** (Nix install check **709 passed, 3356 subtests**; direct
suite **709 passed**, no subtest count in the runtime environment), including
the new
`test_memtype_parser.py` with
4 tests, `test_memtype_both.py` with 8 tests — adding
`test_constant_boxes_are_both` and
`test_cython_memtype_and_latdata_surface` plus the
`test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views` C++ sections — and
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`; all tests
run by default; 0 skipped, 0 xfailed,
including the multi-chunk `LatData` encoding round trip, the `DataView` C++ public-field/constructor and tagged-error taxonomy tests (including the `uint8_t` raw-byte field-trait guard and updated compatibility counts), the `MemType::Both` C++ public-API contract (`test_memtype_both.py`/`test_memtype_both.cpp`: CPU-only Cpu-equivalence and CUDA/HIP dual-buffer matrices, public `MemoryView`/`vector`/`box` lifecycle and layouts, standalone `<qlat-utils/memory.h>` and installed internal `memory-device.h` self-containment probes, a public-surface token/inline-policy guard (no inline function definitions or `API inline`; `API` declarations for the moved functions; `qacc` allowlist declared in `memory.h` and defined in `memory-device.h`), a static-state API guard (`test_api_functions_with_static_state_are_out_of_line`: no `API inline`/`API static` function bodies in installed qlat-utils headers; moved state getters are `API` declarations with out-of-line definitions), and expanded Cython/PXD exclusion guards; `get_alignment(MemType::Both)` throws and non-Both alignments are positive; external `adopt_external`/bank-sharing C++ coverage, ownership/`set_mem_type` guards, and `NonPlainElement` shared relocation/exception paths; `Memory` internals are not part of this contract, with internal ownership/constructor/`set_mem_type` shape guarded by source-token checks), the public `MemoryView`/`vector`/`box` layout/field `static_assert`s (CPU-only `MemoryView` 16, `vector` 24, `box` 16; CUDA/HIP `MemoryView` 24, `vector` 32, `box` 24; `MemoryView` has `memory_index`/`p` and conditional `p_acc` only, standard-layout but not trivially copyable; `vector`/`vectorGeneric` have `memory_view` then `n`; `box`/`boxGeneric` have `memory_view` only and no `n`/size accessor; no direct `memory_index`/`mem_type` in either), external-memory adoption and bank-slot sharing, copy/move transfer, deep-copy assignment, mutation guards, typed-empty slots, strict `p`/`p_acc` access, `get_data` contracts, `test_memtype_conversions_and_both`, `test_sync_and_mutations`, `test_qacc_closures`, `test_alloc_alignment_and_low_level_api`, `test_memory_type_change_ownership_rules` and `test_non_plain_vector_shared_type_change`; the old `MemoryAcc`/mirror/two-TU tests are removed), the
read-only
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

Current evidence is the task-67 default verification: the default `--group tests` gate exits 0 (all builds), and the Nix install checks report qlat-utils **709 passed, 3356 subtests**, qlat **274 passed, 1133 subtests**, qlat-ref **444 passed, 423 subtests** and repo-tests **7 passed, 2 subtests** (0 skipped). Direct suites report the same test counts (the runtime environment lacks `pytest-subtests`, so direct runs have no subtest counts). The task-67 reduction change was additionally checked in a local `--variant cuda` build: the Nix install check reported qlat **274 passed, 1133 subtests** with the accelerator path on the host GPU, the focused direct run of `test_field_reduce.py` in that environment reported **10 passed, 80 subtests**, and the affected `--cuda` examples (`gf-flow-topo`, `gf-utils`, `field-utils`, `hmc-pions`, `cqlat-fthmc`, `cqlat-selected-field`, `gauge-fixing`, `flow-and-smear`, `smear-api`) plus C++ `field-rng-tests` all passed with zero reference `.log`/`.log.json` changes; cudasupport was not rerun. `lint.py --check` on changed files reports no changes needed and `git diff --check` is clean.

Previous evidence for the earlier task-262 CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both, `IsBasicFieldType<uint8_t>` removal and template-Cython removal pass was the template-Cython removal build: the final default build (`tmp/task-cython-template-default2.log`, exit 0, 11 builds, result `/nix/store/ckc8jci4j42yjmkg63i20qnmfa0nry96-qlat-jhub-env`) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.57 s; qlat-utils **693 passed, 3078 subtests** in 9.52 s from `tmp/task-cython-template-default1.log` (source/tests unchanged since; default2 reuses the qlat-utils store result). The template-Cython machinery is removed: `qlat/qlat/tempita.py` and `qlat-utils/qlat_utils/tempita.py` are deleted; the former `c.py` template is removed and `qlat/qlat/c.py` is now a plain checked-in loader installed directly by `qlat/qlat/meson.build` in `py_files` (no `custom_target`); there are no `.pyx.in`/`.pxd.in` templates or Tempita references left, and all Cython sources are plain `.pyx`/`.pxd`. The plain `c.py` keeps a load-bearing import order (`.mpi` before `.field_base`; `field_base -> mpi_utils -> mpi -> mpi_utils`) with `# ruff: noqa: I001`: Ruff sorting broke `pythonImportsCheck` in the intermediate build (`tmp/task-cython-template-default1.log`: `ImportError: cannot import name glb_sum`), while the final build's `pythonImportsCheck = ["qlat"]` verifies the import. Tests/guards are updated for plain `.pyx`/`.pxd` suffixes and the `lib/libqlat.so`/`lib/libqlat.dylib` built-tree marker (`_path_guard.py`, `test_path_guard.py`, `__init__.py`, `test_lat_data.py`, `test_memtype_both_contract.py`, qlat-utils `test_memtype_both.py`); `test_lat_data_compat.py` drops the `.pyx.in`/`.pxd.in` absence loop, `test_packaging.py` drops the tempita `BUILD_ONLY_MODULES` exclusion/test, and `examples-py/cqlat-fields.py` points at `c.py`. qlat-utils test count drops from 694 tests/3083 subtests to **693 tests/3078 subtests** (one tempita-only packaging test and template-only subtests removed); qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new tests/examples). Source-state final lint and diff checks are clean (`tmp/task-cython-template-lint-final.log`: `No changes needed.`; `tmp/task-cython-template-diffcheck-final.log`); no CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. The final default build's docs derivation ran before this docs-only template-reference update; the updated pages are docs-only changes. Test details: qlat-utils remains **22 modules, 693 tests / 3078 subtests** (existing `TestExtendedDataTypeClass` 2 tests, the DataView/DataType/LatData static guards, and the uint8_t raw-byte field-trait guard remain) and qlat remains **197 tests** (8 modules: `test_ref_parity.py` 46 including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`, `TestCoordinateContainers` 4, `TestGenericFieldCythonGuards` 2, `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py` 11, and `TestGlbSumLatData.test_glb_sum_method_preserves_source`); the C++ `examples-cpp/lat-data` probe still verifies shared copy construction and independent deep assignment. Previous evidence is historical: the `IsBasicFieldType<uint8_t>` removal / compressed-eigen Char build (`tmp/task-uint8-default5.log`, exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.58 s; qlat-utils cached from `tmp/task-uint8-default3.log` 694 passed/3083 subtests in 9.41 s; direct final-env `tmp/task-uint8-qlat-utils-final.log` 694 passed in 8.86 s; `CompressedEigenSystemData : FieldT<Char>`; probe `tmp/task-uint8-compressed-probe-run-final.log` CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`; the uint8_t trait/test-guard updates); the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `-cuda1.log`, `-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes, 2-rank `prop-smear`/`smear-api` passes and `TestSmearParity` pre/post-fix runs; the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with 2-rank `glb_sum`/`test_lat_data.py`/docs-lat_data passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14/38.02 s, qlat 193+2 skipped/584 in 7.75/22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (`tmp/build-current10.log`: qlat-utils 694/3083 in 9.81 s, qlat 192+2 skipped/584 in 7.72 s) and large FieldT/type-erasure build20 evidence (`tmp/field-generic-build20.log`: qlat-utils 694/3083 in 9.14 s, qlat 188+2 skipped/572 in 6.97 s) are historical.

For the previous task-262 Memory ownership refactor and non-plain vector fix, the default/CUDA/cudasupport Nix install checks reported **692 passed, 3061 subtests passed** in 8.87 s / 38.85 s / 38.99 s, with 0 skipped (build logs `tmp/memown-*-build*.log`). The direct one-rank suites reported **692 passed** in 11.92 s / 33.85 s / 33.79 s (no subtest count in that direct environment). The full two-rank suite was not rerun; the last default two-rank check ran only `tests/test_mpi.py` and reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for that refactor (**gate held**); `lint.py --check` and `git diff --check` were not rerun for that docs-only pass. The C++ `dist-io` and `selected-field` examples passed in default, CUDA and cudasupport (exit 0; `tmp/memown-examples-*`). The previous task-262 external-memory and remaining view-API cleanup Nix checks reported **692 passed, 3061 subtests passed** in 8.92 s / 36.62 s / 36.53 s, with 0 skipped; its direct one-rank suite reported **692 passed, 3073 subtests** in 8.71 s / 8.57 s / 8.57 s; its gate finished in **400.9 s** with exit 0 (all 14 builds).

The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks reported **692 passed, 3061 subtests passed** in 8.86 s / 37.35 s / 37.38 s, with 0 skipped; its direct one-rank suite reported **692 passed** in 9.60 s / 34.38 s / 34.19 s (that direct environment lacked `pytest-subtests`, so no subtest count). The previous task-262 memory-device Nix checks were 691/3061 (8.89 s default/38.34 s CUDA/37.13 s cudasupport) and its direct suite 691/3073 (9.29/34.58/35.65 s), with the earlier two-rank run 184 passed, 566 subtests per rank (default 13.31/13.14 s; CUDA 23.89/23.91 s). Historical task-262 inline-policy Nix checks were 690/3050 (7.78 s default/31.33 s CUDA/31.43 s cudasupport) and its earlier public-surface direct run was 690/7.36 s; task-253 Nix checks were 687/3039 (7.96 s default/31.19 s CUDA); task-250 Nix checks were 11.18 s default/37.50 s CUDA; task-245 direct was 7.24/26.26 s (CUDA Nix 30.17 s) and the task-242 default run was 7.39 s.
The static guards
cover the guarded class head, the retained in-class `static_assert`, the
moved definitions and explicit instantiations, `QLAT_ENABLE_IF`/
`QLAT_ENABLE_IF_ND`, the absent `qlat::is_same` wrapper, the absent old element helpers,
the primary type-trait placements and qlat-level `type-traits.h`/`IsMpiDataType`
split, `IsDataContainerType` conditional values and `IsBasicLatDataType`
primary/seven-specialization split, `IsDataVectorType` utils=8/vector=2,
`IsBasicDataType` types.h=37 (generic `WilsonVectorT<T>` present, dormant
`ColorMatrixT<RealDD>` absent), the generic-base/public-container guard split,
`IsMatrixVectorElementType` exact-four values, the absent public codec and
`qlat::latdata` namespace, `DataType::None`,
the tagged-error/Cython-handler contract, the expanded Cython/PXD token
exclusion guards, the read-only
`ConstVector`/`get_data_const` overloads and the `mpi_auto_error` signatures.
The `test_cli.py` CLI regression, `test_data_view_cpp.py` DataView/error
harness, `test_vector_cpp.py`/`test_get_data_const.py` C++ contracts,
`test_memtype_both.py` (`test_memtype_both.cpp`) public-API contract (including
its `memory.h`-before-`vector.h` include, public-surface token/inline-policy
and static-state API guards, `memory-device.h` self-containment probe and
standalone `memory.h` compile probe; `Memory` internals are not part of the
test) and the DataType order/uint32/string-policy guards pass in the fresh
environment (not skipped).
The fresh Nix build install checks also run this suite and pass.
All tests run by default; there is no opt-in slow-test gate. The current default
verification reports **25 test modules, 709 tests** for qlat-utils (Nix
install check **709 passed, 3356 subtests**; direct suite **709 passed**, no
subtest count in the runtime environment); the tree adds the `test_memtype_parser.py` module
(4 tests), two tests in `test_memtype_both.py`,
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`, and new
C++ sections in `test_memtype_both.cpp`. There are no `.pyx.in`/`.pxd.in` Cython templates or `tempita.py` helpers; Cython sources are plain `.pyx`/`.pxd`, and `qlat/qlat/c.py` is plain checked-in Python (not generated).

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
a **standard-library `unittest` suite** in `qlat/tests/` — the current default
verification reports **16 test modules, 274 tests / 1133 subtests**
(Nix install check **274 passed, 1133 subtests** in the default environment, 0 skipped/0 xfailed; direct suite **274 passed**, no
subtest count in the runtime environment). The per-module collection is `test_alias_removal.py` 1,
`test_constvector_contract.py` 5, `test_fft_cpp_contract.py` 2,
`test_fft_selected_shuffle.py` 18, `test_field_io_format.py` 16,
`test_field_public_api.py` 4, `test_field_reduce.py` 10,
`test_geometry_cow.py` 11,
`test_lat_data.py` 68, `test_memory_policy.py` 6, `test_mem_type_api.py` 18,
`test_memtype_both_contract.py` 6, `test_mpi.py` 32,
`test_path_guard.py` 15,
`test_ref_interface_parity.py` 16 and `test_ref_parity.py` 46 (sum 274).
`test_lat_data.py` has 68 tests, including the static guard tests that pass
against the headers; `test_constvector_contract.py` has 5 tests,
`test_memtype_both_contract.py` has 6 `MemType::Both` static guard tests
(including the task-242 no-Both-probe/sync-helper guard, the task-262
Cython/PXD `p_acc` guard, and the API/static-state out-of-line guard);
`test_mem_type_api.py` has 18 tests (memory-API surface on memory-owning and
absent classes, invalid arguments, payload/selection spellings and data
preservation, `view_count` sequence/read-only, active-view guard/same-type
no-op, payload and selection buffer auto-conversion, shared selection slots
pinning all wrappers, conversion-only-needed, objects keeping their type,
`test_shared_viewed_selection_metadata_replacement_succeeds`,
`test_unique_viewed_selection_payload_replacement_raises`,
`test_viewed_field_handle_move_raises_catchable`, plus three static guards
`test_pxd_and_pyx_forward_view_count_to_cpp`,
`test_cpp_forwarding_and_selection_metadata` and
`test_gauge_field_data_size_uses_fieldt_overload`); `test_memory_policy.py`
has 6 tests (probe compiles, fresh-process default `Cpu`, env-override matrix,
both-requested rejected, invalid-name rejected, C++ contract in
`test_memory_policy.cpp`); and
`test_geometry_cow.py` has 11 Geometry copy-on-write tests (8 static/Cython/
example guards, a C++ contract compile/run harness, and a Python
`swap_sp_cast` return/immutability check). `test_field_reduce.py` has 10
tests covering bit-exact repeated `glb_sum`/`glb_max`/`glb_min`/
`glb_sum_tslice` runs, host-vs-device agreement, NaN and signed-zero
comparator behavior, n=1 and large-volume edge cases, fresh-process
`OMP_NUM_THREADS`/`q_acc_num_threads` invariance, and
`get_gm_force_magnitudes`. Current evidence is the task-67 default verification: the default `--group tests` gate exits 0 (all builds), and the Nix install checks report qlat-utils **709 passed, 3356 subtests**, qlat **274 passed, 1133 subtests**, qlat-ref **444 passed, 423 subtests** and repo-tests **7 passed, 2 subtests** (0 skipped). Direct suites report the same test counts (the runtime environment lacks `pytest-subtests`, so direct runs have no subtest counts). The task-67 reduction change was additionally checked in a local `--variant cuda` build: the Nix install check reported qlat **274 passed, 1133 subtests** with the accelerator path on the host GPU, the focused direct run of `test_field_reduce.py` in that environment reported **10 passed, 80 subtests**, and the affected `--cuda` examples (`gf-flow-topo`, `gf-utils`, `field-utils`, `hmc-pions`, `cqlat-fthmc`, `cqlat-selected-field`, `gauge-fixing`, `flow-and-smear`, `smear-api`) plus C++ `field-rng-tests` all passed with zero reference `.log`/`.log.json` changes; cudasupport was not rerun. `lint.py --check` on changed files reports no changes needed and `git diff --check` is clean.

Previous evidence for the earlier task-262 CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both, `IsBasicFieldType<uint8_t>` removal and template-Cython removal pass was the template-Cython removal build: the final default build (`tmp/task-cython-template-default2.log`, exit 0, 11 builds, result `/nix/store/ckc8jci4j42yjmkg63i20qnmfa0nry96-qlat-jhub-env`) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.57 s; qlat-utils **693 passed, 3078 subtests** in 9.52 s from `tmp/task-cython-template-default1.log` (source/tests unchanged since; default2 reuses the qlat-utils store result). The template-Cython machinery is removed: `qlat/qlat/tempita.py` and `qlat-utils/qlat_utils/tempita.py` are deleted; the former `c.py` template is removed and `qlat/qlat/c.py` is now a plain checked-in loader installed directly by `qlat/qlat/meson.build` in `py_files` (no `custom_target`); there are no `.pyx.in`/`.pxd.in` templates or Tempita references left, and all Cython sources are plain `.pyx`/`.pxd`. The plain `c.py` keeps a load-bearing import order (`.mpi` before `.field_base`; `field_base -> mpi_utils -> mpi -> mpi_utils`) with `# ruff: noqa: I001`: Ruff sorting broke `pythonImportsCheck` in the intermediate build (`tmp/task-cython-template-default1.log`: `ImportError: cannot import name glb_sum`), while the final build's `pythonImportsCheck = ["qlat"]` verifies the import. Tests/guards are updated for plain `.pyx`/`.pxd` suffixes and the `lib/libqlat.so`/`lib/libqlat.dylib` built-tree marker (`_path_guard.py`, `test_path_guard.py`, `__init__.py`, `test_lat_data.py`, `test_memtype_both_contract.py`, qlat-utils `test_memtype_both.py`); `test_lat_data_compat.py` drops the `.pyx.in`/`.pxd.in` absence loop, `test_packaging.py` drops the tempita `BUILD_ONLY_MODULES` exclusion/test, and `examples-py/cqlat-fields.py` points at `c.py`. qlat-utils test count drops from 694 tests/3083 subtests to **693 tests/3078 subtests** (one tempita-only packaging test and template-only subtests removed); qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new tests/examples). Source-state final lint and diff checks are clean (`tmp/task-cython-template-lint-final.log`: `No changes needed.`; `tmp/task-cython-template-diffcheck-final.log`); no CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. The final default build's docs derivation ran before this docs-only template-reference update; the updated pages are docs-only changes. Test details: qlat-utils remains **22 modules, 693 tests / 3078 subtests** (existing `TestExtendedDataTypeClass` 2 tests, the DataView/DataType/LatData static guards, and the uint8_t raw-byte field-trait guard remain) and qlat remains **197 tests** (8 modules: `test_ref_parity.py` 46 including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`, `TestCoordinateContainers` 4, `TestGenericFieldCythonGuards` 2, `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py` 11, and `TestGlbSumLatData.test_glb_sum_method_preserves_source`); the C++ `examples-cpp/lat-data` probe still verifies shared copy construction and independent deep assignment. Previous evidence is historical: the `IsBasicFieldType<uint8_t>` removal / compressed-eigen Char build (`tmp/task-uint8-default5.log`, exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.58 s; qlat-utils cached from `tmp/task-uint8-default3.log` 694 passed/3083 subtests in 9.41 s; direct final-env `tmp/task-uint8-qlat-utils-final.log` 694 passed in 8.86 s; `CompressedEigenSystemData : FieldT<Char>`; probe `tmp/task-uint8-compressed-probe-run-final.log` CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`; the uint8_t trait/test-guard updates); the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `-cuda1.log`, `-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes, 2-rank `prop-smear`/`smear-api` passes and `TestSmearParity` pre/post-fix runs; the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with 2-rank `glb_sum`/`test_lat_data.py`/docs-lat_data passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14/38.02 s, qlat 193+2 skipped/584 in 7.75/22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (`tmp/build-current10.log`: 192 passed, 2 skipped, 584 subtests in 7.72 s) and build20 evidence (`tmp/field-generic-build20.log`: 188 passed, 2 skipped, 572 subtests in 6.97 s) are historical; the build20 docs derivation failed on stale concrete-class autosummary.

For the previous task-262 Memory ownership refactor and non-plain vector fix, the qlat Nix install checks reported **184 passed, 2 skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport), the two skips being the sibling-tree static guards absent from a qlat-only source build (build logs `tmp/memown-*-build*.log`). The direct one-rank suite reported **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s cudasupport; no subtest count in that direct environment). The full two-rank suite was not rerun; the last default two-rank check ran `tests/test_mpi.py` only and reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for that refactor (**gate held**); `lint.py --check` and `git diff --check` were not rerun for that docs-only pass. The C++ `dist-io` and `selected-field` examples passed in default, CUDA and cudasupport (exit 0; `tmp/memown-examples-*`). The previous task-262 external-memory and remaining view-API cleanup Nix checks reported **184 passed, 2 skipped, 564 subtests** (7.16 s default, 21.99 s CUDA, 21.94 s cudasupport) and its direct one-rank suite **186 passed, 564 subtests** (7.84 s default, 7.87 s CUDA, 7.88 s cudasupport).

The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks were 183 passed, 2 skipped, 564 subtests (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport), its direct one-rank suite 185 passed (7.88/20.19/20.75 s), and the previous task-262 memory-device Nix checks were 182 passed, 2 skipped, 564 subtests (7.07 s default, 21.76 s CUDA, 21.80 s cudasupport), its direct suite 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA, 22.70 s cudasupport), and its earlier two-rank run 184 passed, 566 subtests per rank (default 13.31/13.14 s; CUDA 23.89/23.91 s). Historical task-262 inline-policy Nix checks were 182+2 skipped/564 subtests (7.12 s default, 22.67 s CUDA, 22.77 s cudasupport), with its earlier public-surface direct run 184/7.74 s. Task-253 Nix
checks were
181+2 skipped/564 (7.59 s default, 25.62 s CUDA); task-250 Nix checks were
181+2 skipped/564 (8.63 s default, 23.05 s CUDA). A task-245 recheck reported
183 passed, 564 subtests (8.00 s default, 22.02 s CUDA) and 181 passed, 2
skipped, 564 subtests (7.12 s default, 24.59 s CUDA). A task-243 two-rank run
before the geometry tests reported **174 passed per rank** (0 skipped; 4.69 s
and 4.67 s); the follow-up did not rerun the two-rank suite; the earlier
task-262 memory-device run reported 184 passed, 566 subtests per rank in both builds. The
historical module
list covers the 8 quoted modules only (it omits the pre-existing
`test_alias_removal.py`, `test_fft_cpp_contract.py`,
`test_fft_selected_shuffle.py`, `test_field_io_format.py` and
`test_field_public_api.py`, plus the new `test_mem_type_api.py` and
`test_memory_policy.py`) and
describes: 46 numerical parity tests in `test_ref_parity.py` (including the new
`TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`), 16
interface parity tests in `test_ref_interface_parity.py` (both against
`qlat_ref`), 32 MPI tests in `test_mpi.py` (including 7 `TestMpiAutoError`
tests), 15 tests of the import guard itself in `test_path_guard.py`, 66
LatData tests in `test_lat_data.py` (exports and the `DataType` API,
`bcast`/`glb_sum` collectives (including the source-preserving copying form), collective load with Cython preflight,
PointsSelection/SelectedPoints adapters, `contract_*` wrappers, and the
Cython/C++ static guards, including enum-order, underlying-type,
v1 4-tuple pickle/string-policy, and the `TestFieldSelectedGuardContract`
Field/Selected class-head and Geometry basic-type checks), and 5 `ConstVector`/
`get_data_const` contract tests in `test_constvector_contract.py`, 6
`MemType::Both` static guard tests in `test_memtype_both_contract.py`
(including the new API/static-state out-of-line guard), and 11
Geometry COW tests in `test_geometry_cow.py`. They are
part of the source tree and of the sdist but
meson does not install them, so the suite runs against the **installed**
package.  They are driven by pytest + pytest-xdist, which ship in the Nix
environments via `qlat-py-pkgs` and remain a pip *test* extra, never a runtime
dependency; `unittest discover` remains supported.  The parity modules are the
ones that moved here out of `qlat-ref/tests/` (see "Test qlat-ref" above).

The same source-tree-shadowing hazard as `qlat-utils` applies — a checkout has
no built `qlat/lib/libqlat.so`/`libqlat.dylib` marker (`qlat/c.py` is plain
checked-in source, not generated) — so `tests/_path_guard.py` + `tests/conftest.py`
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

For the previous task-262 Memory ownership refactor and non-plain vector fix, the qlat Nix install checks report **184 passed, 2 skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport), the two skips being the sibling-tree static guards absent from a qlat-only source build (build logs `tmp/memown-*-build*.log`). The direct one-rank suite reports **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s cudasupport; no subtest count in that direct environment). The full two-rank suite was not rerun; the last default two-rank check ran `tests/test_mpi.py` only and reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for this refactor (**gate held**); `lint.py --check` and `git diff --check` were not rerun for this docs-only pass. The C++ `dist-io` and `selected-field` examples passed in default, CUDA and cudasupport (exit 0; `tmp/memown-examples-*`). The previous task-262 external-memory and remaining view-API cleanup Nix checks reported **184 passed, 2 skipped, 564 subtests** (7.16 s default, 21.99 s CUDA, 21.94 s cudasupport) and its direct one-rank suite **186 passed, 564 subtests** (7.84 s default, 7.87 s CUDA, 7.88 s cudasupport).

The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks were 183 passed, 2 skipped, 564 subtests (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport), its direct one-rank suite 185 passed (7.88/20.19/20.75 s), and the previous task-262 memory-device Nix checks were 182 passed, 2 skipped, 564 subtests (7.07 s default, 21.76 s CUDA, 21.80 s cudasupport), its direct suite 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA, 22.70 s cudasupport), and its earlier two-rank run **184 passed, 566 subtests per rank** in both default and CUDA builds (13.31/13.14 s default, 23.89/23.91 s CUDA). Historical task-262 inline-policy Nix checks were 182+2 skipped/564 (7.12 s default, 22.67 s CUDA, 22.77 s cudasupport) and its earlier public-surface direct run was 184/7.74 s. The historical task-243 two-rank run before the geometry tests reported
**174 passed per rank** (0 skipped; 4.69 s and 4.67 s).
There are no rank-dependent or `qlat_ref`-import skips in the direct full-tree
runs; the only skips are the two sibling-tree static guards in the qlat-only
Nix source build.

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
- **Narrow private-member exception (task-254, updated by task-260/task-262):**
  `Memory` in non-installed
  `qlat-utils/qlat_utils/lib/memory-internal.h` has exactly one private data
  member, its non-negative `Long ref_count`, together with private storage/type
  helpers and `friend struct MemoryView` plus the four `memory_view_*` friend
  helpers (copy/move/swap/clear); its public fields include
  `bool is_external_memory = false` after `alignment`, and its public methods
  include `get_ref_count()`, `is_owned()`, `is_external()`, `is_empty()`, the
  public refcount mutators (`add_ref`, `increase_ref_count`, `release_ref`,
  `decrease_ref_count`), the public accessors/storage helpers (`get_p`,
  `get_p_acc`, `get_size`, `get_mem_type`, `get_alignment`, `data_size`,
  `set_zero`, `copy_from`, `sync_to_acc`, `sync_to_cpu`, `check_sync_range`),
  and the copy-deleted/noexcept-move special members. `Memory::set_mem_type` is
  a private storage-only friend of `MemoryView`; public type changes go through
  `MemoryView::set_mem_type`/`set_slot_mem_type`. This is the sole exception to
  the all-public rule, is required by the internal memory-bank/`MemoryView`
  design, and must not be generalized to other records. `Memory` remains a
  `struct` (not `class`), its other members stay public, and Cython/PXD does not
  declare `Memory` or the private member at all. See the consolidated
  `Memory`/`MemoryView` contract below.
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
  macro, its no-default `QLAT_ENABLE_IF_ND` companion, and the seven generic
  primary trait structs `IsBasicDataType`, `IsDataValueType`,
  `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`,
  `IsBasicLatDataType` and `IsBasicFieldType` in `namespace qlat`; all
  specializations remain in their original headers. `IsBasicFieldType` has 23
  canonical field specializations in `data-type.h` (one for every member of
  the `QLAT_DATA_TYPE_TUPLE`/`QLAT_FIELD_ELEM_TYPE_TUPLE` order; no separate
  compatibility specializations remain); qlat adds only the qlat-local
  compatibility-only `IsBasicFieldType<RngState>` specialization in
  `qlat/qlat/include/qlat/field-rng.h` (`value=true`, `is_complex=false`,
  `dtype=DataType::None`, `ElementaryType=RngState`,
  `get_type_name()=="RngState"`; not one of the 23 canonical tags and not
  exposed through the Python Field registry); only those 23 canonical members
  are public field tags. `uint8_t` is not an `IsBasicFieldType`/`FieldT`
  element (`IsBasicFieldType<uint8_t>` is removed): `IsBasicDataType<uint8_t>`
  remains for raw bytes, while raw-byte field storage uses `FieldT<Char>` and
  `CompressedEigenSystemData` now derives from `FieldT<Char>` (its byte I/O
  views that storage through `uint8_t`). The regression guard asserts `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`. `IsDataContainerType` has primary `value=false`,
  `ElementaryType` and `get_type_name()`; its ten qlat wrapper
  specializations set `value` conditionally from `IsBasicDataType` (the
  `FieldT`/`SelectedFieldT`/`SelectedPointsT`/`vector` families use the inner
  type, `GaugeFieldT<D>` uses `ColorMatrixT<D>`, and `Propagator4dT<D>` uses
  `WilsonMatrixT<D>`), so unsupported-inner wrappers are false. The
  `IsBasicLatDataType` primary is `template <typename M>` with
  `value=false`, `is_complex=false`, `dtype=DataType{}` (value-initialized 0,
  equal to `DataType::None` once `data-type.h` defines the enum),
  `ElementaryType = typename IsBasicDataType<M>::ElementaryType`, and
  `get_type_name()=="unknown_type"`; its seven full specializations are in
  `data-type.h`, alongside the 23 canonical `IsBasicFieldType` full
  specializations. `type-traits.h` forward-declares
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
  `complex.h` for the seven tag aliases, `type-traits.h` and `types.h` (so the
  `IsBasicDataType` specializations used by the `ElementaryType` aliases are
  visible) plus `<cstdint>`/`<string>`/`<type_traits>`, defines the seven
  full `IsBasicLatDataType` specializations (`ComplexD`/`ComplexF` complex,
  `RealD`/`RealF`/`Long`/`Int`/`Char` real/integer; `value=true`, matching `dtype`,
  `ElementaryType = typename IsBasicDataType<...>::ElementaryType`, and
  `get_type_name()` equal to the member name), and declares the dtype
  helpers; it can be included directly. The old
  `is_supported_element_by_lat_data<T>()` and `data_type_from_element<T>()`
  helpers are removed (no aliases), and the former `GetBasicDataType` name is
  removed (no alias; use `IsDataContainerType`).
- `qlat-utils/qlat_utils/include/qlat-utils/memory.h` is the installed,
  self-contained public memory header (191 lines; listed in
  `qlat-utils/qlat_utils/include/qlat-utils/meson.build`). It includes `config.h`, `env.h`, `qacc.h`, `qassert.h`, `timer.h`, `<cstddef>` and, at the end, `<qlat-utils/memory-device.h>` (the installed internal `memory-device.h`, 146 lines, is listed next to `memory.h` in `qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and holds the `qacc`/device inline definitions, so both include orders are self-contained and no non-installed header is included by an installed header); the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp` and is no longer in `memory.h`; it does not include `vector.h`, `handle.h`, `utils.h`,
  `qacc-func.h`, `cache.h` or STL containers. It exposes only the public memory
  API (`MemoryView`, MemType/alignment helpers, low-level alloc/free/copy/set,
  `get_copy_exec_mem_type`, `sync_after_write`, cache-clear and malloc-stat
  declarations); `Memory`, the memory bank, index map and cache/stat internals
  live in non-installed `qlat-utils/qlat_utils/lib/memory-internal.h` (see the
  consolidated contract below). `vector.h` includes `memory.h` and retains
  `vector`/`box` using public `MemoryView` methods; `qacc-func.h` and `cache.h`
  include `memory.h` (`cache.h` no longer includes `vector.h`; include
  `vector.h` explicitly for `vector`/`box` after `cache.h`); `lib/vector.cpp`
  and `lib/cache.cpp` include `memory-internal.h`, and `lib/vector.cpp` also
  includes `qacc-func.h` (required for `qacc_ErrCheck` in CUDA builds). Include
  `memory.h` directly for the public memory API; existing `vector.h` includes
  still see it transitively.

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
- `API` — DLL export macro for out-of-line declarations/definitions and exported records; do not add `API inline` or an `API static` function body with static state to an installed header (use an `API` declaration and an out-of-line definition in the matching `.cpp`).
- `QLAT_ENABLE_IF(X)` — defaulted SFINAE guard from `type-traits.h`
  (`std::enable_if_t<(X), bool> = true`) for template/class heads; function
  guards keep a plain return type. `LatDataT` uses it in its class head
  (`template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>`),
  adding a second defaulted bool class parameter; the typed containers
  `FieldT`/`SelectedFieldT` use `QLAT_ENABLE_IF(IsBasicFieldType<M>::value)` in
  their class heads and `SelectedPointsT` uses it in its forward declaration
  (the definition uses `QLAT_ENABLE_IF_ND`), likewise adding a second defaulted
  bool parameter. The non-template `Field`/`SelectedField`/`SelectedPoints`
  are type-erased handles, not SFINAE-guarded templates.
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
  `SelectedPointsT` definition uses
  `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)` and exactly 15 out-of-line
  member definitions (5 each for `SelectedPointsT`, `FieldT`, and
  `SelectedFieldT`) use `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B` and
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
  8 in the private LatData impl; 16 in qlat `core.h` (1 `SelectedPointsT`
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
`docs/qlat-utils/qlat_types.md` (DataType and Buffer), `docs/qlat-utils/qlat_timer.md`
(`mpi_auto_error` and timer/MPI node helpers), `docs/qlat/qlat_mpi.md`
(collectives and preflight) and `docs/contents/qlat-core.md` (Field/Selected
`get_data`/`ConstVector` APIs).

Current consolidated contract (keep these docs in sync with code):

- **C++ type helpers:** `DataType` is `enum class DataType : std::uint32_t` in
  the self-contained, LatData-independent
  `qlat-utils/qlat_utils/include/qlat-utils/data-type.h` (includes
  `complex.h`, `type-traits.h`, `types.h`, `<cstdint>`/`<string>`/`<type_traits>`):
  `None = 0` is the invalid/absent sentinel; the 23 valid members are
  `RealD = 1`, `RealF = 2`, `ComplexD = 3`, `ComplexF = 4`, `Long = 5`,
  `Int = 6`, `Char = 7`, `CoordinateD = 8`, `Coordinate = 9`,
  `ColorMatrix = 10`, `ColorMatrixF = 11`, `AdjointColorMatrix = 12`,
  `AdjointColorMatrixF = 13`, `WilsonMatrix = 14`, `WilsonMatrixF = 15`,
  `NonRelWilsonMatrix = 16`, `NonRelWilsonMatrixF = 17`,
  `IsospinMatrix = 18`, `IsospinMatrixF = 19`, `SpinMatrix = 20`,
  `SpinMatrixF = 21`, `WilsonVector = 22`, `WilsonVectorF = 23` (Python adds
  aliases `Int64t`/`Int32t`/`Int8t` of `Long`/`Int`/`Char`). The Cython enum
  and Python `DataType` expose all 23 valid members plus the aliases; only the
  seven scalar tags (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`,
  `Char`) satisfy `is_lat_data_dtype` and are LatData storage dtypes. The
  element-type predicate and mapping is the `IsBasicLatDataType<M>` trait: the
  primary is in `type-traits.h`, the seven full specializations are in
  `data-type.h` (`value`, `is_complex`, `dtype`, `ElementaryType`,
  `get_type_name()`); `data-type.h` also has 23 canonical
  `IsBasicFieldType<M>` full specializations (the
  `QLAT_DATA_TYPE_TUPLE`/`QLAT_FIELD_ELEM_TYPE_TUPLE` members; no separate
  compatibility specializations remain) for the typed/erased field
  containers; qlat adds the local compatibility-only
  `IsBasicFieldType<RngState>` specialization in `field-rng.h` (`value=true`,
  `is_complex=false`, `dtype=DataType::None`, `ElementaryType=RngState`,
  `get_type_name()=="RngState"`, not canonical and not exposed through the
  Python Field registry).
  `data-type.h` includes `types.h` for the `IsBasicDataType` mappings and
  `type-traits.h` does not include `types.h`/`data-type.h`/`complex.h`. The
  former `is_supported_element_by_lat_data<T>()` and
  `data_type_from_element<T>()` helpers are removed (no aliases). For
  unsupported types `value=false` and `dtype=DataType::None`;
  `ElementaryType` is `IsBasicDataType<M>::ElementaryType` (so `char` maps to
  `Char`, not literal `char`), and because `DataType::None` is an enum value,
  not a type, `IsBasicLatDataType<DataType::None>` is invalid template
  syntax. The dtype helpers `is_valid_dtype`, `is_lat_data_dtype`,
  `dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name`,
  `dtype_itemsize`, `dtype_format`, `dtype_shape`, `dtype_byte_size`,
  `can_cast` live in `data-type.h` (namespace `qlat`, definitions in
  `lib/lat-data-metadata.cpp`). `dtype_from_name` returns `DataType` (`None`
  for unknown names including `"None"`; the three integer aliases canonicalize),
  `is_valid_dtype(None)` is false, `is_lat_data_dtype` accepts only the seven
  scalar tags, and `dtype_name(None)` rejects with a tagged `ValueError`. The
  extended metadata helpers drive `DataView` (eight public fields including
  `format`) and Python buffer shape/itemsize/format (Char `b`, Coordinate/
  CoordinateD shape `(4,)`). `DataView` accepts every valid non-`None` dtype;
  `check_dataview_mem_type` accepts host-accessible `Cpu` and `Both`
  (`Acc`/`Comm`/`CommAcc` and others throw tagged
  `"ValueError: DataView: memory type must be Cpu or Both; got ..."` in
  `LatData::view()`, typed/generic field and selection views, and Python
  buffer exports). Python container buffer exports use `DataView`; their
  read-only `view_count` is the C++ `Memory` slot pin (see below) and rejects
  structural mutation/re-init while a view is live; a Python buffer view
  auto-converts `Acc`/`Comm`/`CommAcc` storage to `Cpu`, keeps/syncs `Both`,
  and blocks a relocating `set_mem_type` with `BufferError`.
  `LatDataT<T>`'s payload is `qlat::vector<T> res`; the `LatData` handle's
  `LatDataPayload` variant holds the seven scalar `LatDataT<T>` containers
  (default `ComplexD`, shape-() scalar, `Cpu` memory). C++ `LatData` and the
  typed/generic field handles copy-construct cheaply/shared, deep-copy on
  assignment, and move cheaply; `LatData` is host-only `Cpu` (payloads default
  to and are staged to `Cpu`; no `set_mem_type`/`get_mem_type`; it keeps only
  `view_count`), while field/selection payloads follow
  `get_default_mem_type()`, which now defaults to `Cpu` in all builds
  (`q_default_mem_type` overridable with `cpu`/`acc`/`comm`/`comm_acc`,
  rejecting `both` and invalid names such as `bogus_mem_type`; an explicit
  `Both`/`Acc` label is preserved). Python field/selection handles expose
  `set_mem_type(str)`/`get_mem_type()` and the read-only `view_count`
  property (see the memory-policy contract below). The
  `.lat` format and its seven scalar dtypes are unchanged; the extended 16
  `DataType` values are field/selection/`DataView`-only.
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
  `QLAT_ENABLE_IF_ND` plus the seven generic primary trait structs
  (`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`,
  `IsDataContainerType`, `IsBasicLatDataType`, `IsBasicFieldType`), with
  specializations in their original headers and the retained compatibility
  `qacc.h` include.
  `IsDataContainerType` has primary `value=false`, `ElementaryType` and
  `get_type_name()`; its ten wrapper specializations have conditional `value`
  from `IsBasicDataType` (the `FieldT`/`SelectedFieldT`/`SelectedPointsT`/
  `vector` families use the inner type, `GaugeFieldT<D>` uses
  `ColorMatrixT<D>`, and `Propagator4dT<D>` uses `WilsonMatrixT<D>`), so
  unsupported-inner wrappers are false; the former `GetBasicDataType` name is
  removed (no alias).
  `IsBasicLatDataType` has the opaque `enum class DataType : std::uint32_t;`
  declaration and `template <typename M>` primary with `value=false`,
  `is_complex=false`, `dtype=DataType{}` (value-initialized 0, equal to
  `DataType::None`), `ElementaryType = typename IsBasicDataType<M>::ElementaryType`
  and `get_type_name()=="unknown_type"`; its seven full specializations are in
  `data-type.h`, with `value=true`, the matching `dtype`, `is_complex` true
  only for `ComplexD`/`ComplexF`, `ElementaryType` derived from the concrete
  `IsBasicDataType<...>::ElementaryType`, and `get_type_name()` equal to the
  member name (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`, `Char`).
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
  `IsBasicDataType<ColorMatrixT<RealDD>>` specialization is removed. All 33
  `box<Geometry>` uses remain on public `box`; the 16 concrete non-data
  boxes use `boxGeneric`. `ArrayGeneric` is access-only: a fixed-`N`
  non-owning view (`M* p`, constructors, `operator[]`, `data`, `size`,
  `data_size`, `as_const`, view assignment) with no arithmetic, storage,
  resize, variable-length behavior or `get_data`; public `Array`/`ConstArray`
  add the guard, conversions and `as_const` and are pointer-sized
  standard-layout views preserving `offsetof(..., p)==0`.
  `FieldT` and `SelectedFieldT` class heads use
  `template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>` and
  `SelectedPointsT` has a defaulted `QLAT_ENABLE_IF(IsBasicFieldType<M>::value)`
  forward declaration and a `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)`
  definition; exactly 15 out-of-line member definitions (5 per class) use
  `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B` and `Class<M, B>` with
  injected self names. The bare C++ `Field`/`SelectedField`/`SelectedPoints`
  are non-template type-erased handles over a 23-member `std::variant` payload
  (`FieldElemType = DataType`), with `from_typed<M>`/`as_typed<M>()` and
  minimal handle API; `FieldT`/`SelectedFieldT`/`SelectedPointsT` copy
  construction is cheap/shared, assignment deep, move cheap. Python top-level
  `Field`/`SelectedField`/`SelectedPoints` are generic classes; the
  per-element concrete `Field{Type}`/`SelectedField{Type}`/
  `SelectedPoints{Type}` classes, the `set_field_f_f_*` helpers and the
  populated `field_type_dict` registries are removed (the three legacy
  dictionaries remain empty compatibility containers and only the
  `field_ctypes_*` dispatch lists are used). Cython/pxd declare only the
  non-template `Field`/`SelectedField`/`SelectedPoints` handles and their
  bases; there are no templated Cython field classes or declarations.
  Domain alias classes (`GaugeField`, `GaugeTransform`, `GaugeMomentum`,
  `Prop`, `SelProp`, `PselProp`, `SpinProp`, `FermionField4d`, `CommMarks`)
  remain convenience subclasses that fix `dtype`/`multiplicity` over the
  generic handles; C++ `FieldRank`/`FieldIndex` remain `FieldM` aliases.
  Python `.copy(is_copying_data=False)` gives fresh zeroed data
  and independent `fsel`/`psel` metadata; `.copy(True)` deep-copies data.
  `SelectedField`/`SelectedPoints` provide `to_numpy()`/`from_numpy(arr)`;
  `SelectedPoints.init_from_sp_ssp(sp, ssp=None, is_reverse=False)` and
  `init_from_sf_ssp(sf, ssp)` are public initializers from another selected
  object/shuffle plan. `Field.__imatmul__` with a `Field` source (and C++
  `assign_field(Field&, const Field&)`) copies data into an initialized
  destination while preserving its geometry/halo and multiplicity (the source
  geometry must fit inside the destination; an uninitialized destination adopts
  the source). Derived templates (`FieldM`, `GaugeFieldT`, etc.) keep
  their heads and inherit the base guard; no derived guards or free-function
  signature changes; Cython/pxd one-argument declarations are unchanged.
  Invalid `M` is SFINAE-rejected for the guarded classes; passing invalid `M`
  through unguarded derived `FieldM<M, ...>` remains a hard base-class error.
  Default uses mangle as `FieldT<M, true>`, `SelectedFieldT<M, true>` and
  `SelectedPointsT<M, true>`; their own data members are unchanged, but their
  embedded owning containers carry the task-260 `MemoryView` layouts
  (`vectorGeneric` has `MemoryView memory_view`, `Long n` and no inline
  `Memory`; `boxGeneric` has `MemoryView memory_view` and no `n`), so the
  typed `FieldT`/`SelectedFieldT`/`SelectedPointsT` layouts changed (the bare
  `Field`/`SelectedField`/`SelectedPoints` generic handles are separate
  runtime types), and a full qlat/Cython rebuild plus dependent C++ example
  rebuild are required. The new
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
- **Memory API and `memory.h`:** the installed `memory.h` is the minimal public
  memory header (191 lines) and includes `config.h`, `env.h`, `qacc.h`,
  `qassert.h`, `timer.h`, `<cstddef>` and, at the end,
  `<qlat-utils/memory-device.h>` (the installed internal `memory-device.h`, 146
  lines, is listed next to `memory.h` in
  `qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h`
  and holds the `qacc`/device inline definitions, so both include orders are
  self-contained and no non-installed header is included by an installed
  header); the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp` and is no longer in `memory.h`; it does not
  include `vector.h`, `handle.h`, `utils.h`, `qacc-func.h`, `cache.h` or STL
  containers. It declares `clear_mem_cache`/`clear_all_caches`, `get_alignment`,
  the MemType helpers `get_mem_type_comm_use_acc`, `is_same_mem_type`,
  `is_both_dual_mem_type`, `get_storage_mem_type`, `get_eff_mem_type`,
  `get_comm_mem_type` and `is_same_comm_mem_type`, both `alloc_mem` and both
  `free_mem` overloads, `copy_mem`, `set_mem`, `MemoryView`,
  `get_copy_exec_mem_type(dst, src)`, `sync_after_write(MemoryView&, exec)` and
  `displayln_malloc_stats`. The non-installed
  `qlat-utils/qlat_utils/lib/memory-internal.h` owns `Memory` (ownership/refcount
  API, private `ref_count`, `friend struct MemoryView`, private friend
  `Memory::set_mem_type`), `MemoryStats`/`get_mem_stats`,
  `MemCache`/`mk_mem_cache_vec`/`get_mem_cache`, `alloc_mem_alloc`/
  `free_mem_free`, the tuning/stat helpers (`get_mem_chunk_size`,
  `get_chunked_mem_size`, `get_mem_cache_max_size`, `get_alloc_mem_max_size`,
  `get_effective_alignment`, `get_mem_stats`), which are declared `API` in
  `memory-internal.h` and defined out-of-line in `lib/vector.cpp`
  (`get_mem_chunk_size`, `get_mem_cache_max_size` and `get_mem_cache` reject
  dual Both via `qassert(not is_both_dual_mem_type)` and map CPU-only Both
  through `get_storage_mem_type`; `get_effective_alignment` rejects Both
  through `get_alignment`; `get_alloc_mem_max_size`/`get_mem_stats` take no
  `MemType`), `MemoryViewMap`/`get_memory_view_map`, the memory
  bank (`get_memory_bank`, `get_memory_bank_empty_slot_index_list`,
  `get_memory`/`get_memory_const`, `memory_bank_acquire_slot`,
  `memory_bank_push_empty_slot` (`memory_bank_set_mem_type` removed),
  `memory_bank_sync`, `memory_bank_refresh_views`,
  `memory_bank_clear_owned_storage`) and the `memory_view_*` lifecycle helpers
  (declared as friends of `Memory`, defined in `lib/vector.cpp`); `lib/vector.cpp`
  and `lib/cache.cpp` include `memory-internal.h`. `vector.h` includes
  `memory.h` and retains `vectorGeneric`/`vector`/`boxGeneric`/`box` using
  only public `MemoryView` methods; the old `get_memory()` methods are removed
  and installed headers/qlat code no longer use `Memory`/bank/map directly.
  `qacc-func.h` and `cache.h` include `memory.h` (`cache.h` no longer includes
  `vector.h`; include `vector.h` explicitly for `vector`/`box` after
  `cache.h`). Include `memory.h` directly for the memory API; `vector.h` still
  includes it transitively. `everything.pxd` removes the `Memory` cppclass and
  keeps only the `memory.h` extern block with `displayln_malloc_stats`,
  `clear_mem_cache` and `clear_all_caches`; the `vector.h` block keeps the
  minimal `vector`/`box` declarations and the `cache.h` block keeps
    `get_all_caches_info`. `test_memtype_both.cpp` includes
  `<qlat-utils/memory.h>` before `<qlat-utils/vector.h>`; `get_alignment(MemType::Both)`
  throws and non-Both alignments are positive; the Python tests add a standalone
  `memory.h` self-containment compile probe and a public-surface token/inline-policy
  guard (no `API inline` or line-leading `inline`; `API` declarations for the
  moved functions; allowlisted `qacc` markers present).

    The installed `memory.h` (191 lines) and the installed internal `memory-device.h`
  (146 lines, listed next to `memory.h` in
  `qlat-utils/qlat_utils/include/qlat-utils/meson.build`) split declarations from
  device definitions. `memory.h` keeps the `MemoryView` layout fields and all
  public declarations, includes `<qlat-utils/memory-device.h>` at the end, and
  `memory-device.h` includes `<qlat-utils/memory.h>`; both include orders are
  self-contained and no non-installed header is included by an installed header.
  The allowlisted `qacc` items are declared in `memory.h` and defined inline in
  `memory-device.h`: `qacc bool is_both_dual_mem_type`, `qacc MemType get_storage_mem_type`,
  and `MemoryView`'s `qacc` `data()`, `data_acc()`, `get_p_acc()` and `null()`.
  Device-pass special members (default/copy/move constructor, copy/move
  assignment, destructor and `swap`) are `qacc` declarations under
  `#ifdef QLAT_IN_ACC` in `memory.h` and out-of-class `qacc` definitions in
  `memory-device.h` (raw/no-map, with conditional `p_acc` copies/moves/swaps);
  host special members are `API` declarations in `memory.h` with definitions in
  `lib/vector.cpp` guarded by `#ifndef QLAT_IN_ACC`; host `clear()` is
  out-of-line as well. Neither header has inline function definitions or
  `API inline` declarations (the word `inline` appears only in comments); the
  public-surface guard rejects `API inline` and line-leading `inline`. All other
  non-template functions are out-of-line `API` declarations: `get_alignment`,
  `get_mem_type_comm_use_acc`, `is_same_mem_type`, `get_eff_mem_type`,
  `get_comm_mem_type`, `is_same_comm_mem_type`, `get_copy_exec_mem_type(MemType, MemType)`
  and `sync_after_write(MemoryView&, MemType)` are defined in `lib/vector.cpp`;
  `displayln_malloc_stats` is defined in `lib/cache.cpp` and its guarded
  `<malloc.h>` include moved there from `memory.h`. `clear_mem_cache`/
  `clear_all_caches`, `alloc_mem`/`free_mem`/`copy_mem`/`set_mem` and the
  `MemoryView` clear/bank/adopt methods were already out-of-line. `get_alignment`
  unconditionally `qassert(mem_type != MemType::Both)`; its old Both
  forwarding/conditional handling is removed, non-Both env behavior is unchanged,
  low-level `alloc_mem`/`free_mem`/`copy_mem`/`set_mem` already assert Both, and
  container storage maps through `get_storage_mem_type()`.
- **Task-262 external-memory redesign and remaining view-API cleanup:** All
  remaining `set_view*` APIs were removed from `MemoryView`, `vector`/`box`,
  `Field`, `SelectedField`, `SelectedPoints`, `PointsSelection` and
  `FieldSelection`; `adopt_borrowed` and every `is_view` query/flag were also
  removed. Handles use cheap-copy/`MemoryView` sharing: copy construction and
  box-handle copies share/register the slot, moves transfer it, copy assignment
  is a deep copy, and `qlat::vector_share_cast` (core.h) replaces a destination
  with a byte-cast share for `Field`/`SelectedField`/`SelectedPoints::as_type`.
  `Field`/`SelectedField` copy construction share `box<Geometry>` and the field
  handle; copy assignment allocates fresh field data and installs a fresh
  `Both` geometry box. Geometry boxes are always `Both` and never written
  through a shared box: `set_geo_box` ignores its mem-type argument and
  installs a fresh owning `Both` `Geometry`, `ensure_geo_box_both`/
  `copy_geo_box_both` enforce `Both`, `swap_box_handles`/`swap_geo_boxes`
  exchange handles and enforce `Both`, `set_geo`/`set_geo_eo` replace the box,
  `SelectedField` copy assignment/`as_type` and `set_field_from_pointer`
  install fresh `Both` boxes, and geometry cache getters return
  `const Geometry&`.
  `set_field_from_pointer` no longer has an `is_copy` parameter: it locates the
  existing bank slot with `memory_view_find_bank_slot`, prefers an owned slot
  over an external one, errors on metadata mismatch or a pointer not present in
  the bank, shares that slot, and installs fresh owned geometry.
  `FieldG`/`SelectedFieldG` raw-pointer and `vector_gpu` overload paths alias
  external memory via `MemoryView::adopt_external` so in-place writes still
  reach the external buffer. For owned `field_gpu` storage they allocate fresh
  owned `MemoryView` storage with `adopt_owned(size, target, alignof(M))`, copy
  the legacy `field_gpu` data into it, release the legacy `vector_gpu` buffer
  through its original path, and make `field_gpu` a non-owning alias
  (`is_copy=true`) of the base storage. External aliases never keep the source
  allocation alive.
- **`Memory` ownership record (internal `lib/memory-internal.h`):** `struct API
  Memory` keeps its public fields `p`, conditional `p_acc`, `Long size`,
  `mutable MemType mem_type`, `Int alignment = 1`, then
  `bool is_external_memory = false` and the public `Long view_count = 0`,
  followed by the one private non-negative
  `Long ref_count` (the narrow private-member exception; friends `MemoryView` and
  the four `memory_view_*` helpers). The added `view_count` grows the record
  by 8 bytes: a recompiled probe against the final build-7 environments
  measures `Memory` 48 bytes CPU-only and 56 bytes CUDA/HIP with
  `alignof(Memory) == 8`, `MemoryView` 16/24, `vector<int>` 24/32 and
  `box<int>` 16/24 (`tmp/integration/sizeof-probe/probe.cpp` via
  `run-probe.sh`); the internal record is not part of the installed ABI
  surface.
  The default constructor is an empty record (`ref_count=0`); the explicit
  owned constructor `Memory(Long size, MemType, Long alignment=1)` allocates and
  owns storage (`ref_count=1`; dual Both allocates Cpu+Acc and frees the Cpu
  side if the Acc allocation fails; zero size allocates nothing and records an
  owned zero-size typed slot); the explicit-pointer constructor `Memory(void* p,
  void* p_acc, Long size, MemType, Long alignment=1)` always wraps external
  storage (`is_external_memory=true`, `ref_count=1`) and never allocates or
  frees. Copy construction/assignment are deleted; move construction/assignment
  are `noexcept`, transfer the record and reset the source; the destructor frees
  owned storage; `swap`, `clear`, `reset` (alias of `clear`) and
  `clear_storage(target)` are available (`clear`/`reset` release owned storage;
  `clear_storage` keeps a live zero-size typed slot, preserves the refcount and
  never frees external storage). Public refcount mutators are
  `add_ref`/`increase_ref_count` and `release_ref`/`decrease_ref_count`;
  public accessors are `get_ref_count()`, `get_p()`, `get_p_acc()`, `get_size()`,
  `get_mem_type()`, `get_alignment()`, `data_size()`, `is_owned()`,
  `is_external()`, `is_empty()`, `set_zero()`, `copy_from()`, `sync_to_acc()`,
  `sync_to_cpu()` and `check_sync_range()`. `is_owned()` is `ref_count > 0 and
  not is_external_memory`, `is_external()` is `ref_count > 0 and
  is_external_memory`, and `is_empty()` is `ref_count == 0`. On last release an
  owned slot frees raw storage (both sides for CUDA/HIP dual Both) with
  `Memory::alignment`; an external slot clears its record without freeing;
  `p`/`p_acc`/`size` clear and `alignment` resets to 1. Alignment remains owned
  by each record. `alloc_mem`/`free_mem` are called only by `Memory` (and
  tests). `Memory::set_mem_type` is a private storage-only friend of
  `MemoryView` (no bank index/map propagation): external memory is rejected
  with `qerr` including same-type and zero-size calls, shared owned slots are
  allowed with the refcount preserved, zero-size or `is_same_mem_type` slots
  just relabel, and a changed layout allocates/copies a temporary `Memory` and
  swaps. A positive `view_count` blocks the change with a tagged
  `BufferError: Memory::set_mem_type: cannot change memory type from ... to
  ... while N host view(s) are active` (external memory throws first;
  same-type is a no-op). `view_count` is shared by every `MemoryView` handle
  of the slot, independent of `ref_count`, moved/swapped with the record,
  reset on moved-from/unused slots, preserved by `clear_storage` only when
  zero, and guarded on release/bank-slot reuse.
- **`MemoryView`, `set_mem_type`, adoption and bank lookup:** `MemoryView` keeps
  its public 16/24-byte CPU/CUDA layout (`memory_index`, `p`, conditional
  `p_acc`) and the same host/device special-member split; no `is_view` query or
  view flag remains. Its host factories are `adopt_owned(Long size, MemType,
  Long alignment=1)`, which allocates/owns a fresh slot through `Memory`'s owned
  constructor, and `adopt_external(p, p_acc, size, mem_type, alignment)`, which
  validates size, positive power-of-two alignment within `Int`, and non-NULL
  storage for nonempty data, marks `is_external_memory=true` with `ref_count=1`,
  maps the public pointers, and inserts the bank/index-map slot (asserting
  `p_acc == NULL` in CPU-only builds). `MemoryView::set_mem_type(mem_type)` is
  the sole public bank/type-change entry: it validates the live index,
  registration and refcount-map size, synchronizes the bank, calls the private
  friend `Memory::set_mem_type` (storage-only: no index/map, rejects external
  with `qerr` even for same-type/zero-size calls, allows shared owned slots,
  preserves `ref_count`, relabels zero-size/`is_same_mem_type` slots, and
  reallocates/copies/swaps for a changed storage layout), refreshes `p`/`p_acc`
  for every registered `MemoryView` of that slot via
  `memory_bank_refresh_views`, and revalidates the slot; `set_slot_mem_type` is
  a backward-compatible alias. The old `memory_bank_set_mem_type` is removed.
  `vectorGeneric`/`boxGeneric` `set_mem_type` calls this entry: shared owned
  slots may change in place, external slots are rejected, and no detach path
  exists. The bank-facing public methods are `get_slot_mem_type`, `set_mem_type`,
  `set_slot_mem_type`, `get_slot_size`, `get_slot_ref_count`,
  `get_view_count`, `acquire_view`, `release_view`,
  `assert_no_host_views(operation)`, `check_set_mem_type(mem_type)`,
  `is_slot_owned`, `is_slot_external`, `is_slot_empty`, `can_write_slot`,
  `get_storage_p`, `get_storage_p_acc`, `sync_to_acc`/`sync_to_cpu`,
  `clear_owned_storage`,
  `check_consistency`, static `sync_bank`, and `adopt_owned`/`adopt_external`;
  `is_slot_borrowed`, `is_view` and `adopt_borrowed` are removed. The public
  `memory_view_find_bank_slot(p, size, mem_type, alignment)` declaration lives
  in installed internal `memory-device.h` and is defined out-of-line in
  `lib/vector.cpp`; it scans live bank slots with matching pointer/size/
  mem_type/valid alignment, prefers an owned slot over external ones, errors
  with a metadata-mismatch diagnostic when the pointer exists with different
  metadata, and errors when the pointer is not in the bank.
  `data()`/`data_acc()`/`null()` and the strict host/Acc pointer rules are
  unchanged. `get_view_count()` returns the shared slot's host-view pin count
  (0 for a slotless/unregistered handle); `acquire_view()` increments it
  (registering a zero-size typed slot first for a slotless empty container);
  `release_view()` decrements it (normal path non-throwing);
  `assert_no_host_views(operation)` throws the tagged `BufferError`;
  `check_set_mem_type(target)` is the non-mutating preflight that throws the
  same external-`RuntimeError`/active-view `BufferError` that `set_mem_type`
  would (a slotless handle and an owned same-target request are accepted).
- **Non-plain `vectorGeneric`/`boxGeneric`:** `vectorGeneric<M>` with non-plain
  `M` (`!is_plain_vector_element<M>`) uses element-aware relocation in
  `set_mem_type`: copy-construct the old elements into a temporary CPU-owned
  `MemoryView`, destroy the old elements, relabel/reallocate the shared slot
  through `MemoryView::set_mem_type` (the sole bank entry; no detach path), then
  placement-copy-construct the target elements in the new storage and destroy
  the temporary. A failure while filling the temporary or constructing the
  target restores the old type/data in the same slot (refcount and index
  preserved); a failure during the restore path calls `std::terminate`. Plain
  `vector` elements just call `MemoryView::set_mem_type`. Non-plain
  `vectorGeneric` storage is placement-constructed/destroyed. Non-plain
  containers are now `Cpu`-only: only `Cpu` and `Comm` targets are allowed;
  `Acc`/`CommAcc`/`Both` throw a tagged
  `ValueError: vector: non-plain element type is Cpu-only; MemType '<name>'
  is not supported` (the `box:` analogue for `boxGeneric`), and the old `Acc`/`CommAcc` fallback is removed
  (`is_plain_vector_element` is trivially copyable + trivially destructible,
  and `Both` eligibility uses it). `boxGeneric` has no element-lifetime support for non-plain
  `M`: it performs raw `copy_mem`/storage operations without construction or
  destruction, so non-plain box use is unsupported and not lifetime-safe; use
  `vectorGeneric` for non-plain elements.
- **Index map, bank and ownership states:** `MemoryViewMap` maps a bank index
  to the set of live host `MemoryView*`; the set size equals the plain
  `Memory::ref_count` (equivalently `get_slot_ref_count()`) for live owned or
  external slots, with no negative count state. On last release the map
  entry is removed, owned storage is freed or the external record cleared, the
  count becomes 0 and the index returns to the LIFO empty list.
  `get_memory_bank` and its helpers, `memory_bank_sync`/`refresh_views`/
  `clear_owned_storage` and the process-lived/single-host-thread/lifetime
  caveats are unchanged (the bank never shrinks, slots are reused LIFO, and
  clients must not mutate live slots or copy live `Memory` records).
  `qacc_for`/`qacc_forNB` closure capture registers host views; device copies
  copy raw fields with no map/refcount work. The async captured-slot and
  external-lifetime rules remain.
- **Layouts/ABI and Cython/PXD:** public layouts are unchanged: CPU-only
  `MemoryView` 16 bytes (`memory_index` 0, `p` 8; no `p_acc`), `vector` 24
  bytes (`memory_view` 0, `n` 16), `box` 16 bytes (`memory_view` 0), and
  measured `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and `FieldSelection` 168;
  CUDA/HIP `MemoryView` 24 bytes (`memory_index` 0, `p` 8, `p_acc` 16),
  `vector` 32 bytes (`memory_view` 0, `n` 24), `box` 24 bytes (`memory_view` 0),
  and measured `FieldT<Char>` 72, `SelectedFieldT<Char>` 80 and `FieldSelection`
  216. The internal `Memory` record now measures 48 bytes CPU-only and 56 bytes
  CUDA/HIP with `alignof(Memory) == 8` (public `bool is_external_memory =
  false` follows `Int alignment`, the public `Long view_count` follows it, and
  the private `ref_count` is at the end); it is not part of the installed ABI
  surface. The
  task-260 ABI break from inline-`Memory` handles, task-253 `MemoryAcc`/handle
  layouts and the task-260 unconditional-`p_acc` layouts (CPU-only `MemoryView`
  24, `vector` 32, `box` 24 and Field/SelectedField/FieldSelection 72/80/216)
  remains documented; the public-surface simplification itself does not change
  the `MemoryView`/vector/box/Field layouts. Because move transfers and mutation
  requires a sole owner, examples release shared views before mutating their
  source. `everything.pxd` no longer declares `Memory`; `vector[T]`
  exposes `Long n` plus its methods (no `memory_index`), and `box[T]` exposes no
  fields (no `memory_index`, `n` or size accessor). No bank, map or `MemoryView`
  internals are declared to Cython; Cython code uses
  `data()`/`size()`/`get_memory_index()` and never `.memory`. A source-wide
  audit of 83 `.pyx`/`.pxd` files (no `.pyx.in`/`.pxd.in` templates) finds zero `p_acc`,
  `memory_bank_alignment`, `memory_bank_`, `memory_index`, `MemoryView` or
  `cppclass Memory`; the qlat-utils guard checks all six tokens in its package,
  and the qlat guard checks `p_acc` in qlat.
  `test_memtype_both.cpp` includes `memory.h` before `vector.h` and asserts the
  public conditional layouts: CPU-only `MemoryView` 16, `vector` 24, `box` 16;
  CUDA/HIP `MemoryView` 24, `vector` 32, `box` 24; it no longer asserts a
  `Memory` layout. `MemoryView` offsets are `memory_index` 0, `p` 8 and
  (CUDA/HIP only) `p_acc` 16; vector `memory_view` 0/`n` 16 or 24; box
  `memory_view` 0. It asserts `has_p_acc<MemoryView>` false CPU-only/true
  CUDA/HIP, `MemoryView` has no `mem_type`/`size`/`alignment`, is
  standard-layout and not trivially copyable, and checks public
  `MemoryView`/vector/box lifecycle, external adoption and bank-slot sharing,
  typed empty/clear, `p`/`p_acc` strict access, `get_data` contracts, MemType
  conversions/Both, sync/mutations, qacc closures, alloc alignment and the
  low-level public API (`get_alignment(MemType::Both)` throws and non-Both
  alignments are positive). Its C++ sections are `test_basic_lifecycle`,
  `test_external_memory`, `test_typed_empty_and_clear`,
  `test_strict_access_and_null`, `test_get_data_contracts`,
  `test_memtype_conversions_and_both`, `test_sync_and_mutations`,
  `test_qacc_closures`, `test_alloc_alignment_and_low_level_api`,
`test_memory_type_change_ownership_rules` and
`test_non_plain_vector_shared_type_change`. `test_memtype_both.py` has eight
  tests: `test_api_functions_with_static_state_are_out_of_line`,
  `test_cython_and_pxd_do_not_reference_p_acc`,
  `test_memory_header_public_surface`, `test_memory_header_self_contained`,
  `test_memory_device_header_self_contained`,
  `test_constant_boxes_are_both`,
  `test_cython_memtype_and_latdata_surface` and
  `test_memtype_both_cpp_contract`; the public-surface test reads installed
  `memory.h` and installed internal `memory-device.h`, requires `memory.h`'s
  include of `memory-device.h` and declarations only, requires the device
  definitions and `#ifdef QLAT_IN_ACC` special-member definitions in
  `memory-device.h`, rejects internal tokens/forbidden includes and inline
  definitions/`API inline` in both, requires `adopt_external`/
  `is_slot_external` and `memory_view_find_bank_slot` (with no old
  `find_bank_slot`), rejects `is_view`/`set_view`/`adopt_borrowed`/
  `is_slot_borrowed`, checks the ownership/constructor/special-member shape
  (`Memory() = default;`, owned and explicit-pointer constructors, deleted copy
  construction/assignment, noexcept move construction/assignment, destructor,
  `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators and storage
  helpers, private `Memory::set_mem_type` with `qerr` and no `ref_count == 1`,
  `Long ref_count = 0;`, `bool is_external_memory = false;`, and the
  `new_memory(...)` constructor tokens), checks that `memory_bank_set_mem_type`
  and vector `is_view`/`adopt_borrowed` remain absent and that vector
  relocation uses `relocate_non_plain_elements`, and checks the allowlisted
  `qacc` markers;
  the new `test_api_functions_with_static_state_are_out_of_line` scans installed
  qlat-utils headers, forbids `API inline` and `API static` function bodies,
  requires `API` on `get_all_caches`, and maps the moved static-state getters
  to out-of-line definitions; the `memory.h` probe compiles a standalone
  translation unit and exercises the moved accessors, while
  `test_memory_device_header_self_contained` compiles `memory-device.h` alone
  and both include orders and calls the predicates/accessors. The old
  mirror/two-TU test files remain removed. qlat's
  `test_memtype_both_contract.py` has 6 tests (guarding the no-Both-probe/sync
  helpers, FieldG/`vector_gpu` Both rejection, no old view APIs, the API/static
  guard for installed qlat headers, and no inline `.cpp` definitions for
  `expand_tags`/`get_io_vec_cache`) and `test_geometry_cow.py` 11 (adding
  `test_no_field_selected_view_apis`, the C++ FieldG owned/external alias and
  `set_field_from_pointer` external-sharing checks, and the current
  `test_copy_without_data_allocates_fresh_metadata_preserving_objects`), so final counts are
  qlat-utils **709** tests (25 modules; Nix **709 passed, 3356 subtests**;
  direct **709 passed**, no subtest count in the runtime environment) and qlat
  **274** tests / 1133 subtests (16 modules; Nix **274 passed, 1133
  subtests**, 0 skipped; direct 274 passed); these supersede the
  previous-build counts quoted earlier.

- **API markers and static-state out-of-line policy (task-262):** `API` is the
  DLL export marker for out-of-line declarations/definitions and exported
  records; installed headers must not define `API inline` functions or
  `API static` functions with bodies when they carry static state (the two
  test guards forbid both patterns). All 85 `API inline` declarations were
  removed: 77 in built headers became `API` declarations with out-of-line
  definitions (inline members without static state lost `API` too: the
  non-state `Timer`/`ColorMatrixConstants` wrappers, template
  `SpinMatrixConstantsT<T>`, `check_mem_type`/`display_mem_type`), and the 8
  CPS-only legacy ones in `cps-pio.h`/`cps-utils.h` (`dataWriteParNumber`,
  `dataReadParNumber`, `getGeometryNode`, `getDataDirMu`, `defaultDirMode`,
  `jobLock`, `gamma`, `sigma`) were stripped to plain inline. Non-API header
  functions with static state became `API` declarations plus out-of-line
  definitions: `gxxCalc`/`hxCalc`/`f1xxCalc`/`g0xxCalc` (compute-f) and
  `psiFromV` (compute-int-seq) in `qlat/qlat/lib/compute.cpp`;
  `get_va_matrices` in `lib/contract-field.cpp`; `get_log_idx`/
  `is_partially_quench_for_48I_and_64I` in `lib/qlat-setup.cpp`;
  `get_result_path`/`get_project_root_rng_state` in
  `lib/qlat-analysis.cpp`; and the vector_utils state/cache getters (expand
  tags/buffers/plans, IO-vec, FFT plan/desc, shift-vec, smear gauge/plan,
  mcg debug/signature) in `lib/vector_utils_state.cpp`; all five files are in
  `qlat/qlat/lib/meson.build`. `API` was added to the declarations of existing out-of-line
  stateful functions `mpi_alltoallv`/`mpi_bcast`/`mpi_allreduce`/
  `allgatherv_byte_vec_mpi`, `prop_spatial_smear_no_comm` and
  `QFileObjCFile::content`; internal static helpers became file-local or
  out-of-line. Deliberate blockers left unchanged: QUDA-only
  `utils_quda_inverter.h`/`utils_clover_inverter.h`/
  `utils_staggered_multishift_mcg.h`/`utils_staggered_simple.h`; CPS-only
  legacy `cps-pio.h`/`cps-utils.h` (plain inline remains); the broken legacy
  `utils_mcg_reduction.h` (missing includes); templates/qacc/device statics in
  `array.h` (`qacc` `operator[]` static fallback), `matrix.h`
  (`SpinMatrixConstantsT<T>::get_instance_box`), `utils_vector_GPU.h`,
  `utils_multi_shift_cg.h` and three `utils_field_expand.h` templates;
  macro-expanded per-call-site statics in `TIMER*`, `SYNC_NODE` and `Qcheck`;
  the legacy/unbuilt `qlat-analysis.h` itself; `old/` (not installed/built);
  `qlat-grid`/`qlat-cps` (no API markers or static locals); and Cython/PXD (no
  `API inline`). The qlat-utils guard in `test_memtype_both.py` checks
  installed qlat-utils headers and maps the moved getters to their `.cpp`
  definitions; the qlat guard in `test_memtype_both_contract.py` checks
  installed qlat headers, requires `API` declarations for the moved getters,
  and asserts `expand_tags`/`get_io_vec_cache` have no inline `.cpp`
  definitions.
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
  the `Handle`/`Vector`/`Array` view layouts are unchanged, while the owning
  `vector`/`box` embed `vectorGeneric`/`boxGeneric` (task-260/task-262):
  `vectorGeneric` contains `MemoryView memory_view` and `Long n` (CPU-only
  24 bytes: `memory_view` 0, `n` 16; CUDA/HIP 32 bytes: `memory_view` 0, `n`
  24) and `boxGeneric` contains `MemoryView memory_view` (CPU-only 16 bytes,
  CUDA/HIP 24 bytes; `memory_view` 0), with no inline `Memory`, an ABI change.
  `handle.h` includes `type-traits.h`, and public data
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
  keep the public data containers; `vector[T]`/`box[T]` expose `Memory
  memory` (task-242), and Cython code uses `data()`/`size()` instead of
  `.v.p`/`.v.n` (as `qm_action.pyx` does). Public `Vector<M>` parameters still
  take explicit views.
- **Memory types and MemType::Both:** `MemType` (in `qacc.h`) has the five
  values `Cpu=0, Acc=1, Both=2, Comm=3, CommAcc=4, SIZE=5`; this enum layout is an ABI break for prebuilt C++/Cython users. `Both` is a container-only label. `show(MemType::Both)` is `"both"`
  and `read_mem_type("both")` returns `Both`. The process default is now
  `Cpu` in all builds: `read_default_mem_type()` reads `q_default_mem_type`
  with default `cpu`, accepts only `cpu`/`acc`/`comm`/`comm_acc`, and rejects
  `both` (`q_default_mem_type=both is not supported; Both is explicit-only`)
  and invalid names such as `bogus_mem_type` (`RuntimeError: read_mem_type:
  invalid mem_type '<value>'; expected one of cpu, acc, both, comm,
  comm_acc`). The five-type enum is mirrored in `everything.pxd` and the
  Python parser; the alignment/chunk/cache environment variables and
  allocation/copy/free branches cover only these five types. External
  managed pointers are not a qlat memory type: `check_mem_type` reports only
  `Cpu`/`Acc` (`Cpu` in CPU-only builds) and rejects them with tagged
  `RuntimeError: check_mem_type: managed memory is not a qlat MemType; use
  Cpu, Acc or Both`. The raw `qacc_MallocManaged`/`qacc_MemcpyDefault`/
  `qacc_MemoryTypeManaged` pass-through macros remain in `qacc-translator.h`
  for callers managing their own allocations; qlat itself does not call
  `qacc_MallocManaged`.
  `box`/`boxGeneric` default to `MemType::Both` (empty and value
  constructors), while `vector`/`vectorGeneric` keep
  `get_default_mem_type()` (now `Cpu`) and do not gain an implicit Both
  default. `Both` is explicit-only and used carefully (2x memory on CUDA/HIP)
  for small host+device containers: the constant matrix boxes
  (`SpinMatrixConstantsT`/`ColorMatrixConstants`), selection metadata
  (`selection_metadata_mem_type()`: `PointsSelection::xgs` and the four
  `FieldSelection` members are `Both` on CUDA/HIP and explicit `Cpu` on
  CPU-only builds), geometry tables (`geo_to_nv`'s `Nv`/`nv`/`mv`, host
  filled then `sync_to_acc` on CUDA, `Cpu` on CPU-only) and geometry boxes
  (always `Both`). Ordinary payloads default to `Cpu`, and Python
  `Field`/`SelectedField`/`SelectedPoints` payload handles default to `Cpu`,
  while Python `PointsSelection`/`FieldSelection` metadata defaults to `Both`
  on CUDA/HIP (explicit `Cpu` on CPU-only builds). There
  are no `_both` environment
  knobs or cache buckets. Both behavior depends on `QLAT_USE_ACC`:
  - In CUDA/HIP builds (`QLAT_USE_ACC` defined), Both is dual Cpu+Acc storage
    on owning `qlat::vector`/`box`: the internal `Memory` record holds the Cpu
    copy in `p` and the Acc copy in `p_acc` (exposed through `MemoryView`);
    `get_eff_mem_type(Both)` is `Acc`; `is_same_mem_type` treats
    Both as the same type only with Both; the internal
    alignment/chunk-size/cache-size/`get_mem_cache`/`MemCache` queries reject
    Both; `data_acc()`, `get_data_acc`/`get_data_acc_const` and
    `get_data_char_acc` return the Acc copy; `sync_to_acc`/`sync_to_cpu`
    perform real copies; `set_zero` zeroes both copies.
  - In CPU-only builds (`QLAT_USE_ACC` undefined), Both behaves as Cpu:
    owning containers allocate one Cpu block in the internal `Memory` record's
    `p` field (CPU-only has no `p_acc` field);
    `get_eff_mem_type(Both)` is `Cpu`; `get_storage_mem_type`
    maps Both to `Cpu` (`is_both_dual_mem_type` is false); `is_same_mem_type`
    treats Both like Cpu, so Both matches Cpu/Acc but not Comm/CommAcc;
    `get_alignment` rejects Both in all builds (`qassert(mem_type != MemType::Both)`), with no Both forwarding; the out-of-line helpers `get_mem_chunk_size`, `get_mem_cache_max_size`, `get_mem_cache` and `MemCache::init` (the tuning/mem-cache getters are declared `API` in `memory-internal.h`) reject dual Both (`qassert(not is_both_dual_mem_type)`) while CPU-only Both maps to Cpu through `get_storage_mem_type`,
    and allocation/cache accounting uses the Cpu slot; the explicit Acc
    accessors (`data_acc()`, `get_data_acc`/`get_data_acc_const` and
    `get_data_char_acc`) require `p_acc`, which is absent in CPU-only builds
    (`get_p_acc()` is NULL), and therefore assert/error instead of aliasing the
    host view; whole/range
    `sync_to_acc`/`sync_to_cpu` validate their ranges and are no-ops; `set_zero`,
    assignment, `resize`/`resize_zero`,
    clear/copy, `qswap`/`qswap_cast`, box paths and Both<->Cpu/Acc
    conversions treat Both as Cpu.
  In CUDA/HIP builds a default-`Both` box is dual Cpu+Acc; host writes through
  its host view after construction update only the CPU copy until an explicit
  `sync_to_acc`. Initialize a host array before constructing a box read by a
  qacc kernel (or construct an explicit Acc box). `prop_smear` in
  `qlat/qlat/lib/smear.cpp` fills `mom_factors_v` before constructing its
  default-`Both` `mom_factors` box; the box-`Both` audit found no other mutable
  host-written generic box (`prop_spatial_smear_no_comm_acc`/`cpu` fill before
  their explicit `MemType::Acc` boxes; the constant matrix boxes
  (`SpinMatrixConstantsT`/`ColorMatrixConstants`) are explicit `Both`; geometry
  boxes use `set_geo_box`/Both helpers).
  `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` guards
  the standard-mode qacc path in CUDA/cudasupport.
  Both reuses the Cpu/Acc alignment, chunk-size, cache-size and cache paths
  (for example `q_alignment_cpu`/`q_alignment_acc` and
  `q_mem_cache_max_size_acc`).
  In both modes, low-level qacc allocation/free/copy/set/memset and the internal
  `MemCache` add/del/gc still reject Both (container-only);
  `clear_mem_cache`/`mk_mem_cache_vec` keep the Both slot inert. Ownership is
  the plain non-negative bank `ref_count` together with `is_external_memory`
  (owned, external, or empty; copy construction shares/registers, move
  transfers and empties the source); an empty Both container has
  `size() == 0`, `n == 0`, `p == NULL`, `p_acc == NULL` in CUDA/HIP and a typed
  empty slot when its type is remembered; CPU-only has no `p_acc` field.
  Raw
  `Vector`/`ConstVector`/`Handle`/`Array`/`M&` views and non-data `M` reject
  Both; cheap copies/`MemoryView` shares (`vector`/`box` copy construction,
  `_cast` helpers and `set_field_from_pointer`) preserve the label.
  `data()`/`operator[]`/`get_data` keep their context-selected meaning (host
  compilation uses `p`/Cpu; `QLAT_IN_ACC` uses `p_acc`/Acc in CUDA/HIP builds).
  The explicit side surface is `data_acc()`, `get_data_acc`/`get_data_acc_const`
  and `get_data_char_acc`; they all require `p_acc` strictly (absent in CPU-only
  builds) and error rather than falling back to the host pointer for non-Both or
  CPU-only Both. The only sync
  names are `sync_to_acc`/`sync_to_cpu` (range forms
  on `vector`, whole forms on `box`; there is no `copy_to_acc`/`copy_to_host`
  API); sync is strict explicit-only and empty box sync is a no-op.
  `check_mem_type` reports the physical `Cpu`/`Acc` type (`Cpu` in CPU-only
  builds), never Both, and rejects external managed pointers as above.
  The current enum layout and the task-260/task-262 public layout changes
  (CPU-only `MemoryView` 16, `vectorGeneric` 24, `boxGeneric` 16 and
  Field/SelectedField/FieldSelection 56/64/168; CUDA/HIP `MemoryView` 24,
  `vectorGeneric` 32, `boxGeneric` 24 and 72/80/216; the internal `Memory`
  record grew from 40/48 to 48/56 bytes (measured in build 7; `alignof` 8) and
  is not part of the installed surface) mean a full
  qlat/Cython/dependent-example rebuild is required; the Field/selection
  wrappers embedding owning containers change layout with them.
- **Memory-policy helpers, Python memory API and operation policy:**
  qlat-utils exposes out-of-line `API` predicates
  `is_host_accessible(MemType)` (dual `Both`, or any effective type other
  than `Acc`: `Cpu`, `Comm` and CPU-only `Both`, plus `CommAcc` only when
  `q_mem_type_comm_use_acc` is `false`) and
  `is_device_accessible(MemType)` (`false` in CPU-only builds; on CUDA/HIP
  true for dual `Both` or effective `Acc`, i.e. `Acc` and `CommAcc` by
  default), plus
  inline `ensure_acc`/`ensure_cpu`/`stage_acc_copy`/`stage_cpu_copy`/
  `HostReadView`/`with_host_write`/`get_device_ptr` and container overloads
  `is_host_accessible`/`is_device_accessible` in `vector.h`. `field.h`
  provides the wrappers `ensure_acc`, `ensure_cpu`, `init_for_compute`,
  `HostFieldRead` and `with_host_field`. The Cython parser helpers
  `parse_mem_type_name`/`mem_type_to_name` live in `qlat_utils.types`
  (`types.pyx`/`types.pxd`, `MemType` re-declared in
  `everything.pxd`) and back Python `FieldCore`/`SelectedFieldCore`/
  `SelectedPointsCore`/`PointsSelectionCore`/`FieldSelectionCore`
  `set_mem_type(str)`/`get_mem_type()`/`view_count`: a non-`str` raises
  tagged `TypeError("set_mem_type: mem_type must be a str, got ...")`, an
  invalid name raises tagged `ValueError("set_mem_type: invalid mem_type %r;
  expected one of Cpu, Acc, Both, Comm, CommAcc")`, names are accepted
  case-insensitively and `get_mem_type()` returns the lowercase canonical
  spelling (`cpu`/`acc`/`both`/`comm`/`comm_acc`). `LatData` is
  host-only `Cpu` with `view_count` only (no set/get; `cast`/MPI/
  save/load stage a legacy non-`Cpu` payload to `Cpu`). Pure-Python
  operations convert only objects whose host memory they need: cheap
  copies/assignments preserve the memory type, GPU-kernel compute may
  leave/return `Acc`, and host-only compute stages `Cpu`; a Python
  buffer/NumPy view converts `Acc`/`Comm`/`CommAcc` to `Cpu`, keeps/syncs
  `Both`, then pins the C++ `Memory` slot (`view_count`), and a relocating
  `set_mem_type` while `view_count > 0` raises tagged `BufferError`.
- **Operation destination policy and `Both` eligibility:** cheap
  copy/astype/zero-like operations adopt the source memory type: `Both`,
  explicit `Acc` (GPU builds only) and `Cpu` are preserved, while `Comm`/
  `CommAcc` sources fall back to `Cpu` so no new `Comm` output is created
  (`normalize_cheap_output_mem_type` in `field-ops.cpp`);
  split output is `Acc` only for an explicit `Acc` source on GPU builds else
  `Cpu`, merge output is `Acc` only when all inputs are explicit `Acc` on GPU
  builds else `Cpu` (`field_detail::resolve_split_merge_output_mem_type`/
  `resolve_merge_output_mem_type`), and an explicit destination request wins
  except that CPU-only builds normalize `Acc` to `Cpu`. The selected-shuffle
  auto destination (`resolve_shuffle_dest_mem_type` in
  `selected-shuffle.cpp`) honors an explicit `Cpu`/`Acc` request; otherwise it
  selects `Acc` only for uniform explicit-`Acc` non-empty sources and `Cpu`
  for uniform `Cpu`, mixed, empty or `Both`/`Comm` sources. `Both`
  eligibility is gated by
  `is_plain_vector_element` (trivially copyable and trivially destructible):
  non-plain `vectorGeneric`/`boxGeneric` accept only `Cpu` and `Comm` and
  reject `Acc`/`CommAcc`/`Both` with a tagged `ValueError`.
- **Host-view pinning and replacement guards:** a live Python buffer/NumPy
  view (or C++ `acquire_view`) increments the shared slot's `view_count`; C++
  field/selection assignment/move/init and selection share/replacement
  preflights (`assert_slot_releases_no_host_views` and the per-container
  wrappers in `core.h`) throw a tagged `BufferError` only when the operation
  would release the **last** reference to a viewed slot
  (`get_slot_ref_count() <= n_releases`), so dropping a shared reference while
  another handle keeps the slot alive succeeds
  (`test_shared_viewed_selection_metadata_replacement_succeeds`); many Cython
  structural helpers (`_init_from_geo`, `_adopt_core`, `_load_*`,
  `_share_fsel_core`, `_share_psel_core`) instead check `get_view_count() > 0`
  unconditionally on the destination handle, and `LatData` mutators raise
  unconditionally while `view_count > 0` (no shared-reference relaxation).
  In-place writes under a view are allowed (same-size `PointsSelection`/field
  copies and writable `np.asarray` buffers). A relocating `set_mem_type` while
  any view is active raises the tagged `BufferError`.
- **Both propagation through Field and selections:** `Field`, `SelectedField`,
  `SelectedPoints`, `FieldSelection` and `PointsSelection` accept and preserve
  `MemType::Both`. Wrappers do not probe `MemType::Both` or branch on dual
  storage: they call `sync_to_acc`/`sync_to_cpu` unconditionally after
  modifications (range-validated no-ops when not applicable) and use
  `get_copy_exec_mem_type`/`qmem_for`/`sync_after_write` for writes.
  `Field`/`SelectedField` whole/range sync applies to field
  elements and includes the whole Geo (`sync_to_acc`/`sync_to_cpu`); their
  ranges include the whole geo, not ranged geo copies. `FieldT`/
  `SelectedFieldT`/`SelectedPointsT` `set_mem_type` changes only their payload
  data (and the generic handles forward to that payload); the embedded
  `box<Geometry>` is always `Both` and is not changed by `set_mem_type`. `FieldSelection` has
  whole-object `sync_to_acc()`/`sync_to_cpu()` (no offset/count; it syncs each
  Both member and requires at least one); `PointsSelection` and
  `SelectedPoints` support whole/range sync on `xgs`/`points`. `get_data_acc`/
  `get_data_acc_const` and `get_elems_acc`/`get_elems_acc_const` are the
  explicit Acc aliases (`PointsSelection` also has `data_acc()`), and
  `get_data`/`get_elems` remain context-selected. `Field::init(const Field&)`
  adopts the source payload label (including Both) only when the uninitialized
  target payload is at `get_default_mem_type()`; a pre-set non-default payload
  label is kept and geometry is always `Both`. `Field::operator=`
  computes the execution side via `get_copy_exec_mem_type(f0.field, f.field)`, writes with `qmem_for`, and finishes with
  `sync_after_write(f0.field, exec_mem_type)`.
  `set_field_from_pointer` has no `is_copy`; it shares an existing owned or
  external bank slot found by `memory_view_find_bank_slot` (preferring owned,
  rejecting metadata mismatch or absent pointer) and installs fresh geometry;
  it rejects Both. `mk_grid_field_selection` builds a
  host Cpu `FieldRank` and assigns it into the target then syncs;
  `set_field_selection` and the selection builders/updaters use `qmem_for` and
  `sync_after_write`; host loops sync before reads and after writes; query
  functions call `sync_to_cpu` before host reads. `set_geo_from_psel`
  installs a fresh `Both` geometry box and reads through a host Cpu copy. A static guard in
  `test_memtype_both_contract.py` asserts that `core.h`,
  `selected-field.cpp` and `core.cpp` contain no `Both` probes or
  `.field.mem_type`/`.geo.mem_type` accesses and use
  `get_copy_exec_mem_type`/`sync_after_write`/`qmem_for`. In CPU-only builds the labels and
  propagation rules above are unchanged, but explicit acc accessors require
  `p_acc` (absent; `get_p_acc()` NULL) and therefore error, while every
  whole/range sync validates
  its ranges and then no-ops (including `FieldSelection` whole-object sync and
  the Field/Selected geo sync); in CUDA/HIP builds the acc accessors select the
  Acc copy and the syncs perform copies.
- **Geometry copy-on-write (task-245; geometry-box `Both` audit task-262):**
  `Field` and `SelectedField` never write a `Geometry` through a shared,
  cached or viewing `box<Geometry>`, and all geometry boxes are `Both`.
  `core.h` provides `set_geo_box(box<Geometry>&, const Geometry&, MemType)`,
  which keeps `MemType` for API compatibility, ignores it, and installs a
  fresh owning `Both` Geometry via move assignment; `ensure_geo_box_both`
  converts a shared owned slot in place (all handles then observe `Both`) and
  copies an external slot into a fresh `Both` box; `copy_geo_box_both` shares
  a box handle then enforces `Both`; and
  `swap_geo_boxes(box<Geometry>&, box<Geometry>&)` delegates to the
  view-safe `swap_box_handles` added to `qlat-utils/vector.h` and enforces
  `Both` on both boxes (the swapped boxes keep their own storage, and a
  moved-from box is empty). `FieldT`/`SelectedFieldT` default construction,
  init/init_zero, copy/move construction, copy/move assignment, `as_type`,
  generic `Field`/`SelectedField` handles (forwarding to the typed payload),
  `FieldSelection`'s `f_rank`/`f_local_idx` and the geometry cache boxes all
  install or retain `Both`. `FieldT::set_geo`/`set_geo_eo` and
  `SelectedFieldT::set_geo`/`set_geo_eo` validate the matching geometry,
  expansion, only-local and field-size invariants and install a fresh `Both`
  box; `set_geo_eo` copies the current Geometry, sets `eo`, and reinstalls it.
  Fresh-box paths also cover `FieldT::init(const FieldT&)` (adopting a source
  payload label only for an uninitialized target payload at
  `get_default_mem_type()`; geometry stays `Both`), `FieldT::init(geo)`/
  `init_zero(geo)`, `SelectedFieldT::init(geo,...)`/`init_zero`,
  `SelectedFieldT::operator=(const SelectedFieldT&)` (copy metadata, install a
  fresh `Both` geometry box or clear it on an uninitialized source, and copy
  field data), `SelectedFieldT::as_type`, `FieldT::as_type`'s box copy,
  `set_field_from_pointer`, `SelectedFieldG::set_pointer`, `set_field`, the
  inverter/`CommPlanKey` geometry installation, and the geometry cache box
  helpers. `FieldSelection` rebuilds such as `set_field_selection` allocate
  independent `f_rank`/`f_local_idx` geometry and data and leave the source box
  unchanged. `SelectedPoints` holds no `Geometry` box; geometry interop is
  pure/value-returning through `make_geo_from_psel` and the `qswap_cast`
  overloads below. Geometry cache getters (`get_geo_cache`,
  `get_geo_cache_resize`, `get_geo_cache_local`, `get_geo_local`) return
  `const Geometry&` owned by the cache; the box helpers `get_geo_cache_resize`/
  `get_geo_cache_local` (renamed from the previously declared
  `get_geo_resize`/`get_geo_local`) and `get_geo_cache(tot, box&)` install a
  detached `Both` copy into the caller box, and the internal `Gbox_key` cache
  boxes are `Both`. `make_geo_from_psel(const
  PointsSelection&)` is pure (CPU copy of `xgs`; source storage and labels
  unchanged); `set_geo_from_psel(box<Geometry>&, psel)` installs the made
  Geometry in a fresh `Both` box. `qswap_cast` between `Field`/
  `SelectedField` and `SelectedPoints` removed the `Geometry&` output
  overloads, keeps the box overload using `swap_geo_boxes`, and adds 2-arg
  and 3-arg (`const Geometry&` input) value-returning overloads; the input
  Geometry is never mutated. Cython's
  `swap_sp_cast(self, SelectedPoints f1, Geometry geo=None)` (Char-dtype
  `SelectedPoints`) returns the
  resulting `Geometry` (the input `geo` is not modified); `field_selection.pyx`
  and `examples-py/selected-shuffle.py` rebind the returned value.
  `everything.pxd` declares the value-returning `qswap_cast` overloads and
  `make_geo_from_psel`. All 10 dslash `eo` writes use `set_geo_eo`, so shared
  input geometry is not mutated. Static guards in `test_geometry_cow.py` reject
  active `.geo().<field> =` writes and direct `.geo.set`/`set_mem_type` calls;
  the module's 10 tests also cover const cache returns, no old
  `set_view`/`is_view`/`is_copy` view APIs, Cython signatures, example
  rebinding, the C++ contract compile/run, and Python
  `Field`/`SelectedField` (Char dtype) `swap_sp_cast` return/immutability. The
  `test_geometry_cow.cpp` contract covers helper/cache/view detachment,
  Field/SelectedField/FieldSelection, make/set_geo_from_psel, value-returning
  qswap_cast, dslash shared-geometry protection, owned/external FieldG alias and
  in-place writeback, `set_field_from_pointer` sharing an external bank slot,
  the geometry-box `Both` lifecycle across `FieldT`/`SelectedFieldT`/`FieldBoxT`/
  generic handles/`FieldSelection`/caches/helpers, and payload/geometry
  `set_mem_type` isolation. Two sibling-tree static guards skip in the qlat-only Nix source build;
  direct full-tree runs have all 11 tests.
- **Geometry/view/FieldG follow-up (task-262):** Geometry handle reuse in
  `FieldBoxT` copy/move/assign/init and swap and `FieldG::set_pointer` uses
  cheap `box<Geometry>` copies and `swap_box_handles`; updates install fresh
  `Both` boxes and copy/move/assign/init enforce `Both` on their geometry
  boxes. `field_shift_directT`'s local in-place branch (`shift_corrected ==
  Coordinate()` with the same field pointer) instead pre-sets the temporary
  field data label to `mem_comm` (`buf.field.set_mem_type(mem_comm)`) and
  installs a fresh `Both` geometry via
  `set_geo_box(buf.geo, geo, MemType::Both)` (the helper always installs
  `Both`) before deep-copying `fs[iv]`; this keeps the temporary geometry
  host+device accessible for Acc/CommAcc (which has no host pointer) and
  avoids the host `MemoryView::data()` qassert.
  `field_shift_local`'s read-only `FieldT<M> f0(fs)` remains a shared copy, and
  the single-field `field_shift_direct` wrapper uses shared
  `FieldT<M>(fr)`/`FieldT<M>(fs)` copies instead of the removed `set_view` APIs.
  `vector_field_cast` shares owned bank storage via `vector_share_cast` for
  element vectors and has a `std::vector<FieldT<M>>` overload using `as_type`;
  `vector_to_acc` copies elements and then restores the source `mem_type`
  rather than viewing. The C++ view API retains `as_selected_points()` and
  `as_type<N>()` (no Python signature change), with `as_type` now using
  `vector_share_cast`.
  `set_field_from_pointer` shares an existing bank slot through
  `memory_view_find_bank_slot` and has no `is_copy`; `FieldG`/`SelectedFieldG`
  raw-pointer paths alias external memory through `adopt_external`; for owned
  `field_gpu` storage they allocate fresh owned `MemoryView` storage with
  `adopt_owned(size, target, alignof(M))`, set the base `Field::n`, copy the
  legacy `field_gpu` data in, release the legacy `vector_gpu` buffer through
  its original path, and leave `field_gpu` a non-owning alias with
  `is_copy=true`. External aliases do not keep the source allocation alive.
  Python `copy(is_copying_data=...)` is unchanged.
- **Known residual limitations and caveats (memory-policy migration):** the
  legacy host-oriented `qlat/qlat/include/qlat/vector_utils/` helpers use
  explicit `Cpu`/`Acc` storage (some descriptor tables are explicit `Both`),
  have no managed staging, are not migrated to `Both` for payloads, and
  representative helpers reject `Both`; raw host-pointer extraction in
  `vector_utils`, MPI and QUDAs paths remains follow-up, and no HIP toolchain
  was available. External non-owned
  payloads (`MemoryView::adopt_external`, `set_field_from_pointer`, `FieldG`
  raw-pointer aliases, `set_ghost_field_pointer`) are non-owning aliases that
  do not keep the source allocation alive; `Memory::set_mem_type` refuses
  external memory (`RuntimeError: ... external memory cannot change memory
  type`, including same-type calls), so compute/helpers needing another memory
  type raise rather than stage a copy. Pre-existing latent bug in
  `qlat/qlat/include/qlat/qed.h` line 149: `set_stochastic_qed_field_mass`
  calls `set_mom_stochastic_qed_field_mass(f, geo, mass, rs)` without the
  required `multiplicity` argument (definition at lines 109-112 takes `f, geo,
  multiplicity, mass, rs`); the template is uninstantiated and untouched by
  the migration. The pre-existing `qlat/qlat_gpt.py` copy-plan cache
  (`mk_qlat_gpt_copy_plan`, lines 79-129) creates a temporary `Field f_qlat`
  and `buf = memoryview(f_qlat)` and stores the plan in the process-wide
  `cache_qlat_gpt_copy_plan` (line 120); the cached plan keeps that temporary
  field/buffer host-view pin alive for the cache lifetime (untouched by the
  migration). See the current-evidence paragraph above.
- **Legacy single-sided wrappers and unsupported Both paths:**
  `FieldG`/`SelectedFieldG` inherit `Field`/`SelectedField` and own a
  `vector_gpu<M> field_gpu` (legacy single-sided allocation; its `GPU` flag is
  only 0/1 for Cpu/Acc, `Both` is rejected, there is no unified mode, and
  host/Acc transfers are explicit copies). `set_ghost_field_pointer` now
  distinguishes owned and raw-external paths: for an owned `field_gpu` it
  allocates fresh owned `MemoryView` storage
  with `adopt_owned(size, target, alignof(M))`, sets the base `Field::n`, copies
  the legacy `field_gpu` data in (after `MemoryView::sync_bank()` and
  `copy_mem`), releases the legacy `vector_gpu` buffer through its original
  path, and leaves `field_gpu` as a non-owning alias (`is_copy=true`); for a raw
  pointer (`set_pointer(M*, ...)`,
  `set_pointer(FieldG&, ...)`, `set_pointer(Field&, ...)`, the `vector_gpu`
  overloads, and `set_field(FieldT<M>&, M*, ...)`) it aliases the external
  buffer with `adopt_external`, preserving in-place writeback; `clear_copy`
  releases the base `Field` record and clears the external handle without
  freeing the external buffer. External aliases do not keep the source
  allocation alive. `FieldG::set_ghost_field`/`SelectedFieldG::set_ghost_field`
  copy path (`copy_data`) uses `data_acc()` under `QLAT_USE_ACC` and `data()`
  in CPU-only builds (where `data_acc()` would error because there is no
  `p_acc` member).
  They reject Both sources/targets, `set_mem_type(Both)`, Base Both pointers/
  init and Both in `get_data`/`get_data_const` in both CPU-only and CUDA/HIP
  builds. `vector_gpu` rejects Both in `set_mem_type` and in
  `copy_from`/`copy_to` for `qlat::vector`; `set_field` rejects Both;
  representative `vector_utils` helpers reject Both. Full `FieldG` dual
  support would require the legacy ownership change. CPU-only Both is a
  Cpu-equivalence of the owning containers, not support in these legacy
  wrappers.
  `vector_utils`/MPI/QUDAs are not migrated to Both (QUDAs/MPI paths that
  directly extract raw host pointers still need follow-up guards/migration),
  `vector_to_acc` in qlat `field.h` keeps its signature but now copies elements
  (then restores the source `mem_type`) instead of using the removed view API.   No HIP toolchain was available; the default, CUDA and cudasupport variants were
built and tested for task-236, after the task-239 `memory.h` header split
(`vector.cpp` includes `qacc-func.h` for `qacc_ErrCheck` in CUDA builds), after
the task-242 `Memory` refactor, for task-245 Geometry copy-on-write, for
task-250 `Memory.size`/`vector.n`, for task-253 memory bank/refcount/CUDA
`memory_bank_acc`, for task-257 Acc-memory `memory_bank_acc` (mirror removed),
for task-260 `MemoryView`/index map (removing `MemoryAcc` and the mirror),
for task-262 conditional `MemoryView::p_acc`/CPU-only layouts and the FieldG
fallback, the task-262 public-surface simplification, the task-262 memory.h inline-policy follow-up and the task-262 memory-device header split. Clang was not run; cudasupport was built and its selected checks passed.
Current evidence is the task-67 default verification: the default `--group tests` gate exits 0 (all builds), and the Nix install checks report qlat-utils **709 passed, 3356 subtests**, qlat **274 passed, 1133 subtests**, qlat-ref **444 passed, 423 subtests** and repo-tests **7 passed, 2 subtests** (0 skipped). Direct suites report the same test counts (the runtime environment lacks `pytest-subtests`, so direct runs have no subtest counts). The task-67 reduction change was additionally checked in a local `--variant cuda` build: the Nix install check reported qlat **274 passed, 1133 subtests** with the accelerator path on the host GPU, the focused direct run of `test_field_reduce.py` in that environment reported **10 passed, 80 subtests**, and the affected `--cuda` examples (`gf-flow-topo`, `gf-utils`, `field-utils`, `hmc-pions`, `cqlat-fthmc`, `cqlat-selected-field`, `gauge-fixing`, `flow-and-smear`, `smear-api`) plus C++ `field-rng-tests` all passed with zero reference `.log`/`.log.json` changes; cudasupport was not rerun. `lint.py --check` on changed files reports no changes needed and `git diff --check` is clean.

For the previous task-262 Memory ownership refactor and non-plain vector fix, the default, CUDA
and cudasupport Nix builds/install checks exit 0 (12/12/8 derivations in
4m18s/10m2s/10m4s; logs `tmp/memown-*-build*.log`). The qlat-utils Nix install
checks report **692 passed, 3061 subtests** (8.87 s default, 38.85 s CUDA,
38.99 s cudasupport) and the qlat Nix install checks report **184 passed, 2
skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport), the
two skips being the sibling-tree static guards absent from a qlat-only source
build. The direct one-rank suites report qlat-utils **692 passed** (11.92 s
default, 33.85 s CUDA, 33.79 s cudasupport; no subtest count in that direct
environment) and qlat **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s
cudasupport). The C++ `dist-io` and `selected-field` examples pass in default,
CUDA and cudasupport (exit 0; `tmp/memown-examples-*`). The full two-rank suite
was not rerun; the last default two-rank check ran `tests/test_mpi.py` only and
reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was
not rerun for this refactor (**gate held**); `lint.py --check` and
`git diff --check` were not rerun for this docs-only pass. The previous
task-262 external-memory and remaining view-API cleanup default, CUDA and
cudasupport installs exit 0; its qlat-utils Nix checks reported **692 passed,
3061 subtests** (8.92/36.62/36.53 s), its qlat Nix checks **184 passed, 2
skipped, 564 subtests** (7.16/21.99/21.94 s), its direct qlat-utils suite
**692 passed, 3073 subtests** (8.71/8.57/8.57 s), its direct qlat suite **186
passed, 564 subtests** (7.84/7.87/7.88 s), and its gate **400.9 s** (all 14
builds).

The previous task-262 API/static-audit and MemoryView/view/geometry cleanup
default, CUDA and cudasupport installs exited 0 with qlat-utils **692 passed,
3061 subtests** (8.86 s default, 37.35 s CUDA, 37.38 s cudasupport), qlat **183
passed, 2 skipped, 564 subtests** (7.13 s default, 21.90 s CUDA, 22.00 s
cudasupport), direct one-rank qlat-utils **692 passed** (9.60/34.38/34.19 s)
and qlat **185 passed** (7.88/20.19/20.75 s; no subclass counts in that
environment), and a **404.3 s** `--group tests` gate (all 14 builds).

The previous task-262 memory-device default, CUDA and cudasupport installs
reported qlat-utils **691 passed, 3061 subtests** (8.89 s default, 38.34 s CUDA,
37.13 s cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.07 s
default, 21.76 s CUDA, 21.80 s cudasupport); its direct one-rank suites reported
qlat-utils 691 passed, 3073 subtests (9.29 s default, 34.58 s CUDA, 35.65 s
cudasupport) and qlat 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA,
22.70 s cudasupport), the `result-py-local` jhub environment lacking
`pytest-subtests` only for earlier historical runs. Its selected example checks
were `selected-shuffle` with `--cudasupport` and C++ `vector-utils` with
`--cudasupport`; its full `--group tests` gate finished in 399.5 s (all 14
builds).

The historical task-262 memory.h inline-policy default, CUDA and cudasupport
installs reported qlat-utils 690 passed, 3050 subtests (7.78 s default, 31.33 s
CUDA, 31.43 s cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.12 s
default, 22.67 s CUDA, 22.77 s cudasupport); its direct one-rank suite was not
rerun (the earlier task-262 public-surface direct default run reported
qlat-utils 690 passed in 7.36 s and qlat 184 passed in 7.74 s; the
`result-py-local` jhub environment lacks `pytest-subtests`, so direct runs
report no subtest count), its selected checks were `selected-shuffle` with
`--cuda` and C++ `selected-field` with `--cudasupport`, and its `--group tests`
gate finished in 254.3 s (all 10 builds).
Earlier task-262 public-surface default/CUDA/cudasupport installs reported
qlat-utils 690 passed, 3050 subtests (7.71 s default, 31.51 s CUDA, 31.43 s
cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.14 s default,
22.33 s CUDA, 22.39 s cudasupport); its direct default run reported qlat-utils
690 passed (7.36 s) and qlat 184 passed (7.74 s), its selected checks included
`gpt-qlat-auto-simple` with `--cudasupport`, and its `--group tests` gate
finished in 250.8 s. Earlier task-262 follow-up default/CUDA installs reported
qlat-utils 688 passed, 3039 subtests (7.79 s default, 35.15 s CUDA) and qlat
182+2 skipped/564 subtests (7.69 s default, 22.88 s CUDA); its direct
default/CUDA suites reported qlat-utils 688/3051 (10.09/29.62 s) and qlat
184/564 (8.07/23.12 s), and its full `--group tests` gate finished in 409.1 s.
Task-253 Nix checks were qlat-utils 687/3039 (7.96 s default, 31.19 s CUDA) and
qlat 181+2 skipped/564 (7.59 s default, 25.62 s CUDA); task-250 Nix checks were
qlat-utils 687/3039 (11.18 s default, 37.50 s CUDA) and qlat 181+2 skipped/564
(8.63 s default, 23.05 s CUDA); task-245 direct evidence was qlat-utils 687/3051
(7.24/26.26 s) and qlat 183/564 (8.00/22.02 s), with qlat Nix 181+2 skipped/564
(7.12/24.59 s) and CUDA qlat-utils Nix 687/3039; task-242 direct was qlat-utils
687/3051 and qlat 174/564 with Nix checks 687/3039 and 174/564. Gate history is
400.9 s for the external-memory and remaining view-API cleanup, 404.3 s for the
previous API/static audit and MemoryView/view/geometry cleanup, 399.5 s for the previous memory-device update, 254.3 s for the inline-policy update,
409.1 s for the earlier task-262 follow-up, 436.4 s for task-260 (14/14 builds;
its snapshot predates only the CUDA-only test fix and helper `noexcept`
cleanup), 350.3 s for task-257, 282.3 s for task-253, 305.0 s for task-242,
422.0 s for task-245 (13 derivations), 255.2 s for task-250 and 250.8 s for the
task-262 public-surface update. The qlat-utils `test_memtype_both.py` had six tests in that pre-migration build (now eight: the six below plus
`test_constant_boxes_are_both` and
`test_cython_memtype_and_latdata_surface`; the memory-policy migration also
adds the `test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views` C++ sections, the
`test_memtype_parser.py` module (4 tests), and
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`): the
C++ public-API contract (`test_memtype_both.cpp`: `MemoryView`/vector/box
layouts and lifecycle, external adoption and bank-slot sharing, typed-empty,
strict access, get_data, Both, sync/mutations, qacc closures, alloc alignment
and low-level API; `get_alignment(MemType::Both)` throws and non-Both
alignments are positive; no `Memory` layout), the public-surface token/inline-policy guard over installed
`memory.h` and installed internal `memory-device.h` (no inline function
definitions or `API inline`; `API` declarations for every moved function;
`memory.h`'s include of `memory-device.h`; declarations in `memory.h` versus
out-of-class `qacc` definitions and `#ifdef QLAT_IN_ACC` special members in
`memory-device.h`; the allowlisted `qacc` markers declared in `memory.h` and
defined in `memory-device.h`), the standalone `memory.h` compile probe,
`test_memory_device_header_self_contained` (compiles `memory-device.h` alone
and both include orders and calls the predicates and accessors), the expanded
Cython/PXD guard, and the new `test_api_functions_with_static_state_are_out_of_line`
guard (installed qlat-utils headers forbid `API inline` and `API static`
function bodies, require `API` on `get_all_caches`, and map the moved
static-state getters to out-of-line definitions with no inline definitions).
With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). qlat `test_memtype_both_contract.py` now has six tests: the no-Both-probe/
sync-helper guard, the wrapper/FieldG/`vector_gpu` rejection guards and
Cython/PXD `p_acc` guard, plus the new
`test_api_functions_with_static_state_are_out_of_line` guard (installed qlat
headers forbid `API inline` and `API static` function bodies, require `API`
declarations for the moved state/cache getters, and assert `expand_tags`/
`get_io_vec_cache` have no inline definitions in a `.cpp`). for the previous Memory ownership pass, qlat counts are
**186** (Nix 184+2 skipped/564). `test_geometry_cow.py` adds
`test_no_field_selected_view_apis` and the C++ `test_fieldg_external_alias`
(owned/external FieldG alias, in-place writeback, `set_field_from_pointer`
external sharing); `test_geometry_cow.cpp` also reads `h.memory_view.p`. The public layouts are CPU `MemoryView` 16, `vector<int>`
24, `box<int>` 16, `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and
`FieldSelection` 168; CUDA `MemoryView` 24, `vector<int>` 32, `box<int>` 24,
`FieldT<Char>` 72, `SelectedFieldT<Char>` 80 and `FieldSelection` 216. The
internal `Memory` record was 40 bytes CPU-only and 48 bytes CUDA/HIP with
`alignof(Memory) == 8` (`bool is_external_memory` follows `Int alignment`,
private `ref_count` at the end, private friend `Memory::set_mem_type`); the
memory-policy migration adds the public `Long view_count` after
`is_external_memory` (48 bytes CPU-only / 56 bytes CUDA/HIP measured in build
7; `alignof(Memory) == 8`); it is not part of the installed surface.
The task-236
CPU-only/CUDA wrapper smokes remain recorded and were not rerun through
task-262; there is no committed qlat runtime wrapper test for CPU-only Both. The
memory bank/index-map statics are process-lived (single host thread), the bank
never shrinks, and raw custom kernels/streams outside
`qacc_for`/`qacc_forNB` must respect the host-closure/device-raw model and
synchronize before mutating or freeing captured slots. The
  CPU-only helper mapping of Both to Cpu is deliberate; low-level
  alloc/free/copy/set and `MemCache` add/del/gc still reject Both.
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
  accumulator for all seven dtypes (integers converted to double); `LatDataT<T>`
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
  out-of-place `glb_sum` remains. The copying C++ `glb_sum(const LatData&)`
  uses a deep-assigned working copy (`LatData work; work = ld;` in
  `collective_glb_sum_core`), so it leaves its source and shared aliases
  untouched; `bcast`/collective load decode into independent results.
  The shared-copy alias audit also fixed `contract_two_point_wall_snk_function`
  (`contract-pion.h`) and `lat_data_cratio`/`lat_data_cratio_sqrt`/
  `get_wall_src_prop_norm_ratio_compute` in
  `examples-cpp/__load-select-data__/compute-wall-src-prop-norm-ratio.h` by
  deep-assigning their const `LatDataT<ComplexD>` inputs. The new
  `TestGlbSumLatData.test_glb_sum_method_preserves_source` covers all seven
  dtypes at 1 and 2 ranks, and `test_glb_sum_copy_all_dtypes_and_shapes` now
  asserts source preservation after `q.glb_sum` dispatch. The C++ `examples-cpp/lat-data` probe continues to verify shared copy construction and independent deep assignment.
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
- CI (`.github/workflows/qlat.yml`) triggers on **push to `master`** and **`workflow_dispatch`**; pull requests do not trigger it. Automatic push runs are controlled by the repository variable `QLAT_CI_AUTORUN`: when it is `false`, pushes still create a run record but all 10 jobs are skipped (no runner minutes); when it is unset or any value other than `false` (the default), a push to `master` runs the 9 build jobs plus `deploy_docs`. Pause auto push runs with `gh variable set QLAT_CI_AUTORUN --body false --repo frankjinluchang/Qlattice` and resume with `--body true` or `gh variable delete QLAT_CI_AUTORUN --repo frankjinluchang/Qlattice` (also Settings -> Secrets and variables -> Actions -> Variables tab). Explicit `gh workflow run` requests ignore `QLAT_CI_AUTORUN` and work whenever the workflow is enabled; they need no file edits for per-job/per-commit runs: `gh workflow run qlat.yml --repo frankjinluchang/Qlattice --ref master -f commit=<sha-or-branch-or-tag> -f targets=<selection>` (a manual dispatch runs only the selected build jobs and deploys docs only when requested, with `-f deploy_docs=true` or `-f targets=docs`). `targets` (default `all`) is a space- and/or comma-separated list of the groups `all` (the 9 build jobs, not `deploy_docs`), `ubuntu`, `mac`, `nix`, `docs` (`build_nix_ubuntu` plus `deploy_docs`) and/or exact job names; `commit` defaults to the current ref's commit (`github.sha`). To save GitHub Actions runner minutes, dispatch **one job at a time**: pass a single exact job name in `targets` (e.g. `-f targets=build_nix_mac_clang`) and wait for that run to finish before dispatching the next; never queue several jobs — especially macOS jobs — in one `workflow_dispatch`, because a job waiting in the queue for a scarce hosted runner is auto-cancelled after ~15 minutes. Do not disable the workflow to stop push runs: disabling also blocks dispatch (re-enable first) and re-enabling does not replay pushes made while it was disabled. A run still builds `nixpkgs/q-pkgs.nix` attributes (`pkgs-std-ucxless.qlat-env`/`qlat-tests`, then the GPT/CPS and jhub-env variants), so any change must survive a full nix build and the whole test suite; it also publishes the PyPI packages and deploys the docs (on enabled push, or when requested on manual dispatch)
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
- **Push `master` to `origin` after every commit** once the working tree is
  clean and verification has passed, without waiting for a separate request.
  `origin` is the fork `frankjinluchang/Qlattice`; the upstream remotes
  (`github`, `gitee`) are never pushed without an explicit user request.
  Automatic push-triggered CI on the fork is currently paused by the
  repository variable `QLAT_CI_AUTORUN=false`, so a push creates a run record
  whose jobs are all skipped (no runner minutes) — this is expected. To test
  a commit, request a run explicitly with `gh workflow run qlat.yml --repo
  frankjinluchang/Qlattice --ref master -f commit=<sha> -f
  targets=<selection>` (the workflow must be enabled; explicit dispatch
  ignores the variable). Dispatch one job at a time (see Important Notes) and wait for it to finish before dispatching the next. The cancel-before-push rule below still applies:
  list the queued/in-progress runs for the target repo/branch and cancel any
  you no longer need before pushing.
- **Cancel stale GitHub Actions CI runs you no longer need.** Pushes to
  `master` still start CI runs (and deploy docs) while auto push runs are
  enabled (`QLAT_CI_AUTORUN` unset or not `false`), and explicit
  `gh workflow run` requests also create runs. Before pushing or
  dispatching, list the active (`queued`/`in_progress`) runs for the branch
  and target repository you are about to use, cancel any run you no longer
  need, and verify that it is cancelled. Old runs consume scarce hosted
  runners — especially macOS-arm64 — and contend with new runs. To pause
  automatic push runs while keeping dispatch working, set the repository
  variable `QLAT_CI_AUTORUN` to `false` (`gh variable set QLAT_CI_AUTORUN
  --body false --repo frankjinluchang/Qlattice`, or Settings -> Secrets and
  variables -> Actions -> Variables tab); resume with `--body true` or
  `gh variable delete QLAT_CI_AUTORUN --repo frankjinluchang/Qlattice`.
  Do not use "Disable workflow" for this: disabling also blocks dispatch,
  and re-enabling does not replay pushes made while it was disabled. Cancel
  only runs on the repository/branch you are about to push to or dispatch
  on (for `origin` here use the fork `frankjinluchang/Qlattice`, not
  upstream or other branches):

  ```bash
  gh run list --repo <owner>/<repo> --branch master --limit 20 \
    --json databaseId,status,conclusion,headSha,createdAt,displayTitle
  gh run cancel <databaseId> --repo <owner>/<repo>
  gh run view <databaseId> --repo <owner>/<repo> --json status,conclusion
  # Dispatch a new manual run on a specific commit (workflow from master):
  gh workflow run qlat.yml --repo <owner>/<repo> --ref master \
    -f commit=<sha-or-branch-or-tag> -f targets="build_nix_ubuntu"
  git push origin master
  ```
