# `qlat-utils`

Core utilities for `qlat`: the parallel-safe RNG (`RngState`), timers and
profiling, integer and floating coordinates, the QAR chunked file format (plus a
gzip/bzip2-aware `QFile` layer, caches and `qtouch`/`qcat`/`qappend` helpers),
the `LatData` labelled multi-dimensional array, and the data-analysis toolbox
(jackknife estimators, correlated fits, a gnuplot wrapper, JSON round-trips).

The compiled parts are C++17 with Cython bindings (`timer`, `types`, `cutils`,
`rng_state`, `coordinate`, `qar`, `mat`, and the generated `lat_data`); the rest
is pure Python.

```python
import numpy as np
import qlat_utils as qu

rng = qu.RngState("example")
sub = rng.split("traj-0")                       # deterministic RNG tree
print(type(sub).__name__)                       # RngState

ld = qu.mk_lat_data([["t", 8], ["mom", 3]])     # labelled multi-dim array
print(ld.dim_names())                           # ['t', 'mom']
print(np.asarray(ld).shape)                     # (8, 3) -- zero-copy view
```

`import qlat as q` re-exports everything from `qlat_utils`, so both entry points
expose the same names.

## Installation

```bash
# nix (the derivation is pkgs-std-ucxless.qlat_utils; it is part of the
# qlat-jhub-env / qlat-tests package sets)
./nixpkgs/install-py-local-kernel-with-nix.py
source result-py-local/bin/setenv-qlat.sh

# ./scripts flow (build.default*.sh and qlat-all.sh call it)
./scripts/qlat-utils.sh

# or directly with pip; the released package is on PyPI as "qlat-utils"
pip install qlat-utils

# ... or install this checkout instead of the released package
pip install ./qlat-utils
```

A checkout is **not** importable in place: the compiled
`qlat_utils/lib/libqlat-utils.so` only exists in a built/installed tree, so
`import qlat_utils` from `qlat-utils/` asserts in `qlat_utils/c.py`.  Build or
install it first (above).

## Tests

The tests are a standard-library `unittest` suite in `tests/` (13 modules, **708
tests**).  They are part of the source tree and of the sdist but are **not**
installed with the package, so the suite always runs against the *installed*
`qlat_utils`.  Two runners run the same tests; only the speed differs.

All 708 tests run by default: there are no expected failures, no skipped tests
and no opt-in slow-test gate.  The formerly slow cases — the multi-chunk
`LatData` encoding round trip and the randomized-jackknife convergence stress
test (now 4096 resamples, deterministic) — are part of the default suite.

**pytest (the canonical runner; serial by default, xdist opt-in).**  The runner
settings live in `[tool.pytest.ini_options]` of `pyproject.toml`, so the plain
command runs serially in one process and needs no flags:

```bash
cd qlat-utils
python3 -m pytest                      # serial by default (-n 0)
python3 -m pytest -n auto              # opt in: up to 4 workers, loadfile
python3 -m pytest -n 0                 # explicit serial, one interpreter
python3 -m pytest -n 8                 # explicit worker count
```

pytest and pytest-xdist ship in the Nix environments (`qlat-py-pkgs`, hence the
default `qlat-env` and `result-py-local`/`qlat-jhub-env`) and remain a **test
extra** for pip installs, never a runtime dependency:

```bash
pip install -e '.[test]'               # or: pip install pytest pytest-xdist
```

A runtime install (`pip install .`) still pulls in `numpy`, `psutil` and
`cython` only.

- `--dist loadfile` sends every test **file** to exactly one worker.  This is a
  correctness rule: the suite drives the process-global cache tree
  (`qu.cache`, `clear_all_caches`) and runs the `tests/_path_guard.py` import
  guard once per interpreter, so a file's tests must share one interpreter.  Do
  not switch to `--dist load` or `loadscope` without re-checking those hooks.
- `--maxprocesses=4` caps the worker count when xdist is used; the suite is
  small (~1.6 s of test time serially), so serial is the default and parallel
  workers only add startup cost here.
- Without pytest-xdist the default invocation still stops with `Missing required
  plugins: pytest-xdist` (the `-n`/`--dist` options come from xdist).  The Nix
  environments include it; for a pip install without the test extra, pass
  `-o addopts= -o required_plugins= -p no:cacheprovider` to run anyway.

**unittest (no extra dependencies).**  Still fully supported — the fallback when
pytest is not installed:

```bash
cd qlat-utils
python3 -m unittest discover -s tests -t . -v
```

From the repository root (the trailing `-t qlat-utils` makes `tests/`
importable):

```bash
python3 -m unittest discover -s qlat-utils/tests -t qlat-utils -v
```

`qlat-ref` is a **test-time** dependency only: the reference-parity checks
compare against its pure-NumPy implementations.  It is not required at runtime
and must not be added to `dependencies`.  The suite never imports `qlat` — that
would be a build cycle (`qlat` depends on `qlat_utils`).

**Measured counts** on this checkout:

| Invocation | Result |
|---|---|
| `pytest` (default, serial) | **708 passed + 757 subtests passed (0 skipped, 0 xfailed)** |
| `pytest -n auto` (4 workers, loadfile) | **708 passed + 757 subtests passed (0 skipped, 0 xfailed)** |
| `unittest discover` | **708 run, OK (skipped=0)** |
| `python3 -O -m pytest` | **694 passed + 14 skipped** |

All 708 tests run by default; there are no expected failures or slow-test skips.
Under `-O`, `qlat_utils` validates several arguments with a bare `assert`,
which `-O` strips, so the 14 input-validation tests skip themselves rather than
fail (`unittest discover -O` gives the same 14 skips).

**Timings** (wall clock including interpreter startup, measured in the rebuilt
Nix environment, where pytest and pytest-xdist are installed):

| Invocation | Wall time |
|---|---|
| `pytest` (default, serial) | **~2.62 s** |
| `pytest -n auto` (4 workers, loadfile) | **~3.68 s** |
| `unittest discover` | **~0.70 s** |

pytest reports ~1.59 s of test time in the default serial run and ~2.63 s with
xdist; unittest ~0.5 s.  The suite is small enough that xdist worker startup
makes the opt-in `-n auto` run slower here, so serial is the default.

| File | Tests | Contents |
|---|---|---|
| `tests/__init__.py` | — | package marker, applies the import guard before any test imports `qlat_utils` |
| `tests/helpers.py` | — | shared deterministic helpers (`QlatUtilsTestCase`, array/field factories, the `DEBUG_ASSERTS` gate) |
| `tests/conftest.py` | — | re-applies the import guard for pytest, which re-inserts the package root itself |
| `tests/_path_guard.py` | — | strips unbuilt source trees from `sys.path` and binds the installed package; entries are compared in canonical (realpath) form, the sweep is idempotent per interpreter, and the module purge is symlink-aware |
| `tests/test_cache.py` | 38 | `LRUCache`, the `cache_call` decorator and the `cache` tree |
| `tests/test_coordinate.py` | 62 | `Coordinate`, `CoordinateD` and the free integer-coordinate helpers |
| `tests/test_data.py` | 70 | the pure-Python analysis helpers |
| `tests/test_import.py` | 23 | import smoke tests: the public surface resolves and comes from an installable tree |
| `tests/test_jackknife.py` | 55 | the jackknife API (`g_mk_jk` / `g_jk_avg_err` / ..., including the 4096-resample deterministic stress test) |
| `tests/test_json.py` | 38 | the tagged-object JSON codec |
| `tests/test_lat_data.py` | 104 | `LatData` and its typed variants (includes the multi-chunk `LatData` encoding round trip and the RealD-only operator/display block) |
| `tests/test_lat_data_variants.py` | 64 | the shared API across all four `LatData*` variants: per-class defaults, type rules, complex-integer rejection, loaders and pickle |
| `tests/test_mat.py` | 57 | the matrix types and kernels of the compiled `mat` extension |
| `tests/test_packaging.py` | 16 | every installed module is listed in `meson.build`, and `tests/` is not installed |
| `tests/test_qar.py` | 44 | the QAR chunked file format and the file/directory helpers |
| `tests/test_rng.py` | 64 | `RngState` against the C++ vectors, the split tree, data signatures |
| `tests/test_utils.py` | 73 | general utilities, `utils_io` and the pure parts of `timer` |

The 13 enumerable modules hold 708 tests; the four support files above hold
none of their own.

The nix derivation runs the same suite as an install check with
`pytestCheckHook` + pytest + pytest-xdist (so a pytest-only collection failure
cannot hide behind a green unittest run), and a failing test fails the nix
build.  The check is enabled only for working-tree sources
(`doCheck = builtins.isPath qlat-src.qlat-utils`): the
`-pypi` variants build from released sdists that carry no `tests/`, where
pytest would exit 5 ("no tests ran") and fail the build.
`./scripts/qlat-utils-tests.sh` runs the suite in the `./scripts` flow.

## Documentation

Per-module pages live in [`docs/qlat-utils/`](../docs/qlat-utils/); the module
docstrings name their page.
