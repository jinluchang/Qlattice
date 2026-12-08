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

The tests are a standard-library `unittest` suite in `tests/` (12 modules, **588
tests**).  They are part of the source tree and of the sdist but are **not**
installed with the package, so the suite always runs against the *installed*
`qlat_utils`.  Two runners run the same tests; only the speed differs.

Of those 588, two are skipped unless `QLAT_UTILS_SLOW=1` (a multi-chunk
`LatData` encoding round trip and a 16384-resample randomized-jackknife
convergence stress test), one more is skipped when the optional `xarray` is
absent, and two are `@unittest.expectedFailure` markers that document live
defects — they *pass* the run as `xfailed` and are not failures:

| Marker | Documents |
|---|---|
| `tests/test_data.py` | `ShowKwargs.__exit__` restores the saved values only after asserting the exception args are `None`, so an exception inside the block is masked by an `AssertionError` and the override leaks (`qlat_utils/data.py`) |
| `tests/test_jackknife.py` | `g_jk_sample_size` raises `NameError: name 'kwargs' is not defined` (`qlat_utils/jackknife_utils.py`) |

Both tests assert the *contract*, not the defect, so each flips to "unexpected
success" the moment the bug is fixed — the decorator is then the signal to
delete it.

**pytest (parallel, the fast runner).**  The runner settings live in
`[tool.pytest.ini_options]` of `pyproject.toml`, so the plain command needs no
flags:

```bash
cd qlat-utils
python3 -m pytest                      # -n auto --maxprocesses=4 --dist loadfile
python3 -m pytest -n 0                 # sequential, in one interpreter
python3 -m pytest -n 8                 # explicit worker count
```

pytest and pytest-xdist are a **test extra**, never a runtime dependency:

```bash
pip install -e '.[test]'               # or: pip install pytest pytest-xdist
```

A runtime install (`pip install .`) still pulls in `numpy`, `psutil` and
`cython` only.

`xarray` is **optional and never a dependency** — not a runtime one and not
part of the `[test]` extra either.  Only `LatData.to_xarray()` needs it, and it
imports it lazily inside the method; the single test that exercises it skips
with a one-line reason when `xarray` is missing.  The suite therefore passes in
a nix install check (or any bare `pip install`), which has no `xarray` by
design.

- `--dist loadfile` sends every test **file** to exactly one worker.  This is a
  correctness rule: the suite drives the process-global cache tree
  (`qu.cache`, `clear_all_caches`) and runs the `tests/_path_guard.py` import
  guard once per interpreter, so a file's tests must share one interpreter.  Do
  not switch to `--dist load` or `loadscope` without re-checking those hooks.
- `--maxprocesses=4` caps the worker count; the suite is small (~1.3 s of test
  time), so more workers only add startup cost.
- Without pytest-xdist the default invocation stops with `Missing required
  plugins: pytest-xdist`.  Pass the overrides to run anyway:
  `python3 -m pytest -o addopts= -o required_plugins= -p no:cacheprovider`.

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
| `pytest` | **584 passed + 2 xfailed + 2 skipped** |
| `pytest`, no `xarray` (sandbox / nix install check) | **583 passed + 2 xfailed + 3 skipped** |
| `unittest discover` | **588 run, OK (skipped=2, expected failures=2)** |
| `unittest discover`, no `xarray` | **OK (skipped=3, expected failures=2)** |
| `python3 -O` | **OK (skipped=9, expected failures=1)** |
| `python3 -O`, no `xarray` | **OK (skipped=10, expected failures=1)** |

The one difference in the no-`xarray` runs is the extra `to_xarray` skip —
nothing fails.  `QLAT_UTILS_SLOW=1` runs the two slow tests: **588 run, OK
(expected failures=2)**.  Under `-O`, `qlat_utils` validates several arguments
with a bare `assert`, which `-O` strips, so the input-validation tests skip
themselves rather than fail.

**Timings** (wall clock including interpreter startup, median of repeated runs
on this host):

| Invocation | Wall time |
|---|---|
| `pytest` sequential (overrides, since xdist is absent here) | **~2.4 s** |
| `unittest discover` | **~1.1 s** |

pytest reports ~1.3 s of test time and unittest ~0.6 s; the rest is
import/collection overhead, which dominates at this suite size — parallel
workers would not pay for themselves here, but the same configuration is what
the qlat-ref suite uses and the nix check runs it.

| File | Tests | Contents |
|---|---|---|
| `tests/__init__.py` | — | package marker, applies the import guard before any test imports `qlat_utils` |
| `tests/helpers.py` | — | shared deterministic helpers (`QlatUtilsTestCase`, array/field factories, the `SLOW` and `xarray` gates) |
| `tests/conftest.py` | — | re-applies the import guard for pytest, which re-inserts the package root itself |
| `tests/_path_guard.py` | — | strips unbuilt source trees from `sys.path` and binds the installed package; entries are compared in canonical (realpath) form, the sweep is idempotent per interpreter, and the module purge is symlink-aware |
| `tests/test_cache.py` | 38 | `LRUCache`, the `cache_call` decorator and the `cache` tree |
| `tests/test_coordinate.py` | 62 | `Coordinate`, `CoordinateD` and the free integer-coordinate helpers |
| `tests/test_data.py` | 68 | the pure-Python analysis helpers (one `expectedFailure`: `ShowKwargs.__exit__` ordering) |
| `tests/test_import.py` | 23 | import smoke tests: the public surface resolves and comes from an installable tree |
| `tests/test_jackknife.py` | 55 | the jackknife API (`g_mk_jk` / `g_jk_avg_err` / ...; one `expectedFailure`: `g_jk_sample_size`) |
| `tests/test_json.py` | 38 | the tagged-object JSON codec |
| `tests/test_lat_data.py` | 50 | `LatData` and its typed variants (includes the opt-in `QLAT_UTILS_SLOW` chunk test and the `xarray` skip) |
| `tests/test_mat.py` | 57 | the matrix types and kernels of the compiled `mat` extension |
| `tests/test_packaging.py` | 16 | every installed module is listed in `meson.build`, and `tests/` is not installed |
| `tests/test_qar.py` | 44 | the QAR chunked file format and the file/directory helpers |
| `tests/test_rng.py` | 64 | `RngState` against the C++ vectors, the split tree, data signatures |
| `tests/test_utils.py` | 73 | general utilities, `utils_io` and the pure parts of `timer` |

The 12 enumerable modules hold 588 tests; the four support files above hold
none of their own.

The two slow tests are gated behind `QLAT_UTILS_SLOW=1`.

The nix derivation runs the same suite as an install check with
`pytestCheckHook` + pytest + pytest-xdist (so a pytest-only collection failure
cannot hide behind a green unittest run), and a failing test fails the nix
build.  That environment has no `xarray`, so the run is the "no `xarray`" row
above — one extra skip, nothing fails.  The check is enabled only for
working-tree sources (`doCheck = builtins.isPath qlat-src.qlat-utils`): the
`-pypi` variants build from released sdists that carry no `tests/`, where
pytest would exit 5 ("no tests ran") and fail the build.
`./scripts/qlat-utils-tests.sh` runs the suite in the `./scripts` flow.

## Documentation

Per-module pages live in [`docs/qlat-utils/`](../docs/qlat-utils/); the module
docstrings name their page.
