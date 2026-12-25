qlat-ref
========

Pure-NumPy reference implementations used to cross-check the C++/Cython code
in `qlat`.  It is a regular packaged Python package (pure Python, only `numpy`
is required, built with `meson-python` like the other packages) and is
imported as `qlat_ref`.  It is published on PyPI as the `qlat-ref`
distribution, so `pip install qlat-ref` installs it (there is nothing to
compile).

It is installed like the other packages: with nix it is the `qlat_ref`
attribute of `nixpkgs/q-pkgs.nix` and part of the `qlat-jhub-env` /
`qlat-tests` package sets, so it is present in the environment created by
`./nixpkgs/install-py-local-kernel-with-nix.py`; in the `./scripts` flow use
`./scripts/qlat-ref.sh`.

Its tests are a standard-library `unittest` suite in `qlat-ref/tests/` (not
log-comparison examples): **444 qlat-free tests in 17 test modules**, needing
only `numpy`.  All 444 run by default (**0 skipped, 0 xfailed; 423 subtests**);
the 18 former slow multi-trajectory tests run with reduced trajectory counts,
and the packaging tests fail hard if `meson.build` is missing rather than
skipping.  They run fastest under pytest + pytest-xdist, which ship in the Nix
environments (`qlat-py-pkgs`, hence the default `qlat-env` and
`result-py-local`/`qlat-jhub-env`) and remain a *test* extra for pip installs
(`pip install -e '.[test]'`), never a runtime dependency, so the runtime
requirement stays `numpy` alone::

    cd qlat-ref
    python3 -m pytest            # -n auto --maxprocesses=8 --dist loadfile
    python3 -m pytest -n 0       # sequential, one interpreter

`--dist loadfile` keeps every test file on a single worker — the file-per-worker
setting the other packages use — so a module's tests share one interpreter and
the failures stay grouped by file.

In the final memory-policy build-7 direct suite the default xdist run reports
**444 passed, 423 subtests** (40.76 s default, 41.15 s cudasupport); the
earlier fresh task-130 default Nix environment reported **41.74 s**.  Serial
mode (`pytest -n 0` or `unittest discover`) remains supported.

The cross-checks against a live `qlat` no longer live here: they are in
`qlat/tests/test_ref_parity.py` (numerical parity) and
`qlat/tests/test_ref_interface_parity.py` (names, signatures and type members),
and they depend on `qlat_ref` as an unconditional check-time dependency (a
missing `qlat_ref` fails collection instead of skipping).  `qlat-ref`'s own
suite therefore needs no `qlat` at all.

Without the test extra the identical suite runs on the standard library::

    cd qlat-ref
    python3 -m unittest discover -s tests -t . -v

or, from the repository root::

    python3 -m unittest discover -s qlat-ref/tests -t qlat-ref -v

The nix derivation runs the same suite as an install check with
`pytestCheckHook` + pytest-xdist, so a failing test fails the nix build.

.. toctree::
   :maxdepth: 1

   qlat-ref/qlat_ref_overview.md
   qlat-ref/qlat_types.md
   qlat-ref/qlat_gauge.md
   qlat-ref/qlat_observables.md
   qlat-ref/qlat_smear.md
   qlat-ref/qlat_wilson_flow.md
   qlat-ref/qlat_rng.md
   qlat-ref/qlat_hmc.md
   qlat-ref/qlat_cgfhmc.md
