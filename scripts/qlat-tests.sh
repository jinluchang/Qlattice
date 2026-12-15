#!/usr/bin/env bash

# Manual helper (the same role scripts/qlat-test.sh and scripts/qlat-ref-test.sh
# play): run the `qlat` unit-test suite in `qlat/tests/`.  No build.*.sh or CI
# step calls this by default.
#
# `-e -o pipefail` so a failing test makes this script exit non-zero instead of
# being masked by the trailing `| tee`.
set -e -o pipefail

name=qlat-tests

source qcore/set-prefix.sh $name

{ time {
    echo "!!!! build $name !!!!"
    source qcore/conf.sh ..

    # `python3 -m pytest` is the canonical runner: `[tool.pytest.ini_options]`
    # in qlat/pyproject.toml supplies `testpaths = [ 'tests' ]` plus the
    # pytest-xdist defaults (`-n auto --maxprocesses=4 --dist loadfile`), so no
    # flags are needed here.
    #
    # `--dist loadfile` keeps one test file per worker, which is a correctness
    # requirement: `tests/test_ref_parity.py` owns process-global MPI state (it
    # calls `q.begin_with_mpi([[1,1,1,1]])` once per module in `setUpModule`,
    # guarded by `q.is_initialized()`, and has no `q.end_with_mpi()` in
    # `tearDownModule` because begin -> end -> begin aborts), and the qlat
    # geometry it initialises is a process-wide singleton, so all tests of a
    # file must share one interpreter.
    #
    # Use `-n 0` to run everything sequentially in a single interpreter, which
    # is also what a multi-node run needs: xdist parallelises *files within one
    # MPI rank*, never the ranks themselves.  A multi-node run spawns one
    # pytest per rank, so each rank must be told not to fork workers:
    #
    #   mpiexec -n 2 --oversubscribe --bind-to none \
    #       python3 -m pytest -n 0 tests/test_mpi.py
    #
    # (`-n 0` needs pytest-xdist installed, as the `.[test]` extra does.  With
    # a plain pytest, drop it and override the pyproject defaults instead:
    # `python3 -m pytest tests/test_mpi.py -o addopts= -o required_plugins=`
    # `-p no:cacheprovider`.)
    #
    # `tests/test_mpi.py` is valid at one rank too -- its tests branch on
    # `q.get_num_node()` instead of skipping, so all 25 run at both one and
    # two ranks.
    #
    # `python3 -m unittest discover -s tests -t . -v` (run from the qlat
    # directory) remains the equivalent sequential fallback and needs no pytest
    # install at all; from the repository root it is
    # `python3 -m unittest discover -s qlat/tests -t qlat -v`.
    #
    # pytest and pytest-xdist are a test-only extra, never a runtime
    # dependency: `pip install '.[test]'` (or `pip install pytest
    # pytest-xdist`).  `qlat-ref` is installed by that extra too -- the parity
    # tests cross-check `qlat` against the pure-NumPy `qlat_ref`.
    cd "$wd"/qlat
    time-run python3 -m pytest

    echo "!!!! $name build !!!!"
    rm -rf "$temp_dir" || true
} } 2>&1 | tee $prefix/log.$name.txt
