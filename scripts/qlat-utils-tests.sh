#!/usr/bin/env bash

# Manual helper (the same role scripts/qlat-ref-test.sh plays): run the
# `qlat-utils` test suite.  No build.*.sh or CI step calls this by default --
# the nix derivation runs the same suite as an install check, and CI builds it.
#
# `-e -o pipefail` so a failing test makes this script exit non-zero instead of
# being masked by the trailing `| tee`.
set -e -o pipefail

name=qlat-utils-tests

source qcore/set-prefix.sh $name

{ time {
    echo "!!!! build $name !!!!"
    source qcore/conf.sh ..

    # `python3 -m pytest` is the canonical runner: `[tool.pytest.ini_options]`
    # in qlat-utils/pyproject.toml supplies `testpaths` plus the pytest-xdist
    # settings (`-n 0 --maxprocesses=4 --dist loadfile`, serial by default),
    # so no flags are needed here.  Pass `-n auto` to opt in to parallel
    # workers (at most 4, one file per worker).
    #
    # This needs pytest + pytest-xdist in the configured prefix: install them
    # with `pip3 install pytest pytest-xdist`, or as the package's test extra
    # with `pip3 install -e '.[test]'`.  Without pytest-xdist the run aborts
    # with "Missing required plugins: pytest-xdist" (the `required_plugins`
    # entry is deliberate: it turns a bare "-n unconsumed argument" error into
    # an actionable message).  On such a host, pass
    # `-o addopts= -o required_plugins= -p no:cacheprovider` to run sequentially.
    #
    # `--dist loadfile` keeps one test file per worker; the suite drives the
    # process-global cache tree and runs the `tests/_path_guard.py` import guard
    # once per interpreter, so a file's tests must not be split across workers.
    #
    # `python3 -m unittest discover -s tests -t . -v` (run from the qlat-utils
    # directory) remains the equivalent sequential fallback and needs no
    # pytest install at all.
    cd "$wd"/qlat-utils
    time-run python3 -m pytest

    echo "!!!! $name build !!!!"
    rm -rf "$temp_dir" || true
} } 2>&1 | tee $prefix/log.$name.txt
