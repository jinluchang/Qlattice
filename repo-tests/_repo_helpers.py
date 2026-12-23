"""Shared helpers for repository-level integration tests in ``repo-tests/``.\n
Unlike the tests in ``qlat/tests/``, these tests deliberately inspect the
whole monorepo checkout and require every sibling package to be present and
installed.  They must never skip when a source tree or package is missing.
"""

import os
from pathlib import Path

_REQUIRED_PATHS = (
    ("qlat", "qlat"),
    ("qlat-utils", "qlat_utils"),
    ("qlat-ref", "qlat_ref"),
    ("qlat-grid", "qlat_grid"),
    ("qlat-cps", "qlat_cps"),
    ("repo-tests",),
    ("examples-py",),
    ("examples-cpp",),
    ("docs",),
    ("qlat", "tests"),
    ("qlat-utils", "tests"),
    ("qlat-ref", "tests"),
    ("qlat", "tests", "fixtures", "field-io", "manifest.json"),
    ("qlat-utils", "tests", "data", "lat_fixtures", "manifest.json"),
)

def _is_repo_root(root):
    return all((root.joinpath(*parts)).exists() for parts in _REQUIRED_PATHS)

def find_repo_root():
    """Return the full checkout root, honoring ``QLAT_REPO_ROOT`` first."""
    candidates = []
    env_root = os.environ.get("QLAT_REPO_ROOT")
    if env_root:
        candidates.append(Path(env_root).expanduser().resolve())
    here = Path(__file__).resolve()
    candidates.extend([here.parent, *here.parents])
    seen = set()
    for candidate in candidates:
        candidate = candidate.resolve()
        if candidate in seen:
            continue
        seen.add(candidate)
        if _is_repo_root(candidate):
            return candidate
    raise RuntimeError(
        "repo-tests require the full Qlattice checkout (qlat, qlat-utils, "
        "qlat-ref, qlat-grid, qlat-cps, examples-py and qlat/tests/fixtures). "
        "Run from the checkout root or set QLAT_REPO_ROOT to it."
    )

REPO_ROOT = find_repo_root()
