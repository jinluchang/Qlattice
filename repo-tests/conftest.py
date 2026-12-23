"""Path guard for the repository-level tests.\n
These tests read the full checkout as data, but the Python modules they test
must always be the installed packages; an unbuilt source tree (for example
``<repo>/qlat/qlat`` when cwd is ``<repo>/qlat``) must never shadow the
installed ``qlat`` package.  This conftest runs before test collection and
removes the source-tree entries from ``sys.path`` and verifies that the
installed packages resolve outside the checkout.
"""

import importlib.util
import os
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from _repo_helpers import REPO_ROOT

os.environ.setdefault("QLAT_REPO_ROOT", str(REPO_ROOT))

_SOURCE_ROOTS = {
    str(REPO_ROOT),
    str(REPO_ROOT / "qlat"),
    str(REPO_ROOT / "qlat-utils"),
    str(REPO_ROOT / "qlat-ref"),
    str(REPO_ROOT / "qlat-grid"),
    str(REPO_ROOT / "qlat-cps"),
}

def _normalize(path):
    if path == "":
        return str(Path.cwd().resolve())
    try:
        return str(Path(path).resolve())
    except OSError:
        return path

sys.path[:] = [entry for entry in sys.path if _normalize(entry) not in _SOURCE_ROOTS]

for _name in ("qlat", "qlat_utils", "qlat_ref", "qlat_cps", "qlat_grid"):
    _spec = importlib.util.find_spec(_name)
    if _spec is None or _spec.origin is None:
        raise RuntimeError(
            f"repo-tests require {_name} to be installed in the test environment"
        )
    _origin = Path(_spec.origin).resolve()
    if _origin == REPO_ROOT or REPO_ROOT in _origin.parents:
        raise RuntimeError(
            f"repo-tests resolved {_name} from the unbuilt source tree at "
            f"{_origin}; run with the installed packages on sys.path"
        )

# Bind the installed modules that tests import before pytest collects them.
import qlat_ref  # noqa: F401
import qlat_utils  # noqa: F401

import qlat  # noqa: F401
