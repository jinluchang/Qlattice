"""
pytest entry hook: apply the import guard before the test modules load.\n
``unittest discover`` imports ``tests/__init__.py`` first, which is enough for
that runner.  pytest does not: it imports ``conftest.py`` and then inserts the
test package's parent directory (``qlat/``) at the front of ``sys.path`` before
importing each ``tests/test_*.py`` module.  That insertion re-creates the
shadowing that ``tests/__init__.py`` just removed, so the guard has to run again
from the hooks that pytest calls after its own path manipulation.\n
``tests/`` is deliberately not treated as an importable package here: the guard
module is loaded by path with ``importlib`` so this file does not depend on the
``tests`` package already being importable under any particular name, and so it
works in all of ``cd qlat && python3 -m pytest``, ``python3 -m pytest
qlat/tests``, ``mpiexec -n 2 ... python3 -m pytest qlat/tests`` and the nix
install check.\n
The hook only touches ``sys.modules`` (by importing the installed packages while
the shadowing entries are off ``sys.path``); it never fails collection.
"""

import importlib.util
import os

_HERE = os.path.dirname(os.path.abspath(__file__))

### -------------------------------------------------------------------

def _load_guard():
    """Load ``tests/_path_guard.py`` as a standalone module."""
    path = os.path.join(_HERE, "_path_guard.py")
    spec = importlib.util.spec_from_file_location("qlat_tests_path_guard", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

_guard = _load_guard()

### -------------------------------------------------------------------

_installed_packages = _guard.ensure_installed()

def pytest_configure(config):
    """Re-apply the guard as early as pytest calls a plugin/conftest hook."""
    _guard.ensure_installed()

def pytest_collectstart(collector):
    """Re-apply the guard before each collector imports a test module.\n
    pytest prepends the package root to ``sys.path`` for every module it
    imports, so the installed binding has to survive a *sequence* of those
    insertions, not just the first one.
    """
    _guard.ensure_installed()
