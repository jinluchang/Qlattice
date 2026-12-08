"""
Standard-library ``unittest`` suite of :mod:`qlat_utils`.
=======================================================================\n
The suite lives *inside* the package source tree (``qlat-utils/tests/``) but it
is **not** part of the installed wheel: ``qlat-utils/qlat_utils/meson.build``
installs only ``py_files``/``init_files``/``pxd_files`` from ``qlat_utils/``, and
``tests/test_packaging.py`` pins that.  Keeping the suite next to the code it
tests is what makes ``test_packaging.py`` able to read ``meson.build``.\n
Import contract
---------------
The package marker is required: ``python3 -m unittest discover -s tests -t .``
fails with ``ImportError: Start directory is not importable`` without it.  The
test modules import the shared helpers as ``from tests.helpers import ...``,
which works both from this directory (``-t .``) and from the repository root
(``-s qlat-utils/tests -t qlat-utils``).\n
Running the suite
-----------------
From ``qlat-utils/`` (the package directory)::\n
    python3 -m pytest
    python3 -m unittest discover -s tests -t . -v\n
From the repository root::\n
    python3 -m pytest qlat-utils/tests
    python3 -m unittest discover -s qlat-utils/tests -t qlat-utils -v\n
``pytest`` is configured by ``qlat-utils/pyproject.toml``; on a host where
``pytest-xdist`` is not installed, pass the override flags::\n
    python3 -m pytest -o addopts= -o required_plugins= -p no:cacheprovider -q\n
IMPORTANT: the source tree is not importable
--------------------------------------------
A checkout has no compiled ``qlat_utils/lib/libqlat-utils.so``, so
``import qlat_utils`` from ``qlat-utils/`` asserts in ``qlat_utils/c.py``.  Every
runner nevertheless puts the package root on ``sys.path``, which would shadow the
installed package.  ``tests/_path_guard.py`` fixes that, and this ``__init__``
runs it *before* any test module imports ``qlat_utils``; ``conftest.py`` does the
same for pytest, whose own ``sys.path`` insertion would otherwise undo it.
See ``tests/_path_guard.py`` for the mechanism and
``tests/test_import.py`` for the tests that pin it.
"""

from . import _path_guard

# ``unittest discover`` imports this package first, so the guard is already
# active by the time a ``test_*.py`` module does ``import qlat_utils``.
_removed_path_entries = _path_guard.ensure_clean_sys_path()

_installed_package = _path_guard.ensure_installed_package()
