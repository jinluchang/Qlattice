"""
Standard-library ``unittest`` suite of :mod:`qlat`.
=======================================================================\n
The suite lives *inside* the package source tree (``qlat/tests/``) but it is
**not** part of the installed wheel: ``qlat/meson.build`` installs only the
``qlat/`` package sources and never ``tests/``, so an installed ``qlat`` carries
no test code.  The suite therefore runs against the *installed* package (this is
what the nix install check does), and ``tests/_path_guard.py`` is what makes an
unpacked source root import it correctly.  Keeping the suite next to the code it
tests is what lets it read the checkout's ``meson.build`` and
``pyproject.toml``.\n
What is tested here
-------------------
Two kinds of tests live in this directory:\n
1. **qlat's own behaviour** -- the MPI and geometry invariants of
   ``tests/test_mpi.py``.  These need nothing but ``qlat`` itself and run at any
   rank count.\n
2. **Parity against the pure-NumPy reference** -- ``tests/test_ref_parity.py``
   (values) and ``tests/test_ref_interface_parity.py`` (names and signatures)
   cross-check this package against :mod:`qlat_ref`, which is a *check-time*
   dependency only: ``pip install qlat`` never pulls it in.  The parity modules
   import it unconditionally, so a missing reference package fails collection
   instead of producing skips.\n
3. **The import guard itself** -- ``tests/test_path_guard.py`` pins the
   invariant that makes the other two possible: the tests import the *installed*
   ``qlat``, not an unbuilt checkout that happens to be on ``sys.path``.  That
   guard rewrites ``sys.path``, so its normalisation and idempotency are tested
   rather than assumed (one directory spelled ``''``, ``'.'``, relative,
   absolute, symlinked or with a trailing slash must count as one tree).\n
The split is deliberate.  ``qlat-ref`` is the package that must stay importable
with nothing but ``numpy``, so its own suite is strictly qlat-free; every test
that imports ``qlat`` lives here, on the side of the dependency edge.\n
Import contract
---------------
The package marker is required: ``python3 -m unittest discover -s tests -t .``
fails with ``ImportError: Start directory is not importable`` without it.  The
test modules import the shared helpers as ``from tests.helpers import ...``,
which works both from ``qlat/`` (``-t .``) and from the repository root
(``-s qlat/tests -t qlat``).\n
IMPORTANT: the source tree is not importable
--------------------------------------------
A checkout has no generated ``qlat/c.py`` and no compiled extensions, so
``import qlat`` from ``qlat/`` fails with
``ModuleNotFoundError: No module named 'qlat.c'``.  Every runner nevertheless
puts ``qlat/`` on ``sys.path``, which would shadow the installed package.
``tests/_path_guard.py`` fixes that, and this ``__init__`` runs it *before* any
test module imports ``qlat``; ``conftest.py`` does the same for pytest, whose
own ``sys.path`` insertion would otherwise undo it.  See
``tests/_path_guard.py`` for the mechanism.\n
Running the suite
-----------------
From ``qlat/`` (the package directory)::\n
    python3 -m pytest
    python3 -m unittest discover -s tests -t . -v\n
From the repository root::\n
    python3 -m pytest qlat/tests
    python3 -m unittest discover -s qlat/tests -t qlat -v\n
``pytest`` is configured by ``qlat/pyproject.toml``; on a host where
``pytest-xdist`` is not installed, pass the override flags::\n
    python3 -m pytest -o addopts= -o required_plugins= -p no:cacheprovider -q\n
Multi-rank runs
---------------
The default suite runs single rank in-process: ``tests/test_ref_parity.py``
owns the one ``q.begin_with_mpi()`` call of the process, and per-rank behaviour
is pinned by ``tests/test_mpi.py``.  To exercise more than one rank, run the
whole suite under ``mpiexec`` with one interpreter per rank (never combine a
multi-node run with ``pytest-xdist``; ``--dist loadfile`` parallelises *files
within one rank*, it can never parallelise the ranks)::\n
    mpiexec -n 2 --oversubscribe --bind-to none python3 -m pytest qlat/tests\n
"""

from . import _path_guard

# ``unittest discover`` imports this package first, so the guard is already
# active by the time a ``test_*.py`` module does ``import qlat``.  The pytest
# hook in ``conftest.py`` re-runs it after pytest's own path manipulation.
_INSTALLED_PACKAGES = _path_guard.ensure_installed()

_removed_path_entries = list(_path_guard.REMOVED_PATH_ENTRIES)
