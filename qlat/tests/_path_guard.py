"""
Import guard that makes the ``qlat`` tests import the INSTALLED packages.\n
Why this module exists
----------------------
``qlat/qlat/`` in a source checkout is **not importable**, because the compiled
extension modules and the shared library ``qlat/lib/libqlat.so`` (or
``libqlat.dylib`` on macOS) are produced by meson and only exist in an
installed tree.\n
Every way of running the suite nevertheless puts the *parent* of the package on
``sys.path``:\n
- ``python3 -m pytest`` inserts the CWD (``-m`` puts the current directory
  first), which is ``qlat/`` when you run the suite from the package directory;\n
- ``pytest qlat/tests`` inserts the parent of the test package, which for
  ``qlat/tests/`` is exactly ``qlat/`` -- the directory that holds the ``qlat/``
  package and therefore shadows the installed one;\n
- ``python3 -m unittest discover -s qlat/tests -t qlat`` inserts the top level
  directory, again ``qlat/``.\n
Because ``sys.path`` order decides the import, the checkout shadows the
installed package and every test dies on the missing compiled modules.\n
The fix
-------
:func:`ensure_installed` does three things, all idempotent and all
exception-proof:\n
1. it **purges** guarded modules that a previous attempt imported from a source
   tree, so the reuse of a broken ``qlat`` cannot happen;\n
2. it imports ``qlat``, ``qlat_utils`` and ``qlat_ref`` with the offending
   source roots *temporarily* removed from ``sys.path``, so
   ``sys.modules["qlat"]`` is bound to the installed package;\n
3. it **restores** ``sys.path``.  The restoration is deliberate: the binding
   from step 2 is what makes the guard stick (every later ``import qlat.hmc``
   resolves through ``qlat.__path__``, the installed directory, no matter where
   the shadowing entry sits), while permanently removing entries would break
   ``import tests`` for the runner that put them there.\n
``qlat_ref`` needs the same treatment for a different reason: the reference
package is pure Python, so a checkout's copy *is* importable, and testing it
instead of the installed one is a silent correctness hazard rather than a
crash.  Binding ``qlat_ref`` the same way removes that hazard.\n
An entry that holds ``qlat/lib/libqlat.so`` or ``libqlat.dylib`` is a genuinely
built in-tree
package, not a source tree, so it is left alone: the guard can never be the
reason a real build fails.  When a package is simply unavailable, the guard
records it and lets the parity modules report the missing dependency as an
import error.\n
The guard deliberately lives in ``tests/`` rather than in the package: it is
test infrastructure, never installed (``qlat/meson.build`` installs nothing
from ``tests/``), and it must not change how the library itself imports.
"""

import importlib.util
import os
import sys

### -------------------------------------------------------------------

#: The packages bound to their installed copies by the guard.
GUARDED_PACKAGES = (
    "qlat",
    "qlat_utils",
    "qlat_ref",
)

#: Files whose presence marks a ``qlat`` directory as a built/installed package.
_QLAT_LIB_NAMES = (
    "lib/libqlat.so",
    "lib/libqlat.dylib",
)

#: ``sys.path`` entries removed (temporarily, and recorded here) by the guard.
REMOVED_PATH_ENTRIES = []

### -------------------------------------------------------------------

def resolve_shared_library(lib_dir, name, platform=None):
    """Return the installed shared-library path for ``name``.\n
    Meson builds ``libqlat.so`` on Linux and ``libqlat.dylib`` on macOS.  The
    platform's preferred suffix is checked first, then the other suffix, so
    either artifact is found.  If neither exists, the platform-preferred path
    is returned for callers to report in their diagnostics; callers still need
    to verify existence.
    """
    if platform is None:
        platform = sys.platform
    suffixes = (".dylib", ".so") if platform == "darwin" else (".so", ".dylib")
    candidates = [os.path.join(lib_dir, name + suffix) for suffix in suffixes]
    for candidate in candidates:
        if os.path.isfile(candidate):
            return candidate
    return candidates[0]

### -------------------------------------------------------------------

def _resolve(entry, cwd):
    """Return ``entry`` in the one canonical form the guard compares and stores.\n
    Every ``sys.path`` spelling of the same directory has to collapse to one
    string, otherwise the guard's bookkeeping is spelling-sensitive:\n
    - ``''`` is the CWD, ``'.'`` is the CWD, ``'qlat'`` is the CWD joined with
      ``qlat`` -- all three are resolved against ``cwd`` first;\n
    - :func:`os.path.abspath` then removes ``.``/``..``/trailing slashes, so
      ``'<abs>/qlat/'`` and ``'<abs>/qlat/.'`` become ``'<abs>/qlat'``;\n
    - :func:`os.path.realpath` finally follows symlinks, so a checkout reached
      through a symlink and the same checkout spelled directly are one tree.\n
    Without this normalisation the same source root stripped via ``'.'`` and
    later re-appended as an absolute path was recorded twice, and a symlinked
    spelling was not recognised at all -- so the guard could both accumulate
    stale entries and fail to remove a real one.
    """
    if entry in ("", "."):
        base = cwd
    else:
        base = entry if os.path.isabs(entry) else os.path.join(cwd, entry)
    return os.path.realpath(os.path.abspath(base))

def _absolute(entry, cwd):
    """Backwards-compatible alias of :func:`_resolve`."""
    return _resolve(entry, cwd)

### -------------------------------------------------------------------

def is_unbuilt_source_root(entry, cwd=None):
    """Return whether ``entry`` is an unbuilt ``qlat`` source tree.\n
    An entry qualifies when it contains ``qlat/__init__.py`` but not the
    shared library that an installed (or fully built in-tree) package always
    has.  Such an entry cannot provide a working ``qlat``, so it must not
    shadow the installed package.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        package_dir = os.path.join(_absolute(entry, cwd), "qlat")
        if not os.path.isfile(os.path.join(package_dir, "__init__.py")):
            return False
        for name in _QLAT_LIB_NAMES:
            if os.path.isfile(os.path.join(package_dir, name)):
                return False
        return True
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return False

def is_source_package_root(entry, cwd=None):
    """Return whether ``entry`` is a monorepo *source* root of a guarded package.\n
    Broader than :func:`is_unbuilt_source_root`: it also matches an unbuilt
    ``qlat_utils`` or ``qlat_ref`` tree, whose import succeeds but would test the
    working tree instead of the installed package.\n
    A source root is identified by the monorepo layout -- ``<entry>/<name>/__init__.py``
    *and* a ``meson.build`` in ``<entry>`` -- because the layout alone is not
    enough: an installed ``site-packages`` directory also contains
    ``qlat_ref/__init__.py`` and must never be dropped from ``sys.path``.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        root = _absolute(entry, cwd)
        if is_unbuilt_source_root(entry, cwd):
            return True
        if not os.path.isfile(os.path.join(root, "meson.build")):
            return False
        for name in GUARDED_PACKAGES:
            if os.path.isfile(os.path.join(root, name, "__init__.py")):
                return True
        return False
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return False

### -------------------------------------------------------------------

def source_root_entries(cwd=None):
    """Return the ``sys.path`` entries that are source roots of the packages."""
    try:
        if cwd is None:
            cwd = os.getcwd()
        return [e for e in sys.path if is_source_package_root(e, cwd)]
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return []

### -------------------------------------------------------------------

def strip_source_roots(cwd=None):
    """Remove every guarded source root from ``sys.path``; return what went.\n
    Idempotent in the strong sense: a second sweep records nothing new, and a
    sweep after a runner re-appends *another spelling of the same tree* (the
    absolute realpath after ``''`` was already stripped, say) also records
    nothing new.  That holds because every entry is compared and stored in the
    canonical form produced by :func:`_resolve`, so ``''``, ``'.'``, a relative
    path, an absolute path and a symlinked path to one checkout are one entry.\n
    The surviving entries keep their original relative order.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        keep = []
        seen_removed = {_resolve(e, cwd) for e in REMOVED_PATH_ENTRIES}
        for entry in sys.path:
            if is_source_package_root(entry, cwd):
                resolved = _resolve(entry, cwd)
                if resolved not in seen_removed:
                    seen_removed.add(resolved)
                    REMOVED_PATH_ENTRIES.append(resolved)
            else:
                keep.append(entry)
        sys.path[:] = keep
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        pass
    return list(REMOVED_PATH_ENTRIES)

### -------------------------------------------------------------------

def _import_with_clean_path():
    """Import the guarded packages with the source roots off ``sys.path``.\n
    The path is restored in a ``finally`` block whatever happens, so a failed
    import can never leave the interpreter with a mangled ``sys.path``.
    The sweep is delegated to :func:`strip_source_roots`, which rebuilds
    ``sys.path`` from the survivors and records each removal in the canonical
    form of :func:`_resolve`, so one tree yields one bookkeeping entry however
    it was spelled and the relative order of the survivors is preserved.
    """
    found = {}
    saved = list(sys.path)
    try:
        strip_source_roots()
        for name in GUARDED_PACKAGES:
            module = sys.modules.get(name)
            if module is None:
                try:
                    module = importlib.import_module(name)
                except Exception:  # noqa: BLE001 - a missing package is not fatal
                    module = None
            found[name] = module
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        pass
    finally:
        sys.path[:] = saved
    return found

def _is_from_source_root(module, roots):
    """Return whether ``module`` was imported from one of ``roots``.\n
    The module path is resolved with :func:`os.path.realpath` as well, because
    the file may have been imported through a symlinked spelling of the checkout
    while ``roots`` holds the canonical one; comparing ``abspath`` strings
    alone missed that case and let a stale module survive the purge.
    """
    try:
        filename = getattr(module, "__file__", None)
        if filename is None:
            return False
        real = os.path.realpath(os.path.abspath(filename))
        for root in roots:
            if real == root or real.startswith(root + os.sep):
                return True
        return False
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return False

def purge_stale_modules(cwd=None):
    """Drop guarded modules that a previous attempt imported from a source tree.\n
    A failed ``import qlat`` from the checkout can leave partially initialised
    submodules in ``sys.modules``; they would be reused instead of the installed
    ones.  Only modules that really live under a source root are dropped, so a
    correctly bound installed package is never touched.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        roots = [_resolve(e, cwd) for e in source_root_entries(cwd)]
        if not roots:
            return []
        stale = []
        for name, module in list(sys.modules.items()):
            if name.split(".")[0] not in GUARDED_PACKAGES:
                continue
            if _is_from_source_root(module, roots):
                stale.append(name)
        for name in stale:
            del sys.modules[name]
        return stale
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return []

### -------------------------------------------------------------------

def ensure_installed(cwd=None):
    """Bind the guarded packages to their installed copies; return them.\n
    Idempotent and never raising.  Returns a ``{name: module}`` mapping with
    ``None`` for a package that is genuinely unavailable, so the caller can
    report a useful reason instead of a traceback.
    """
    try:
        purge_stale_modules(cwd)
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        pass
    return _import_with_clean_path()

### -------------------------------------------------------------------

def find_spec_safely(name):
    """Return ``importlib.util.find_spec(name)``, or ``None`` if it raises."""
    try:
        return importlib.util.find_spec(name)
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return None
