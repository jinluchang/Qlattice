"""
Import guard that makes the ``qlat_utils`` tests import the INSTALLED package.\n
Why this module exists
----------------------
``qlat-utils/qlat_utils/`` in a source checkout is **not importable**: it has no
compiled ``qlat_utils/lib/libqlat-utils.so`` (that file is produced by meson and
only exists in an installed tree), so ``import qlat_utils`` from the checkout
fails in ``qlat_utils/c.py`` with ``assert os.path.isfile(lib_path)``.\n
Every way of running the suite puts the package root on ``sys.path``:\n
- ``python3 -m pytest`` inserts the *rootdir*/CWD (``-m`` puts the CWD first);
- ``pytest qlat-utils/tests`` inserts the parent of the test package, which for
  ``qlat-utils/tests/`` is exactly ``qlat-utils/``;
- ``python3 -m unittest discover -s qlat-utils/tests -t qlat-utils`` inserts the
  top level directory, again ``qlat-utils/``.\n
Because ``sys.path`` order decides the import, the checkout would shadow the
installed package and every test would die on that assertion.  The fix has two
independent halves, both applied here:\n
1. :func:`ensure_clean_sys_path` removes the ``sys.path`` entries that are an
   *unbuilt* ``qlat_utils`` source tree (a directory holding
   ``qlat_utils/__init__.py`` but no ``qlat_utils/lib/libqlat-utils.so``).  An
   entry that does hold the shared library is a genuinely importable in-tree
   build and is left alone, so the guard never breaks a real build.
2. :func:`ensure_installed_package` imports ``qlat_utils`` *while* the path is
   clean, so ``sys.modules["qlat_utils"]`` is bound to the installed package.
   That is what survives the second half of the hazard: pytest re-inserts the
   package root before importing **every** test module, so a purely
   path-stripping fix would be undone.  Once the parent package is imported,
   ``import qlat_utils.data`` resolves through ``qlat_utils.__path__`` (the
   installed directory) and the re-inserted entry is irrelevant.\n
Both functions are idempotent, never raise, and do nothing when the package is
genuinely importable from the source tree (the order is always fix-then-import,
so the guard can never be the reason a legitimate in-tree build fails).
"""

import os
import sys

### -------------------------------------------------------------------

#: Resolved paths of the unbuilt source trees removed from ``sys.path``.
#: Entries are stored in their canonical form (:func:`_resolve`), so the same
#: logical tree is recorded exactly once no matter whether a runner put it on
#: the path as ``''``, ``'.'``, a relative path or an absolute one.
REMOVED_PATH_ENTRIES = []

_LIB_NAMES = (
    "libqlat-utils.so",
    "libqlat-utils.dylib",
)

### -------------------------------------------------------------------

def _resolve(entry, cwd):
    """Return the canonical form of a ``sys.path`` entry.\n
    This is the single place that decides what two path entries mean, so that
    the rest of the module can compare them safely.\n
    ``''`` and ``'.'`` both mean "the current directory" to the import system,
    so they resolve to ``cwd``.  Every form is then made absolute, normalised
    (``a/../b`` -> ``b``) and finally passed through :func:`os.path.realpath`,
    which follows symlinks: a checkout reached through a symlink and the same
    checkout spelled directly must be recognised as one tree.  Without the
    realpath step the guard would strip the tree once per spelling, and its
    bookkeeping would accumulate duplicates instead of staying idempotent.
    """
    if entry in ("", "."):
        base = cwd
    else:
        base = entry if os.path.isabs(entry) else os.path.join(cwd, entry)
    return os.path.realpath(os.path.abspath(base))

def _absolute(entry, cwd):
    """Backwards-compatible alias of :func:`_resolve`."""
    return _resolve(entry, cwd)

def is_unbuilt_source_root(entry, cwd=None):
    """Return whether ``entry`` is an unbuilt ``qlat_utils`` source tree.\n
    An entry qualifies when it contains ``qlat_utils/__init__.py`` but not the
    compiled shared library that an installed (or fully built in-tree) package
    always has.  Such an entry cannot provide a working ``qlat_utils``, only a
    ``ModuleNotFoundError``-shaped assertion failure, so it must not shadow the
    installed package.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        package_dir = os.path.join(_resolve(entry, cwd), "qlat_utils")
        if not os.path.isfile(os.path.join(package_dir, "__init__.py")):
            return False
        for name in _LIB_NAMES:
            if os.path.isfile(os.path.join(package_dir, "lib", name)):
                return False
        return True
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return False

### -------------------------------------------------------------------

def ensure_clean_sys_path(cwd=None):
    """Strip the unbuilt source trees from ``sys.path`` and return what went.\n
    Idempotent in the strong sense: applying it twice records nothing new, and
    applying it again after a runner appended *another spelling of the same
    tree* (for example the absolute realpath after ``''`` was already stripped)
    also records nothing new.  That holds because every entry is compared and
    stored in the canonical form produced by :func:`_resolve`, so ``''``,
    ``'.'``, a relative path, an absolute path and a symlinked path to one
    checkout are all the same entry.\n
    The surviving entries keep their original relative order.  ``cwd`` defaults
    to the current directory and is used to resolve the relative and ``''``
    entries that ``python3 -m`` / ``-c`` put on the path.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        keep = []
        seen_removed = {_resolve(entry, cwd) for entry in REMOVED_PATH_ENTRIES}
        for entry in sys.path:
            if is_unbuilt_source_root(entry, cwd):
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

def purge_stale_modules(cwd=None):
    """Drop ``qlat_utils`` modules imported from an unbuilt source tree.\n
    A previous, failed ``import qlat_utils`` can leave submodules behind in
    ``sys.modules``; they would be reused instead of the installed ones.  Called
    before the real import so the bound package is always the installed one.
    """
    try:
        if cwd is None:
            cwd = os.getcwd()
        roots = [_resolve(entry, cwd) for entry in REMOVED_PATH_ENTRIES]
        stale = []
        for name, module in list(sys.modules.items()):
            if name != "qlat_utils" and not name.startswith("qlat_utils."):
                continue
            filename = getattr(module, "__file__", None)
            if filename is None:
                continue
            real = os.path.realpath(os.path.abspath(filename))
            for root in roots:
                if real == root or real.startswith(root + os.sep):
                    stale.append(name)
                    break
        for name in stale:
            del sys.modules[name]
        return stale
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return []

### -------------------------------------------------------------------

def ensure_installed_package(cwd=None):
    """Import and return the *installed* :mod:`qlat_utils`, or ``None``.\n
    Never raises: if the import fails the caller is left to report a useful
    error, and a checkout where the package genuinely builds in place is
    imported as-is (it is not treated as a failure).
    """
    try:
        module = sys.modules.get("qlat_utils")
        if module is not None and not _is_from_unbuilt_source(module, cwd):
            return module
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        pass
    try:
        purge_stale_modules(cwd)
        ensure_clean_sys_path(cwd)
        import qlat_utils
        #
        return qlat_utils
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return None

def _is_from_unbuilt_source(module, cwd=None):
    """Return whether an already-imported module came from an unbuilt tree."""
    try:
        if cwd is None:
            cwd = os.getcwd()
        filename = getattr(module, "__file__", None)
        if filename is None:
            return False
        package_dir = os.path.dirname(os.path.abspath(filename))
        for name in _LIB_NAMES:
            if os.path.isfile(os.path.join(package_dir, "lib", name)):
                return False
        return True
    except Exception:  # noqa: BLE001 - a guard must never fail the suite
        return False

### -------------------------------------------------------------------

def sanitize():
    """Run the whole guard (path strip, purge, import) and return the module."""
    ensure_clean_sys_path()
    return ensure_installed_package()
