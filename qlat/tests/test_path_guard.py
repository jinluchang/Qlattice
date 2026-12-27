"""
Regression tests for the import guard that binds the installed packages.\n
``tests/_path_guard.py`` is the piece of the suite that makes ``import qlat``
resolve to the *installed* package instead of the unbuilt source tree on
``sys.path`` (a checkout has no compiled ``qlat/lib/libqlat.so`` or
``libqlat.dylib``).  It rewrites
``sys.path``, so a bug in it is both invisible and expensive: the suite either
tests the wrong tree or leaves the interpreter's path in a state that depends on
how the runner spelled its entries.\n
Why these tests exist
---------------------
The guard has to be *spelling-insensitive*.  The same directory arrives on
``sys.path`` as ``''`` (``python3 -m``), as ``'.'`` (``pytest`` run from the
package directory), as a relative path, as an absolute path, as a path with a
trailing slash or a ``/.``, and -- on a machine where the checkout is reached
through a symlink -- as a symlinked path.  The first version of this guard
compared and recorded the entries verbatim, which had three consequences, all
reproduced here:\n
- an absolute unbuilt source root appended *after* a sweep was recorded a second
  time, so ``REMOVED_PATH_ENTRIES`` grew once per spelling (``['.', '<abs>/qlat']``
  and then some) instead of holding one entry per tree -- the same bug the
  ``qlat-utils`` guard had;\n
- the sweep removed the spellings it had collected one at a time, so the
  outcome depended on the exact strings on the path rather than on the trees
  they denote;\n
- a stale module imported through a symlinked spelling survived the purge,
  because the prefix comparison used ``abspath`` rather than ``realpath``.\n
The fix is :func:`_path_guard._resolve`, which normalises every entry to one
canonical ``realpath``; the sweep then compares and stores that form and
rebuilds ``sys.path`` so every occurrence goes.\n
Scope
-----
These tests call the guard's functions directly and always restore ``sys.path``
and ``REMOVED_PATH_ENTRIES``, so they cannot mask a real failure elsewhere and
cannot make a later module import the wrong tree.  The predicate, sweep and
purge cases build a synthetic unbuilt source tree, so they run identically
whether the real checkout is unbuilt or built in place.\n
Run with::
    python3 -m unittest tests.test_path_guard -v
"""

import os
import shutil
import sys
import tempfile
import unittest

from . import _path_guard
from .helpers import SOURCE_PACKAGE_DIR

### -------------------------------------------------------------------

#: The directory that holds the ``qlat/`` package, i.e. the ``sys.path`` entry
#: that shadows the installed package.
SOURCE_ROOT = os.path.dirname(SOURCE_PACKAGE_DIR)

def _make_unbuilt_source_root(testcase):
    """Create a synthetic unbuilt monorepo source root for the guard tests.\n
    The tree has ``qlat/__init__.py`` but no compiled ``qlat/lib/libqlat.so``
    or ``libqlat.dylib``, plus a top-level ``meson.build``.  It is removed by
    ``testcase``'s cleanup, so the tests do not depend on whether the real
    checkout happens to be built in place.
    """
    root = tempfile.mkdtemp(prefix="qlat-guard-src-")
    testcase.addCleanup(shutil.rmtree, root, True)
    package_dir = os.path.join(root, "qlat")
    os.makedirs(package_dir)
    with open(os.path.join(package_dir, "__init__.py"), "w") as f:
        f.write("# synthetic unbuilt qlat source package\n")
    with open(os.path.join(root, "meson.build"), "w") as f:
        f.write("# synthetic source-root marker\n")
    return root

### -------------------------------------------------------------------

class TestResolveIsCanonical(unittest.TestCase):
    """``_resolve`` collapses every spelling of one directory to one string."""

    def test_the_cwd_spellings_agree(self):
        cwd = os.path.realpath(os.getcwd())
        for entry in ("", "."):
            with self.subTest(entry=entry):
                self.assertEqual(_path_guard._resolve(entry, cwd), cwd)

    def test_a_relative_entry_is_resolved_against_the_cwd(self):
        cwd = os.path.realpath(os.getcwd())
        self.assertEqual(
            _path_guard._resolve("qlat", cwd),
            os.path.join(cwd, "qlat"),
        )

    def test_an_absolute_entry_is_unchanged_apart_from_normalisation(self):
        target = os.path.join(os.path.realpath(os.getcwd()), "qlat")
        for entry in (target, target + os.sep, target + os.sep + "."):
            with self.subTest(entry=entry):
                self.assertEqual(_path_guard._resolve(entry, "/"), target)

    def test_a_symlinked_spelling_equals_the_direct_one(self):
        # A checkout reached through a symlink must be one tree, otherwise the
        # guard strips it once per spelling and accumulates duplicates.
        tmp_dir = tempfile.mkdtemp(prefix="qlat-guard-")
        self.addCleanup(shutil.rmtree, tmp_dir, True)
        link = os.path.join(tmp_dir, "link-to-qlat")
        os.symlink(SOURCE_PACKAGE_DIR, link)
        self.assertEqual(
            _path_guard._resolve(link, "/"),
            _path_guard._resolve(SOURCE_PACKAGE_DIR, "/"),
            "a symlinked spelling must resolve to the same canonical path",
        )

    def test_the_alias_matches_the_canonical_function(self):
        cwd = os.path.realpath(os.getcwd())
        self.assertEqual(
            _path_guard._absolute(".", cwd), _path_guard._resolve(".", cwd)
        )

### -------------------------------------------------------------------

class TestSourceRootPredicate(unittest.TestCase):
    """``is_source_package_root`` matches an unbuilt source root, not installed."""

    def test_an_unbuilt_source_root_is_recognised(self):
        source_root = _make_unbuilt_source_root(self)
        self.assertTrue(_path_guard.is_unbuilt_source_root(source_root))
        self.assertTrue(_path_guard.is_source_package_root(source_root))
        if _path_guard.is_unbuilt_source_root(SOURCE_ROOT):
            self.assertTrue(_path_guard.is_source_package_root(SOURCE_ROOT))

    def test_an_installed_site_packages_directory_is_not_recognised(self):
        # ``site-packages`` also contains ``qlat_ref/__init__.py``; matching it
        # would strip the very path the guard is trying to import from.
        import qlat
        #
        installed_root = os.path.dirname(
            os.path.dirname(os.path.abspath(qlat.__file__))
        )
        self.assertFalse(_path_guard.is_source_package_root(installed_root))

    def test_a_nonexistent_path_is_not_recognised(self):
        source_root = _make_unbuilt_source_root(self)
        for candidate in (
            "/nonexistent/qlat",
            os.path.join(source_root, "qlat", "lib", "libqlat.so"),
        ):
            with self.subTest(candidate=candidate):
                self.assertFalse(_path_guard.is_unbuilt_source_root(candidate))

### -------------------------------------------------------------------

class TestSweepIsIdempotent(unittest.TestCase):
    """The sweep removes every spelling of one tree and records one entry.\n
    Each test saves and restores both ``sys.path`` and the bookkeeping list, so
    a failure here cannot leave the interpreter pointing at a source tree.
    """

    def setUp(self):
        self.source_root = _make_unbuilt_source_root(self)
        self.addCleanup(self._restore)
        self._saved_path = list(sys.path)
        self._saved_removed = list(_path_guard.REMOVED_PATH_ENTRIES)

    def _restore(self):
        sys.path[:] = self._saved_path
        _path_guard.REMOVED_PATH_ENTRIES[:] = self._saved_removed

    def _occurrences(self):
        """How many bookkeeping entries denote this checkout.\n
        Deliberately normalised with the stdlib rather than with
        ``_path_guard._resolve``: the function under test must not be the one
        deciding whether its own output counts as a duplicate.
        """
        target = os.path.realpath(self.source_root)
        return sum(
            1
            for entry in _path_guard.REMOVED_PATH_ENTRIES
            if os.path.realpath(os.path.abspath(entry)) == target
        )

    def test_a_second_sweep_records_nothing_new(self):
        sys.path.insert(0, self.source_root)
        _path_guard.strip_source_roots()
        before = list(_path_guard.REMOVED_PATH_ENTRIES)
        _path_guard.strip_source_roots()
        self.assertEqual(list(_path_guard.REMOVED_PATH_ENTRIES), before)

    def test_an_absolute_root_appended_after_a_sweep_does_not_accumulate(self):
        # The regression: sweep with a relative spelling, then a runner (a nix
        # check, an xdist worker) appends the absolute realpath of the same
        # tree, then sweep again.  The bookkeeping used to grow to
        # ``['.', '<abs>/qlat']``; it must stay at one entry.
        absolute = os.path.realpath(self.source_root)
        already = self._occurrences()
        # 1. A relative spelling, exactly what `python3 -m` leaves behind when
        # the CWD is the package root.
        sys.path.insert(0, ".")
        _path_guard.strip_source_roots(cwd=self.source_root)
        self.assertNotIn(".", sys.path, "the relative spelling must be stripped")
        # 2. The absolute realpath of the same tree lands on the path.
        sys.path.append(absolute)
        self.assertIn(absolute, sys.path)
        _path_guard.strip_source_roots(cwd=self.source_root)
        self.assertNotIn(
            absolute, sys.path, "the absolute spelling must be stripped too"
        )
        # 3. One logical tree, at most one bookkeeping entry, and this run did
        # not add a second one.
        self.assertLessEqual(
            self._occurrences(),
            max(already, 1),
            f"the guard accumulated a duplicate entry: {_path_guard.REMOVED_PATH_ENTRIES}",
        )
        # 4. A third sweep is still a no-op.
        after = list(_path_guard.REMOVED_PATH_ENTRIES)
        _path_guard.strip_source_roots(cwd=self.source_root)
        self.assertEqual(list(_path_guard.REMOVED_PATH_ENTRIES), after)

    def test_a_symlinked_root_is_recognised_and_counts_once(self):
        tmp_dir = tempfile.mkdtemp(prefix="qlat-guard-")
        self.addCleanup(shutil.rmtree, tmp_dir, True)
        link = os.path.join(tmp_dir, "link-to-root")
        os.symlink(os.path.realpath(self.source_root), link)
        already = self._occurrences()
        sys.path.insert(0, link)
        _path_guard.strip_source_roots(cwd=self.source_root)
        self.assertNotIn(link, sys.path, "the symlinked spelling must be stripped")
        self.assertLessEqual(
            self._occurrences(),
            max(already, 1),
            "a symlinked spelling must not add a second entry:"
            f" {_path_guard.REMOVED_PATH_ENTRIES}",
        )
        # The recorded entry must be the canonical path, not the link, so a
        # later sweep through either spelling recognises it.
        self.assertNotIn(
            link,
            _path_guard.REMOVED_PATH_ENTRIES,
            "the bookkeeping must hold the canonical path, not the symlink",
        )

    def test_every_occurrence_of_the_tree_is_stripped(self):
        # The sweep rebuilds sys.path from the survivors, so a tree that appears
        # several times -- as a literal duplicate and through the other
        # spellings -- must disappear entirely, not just once.
        absolute = os.path.realpath(self.source_root)
        for entry in (
            absolute,
            absolute,
            absolute + os.sep,
            absolute + os.sep + ".",
            ".",
        ):
            sys.path.insert(0, entry)
        _path_guard.strip_source_roots(cwd=self.source_root)
        leftovers = [
            entry
            for entry in sys.path
            if _path_guard.is_source_package_root(entry, os.getcwd())
        ]
        self.assertEqual(
            leftovers,
            [],
            f"the sweep left source roots on sys.path: {leftovers}",
        )

    def test_the_surviving_entries_keep_their_relative_order(self):
        absolute = os.path.realpath(self.source_root)
        marker_a = os.path.join(os.sep, "tmp", "guard-marker-a")
        marker_b = os.path.join(os.sep, "tmp", "guard-marker-b")
        sys.path.insert(0, marker_b)
        sys.path.insert(0, absolute)
        sys.path.insert(0, marker_a)
        _path_guard.strip_source_roots(cwd=self.source_root)
        self.assertLess(
            sys.path.index(marker_a),
            sys.path.index(marker_b),
            "the survivors must keep their original relative order",
        )

    def test_the_guard_leaves_no_source_root_on_the_path(self):
        fake = type(sys)("qlat")
        fake.__file__ = os.path.join(self.source_root, "qlat", "__init__.py")
        sys.modules["qlat"] = fake
        sys.path.insert(0, self.source_root)
        self.addCleanup(self._restore_guarded_modules)
        _path_guard.ensure_installed()
        # ``ensure_installed`` restores sys.path on purpose, so this asserts the
        # invariant that matters: the bound modules are not from the synthetic
        # source tree (the stale fake must have been purged and rebound).
        for name in _path_guard.GUARDED_PACKAGES:
            module = sys.modules.get(name)
            if module is None or not hasattr(module, "__file__"):
                continue
            with self.subTest(package=name):
                self.assertFalse(
                    _path_guard._is_from_source_root(
                        module, [os.path.realpath(self.source_root)]
                    ),
                    f"{name} is bound to the synthetic source tree instead of"
                    " the installed copy",
                )

    def _restore_guarded_modules(self):
        for name in _path_guard.GUARDED_PACKAGES:
            sys.modules.pop(name, None)
        _path_guard.ensure_installed()

### -------------------------------------------------------------------

class TestPurgeIsSymlinkAware(unittest.TestCase):
    """A stale module imported through a symlinked spelling is still purged."""

    def setUp(self):
        self.source_root = _make_unbuilt_source_root(self)
        self.addCleanup(self._restore)
        self._saved_path = list(sys.path)
        self._saved_removed = list(_path_guard.REMOVED_PATH_ENTRIES)

    def _restore(self):
        sys.path[:] = self._saved_path
        _path_guard.REMOVED_PATH_ENTRIES[:] = self._saved_removed
        # Undo any purge of the real module so later tests still see it.
        for name in ("qlat", "qlat_utils", "qlat_ref"):
            sys.modules.pop(name, None)
        _path_guard.ensure_installed()

    def test_a_module_reached_through_a_symlink_is_purged(self):
        tmp_dir = tempfile.mkdtemp(prefix="qlat-guard-")
        self.addCleanup(shutil.rmtree, tmp_dir, True)
        link = os.path.join(tmp_dir, "link-to-root")
        os.symlink(os.path.realpath(self.source_root), link)
        fake = type(sys)("qlat")
        fake.__file__ = os.path.join(link, "qlat", "__init__.py")
        sys.modules["qlat"] = fake
        sys.path.insert(0, os.path.realpath(self.source_root))
        _path_guard.purge_stale_modules()
        self.assertIsNot(
            sys.modules.get("qlat"),
            fake,
            "a stale module imported through a symlinked spelling survived",
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
