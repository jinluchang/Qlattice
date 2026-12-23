"""
Import smoke tests: the package imports, its public surface resolves, and it
comes from an **importable** (not an unbuilt source) tree.\n
This is the module that proves the suite's central environmental fix works.  A
``qlat-utils`` checkout is not importable: ``qlat_utils/c.py`` asserts that
``qlat_utils/lib/libqlat-utils.so`` exists, and that file is produced by meson
and only shipped in an installed tree.  Every runner nevertheless puts the
package root on ``sys.path`` -- ``python3 -m pytest`` and ``-m unittest`` put the
CWD there, and discovering ``qlat-utils/tests`` with ``-t qlat-utils`` puts
``qlat-utils/`` there -- so without a guard ``import qlat_utils`` would pick the
checkout and every module would fail on that assertion.\n
``tests/_path_guard.py`` removes the unbuilt source trees from ``sys.path`` and
imports the installed package *while* the path is clean, so
``sys.modules["qlat_utils"]`` is bound before any test module loads.
``tests/__init__.py`` does it for ``unittest discover`` and ``tests/conftest.py``
does it for pytest (pytest re-inserts the path before importing each module).
The assertions below are what makes that verifiable from inside the run.\n
NOTE: this module must never import ``qlat`` -- ``qlat`` depends on
``qlat_utils``, so importing it here would be a build cycle and the ``qlat-utils``
install check would start requiring the whole lattice library.
"""

import importlib
import os
import sys
import unittest

import numpy as np
import qlat_utils as qu
from tests import _path_guard
from tests.helpers import PACKAGE_DIR, QlatUtilsTestCase

### -------------------------------------------------------------------

#: Public names the rest of the package (and everything downstream) relies on.
REQUIRED_NAMES = (
    # Coordinate
    "Coordinate",
    "CoordinateD",
    "coordinate_from_index",
    "index_from_coordinate",
    # RNG
    "RngState",
    "get_data_sig",
    "get_data_sig_arr",
    "random_permute",
    # Matrices
    "ColorMatrix",
    "SpinMatrix",
    "WilsonMatrix",
    "get_gamma_matrix",
    # LatData
    "DataType",
    "LatData",
    "DEFAULT_DTYPE",
    "SUPPORTED_DTYPES",
    "mk_lat_data",
    "load_lat_data",
    # Files
    "QFile",
    "QarFile",
    "open_qfile",
    "open_qar",
    "qcat",
    "qls",
    # Analysis
    "g_mk_jk",
    "g_jk_avg_err",
    "g_jk_size",
    "default_g_jk_kwargs",
    "JkKwargs",
    "jackknife",
    # Utilities
    "show_val",
    "show_val_err",
    "interp",
    "Timer",
    "TimerFork",
    "LRUCache",
    "cache_call",
    "json_dumps",
    "json_loads",
    "get_id_node",
    "get_num_node",
    "get_distributed_range",
)

#: Modules that must be importable as ``qlat_utils.<name>``.
REQUIRED_MODULES = (
    "coordinate",
    "rng_state",
    "mat",
    "lat_data",
    "qar",
    "types",
    "timer",
    "data",
    "jackknife_utils",
    "utils",
    "utils_io",
    "cache",
    "lru_cache",
    "parallel",
    "json",
    "c",
)

### -------------------------------------------------------------------

class TestImportContract(QlatUtilsTestCase):
    """The package imports, and from the right place."""

    def test_the_package_imports(self):
        self.assertTrue(hasattr(qu, "__file__"))
        self.assertTrue(os.path.isfile(qu.__file__))

    def test_the_package_is_not_the_unbuilt_source_tree(self):
        # The real assertion of the whole guard: the imported directory carries
        # the compiled shared library, which an unbuilt checkout does not have.
        self.assert_installed_package()

    def test_the_imported_package_is_importable_at_all(self):
        # Importing a submodule forces a fresh resolution through the parent
        # package's __path__; a bound-but-broken package would fail here.
        self.assertIsNotNone(importlib.import_module("qlat_utils.types"))

    def test_the_guard_removed_the_checkout_from_the_path(self):
        # ``_path_guard`` records what it stripped.  When the suite is run from a
        # checkout the package root is on sys.path, so it must have been removed;
        # when the package is installed and the checkout is absent there is
        # nothing to remove and the list is legitimately empty.
        removed = list(_path_guard.REMOVED_PATH_ENTRIES)
        # A removed entry is either a directory (resolved from "", ".", a
        # relative entry, or an absolute one) or a raw sys.path entry such as ""
        # whose meaning depends on the CWD.  Both are normalised here.
        cwd = os.getcwd()
        for entry in removed:
            with self.subTest(entry=entry):
                resolved = entry if os.path.isabs(entry) else cwd
                self.assertTrue(
                    _path_guard.is_unbuilt_source_root(resolved, cwd=cwd),
                    "only an unbuilt source tree may be removed from sys.path",
                )
        if os.path.isdir(PACKAGE_DIR):
            # We are in a checkout.  If its package directory is unbuilt, the
            # guard had to fire; if it happens to be built in place, importing
            # from the tree is legitimate and nothing is removed.
            source_root = os.path.dirname(PACKAGE_DIR)
            if _path_guard.is_unbuilt_source_root(source_root):
                self.assertIn(
                    source_root,
                    removed,
                    "the unbuilt checkout must have been stripped from sys.path",
                )

    def test_the_checkout_is_not_shadowing_the_package(self):
        # Whatever sys.path holds now, ``sys.modules`` must be the working
        # package: that is the invariant tests/conftest.py restores for pytest.
        bound = sys.modules["qlat_utils"]
        self.assertIs(bound, qu)
        self.assertTrue(
            hasattr(bound, "RngState"),
            "the bound package must be fully initialised",
        )

    def test_the_guard_is_idempotent(self):
        # Running it again must not record anything new.  ``sys.path`` itself is
        # allowed to change: pytest re-inserts the rootdir before importing every
        # module, so the guard's job is to keep removing it, not to freeze the
        # list.  What must be stable is the set of entries it strips and the fact
        # that no unbuilt source tree is left behind.
        before = list(_path_guard.REMOVED_PATH_ENTRIES)
        _path_guard.ensure_clean_sys_path()
        self.assertEqual(list(_path_guard.REMOVED_PATH_ENTRIES), before)
        cwd = os.getcwd()
        leftovers = [
            entry
            for entry in sys.path
            if _path_guard.is_unbuilt_source_root(entry, cwd=cwd)
        ]
        self.assertEqual(
            leftovers,
            [],
            f"the guard left unbuilt source trees on sys.path: {leftovers}",
        )
        # And the package is still the working one.
        self.assertIs(sys.modules["qlat_utils"], qu)

    def test_a_re_appended_source_root_does_not_accumulate(self):
        # Regression test for an environment-dependent false failure.
        # ``ensure_clean_sys_path`` used to record a ``sys.path`` entry verbatim,
        # so the *same* tree spelled two ways counted as two entries.  A runner
        # that puts `.` (or `''`) on the path -- which is what ``python3 -m``
        # does, with the CWD being the package root -- and then appends the
        # absolute realpath of that root (a nix check, an xdist worker or a
        # future runner may) made ``REMOVED_PATH_ENTRIES`` grow to
        # ``['.', '<abs>/qlat-utils']``.  The guard now compares and stores the
        # canonical form, so the second sweep must record nothing.
        source_root = os.path.realpath(os.path.dirname(PACKAGE_DIR))
        if not _path_guard.is_unbuilt_source_root(source_root):
            self.skipTest("the checkout is built in place, so it is not stripped")
        saved_path = list(sys.path)
        self.addCleanup(lambda: sys.path.__setitem__(slice(None), saved_path))
        # The guard may already have recorded this root during collection; the
        # assertion below is about the *number of occurrences*, so start by
        # counting what is there rather than assuming it is empty.
        already = sum(
            1
            for entry in _path_guard.REMOVED_PATH_ENTRIES
            if _path_guard._resolve(entry, os.getcwd()) == source_root
        )
        # 1. First sweep with the relative spelling -- exactly what `python3 -m`
        # leaves behind when the CWD is the package root.
        sys.path.insert(0, ".")
        _path_guard.ensure_clean_sys_path(cwd=source_root)
        self.assertNotIn(".", sys.path, "the relative spelling must be stripped")
        # 2. A runner then appends the absolute realpath of the same tree.
        sys.path.append(source_root)
        self.assertIn(source_root, sys.path)
        _path_guard.ensure_clean_sys_path(cwd=source_root)
        self.assertNotIn(
            source_root, sys.path, "the absolute spelling must be stripped too"
        )
        # 3. The same logical tree must appear at most once in the bookkeeping,
        # and this run must not have added a second occurrence.
        occurrences = sum(
            1
            for entry in _path_guard.REMOVED_PATH_ENTRIES
            if _path_guard._resolve(entry, os.getcwd()) == source_root
        )
        self.assertEqual(
            occurrences,
            min(already, 1),
            "the guard accumulated a duplicate entry for one source tree:"
            f" {_path_guard.REMOVED_PATH_ENTRIES}",
        )
        # And a third sweep is a no-op on the bookkeeping.
        after = list(_path_guard.REMOVED_PATH_ENTRIES)
        _path_guard.ensure_clean_sys_path(cwd=source_root)
        self.assertEqual(list(_path_guard.REMOVED_PATH_ENTRIES), after)
        # The bound package is untouched by all of this.
        self.assertIs(sys.modules["qlat_utils"], qu)

    def test_the_installed_package_can_be_reimported(self):
        module = importlib.import_module("qlat_utils")
        self.assertIs(module, qu)

    def test_querying_an_unbuilt_source_root_is_safe(self):
        # The predicate must not raise for paths that do not exist or are files.
        for candidate in ("/nonexistent/qlat-utils", os.path.join(PACKAGE_DIR, "c.py")):
            with self.subTest(candidate=candidate):
                self.assertFalse(_path_guard.is_unbuilt_source_root(candidate))

    def test_a_relative_entry_is_resolved_against_the_cwd(self):
        # ``python3 -m`` puts "" or "." on the path; the guard has to resolve
        # those before it can recognise a checkout.
        self.assertFalse(
            _path_guard.is_unbuilt_source_root(".", cwd=os.path.abspath(PACKAGE_DIR))
        )

### -------------------------------------------------------------------

class TestPublicSurface(QlatUtilsTestCase):
    """The names the package exports."""

    def test_the_required_names_exist(self):
        missing = [name for name in REQUIRED_NAMES if not hasattr(qu, name)]
        self.assertEqual(missing, [], f"the package lacks these names: {missing}")

    def test_the_required_modules_import(self):
        for name in REQUIRED_MODULES:
            with self.subTest(module=name):
                module = importlib.import_module(f"qlat_utils.{name}")
                self.assertIsNotNone(getattr(module, "__name__", None))

    def test_the_class_types_are_classes(self):
        for name in (
            "Coordinate",
            "CoordinateD",
            "RngState",
            "ColorMatrix",
            "SpinMatrix",
            "WilsonMatrix",
            "DataType",
            "LatData",
            "QFile",
            "QarFile",
            "LRUCache",
            "Timer",
            "TimerFork",
            "JkKwargs",
        ):
            with self.subTest(name=name):
                self.assertIsInstance(getattr(qu, name), type)

    def test_the_callables_are_callable(self):
        for name in (
            "coordinate_from_index",
            "index_from_coordinate",
            "get_data_sig",
            "random_permute",
            "get_gamma_matrix",
            "mk_lat_data",
            "load_lat_data",
            "open_qfile",
            "open_qar",
            "qcat",
            "qls",
            "g_mk_jk",
            "g_jk_avg_err",
            "g_jk_size",
            "show_val",
            "show_val_err",
            "interp",
            "cache_call",
            "json_dumps",
            "json_loads",
            "get_id_node",
            "get_num_node",
            "get_distributed_range",
        ):
            with self.subTest(name=name):
                self.assertTrue(callable(getattr(qu, name)))

    def test_the_default_settings_dicts_exist(self):
        self.assertIsInstance(qu.default_g_jk_kwargs, dict)
        self.assertIsInstance(qu.default_show_val_kwargs, dict)
        self.assertIsInstance(qu.default_timer_kwargs, dict)

    def test_the_lat_data_single_class_surface(self):
        # The single-class contract: one concrete LatData, canonical dtype
        # constants, and no old typed shim classes, factories, loaders or
        # C++ element-type names.
        self.assertIsInstance(qu.DataType, type)
        self.assertIs(qu.DataType.ComplexD, qu.DEFAULT_DTYPE)
        self.assertEqual(
            qu.SUPPORTED_DTYPES,
            (
                qu.DataType.RealD,
                qu.DataType.RealF,
                qu.DataType.ComplexD,
                qu.DataType.ComplexF,
                qu.DataType.Long,
                qu.DataType.Int,
                qu.DataType.Char,
            ),
        )
        for dt in qu.SUPPORTED_DTYPES:
            with self.subTest(dtype=dt):
                self.assertIsInstance(dt, qu.DataType)
                self.assertIsInstance(dt.to_numpy(), np.dtype)
        for old_member in (
            "Complex128",
            "Float64",
            "Complex64",
            "Float32",
            "Int32",
            "Int64",
        ):
            with self.subTest(old_member=old_member):
                self.assertFalse(hasattr(qu.DataType, old_member))
        # The DataType class is Python/Cython API now; DataView and the old
        # internal element-typed C++ LatData names are not part of the Python
        # surface.
        for old_name in (
            "LatDataState",
            "DataView",
            "LatDataT",
            "LatDataTypedView",
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
            "mk_lat_data_complex_d",
            "mk_lat_data_real_d",
            "mk_lat_data_complex_f",
            "mk_lat_data_real_f",
            "mk_lat_data_int",
            "mk_lat_data_long",
            "load_lat_data_complex_d",
            "load_lat_data_real_d",
            "load_lat_data_complex_f",
            "load_lat_data_real_f",
            "load_lat_data_int",
            "load_lat_data_long",
        ):
            with self.subTest(name=old_name):
                self.assertFalse(hasattr(qu, old_name))
        for method in ("is_shaped",):
            with self.subTest(method=method):
                self.assertFalse(hasattr(qu.LatData, method))
        self.assertFalse(hasattr(qu.LatData, "state"))

    def test_the_surface_is_large(self):
        # A sanity bound: the package re-exports several hundred names, so a
        # collapsed surface (e.g. a failed `from .c import *`) is caught even
        # though REQUIRED_NAMES is only a sample.
        names = [name for name in dir(qu) if not name.startswith("_")]
        self.assertGreater(len(names), 200)

### -------------------------------------------------------------------

class TestVersionHandling(QlatUtilsTestCase):
    """The version is discoverable without the package hardcoding it.\n
    The package does not export ``__version__`` itself; the version comes from
    the distribution metadata that meson-python writes.  The tests assert that
    reading it does not crash and gives a plausible string -- never the value,
    because the source tree and the installed package may legitimately differ
    (v1.22 in the tree, v1.21 installed when this suite was written).
    """

    def test_the_package_has_no_hardcoded_version_attribute(self):
        # Pinned so a future addition of ``qlat_utils.__version__`` is noticed
        # (it would then need a test of its own); the current contract is that
        # the version lives in the distribution metadata.
        for name in ("__version__", "version", "get_version"):
            with self.subTest(name=name):
                self.assertFalse(
                    hasattr(qu, name),
                    f"qlat_utils gained {name}; add a version test",
                )

    def test_the_distribution_metadata_is_readable(self):
        try:
            from importlib import metadata
        except ImportError:  # pragma: no cover - Python < 3.8
            self.skipTest("importlib.metadata is unavailable")
        try:
            version = metadata.version("qlat-utils")
        except metadata.PackageNotFoundError:
            self.skipTest("qlat-utils is not installed as a distribution")
        self.assertIsInstance(version, str)
        self.assertNotEqual(version.strip(), "")

    def test_the_project_version_in_meson_is_plausible(self):
        # Reading the build file must not crash, and a version that looks like a
        # version is the only thing asserted about it.
        meson_path = os.path.join(os.path.dirname(PACKAGE_DIR), "meson.build")
        if not os.path.isfile(meson_path):
            self.skipTest("meson.build is not available (installed package)")
        import re
        #
        with open(meson_path, encoding="utf-8") as fp:
            text = fp.read()
        match = re.search(r"""version\s*:\s*['"]([^'"]+)['"]""", text)
        self.assertIsNotNone(match, "the project() call declares no version")
        self.assertRegex(match.group(1), r"^v?\d+\.\d+")

### -------------------------------------------------------------------

class TestNumpyIntegration(QlatUtilsTestCase):
    """The package cooperates with NumPy, which it is built against."""

    def test_numpy_is_importable(self):
        self.assertTrue(hasattr(np, "__version__"))

    def test_the_compiled_extensions_expose_a_buffer(self):
        # Each matrix type must expose the buffer protocol; that is what makes
        # ``np.asarray`` a view instead of an error.
        for cls, shape in (
            (qu.ColorMatrix, (3, 3)),
            (qu.SpinMatrix, (4, 4)),
            (qu.WilsonMatrix, (12, 12)),
        ):
            with self.subTest(cls=cls.__name__):
                array = np.asarray(cls())
                self.assertEqual(array.shape, shape)
                self.assertEqual(array.dtype, np.complex128)

    def test_a_coordinate_is_a_sized_sequence(self):
        x = qu.Coordinate((1, 2, 3, 4))
        self.assertEqual(len(x), 4)
        self.assertEqual(list(x), [1, 2, 3, 4])

    def test_the_rng_is_reproducible_across_import_paths(self):
        # The same constructor kwargs must give the same stream regardless of how
        # the module was imported.
        module = importlib.import_module("qlat_utils.rng_state")
        self.assertEqual(
            qu.RngState("import-check").rand_gen(),
            module.RngState("import-check").rand_gen(),
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
