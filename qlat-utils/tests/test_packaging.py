"""
Packaging contract: every installed module is listed in ``meson.build``, and the
test suite itself is not installed.\n
This is the qlat-ref ``TestPackaging`` idea adapted to ``qlat-utils``.  The suite
lives *inside* the source tree, so it can read ``qlat-utils/meson.build`` and
``qlat-utils/qlat_utils/meson.build`` directly -- but only when the test file is
run from a checkout.  In the nix install check and in any installed deployment
those files are absent, so every test here skips itself with ``self.skipTest``
instead of failing; the package is still perfectly usable without its build
files.\n
``meson.build`` is meson's own language, not Python, so the ``files(...)`` lists
are read with a regular expression over the quoted paths.  The check is
deliberately tolerant about *how* the lists are assembled (the package root uses
``init_files + py_files + pxd_files``, ``qlat_utils/meson.build`` concatenates
``init_files + pxd_files`` for the Cython targets) and only asserts the two
things that matter:\n
1. every ``*.py`` module that the source tree ships is listed, so the installed
   package cannot silently lose one;
2. nothing under ``tests/`` is installed.
"""

import os
import re
import unittest

from tests.helpers import PACKAGE_DIR, PACKAGE_ROOT, QlatUtilsTestCase

### -------------------------------------------------------------------

#: ``meson.build`` of the ``qlat-utils`` package root.
ROOT_MESON = os.path.join(PACKAGE_ROOT, "meson.build")

#: ``meson.build`` of the ``qlat_utils`` Python package directory.
PACKAGE_MESON = os.path.join(PACKAGE_DIR, "meson.build")

#: Directory holding this suite (``qlat-utils/tests``).
TESTS_DIR = os.path.dirname(os.path.abspath(__file__))

#: Modules that live in ``qlat_utils/`` but are build-time tools rather than part
#: of the installed package.  ``tempita.py`` is the historical templating engine
#: (the ``lat_data.pyx.in``/``.pxd.in`` generation was removed when the
#: single-class ``LatData`` landed).  It is deliberately retained in the source
#: tree for now (lead decision 5a) but is not referenced by ``meson.build`` and
#: not installed; nothing imports it at runtime.  Listing it here keeps the
#: "every shipped module is installed" check strict for everything else.
BUILD_ONLY_MODULES = frozenset({"tempita.py"})

### -------------------------------------------------------------------

def find_meson_build():
    """Return ``(root_path, package_path)``, or ``None`` if unavailable."""
    if os.path.isfile(ROOT_MESON) and os.path.isfile(PACKAGE_MESON):
        return ROOT_MESON, PACKAGE_MESON
    return None

def read_text(path):
    """Return the contents of ``path`` as text."""
    with open(path, encoding="utf-8") as fp:
        return fp.read()

def get_meson_list(text, variable):
    """Return the quoted entries of ``variable = files(...)`` as a list.\n
    A missing or differently spelled variable yields ``[]`` so the caller can
    distinguish "not expressed this way" from "empty".
    """
    pattern = re.compile(re.escape(variable) + r"\s*=\s*files\((.*?)\)", re.DOTALL)
    match = pattern.search(text)
    if match is None:
        return []
    return re.findall(r"['\"]([^'\"]+)['\"]", match.group(1))

def get_installed_python_files():
    """Return the ``*.py`` file names that ``qlat_utils/meson.build`` installs.\n
    The package installs ``init_files + py_files + pxd_files`` through
    ``py3.install_sources(...)``; only the ``.py`` entries of those lists exist in
    the tree as Python modules, and they are all that matter here.
    """
    meson_path = find_meson_build()
    if meson_path is None:
        return None
    text = read_text(meson_path[1])
    names = []
    for variable in ("init_files", "py_files"):
        names.extend(get_meson_list(text, variable))
    return [name for name in names if name.endswith(".py")]

def get_installed_sources_text():
    """Return the full text of the two meson files, or ``None``."""
    meson_path = find_meson_build()
    if meson_path is None:
        return None
    return read_text(meson_path[0]) + "\n" + read_text(meson_path[1])

### -------------------------------------------------------------------

class TestPackaging(QlatUtilsTestCase):
    """The ``meson.build`` install lists against the source tree."""

    def setUp(self):
        if find_meson_build() is None:
            self.skipTest("meson.build is not available (installed package)")

    def test_the_build_files_are_present(self):
        root, package = find_meson_build()
        self.assertTrue(os.path.isfile(root))
        self.assertTrue(os.path.isfile(package))

    def test_the_python_install_list_is_not_empty(self):
        installed = get_installed_python_files()
        self.assertIsNotNone(installed)
        self.assertIn("__init__.py", installed)
        self.assertIn("data.py", installed)
        self.assertIn("jackknife_utils.py", installed)

    def test_every_listed_python_file_exists_in_the_tree(self):
        installed = get_installed_python_files()
        missing = [
            name
            for name in installed
            if not os.path.isfile(os.path.join(PACKAGE_DIR, name))
        ]
        self.assertEqual(
            missing,
            [],
            f"these files are listed in meson.build but are not in the tree: {missing}",
        )

    def test_every_python_module_of_the_tree_is_listed(self):
        installed = set(get_installed_python_files())
        actual = {
            name
            for name in os.listdir(PACKAGE_DIR)
            if name.endswith(".py") and not name.startswith(".")
        } - BUILD_ONLY_MODULES
        unlisted = sorted(actual - installed)
        self.assertEqual(
            unlisted,
            [],
            "these modules are in the tree but not installed by meson.build, so"
            f" the wheel would lack them: {unlisted}",
        )

    def test_the_build_only_modules_are_deliberately_not_installed(self):
        # The counterpart of the check above: the exclusion list must not hide a
        # module the package actually needs, so each entry is verified to be a
        # build-time file that no runtime module imports.  tempita is retained in
        # the tree but is no longer wired into meson (decision 5a), so this tests
        # presence + not-installed and deliberately does NOT require a
        # ``tempita = files('tempita.py')`` build step.
        installed = set(get_installed_python_files())
        for name in BUILD_ONLY_MODULES:
            with self.subTest(name=name):
                self.assertNotIn(name, installed)
                self.assertTrue(os.path.isfile(os.path.join(PACKAGE_DIR, name)))

    def test_the_install_list_has_no_stale_entries(self):
        installed = set(get_installed_python_files())
        actual = {
            name
            for name in os.listdir(PACKAGE_DIR)
            if name.endswith(".py") and not name.startswith(".")
        }
        stale = sorted(installed - actual)
        self.assertEqual(
            stale, [], f"meson.build lists files that do not exist: {stale}"
        )

    def test_the_concatenation_style_is_the_documented_one(self):
        # Pin how the sources are installed: the package concatenates
        # ``init_files + py_files + pxd_files`` in one install_sources call.  If
        # that style changes, the parsing helpers above need updating, so the
        # test quotes what it found.
        text = get_installed_sources_text()
        self.assertIn("py3.install_sources(", text)
        match = re.search(r"py3\.install_sources\(([^\n]*)", text)
        self.assertIsNotNone(match, "no py3.install_sources call found")
        argument = match.group(1)
        self.assertIn("init_files", argument)
        self.assertIn("py_files", argument)
        self.assertIn("pxd_files", argument)
        self.assertIn("subdir: 'qlat_utils'", argument)

    def test_the_tests_directory_is_not_installed(self):
        # The single most important packaging assertion for this suite: the test
        # files must not end up in the wheel.
        text = get_installed_sources_text()
        installed = get_installed_python_files()
        for name in installed:
            with self.subTest(name=name):
                self.assertNotIn("tests/", name)
                self.assertNotIn("test_", name)
        self.assertNotIn("tests/", text)
        self.assertNotIn("subdir: 'tests'", text)

    def test_the_cython_extensions_are_listed(self):
        # The compiled extensions are part of the install, so a missing one would
        # break the import; they are listed by module base name.  ``lat_data`` is
        # now a plain ``lat_data.pyx``/``lat_data.pxd`` extension in
        # ``pyx_name_list`` (the tempita-generated ``name_pyx_in_list`` list is
        # gone).
        text = get_installed_sources_text()
        match = re.search(r"pyx_name_list\s*=\s*\[(.*?)\]", text, re.DOTALL)
        self.assertIsNotNone(match, "pyx_name_list is missing")
        names = re.findall(r"['\"]([^'\"]+)['\"]", match.group(1))
        for expected in (
            "timer",
            "types",
            "rng_state",
            "coordinate",
            "qar",
            "mat",
            "lat_data",
        ):
            with self.subTest(expected=expected):
                self.assertIn(expected, names)

    def test_the_lat_data_sources_are_plain_listed_files(self):
        # The single-class implementation is a plain checked-in
        # ``lat_data.pyx`` + ``lat_data.pxd``; there is no tempita generation
        # list, no ``.pyx.in``/``.pxd.in`` source and no tempita reference left
        # in the build files.
        text = get_installed_sources_text()
        self.assertNotIn("name_pyx_in_list", text)
        self.assertNotIn("tempita", text)
        for name in ("lat_data.pyx", "lat_data.pxd"):
            with self.subTest(name=name):
                self.assertTrue(
                    os.path.isfile(os.path.join(PACKAGE_DIR, name)),
                    f"{name} is missing from the source tree",
                )
        for name in ("lat_data.pyx.in", "lat_data.pxd.in"):
            with self.subTest(name=name):
                self.assertFalse(
                    os.path.exists(os.path.join(PACKAGE_DIR, name)),
                    f"{name} should not be left over from the old generator",
                )
        pxd_names = get_meson_list(text, "pxd_files")
        self.assertIn("lat_data.pxd", pxd_names)

    def test_the_pxd_files_are_listed(self):
        text = get_installed_sources_text()
        names = get_meson_list(text, "pxd_files")
        self.assertIn("__init__.pxd", names)
        self.assertIn("everything.pxd", names)
        self.assertIn("lat_data.pxd", names)
        for name in names:
            with self.subTest(name=name):
                if name.endswith(".pxd"):
                    self.assertTrue(
                        os.path.isfile(os.path.join(PACKAGE_DIR, name)),
                        f"{name} is listed but missing from the tree",
                    )

    def test_the_legacy_lat_fixture_corpus_is_present_and_not_installed(self):
        # The frozen P1-01 fixture corpus lives under tests/data/legacy_lat, is
        # read source-relative by the compatibility tests, and is never part of
        # the installed package.
        fixture_dir = os.path.join(TESTS_DIR, "data", "legacy_lat")
        manifest = os.path.join(fixture_dir, "manifest.json")
        self.assertTrue(os.path.isfile(manifest), "legacy_lat manifest is missing")
        golden_dir = os.path.join(fixture_dir, "golden")
        self.assertTrue(os.path.isdir(golden_dir))
        for name in ("D.lat", "S.lat", "E.lat", "R1.lat", "R2.lat"):
            with self.subTest(name=name):
                self.assertTrue(os.path.isfile(os.path.join(golden_dir, name)))
        installed = get_installed_python_files()
        self.assertFalse(
            [name for name in installed if "data/" in name or "legacy" in name]
        )
        text = get_installed_sources_text()
        self.assertNotIn("legacy_lat", text)

    def test_the_package_version_is_declared(self):
        # The version is dynamic, read from the repository ``VERSION`` file; the
        # test only asserts that a non-empty project version is declared, never
        # the value (the tree and the installed package may differ).
        text = read_text(ROOT_MESON)
        match = re.search(r"version\s*:\s*['\"]([^'\"]+)['\"]", text)
        self.assertIsNotNone(match, "the project() call declares no version")
        self.assertNotEqual(match.group(1).strip(), "")

### -------------------------------------------------------------------

class TestTestsDirectory(QlatUtilsTestCase):
    """This suite's own layout, so a missing file cannot silently skip tests."""

    def test_the_package_marker_exists(self):
        self.assertTrue(os.path.isfile(os.path.join(TESTS_DIR, "__init__.py")))

    def test_the_shared_helpers_exist(self):
        for name in ("helpers.py", "_path_guard.py", "conftest.py"):
            with self.subTest(name=name):
                self.assertTrue(os.path.isfile(os.path.join(TESTS_DIR, name)))

    def test_every_test_module_imports(self):
        # A syntax error or a bad import in a test module would otherwise only
        # surface when that module is collected; import them all here.
        import importlib
        #
        names = sorted(
            name[:-3]
            for name in os.listdir(TESTS_DIR)
            if name.startswith("test_") and name.endswith(".py")
        )
        self.assertGreaterEqual(len(names), 8, f"expected a full suite, got {names}")
        for name in names:
            with self.subTest(module=name):
                module = importlib.import_module(f"tests.{name}")
                self.assertIsNotNone(module)

    def test_the_source_tree_does_not_gain_artifacts(self):
        # The suite must never write into the source tree: caches and outputs
        # belong in tmp/ or a TemporaryDirectory.  ``__pycache__`` is excluded
        # because the interpreter creates it on import.
        # ``data`` holds the frozen legacy-.lat fixture corpus; it is read from
        # the source tree and is not installed with the package.
        allowed = {"__pycache__", "data"}
        leftovers = [
            name
            for name in os.listdir(TESTS_DIR)
            if not name.startswith((".", "test_", "_", "helper", "conftest"))
            and name not in allowed
        ]
        self.assertEqual(leftovers, [], f"unexpected files in tests/: {leftovers}")

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
