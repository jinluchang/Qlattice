"""Static guards for the removed legacy precision type aliases.\n
The project now names the concrete real and complex types explicitly with the
canonical ``RealD``/``RealF`` and ``ComplexD``/``ComplexF`` names.  The old
short precision aliases are gone from the C++ headers, sources, Cython files,
Python modules, tests and documentation, and must not reappear as public or
local aliases, Cython typedefs or Python exports.
"""

import os
import re
import unittest

import qlat_utils as qu
from tests.helpers import PACKAGE_ROOT

_REMOVED_NAMES = ("Re" + "al", "Com" + "plex")
_REMOVED_RE = re.compile(r"\b(?:" + "|".join(_REMOVED_NAMES) + r")\b")
_SKIP_DIRS = {
    "__pycache__",
    ".git",
    ".pytest_cache",
    "build",
    "dist",
    ".mypy_cache",
}
_TEXT_EXTS = {
    ".h",
    ".hpp",
    ".cpp",
    ".cc",
    ".c",
    ".pxd",
    ".pyx",
    ".py",
    ".md",
    ".rst",
}
_REPLACEMENT_NAMES = (
    "Double",
    "Single",
    "CFloat",
    "ComplexDouble",
    "RealDouble",
    "RealT",
)

def _iter_text_files(root):
    for cur, dirs, files in os.walk(root):
        dirs[:] = [d for d in dirs if d not in _SKIP_DIRS]
        for name in files:
            if os.path.splitext(name)[1] in _TEXT_EXTS:
                yield os.path.join(cur, name)

class TestPrecisionAliasRemoval(unittest.TestCase):
    def test_no_removed_names_in_sources_docs_and_tests(self):
        hits = []
        for path in _iter_text_files(PACKAGE_ROOT):
            try:
                with open(path, encoding="utf-8") as f:
                    text = f.read()
            except (UnicodeDecodeError, OSError):
                continue
            for lineno, line in enumerate(text.splitlines(), 1):
                if _REMOVED_RE.search(line):
                    hits.append(
                        f"{os.path.relpath(path, PACKAGE_ROOT)}:{lineno}:{line.strip()}"
                    )
        self.assertEqual(hits, [])

    def test_no_alias_definitions_or_cython_typedefs(self):
        defs = []
        for path in _iter_text_files(PACKAGE_ROOT):
            try:
                with open(path, encoding="utf-8") as f:
                    text = f.read()
            except (UnicodeDecodeError, OSError):
                continue
            for lineno, line in enumerate(text.splitlines(), 1):
                if _REMOVED_RE.search(line):
                    defs.append(
                        f"{os.path.relpath(path, PACKAGE_ROOT)}:{lineno}:{line.strip()}"
                    )
                if re.search(
                    r"\bctypedef\b.*\b(?:" + "|".join(_REMOVED_NAMES) + r")\b", line
                ):
                    defs.append(
                        f"{os.path.relpath(path, PACKAGE_ROOT)}:{lineno}:{line.strip()}"
                    )
        self.assertEqual(defs, [])

    def test_no_replacement_alias_names(self):
        pattern = re.compile(
            r"\b(?:using|typedef)\s+(?:[A-Za-z_][A-Za-z0-9_]*\s+)?"
            r"(" + "|".join(_REPLACEMENT_NAMES) + r")\b"
        )
        hits = []
        for path in _iter_text_files(os.path.join(PACKAGE_ROOT, "qlat_utils")):
            try:
                with open(path, encoding="utf-8") as f:
                    text = f.read()
            except (UnicodeDecodeError, OSError):
                continue
            for lineno, line in enumerate(text.splitlines(), 1):
                if pattern.search(line):
                    hits.append(
                        f"{os.path.relpath(path, PACKAGE_ROOT)}:{lineno}:{line.strip()}"
                    )
        self.assertEqual(hits, [])

    def test_no_runtime_exports(self):
        removed = set(_REMOVED_NAMES)
        self.assertFalse(removed & set(getattr(qu, "__all__", ())))
        self.assertFalse(removed & set(dir(qu)))
        for mod_name in ("types", "lat_data", "c", "everything"):
            try:
                mod = getattr(qu, mod_name)
            except AttributeError:
                continue
            self.assertFalse(removed & set(getattr(mod, "__all__", ())))
            self.assertFalse(removed & set(dir(mod)))
        for name in removed:
            self.assertFalse(hasattr(qu, name))

if __name__ == "__main__":
    unittest.main()
