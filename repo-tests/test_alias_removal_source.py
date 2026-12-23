"""
Repository-level source guards for the removed bare precision aliases.\n
Precision names must always be explicit: RealD, RealF, ComplexD, ComplexF.
No alias definitions, cimports or replacement aliases are allowed in the
package sources, tests or docs.  These source scans inspect the whole checkout
and moved from qlat/tests/test_alias_removal.py to repo-tests/.
"""

import re
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _repo_helpers import REPO_ROOT

_ALIAS_NAMES = ("Re" + "al", "Com" + "plex")
_COMPLEX_NAME = "Com" + "plex"
_ALIAS_RE = re.compile(r"\b(" + "|".join(_ALIAS_NAMES) + r")\b")
_DEFINITION_RE = re.compile(
    r"\b(?:ctypedef|typedef|using)\b[^\n;]*\b(?:" + "|".join(_ALIAS_NAMES) + r")\b"
)
_QUDA_ALLOWED_FILE = Path("qlat/qlat/include/qlat/vector_utils/quda_para.h")
_QUDA_ALLOWED_SNIPPETS = (
    "std::is_same_v<quda::" + _COMPLEX_NAME + ", std::complex<double>>",
    "using ComplexD = quda::" + _COMPLEX_NAME + ";",
)

def _source_roots(include_docs):
    root = REPO_ROOT
    roots = [
        root / "qlat" / "qlat",
        root / "qlat-utils" / "qlat_utils",
        root / "qlat-ref" / "qlat_ref",
        root / "qlat-grid" / "qlat_grid",
        root / "qlat-cps" / "qlat_cps",
        root / "qlat" / "tests",
        root / "qlat-utils" / "tests",
        root / "qlat-ref" / "tests",
        root / "qlat-grid" / "tests",
        root / "qlat-cps" / "tests",
        root / "repo-tests",
        root / "examples-py",
        root / "examples-cpp",
    ]
    if include_docs:
        roots.append(root / "docs")
    return roots

class TestNoBareRealComplexAliases(unittest.TestCase):
    def test_python_cython_docs_sources_have_no_alias_identifiers(self):
        root = REPO_ROOT
        roots = _source_roots(include_docs=True)
        checked = 0
        problems = []
        allowed_file = root / _QUDA_ALLOWED_FILE
        allowed_counts = {snippet: 0 for snippet in _QUDA_ALLOWED_SNIPPETS}
        for base in roots:
            if not base.is_dir():
                continue
            for path in sorted(base.rglob("*")):
                if not path.is_file():
                    continue
                if path.suffix not in (
                    ".py",
                    ".pyx",
                    ".pxd",
                    ".md",
                    ".rst",
                    ".h",
                    ".hpp",
                    ".cpp",
                    ".cc",
                    ".cxx",
                    ".c",
                ):
                    continue
                try:
                    text = path.read_text(encoding="utf-8")
                except (UnicodeDecodeError, OSError):
                    continue
                checked += 1
                if path == allowed_file:
                    for snippet in _QUDA_ALLOWED_SNIPPETS:
                        allowed_counts[snippet] += text.count(snippet)
                        text = text.replace(snippet, "")
                for match in _ALIAS_RE.finditer(text):
                    line = text.count("\n", 0, match.start()) + 1
                    problems.append(
                        f"{path.relative_to(root)}:{line}: {match.group(0)}"
                    )
        self.assertGreater(checked, 0)
        if allowed_file.is_file():
            for snippet, count in allowed_counts.items():
                self.assertEqual(
                    count,
                    1,
                    f"expected exactly one allowed QUDA protocol token {snippet!r}",
                )
        else:
            self.fail("QUDA allowlist file is missing")
        self.assertEqual(
            problems, [], "bare precision alias identifiers found: " + repr(problems)
        )

    def test_no_alias_definition_exports(self):
        root = REPO_ROOT
        roots = _source_roots(include_docs=False)
        problems = []
        allowed_file = root / _QUDA_ALLOWED_FILE
        for base in roots:
            if not base.is_dir():
                continue
            for path in sorted(base.rglob("*")):
                if not path.is_file() or path.suffix not in (
                    ".py",
                    ".pyx",
                    ".pxd",
                    ".h",
                    ".hpp",
                    ".cpp",
                    ".cc",
                    ".cxx",
                    ".c",
                ):
                    continue
                try:
                    text = path.read_text(encoding="utf-8")
                except (UnicodeDecodeError, OSError):
                    continue
                if path == allowed_file:
                    for snippet in _QUDA_ALLOWED_SNIPPETS:
                        text = text.replace(snippet, "")
                for match in _DEFINITION_RE.finditer(text):
                    line = text.count("\n", 0, match.start()) + 1
                    problems.append(
                        f"{path.relative_to(root)}:{line}: {match.group(0)}"
                    )
        self.assertEqual(problems, [], "alias definitions found: " + repr(problems))

if __name__ == "__main__":
    unittest.main()
