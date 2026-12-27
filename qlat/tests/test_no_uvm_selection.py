"""Global guard: the removed ``MemType`` name is absent from production.\n
The old guard allowlisted the Uvm support/parser surface and skipped every
``vector_utils`` directory because that was the one intentional legacy Uvm
user.  Both are now gone, so this guard scans *all* active production and
example source roots, including ``vector_utils`` and every FFT/vector example,
and reports any remaining case-insensitive ``uvm`` token (enum names, parser
strings, environment variables, comments or identifiers such as
``q_alignment_uvm``).\n
Test-only rejection assertions (for example ``parse_mem_type_name("uvm")``)
live under the test roots, which are deliberately not part of this production
scan.  The scanner self-checks call ``find_removed_memtype_references`` on small
fixtures and pin line reporting, case-insensitive matching, snake_case
identifiers and ignored unrelated prose so the real-tree scan cannot pass
vacuously.
"""

import os
import re
import unittest

### -------------------------------------------------------------------

TEST_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(os.path.dirname(TEST_DIR))

def has_sibling_root(root_name, repo_root=None):
    """Whether a source root exists in this checkout/build tree.\n
    The qlat Nix install check builds from a qlat-only source tree, so sibling
    package and example roots are optional there; the direct full-tree run has
    all of them and validates the full set of required files.
    """
    if repo_root is None:
        repo_root = REPO_ROOT
    return os.path.isdir(os.path.join(repo_root, root_name))

# Active production and example source roots, including every installed
# auxiliary directory and top-level installed Python file (qlat, qlat-utils,
# qlat-grid, qlat-cps, qlat-ref and every examples-* tree).  Docs are prose and
# tmp/build trees are not active source.  Unlike the old guard, ``vector_utils``
# is NOT skipped and there is no support or test allowlist.
SCAN_ROOTS = (
    "qlat/qlat",
    "qlat/qlat_gpt.py",
    "qlat/qlat_config",
    "qlat/auto_contractor",
    "qlat/qlat_scripts",
    "qlat/bin",
    "qlat-utils/qlat_utils",
    "qlat-utils/qlat_utils_config",
    "qlat-utils/bin",
    "qlat-ref/qlat_ref",
    "qlat-grid",
    "qlat-cps",
    "examples-cpp",
    "examples-cpp-grid",
    "examples-py",
    "examples-py-gpt",
    "examples-py-cps",
)

# Installed bin/ CLI programs (mostly Python) have no filename suffix.
SCAN_EXTENSIONLESS_ROOTS = (
    "qlat/bin",
    "qlat-utils/bin",
)

SKIP_DIR_NAMES = (
    "old",
    "depend-qlat",
    "tmp",
    "__pycache__",
    "qlat-ref",
    "docs",
    ".git",
    "build",
    "result-py-local",
)

SCAN_SUFFIXES = (
    ".h",
    ".hpp",
    ".hh",
    ".c",
    ".cc",
    ".cpp",
    ".cxx",
    ".py",
    ".pyx",
    ".pxd",
    ".pxi",
    ".sh",
)

_REMOVED_UVM_RE = re.compile(r"uvm", flags=re.IGNORECASE)

### -------------------------------------------------------------------

def find_removed_memtype_references(text, label="<input>"):
    """Return descriptions of every case-insensitive ``uvm`` token in text.\n
    The scan intentionally covers comments, docstrings and string literals as
    well as code: the production sources must not mention the removed MemType
    or its environment variables at all.
    """
    offenders = []
    for match in _REMOVED_UVM_RE.finditer(text):
        line = text.count("\n", 0, match.start()) + 1
        offenders.append(
            f"{label}:{line}: references removed MemType token {match.group(0)!r}"
        )
    return offenders

def _rel(path):
    return os.path.relpath(os.path.abspath(path), REPO_ROOT).replace(os.sep, "/")

def iter_scanned_files(repo_root=None):
    """Yield repo-relative POSIX paths of every active production/example file."""
    if repo_root is None:
        repo_root = REPO_ROOT
    for root in SCAN_ROOTS:
        abs_root = os.path.join(repo_root, root)
        if os.path.isfile(abs_root):
            if abs_root.endswith(SCAN_SUFFIXES):
                yield _rel(abs_root)
            continue
        if not os.path.isdir(abs_root):
            continue
        for dirpath, dirnames, filenames in os.walk(abs_root):
            dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES)
            for filename in sorted(filenames):
                is_bin_script = (
                    root in SCAN_EXTENSIONLESS_ROOTS
                    and dirpath == abs_root
                    and "." not in filename
                )
                if not filename.endswith(SCAN_SUFFIXES) and not is_bin_script:
                    continue
                path = os.path.join(dirpath, filename)
                yield _rel(path)

def scan_repo(repo_root=None):
    """Scan all active production/example sources; return ``(scanned, offenders)``."""
    if repo_root is None:
        repo_root = REPO_ROOT
    scanned = []
    offenders = []
    for rel_path in iter_scanned_files(repo_root):
        scanned.append(rel_path)
        path = os.path.join(repo_root, rel_path)
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
        offenders.extend(find_removed_memtype_references(text, rel_path))
    return scanned, offenders

### -------------------------------------------------------------------

class ScannerSelfCheck(unittest.TestCase):
    """Pin the scanner rules so the real-tree scan cannot pass vacuously."""

    def test_scanner_flags_removed_memtype_references(self):
        text = (
            "vector<int> v(4, MemType::Uvm);\n"
            "if (mt == MemType::Uvm) {}\n"
            "x = MemType.Uvm\n"
            'f.set_mem_type("uvm")\n'
            'f.set_mem_type("Uvm")\n'
            "auto n = get_env('q_alignment_uvm');\n"
            "// legacy comment mentions Uvm\n"
            "qlat::vector<ComplexD> quda_gf_default_uvm;\n"
        )
        offenders = find_removed_memtype_references(text, "fixture")
        self.assertEqual(len(offenders), 8, offenders)
        for line in range(1, 9):
            self.assertTrue(
                any(f":{line}:" in offender for offender in offenders),
                f"line {line} not reported: {offenders}",
            )

    def test_scanner_reports_exact_line_numbers(self):
        text = "first\nsecond\n    fourth has q_mem_chunk_size_uvm\n"
        offenders = find_removed_memtype_references(text, "fixture")
        self.assertEqual(len(offenders), 1, offenders)
        self.assertIn("fixture:3:", offenders[0])

    def test_scanner_ignores_unrelated_memory_text(self):
        text = (
            "Cpu, Acc, Both, Comm, CommAcc\n"
            "DataView: memory type must be Cpu or Both; got acc\n"
            "expected one of Cpu, Acc, Both, Comm, CommAcc\n"
        )
        self.assertEqual(find_removed_memtype_references(text), [])

    def test_scan_roots_cover_production_and_examples(self):
        for roots in (
            (
                "qlat/qlat",
                "qlat/qlat_gpt.py",
                "qlat/qlat_config",
                "qlat/auto_contractor",
                "qlat/qlat_scripts",
                "qlat/bin",
            ),
            (
                "qlat-utils/qlat_utils",
                "qlat-utils/qlat_utils_config",
                "qlat-utils/bin",
            ),
            ("qlat-grid",),
            ("qlat-cps",),
            ("examples-cpp",),
            ("examples-cpp-grid",),
            ("examples-py",),
            ("examples-py-gpt",),
            ("examples-py-cps",),
        ):
            with self.subTest(root=roots[0]):
                for root in roots:
                    self.assertIn(root, SCAN_ROOTS)
        self.assertIn("qlat-ref/qlat_ref", SCAN_ROOTS)
        self.assertNotIn("qlat/tests", SCAN_ROOTS)
        self.assertNotIn("vector_utils", SKIP_DIR_NAMES)

    def test_skip_directories_are_nonproduction_only(self):
        for name in (
            "old",
            "depend-qlat",
            "tmp",
            "__pycache__",
            "qlat-ref",
            "docs",
            ".git",
            "build",
            "result-py-local",
        ):
            with self.subTest(name=name):
                self.assertIn(name, SKIP_DIR_NAMES)

### -------------------------------------------------------------------

class RemovedMemtypeAbsentFromProduction(unittest.TestCase):
    """The global guard: no active production source mentions the removed type."""

    def test_real_tree_has_no_removed_memtype_references(self):
        scanned, offenders = scan_repo()
        # Guard against a vacuous pass from a wrong working directory or root.
        self.assertGreater(len(scanned), 100)
        required_files = [
            "qlat/qlat/lib/field-fft.cpp",
            "qlat/qlat/lib/qcd.cpp",
            "qlat/qlat/include/qlat/field.h",
            "qlat/qlat/include/qlat/vector_utils/utils_shift_vecs.h",
        ]
        if has_sibling_root("qlat-utils"):
            required_files.extend(
                [
                    "qlat-utils/qlat_utils/lib/vector.cpp",
                    "qlat-utils/qlat_utils/lib/qacc.cpp",
                ]
            )
        if has_sibling_root("examples-cpp"):
            required_files.append("examples-cpp/fft-shuffle-tests/main.cpp")
        for required in required_files:
            with self.subTest(required=required):
                self.assertIn(required, scanned)
        self.assertEqual(
            offenders,
            [],
            "removed MemType/uvm reference in production or example source:\n"
            + "\n".join(offenders),
        )

    def test_real_tree_scan_covers_vector_utils_and_fft_example(self):
        scanned, _offenders = scan_repo()
        candidates = [
            "qlat/qlat/include/qlat/vector_utils/utils_fft_desc.h",
            "qlat/qlat/include/qlat/vector_utils/utils_shift_vecs.h",
            "qlat/qlat/include/qlat/vector_utils/utils_vector_ptr.h",
            "examples-cpp/fft-shuffle-tests/main.cpp",
        ]
        checked = 0
        for candidate in candidates:
            path = os.path.join(REPO_ROOT, candidate)
            if not os.path.isfile(path):
                continue
            with self.subTest(candidate=candidate):
                self.assertIn(candidate, scanned)
            checked += 1
        self.assertGreater(checked, 0)
        for candidate in (
            "qlat/qlat_gpt.py",
            "qlat/qlat_config/__init__.py",
            "qlat/auto_contractor/__init__.py",
            "qlat/qlat_scripts/v1/__init__.py",
            "qlat/bin/qlat-config",
            "qlat/bin/bind-gpu-qlat.sh",
            "qlat-utils/qlat_utils_config/__init__.py",
            "qlat-utils/bin/qar",
            "qlat-ref/qlat_ref/__init__.py",
        ):
            path = os.path.join(REPO_ROOT, candidate)
            if os.path.isfile(path):
                self.assertIn(candidate, scanned)

if __name__ == "__main__":
    unittest.main()
