"""Global guard: no code outside ``vector_utils`` selects ``MemType::Uvm``.\n
The memory policy makes ``MemType::Cpu`` the default in every build and bans
*explicit* Uvm selection outside the legacy ``vector_utils`` implementation:\n
* ``set_mem_type(MemType::Uvm)``, ``vector(..., MemType::Uvm)``,
  ``return MemType::Uvm`` and the Python ``set_mem_type("uvm")`` spellings are
  forbidden in production sources, tests and examples;
* the Uvm *name* must still be supportable: the enum, ``show()``/parser
  functions, low-level qlat-utils memory/vector support (including the
  ``DataView`` legacy acceptance and the ``LatData`` host-only staging), and
  tests/examples that deliberately exercise legacy-Uvm compatibility are
  allowlisted below;
* comparisons such as ``mt == MemType::Uvm`` are allowed anywhere: they only
  inspect an existing label (e.g. legacy input handling in the FFT path).\n
The scan strips comments and string literals before looking for
``MemType::Uvm`` / ``MemType.Uvm`` tokens so prose and documentation mentions
are never flagged, and then inspects standalone string literals for the exact
``"uvm"`` spelling.  The real-tree test scans every active source root and
asserts the offender list is empty; the scanner self-checks pin the lexer and
context rules so the guard cannot pass vacuously.
"""

import fnmatch
import os
import re
import unittest

### -------------------------------------------------------------------

TEST_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(os.path.dirname(TEST_DIR))

def has_sibling_root(root_name, repo_root=None):
    """Whether a sibling source tree (e.g. qlat-utils) is present.\n
    The qlat Nix install check builds from a qlat-only source tree, so sibling
    package trees are optional there; the direct full-tree run has all of
    them and validates the full allowlist and required-file coverage.
    """
    if repo_root is None:
        repo_root = REPO_ROOT
    return os.path.isdir(os.path.join(repo_root, root_name))

# Active source roots.  ``qlat-ref`` is a pure-NumPy reference package, docs
# are prose, ``tmp``/``application*``/``old``/build trees are not active
# source, and the low-level ``vector_utils`` implementation is the one
# intentional user of Uvm selection.
SCAN_ROOTS = (
    "qlat/qlat",
    "qlat-utils/qlat_utils",
    "qlat-grid",
    "qlat-cps",
    "qlat/tests",
    "examples-cpp",
    "examples-cpp-grid",
    "examples-py",
    "examples-py-gpt",
    "examples-py-cps",
)

SKIP_DIR_NAMES = (
    "vector_utils",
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

C_SUFFIXES = (".h", ".hpp", ".hh", ".c", ".cc", ".cpp", ".cxx")
PY_SUFFIXES = (".py", ".pyx", ".pxd", ".pxi")
SCAN_SUFFIXES = C_SUFFIXES + PY_SUFFIXES

# This module is the scanner itself: its small self-check fixtures contain
# intentional "uvm" literals, so it is never scanned against itself.
SELF_REL = "qlat/tests/test_no_uvm_selection.py"

# Support/enum/parse/show and low-level qlat-utils memory/vector files: the
# enum value must exist, ``show``/``read_mem_type``/the Cython name parser
# must round-trip ``uvm``, and the memory/DataView/LatData compatibility
# layers must accept a legacy Uvm label.  None of these files *selects* Uvm
# for a new user container; they are the support surface the ban relies on.
SUPPORT_ALLOWLIST = (
    "qlat-utils/qlat_utils/include/qlat-utils/qacc.h",
    "qlat-utils/qlat_utils/include/qlat-utils/qacc-func.h",
    "qlat-utils/qlat_utils/include/qlat-utils/vector.h",
    "qlat-utils/qlat_utils/include/qlat-utils/memory.h",
    "qlat-utils/qlat_utils/include/qlat-utils/memory-device.h",
    "qlat-utils/qlat_utils/include/qlat-utils/data-view.h",
    "qlat-utils/qlat_utils/include/qlat-utils/lat-data.h",
    "qlat-utils/qlat_utils/include/qlat-utils/lat-data-func.h",
    "qlat-utils/qlat_utils/lib/qacc.cpp",
    "qlat-utils/qlat_utils/lib/vector.cpp",
    "qlat-utils/qlat_utils/lib/memory-internal.h",
    "qlat-utils/qlat_utils/lib/data-view.cpp",
    "qlat-utils/qlat_utils/lib/lat-data*.cpp",
    "qlat-utils/qlat_utils/lib/lat-data*.h",
    "qlat-utils/qlat_utils/everything.pxd",
    "qlat-utils/qlat_utils/types.pyx",
    "qlat-utils/qlat_utils/types.pxd",
    "qlat-utils/qlat_utils/lat_data.pyx",
    "qlat-utils/qlat_utils/lat_data.pxd",
)

# Tests and examples that deliberately exercise legacy-Uvm compatibility:
# the C++ FFT/split/merge contract and its example feed explicit Uvm inputs
# through the public API, and the Python ``test_mem_type_api`` module pins the
# supported ``set_mem_type("uvm")`` label round-trip and view behavior.
COMPATIBILITY_TEST_ALLOWLIST = (
    "qlat/tests/test_fft_cpp_contract.cpp",
    "qlat/tests/test_mem_type_api.py",
    "qlat/tests/test_memory_policy.py",
    "examples-cpp/fft-shuffle-tests/main.cpp",
)

ALLOWLIST_PATTERNS = SUPPORT_ALLOWLIST + COMPATIBILITY_TEST_ALLOWLIST

### -------------------------------------------------------------------

def _c_lex(text):
    """Strip C/C++ comments and string/char literals.\n
    Returns ``(code, strings)`` where ``code`` has every comment and literal
    replaced by spaces (newlines preserved, so line numbers still match) and
    ``strings`` is a list of ``(line, value, is_raw)`` tuples for every string
    and character literal.
    """
    code = list(text)
    strings = []
    n = len(text)
    line = 1
    i = 0
    #
    def blank(start, end):
        for k in range(start, end):
            if code[k] != "\n":
                code[k] = " "
    #
    while i < n:
        ch = text[i]
        if ch == "\n":
            line += 1
            i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "/":
            start = i
            while i < n and text[i] != "\n":
                i += 1
            blank(start, i)
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "*":
            start = i
            i += 2
            while i < n and not (text[i] == "*" and i + 1 < n and text[i + 1] == "/"):
                if text[i] == "\n":
                    line += 1
                i += 1
            i = min(i + 2, n)
            blank(start, i)
            continue
        # C++ raw string literal: R"delim( ... )delim"
        if (
            ch == "R"
            and i + 1 < n
            and text[i + 1] == '"'
            and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_"))
        ):
            start = i
            start_line = line
            j = i + 2
            while j < n and text[j] != "(" and text[j] != "\n":
                j += 1
            if j < n and text[j] == "(":
                delim = text[i + 2 : j]
                end_marker = ")" + delim + '"'
                k = j + 1
                while k < n and not text[k:].startswith(end_marker):
                    if text[k] == "\n":
                        line += 1
                    k += 1
                value_start = j + 1
                value_end = k
                if k < n:
                    k += len(end_marker)
                strings.append((start_line, text[value_start:value_end], True))
                i = k
                blank(start, i)
                continue
        if ch in ('"', "'"):
            quote = ch
            start = i
            start_line = line
            i += 1
            value = []
            while i < n:
                c = text[i]
                if c == "\\" and i + 1 < n:
                    nxt = text[i + 1]
                    if nxt == "\n":
                        line += 1
                    else:
                        value.append(nxt)
                    i += 2
                    continue
                if c == quote:
                    i += 1
                    break
                if c == "\n":
                    # Ordinary C/C++ literals cannot span lines; stop so a
                    # stray apostrophe cannot swallow the rest of the file.
                    break
                value.append(c)
                i += 1
            strings.append((start_line, "".join(value), False))
            blank(start, i)
            continue
        i += 1
    return "".join(code), strings

def _py_lex(text):
    """Strip Python/Cython comments and string literals.\n
    Triple-quoted strings (docstrings) are ignored for the ``"uvm"`` literal
    guard; single-line string literals are reported.  Newlines are preserved
    in the stripped code so line numbers still match.
    """
    code = list(text)
    strings = []
    n = len(text)
    line = 1
    i = 0
    #
    def blank(start, end):
        for k in range(start, end):
            if code[k] != "\n":
                code[k] = " "
    #
    while i < n:
        ch = text[i]
        if ch == "\n":
            line += 1
            i += 1
            continue
        if ch == "#":
            start = i
            while i < n and text[i] != "\n":
                i += 1
            blank(start, i)
            continue
        if ch in ('"', "'"):
            quote = ch
            triple = text[i : i + 3] == quote * 3
            start = i
            start_line = line
            i += 3 if triple else 1
            value = []
            while i < n:
                if triple and text[i : i + 3] == quote * 3:
                    i += 3
                    break
                c = text[i]
                if c == "\\" and i + 1 < n:
                    if text[i + 1] == "\n":
                        line += 1
                    else:
                        value.append(text[i + 1])
                    i += 2
                    continue
                if not triple and c == quote:
                    i += 1
                    break
                if not triple and c == "\n":
                    break
                if c == "\n":
                    line += 1
                value.append(c)
                i += 1
            if not triple:
                strings.append((start_line, "".join(value)))
            blank(start, i)
            continue
        i += 1
    return "".join(code), strings

def _strip_source(text, suffix):
    if suffix in PY_SUFFIXES:
        return _py_lex(text)
    return _c_lex(text)

_UVM_TOKEN_RE = re.compile(r"\bMemType\s*(?:::|\.)\s*Uvm\b")
_COMPARE_BEFORE_RE = re.compile(r"(?:==|!=)\s*$")
_COMPARE_AFTER_RE = re.compile(r"^\s*(?:==|!=)")

def find_offenders(text, suffix, label="<input>"):
    """Return a list of human-readable offender descriptions.\n
    ``suffix`` selects the lexer (``.py``/``.pyx``/``.pxd``/``.pxi`` or a
    C/C++ suffix).  Comments and docstrings are ignored; Uvm *comparisons*
    are allowed; standalone ``"uvm"``/``'uvm'`` literals are flagged.
    """
    code, strings = _strip_source(text, suffix)
    offenders = []
    for match in _UVM_TOKEN_RE.finditer(code):
        before = code[max(0, match.start() - 40) : match.start()]
        after = code[match.end() : match.end() + 40]
        if _COMPARE_BEFORE_RE.search(before) or _COMPARE_AFTER_RE.match(after):
            continue
        line = code.count("\n", 0, match.start()) + 1
        offenders.append(
            f"{label}:{line}: selects {match.group(0)!r} outside a comparison"
        )
    for entry in strings:
        line, value = entry[0], entry[1]
        if value.lower() == "uvm":
            offenders.append(
                f"{label}:{line}: uses the standalone Uvm string literal {value!r}"
            )
    return offenders

### -------------------------------------------------------------------

def _rel(path):
    return os.path.relpath(os.path.abspath(path), REPO_ROOT).replace(os.sep, "/")

def is_allowlisted(rel_path):
    """Whether a repo-relative POSIX path is an allowed Uvm reference."""
    rel_path = rel_path.replace(os.sep, "/")
    if "/vector_utils/" in "/" + rel_path + "/":
        return True
    return any(fnmatch.fnmatchcase(rel_path, pattern) for pattern in ALLOWLIST_PATTERNS)

def iter_scanned_files(repo_root=None):
    """Yield repo-relative POSIX paths of every active source file."""
    if repo_root is None:
        repo_root = REPO_ROOT
    for root in SCAN_ROOTS:
        abs_root = os.path.join(repo_root, root)
        if not os.path.isdir(abs_root):
            continue
        for dirpath, dirnames, filenames in os.walk(abs_root):
            dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES)
            for filename in sorted(filenames):
                if not filename.endswith(SCAN_SUFFIXES):
                    continue
                path = os.path.join(dirpath, filename)
                yield _rel(path)

def scan_repo(repo_root=None):
    """Scan all active sources and return ``(scanned, offenders)``."""
    if repo_root is None:
        repo_root = REPO_ROOT
    scanned = []
    offenders = []
    for rel_path in iter_scanned_files(repo_root):
        scanned.append(rel_path)
        if rel_path == SELF_REL or is_allowlisted(rel_path):
            continue
        path = os.path.join(repo_root, rel_path)
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
        suffix = os.path.splitext(rel_path)[1]
        offenders.extend(find_offenders(text, suffix, rel_path))
    return scanned, offenders

### -------------------------------------------------------------------

class ScannerSelfCheck(unittest.TestCase):
    """Pin the lexer/context rules so the real-tree scan cannot be vacuous."""

    def test_c_comments_and_plain_strings_are_ignored(self):
        text = (
            "// set_mem_type(MemType::Uvm);\n"
            "/* vector<RealD> v(4, MemType::Uvm); */\n"
            'const char* s = "MemType::Uvm";\n'
            'const char* t = "set_mem_type(MemType::Uvm)";\n'
        )
        self.assertEqual(find_offenders(text, ".cpp"), [])

    def test_python_comments_docstrings_and_strings_are_ignored(self):
        text = (
            "# q.set_mem_type(MemType.Uvm)\n"
            '"""A docstring mentioning "uvm" and set_mem_type("uvm")."""\n'
            "s = 'MemType.Uvm is prose'\n"
        )
        self.assertEqual(find_offenders(text, ".py"), [])

    def test_c_uvm_comparisons_are_allowed(self):
        for expression in (
            "if (mt == MemType::Uvm) {}",
            "if (mt != MemType::Uvm) {}",
            "if (MemType::Uvm == mt) {}",
            "if (MemType::Uvm != mt) {}",
            "if (get_eff_mem_type(mt) == MemType::Uvm and x) {}",
        ):
            with self.subTest(expression=expression):
                self.assertEqual(find_offenders(expression + "\n", ".cpp"), [])

    def test_python_uvm_comparisons_are_allowed(self):
        for expression in (
            "if mt == MemType.Uvm:\n    pass\n",
            "if mt != MemType.Uvm:\n    pass\n",
            "if MemType.Uvm == mt:\n    pass\n",
        ):
            with self.subTest(expression=expression):
                self.assertEqual(find_offenders(expression, ".py"), [])

    def test_c_uvm_selections_are_flagged(self):
        for statement in (
            "f.set_mem_type(MemType::Uvm);\n",
            "vector<RealD> v(4, MemType::Uvm);\n",
            "return MemType::Uvm;\n",
            "MemType mt = MemType::Uvm;\n",
            "switch (mt) { case MemType::Uvm: break; }\n",
            "set_mem_type(MemType :: Uvm);\n",
        ):
            with self.subTest(statement=statement):
                offenders = find_offenders(statement, ".cpp")
                self.assertEqual(len(offenders), 1, offenders)

    def test_python_uvm_selections_and_literals_are_flagged(self):
        for statement in (
            "f.set_mem_type(MemType.Uvm)\n",
            "x = MemType.Uvm\n",
            'f.set_mem_type("uvm")\n',
            "f.set_mem_type('uvm')\n",
            'value = "Uvm"\n',
        ):
            with self.subTest(statement=statement):
                offenders = find_offenders(statement, ".py")
                self.assertGreaterEqual(len(offenders), 1, offenders)

    def test_scan_ignores_vector_utils_and_docs(self):
        self.assertTrue(
            is_allowlisted("qlat/qlat/include/qlat/vector_utils/utils_fft_desc.h")
        )
        self.assertTrue(is_allowlisted("qlat/tests/test_mem_type_api.py"))
        self.assertTrue(is_allowlisted("qlat-utils/qlat_utils/lib/qacc.cpp"))
        self.assertFalse(is_allowlisted("qlat/qlat/lib/qcd.cpp"))
        self.assertFalse(is_allowlisted("qlat/tests/test_no_uvm_selection.py"))
        self.assertFalse(is_allowlisted("examples-py/foo.py"))

    def test_skip_directories_are_not_scanned(self):
        self.assertIn("vector_utils", SKIP_DIR_NAMES)
        self.assertIn("old", SKIP_DIR_NAMES)
        self.assertIn("tmp", SKIP_DIR_NAMES)
        self.assertIn("depend-qlat", SKIP_DIR_NAMES)

    def test_allowlist_support_files_exist(self):
        missing = []
        checked = []
        for pattern in ALLOWLIST_PATTERNS:
            root = pattern.split("/", 1)[0]
            if not has_sibling_root(root):
                # Sibling package trees are absent in the qlat-only nix
                # source build; only validate allowlist entries for trees
                # that are actually present.
                continue
            checked.append(pattern)
            matches = []
            base = os.path.dirname(pattern)
            abs_base = os.path.join(REPO_ROOT, base)
            leaf = os.path.basename(pattern)
            if os.path.isdir(abs_base):
                matches = [
                    name
                    for name in os.listdir(abs_base)
                    if fnmatch.fnmatchcase(name, leaf)
                ]
            if not matches:
                missing.append(pattern)
        if not checked:
            self.skipTest(
                "no sibling source trees present in this build; "
                "allowlist existence not checkable"
            )
        self.assertEqual(missing, [], f"stale allowlist entries: {missing}")

class NoUvmSelectionInTree(unittest.TestCase):
    """The global guard: no active source selects Uvm outside the allowlist."""

    def test_real_tree_has_no_uvm_selections(self):
        scanned, offenders = scan_repo()
        # Guard against a vacuous pass from a wrong working directory or root.
        self.assertGreater(len(scanned), 100)
        required_files = [
            "qlat/qlat/lib/field-fft.cpp",
            "qlat/qlat/lib/qcd.cpp",
            "qlat/qlat/include/qlat/field.h",
            "qlat/tests/test_memory_policy.py",
        ]
        if has_sibling_root("qlat-utils"):
            required_files.extend(
                [
                    "qlat-utils/qlat_utils/lib/vector.cpp",
                    "qlat-utils/qlat_utils/lib/qacc.cpp",
                ]
            )
        for required in required_files:
            if not os.path.isfile(os.path.join(REPO_ROOT, required)):
                continue
            self.assertIn(required, scanned)
        self.assertEqual(
            offenders,
            [],
            "explicit MemType::Uvm selection outside vector_utils/"
            "allowlist:\n" + "\n".join(offenders),
        )

    def test_fft_legacy_uvm_input_detection_is_only_a_comparison(self):
        path = os.path.join(REPO_ROOT, "qlat/qlat/lib/field-fft.cpp")
        with open(path, "r", encoding="utf-8") as f:
            text = f.read()
        self.assertIn("get_eff_mem_type", text)
        # The FFT path may inspect a legacy Uvm input ...
        code, _ = _strip_source(text, ".cpp")
        self.assertRegex(code, r"get_eff_mem_type\([^\n]*\)\s*==\s*MemType::Uvm")
        # ... but must not request Uvm anywhere.
        self.assertEqual(find_offenders(text, ".cpp", path), [])

    def test_no_uvm_string_literal_in_production_sources(self):
        # Outside allowlisted support/parser files and tests, a standalone
        # "uvm" literal has no legitimate production use.
        _, offenders = scan_repo()
        literal = [o for o in offenders if "string literal" in o]
        self.assertEqual(
            literal,
            [],
            "standalone uvm string literal in production code:\n" + "\n".join(literal),
        )

if __name__ == "__main__":
    unittest.main()
