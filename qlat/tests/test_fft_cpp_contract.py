"""Compile and run the direct Field-erased FFT/split/merge C++ contract.\n
This mirrors the installed-package C++ contract harness style of
``test_geometry_cow.py`` but deliberately does not skip: the lead's validation
contract requires the C++ compile/run probe to fail loudly when the compiler,
headers or libraries are unavailable, or when the erased API regresses.
"""

import os
import re
import shlex
import subprocess
import tempfile
import unittest

import qlat as q

from .test_geometry_cow import (
    find_cxx,
    find_eigen_include_dirs,
    find_include_and_lib_dirs,
    find_mpi_compile_flags,
)

CPP_SOURCE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "test_fft_cpp_contract.cpp"
)
SOURCE_PACKAGE_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "qlat"
)

def _strip_cpp_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    lines = []
    for line in text.splitlines():
        if "//" in line:
            line = line.split("//", 1)[0]
        lines.append(line)
    return "\n".join(lines)

def _read_source(relative_path):
    with open(os.path.join(SOURCE_PACKAGE_DIR, relative_path), encoding="utf-8") as f:
        return _strip_cpp_comments(f.read())

def _function_body(source, name):
    """Return the first definition body for ``name`` in comment-stripped C++."""
    pattern = re.compile(r"\b" + re.escape(name) + r"\s*\(")
    for match in pattern.finditer(source):
        # Find the matching closing parenthesis of the parameter list.
        depth = 0
        pos = match.end() - 1
        quote = None
        while pos < len(source):
            ch = source[pos]
            if quote is not None:
                if ch == "\\":
                    pos += 2
                    continue
                if ch == quote:
                    quote = None
            elif ch in ('"', "'"):
                quote = ch
            elif ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0:
                    break
            pos += 1
        if depth != 0:
            continue
        # A definition has an opening brace before any terminating semicolon.
        cursor = pos + 1
        brace = None
        quote = None
        while cursor < len(source):
            ch = source[cursor]
            if quote is not None:
                if ch == "\\":
                    cursor += 2
                    continue
                if ch == quote:
                    quote = None
            elif ch in ('"', "'"):
                quote = ch
            elif ch == ";":
                break
            elif ch == "{":
                brace = cursor
                break
            cursor += 1
        if brace is None:
            continue
        depth = 0
        cursor = brace
        quote = None
        while cursor < len(source):
            ch = source[cursor]
            if quote is not None:
                if ch == "\\":
                    cursor += 2
                    continue
                if ch == quote:
                    quote = None
            elif ch in ('"', "'"):
                quote = ch
            elif ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    return source[brace + 1 : cursor]
            cursor += 1
    raise AssertionError(f"could not locate function definition: {name}")

def _uvm_non_detection_tokens(text):
    """Return MemType::Uvm tokens that are not simple input-policy comparisons."""
    offenders = []
    for match in re.finditer(r"MemType::Uvm", text):
        before = text[max(0, match.start() - 40) : match.start()]
        after = text[match.end() : match.end() + 40]
        if re.search(r"(?:==|!=)\s*$", before):
            continue
        if re.match(r"\s*(?:==|!=)", after):
            continue
        offenders.append(match.group(0))
    return offenders

class TestFftMemoryPolicySourceGuards(unittest.TestCase):
    """Precise no-Uvm guards for the new FFT path only.\n
    Generic SelectedShuffle/field-ops fallbacks outside the FFT path keep their
    legacy metadata helpers; the function lists below are exactly the new FFT
    path (FFT entry/boundary/normalization, direct plan builder, block fast
    path/dest helpers, and explicit-target split/merge functions).
    """

    def assert_no_uvm_tokens(self, path, function_names):
        source = _read_source(path)
        for name in function_names:
            body = _function_body(source, name)
            offenders = _uvm_non_detection_tokens(body)
            self.assertEqual(
                offenders,
                [],
                f"{path}:{name} allocates/selects MemType::Uvm",
            )

    def test_field_fft_path_no_uvm(self):
        path = os.path.join("lib", "field-fft.cpp")
        names = [
            "fft_full_field_acc_data",
            "fft_full_field_dir_acc",
            "fft_full_field_prefix_acc",
            "fft_scale_field_nosync",
            "get_fft_memory_policy",
            "make_fft_owned_field",
            "init_fft_field",
            "fft_complex_fields_impl",
            "fft_complex_fields",
        ]
        self.assert_no_uvm_tokens(path, names)

    def test_fft_plan_and_block_path_no_uvm(self):
        path = os.path.join("lib", "selected-shuffle.cpp")
        names = [
            "resolve_shuffle_dest_mem_type",
            "init_shuffle_dest",
            "reuse_shuffle_dest",
            "allocate_block_shuffle_dest",
            "allocate_block_shuffle_back_dest",
            "check_fft_block_source",
            "run_fft_block_forward",
            "run_fft_block_back",
            "set_selected_shuffle_plan_fft_fields",
        ]
        self.assert_no_uvm_tokens(path, names)
        plan_body = _function_body(
            _read_source(path), "set_selected_shuffle_plan_fft_fields"
        )
        self.assertNotIn("get_metadata_mem_type", plan_body)
        self.assertNotIn("shuffle_selected_points", plan_body)
        for helper in (
            "resolve_shuffle_dest_mem_type",
            "init_shuffle_dest",
            "reuse_shuffle_dest",
            "allocate_block_shuffle_dest",
            "allocate_block_shuffle_back_dest",
            "check_fft_block_source",
            "run_fft_block_forward",
            "run_fft_block_back",
        ):
            body = _function_body(_read_source(path), helper)
            self.assertNotIn("get_metadata_mem_type", body)

    def test_split_merge_path_no_uvm(self):
        path = os.path.join("lib", "field-ops.cpp")
        names = [
            "resolve_split_merge_output_mem_type",
            "resolve_merge_output_mem_type",
            "split_fields_typed",
            "merge_fields_typed",
            "merge_fields_ms_typed",
            "split_fields_impl",
            "merge_fields_to_mem_type",
            "merge_fields_impl",
            "split_fields",
            "merge_fields",
            "merge_fields_scaled",
            "merge_fields_ms",
        ]
        self.assert_no_uvm_tokens(path, names)

class TestFftCppContract(unittest.TestCase):
    def test_fft_cpp_contract(self):
        self.assertTrue(
            os.path.isfile(CPP_SOURCE),
            f"C++ contract source missing: {CPP_SOURCE}",
        )
        compiler = find_cxx()
        self.assertIsNotNone(
            compiler,
            "no C++ compiler available for the FFT C++ contract test",
        )
        include_dirs, lib_dirs = find_include_and_lib_dirs()
        qlat_header = os.path.join(include_dirs[0], "qlat", "qlat.h")
        libqlat = os.path.join(lib_dirs[0], "libqlat.so")
        libutils = os.path.join(lib_dirs[1], "libqlat-utils.so")
        self.assertTrue(
            os.path.isfile(qlat_header),
            f"qlat C++ headers not available at {qlat_header}",
        )
        self.assertTrue(
            os.path.isfile(libqlat),
            f"libqlat.so not available at {libqlat}",
        )
        self.assertTrue(
            os.path.isfile(libutils),
            f"libqlat-utils.so not available at {libutils}",
        )
        # Additional installed-environment include roots (Grid/Eigen, etc.).
        qlat_package = os.path.dirname(os.path.abspath(q.__file__))
        env_root = os.path.abspath(os.path.join(qlat_package, "..", "..", "..", ".."))
        extra_includes = []
        for candidate in (
            os.path.join(env_root, "include"),
            os.path.join(env_root, "include", "Grid"),
        ):
            if os.path.isdir(candidate) and candidate not in include_dirs:
                extra_includes.append(candidate)
        include_dirs = include_dirs + extra_includes
        include_dirs = include_dirs + [
            d for d in find_eigen_include_dirs() if d not in include_dirs
        ]
        with tempfile.TemporaryDirectory(prefix="qlat-fft-contract-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "fft-contract")
            command = list(compiler) + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
            ]
            command += [f"-I{d}" for d in include_dirs]
            command += find_mpi_compile_flags()
            command += [CPP_SOURCE]
            command += [f"-L{d}" for d in lib_dirs]
            command += [f"-Wl,-rpath,{d}" for d in lib_dirs]
            command += [
                "-lqlat",
                "-lqlat-utils",
                "-lmpi",
                "-lz",
                "-lfftw3",
                "-lfftw3_threads",
                "-o",
                executable,
            ]
            compiled = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=240,
            )
            self.assertEqual(
                compiled.returncode,
                0,
                "FFT C++ contract compilation failed:\n"
                f"command: {shlex.join(command)}\n"
                f"stdout:\n{compiled.stdout}\n"
                f"stderr:\n{compiled.stderr}",
            )
            env = os.environ.copy()
            old_ld_path = env.get("LD_LIBRARY_PATH")
            env["LD_LIBRARY_PATH"] = ":".join(lib_dirs) + (
                ":" + old_ld_path if old_ld_path else ""
            )
            result = subprocess.run(
                [executable],
                capture_output=True,
                text=True,
                timeout=180,
                env=env,
            )
            self.assertEqual(
                result.returncode,
                0,
                "FFT C++ contract checks failed:\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}",
            )
            self.assertIn(
                "CHECK: fft C++ contract passed",
                result.stdout + result.stderr,
                f"missing success marker\nstdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}",
            )

if __name__ == "__main__":
    unittest.main()
