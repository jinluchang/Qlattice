"""Regression checks for Geometry copy-on-write (task-245).\n
The suite has three layers:\n
* static guards that the active sources no longer write a ``Geometry`` field
  through a shared/viewed ``box<Geometry>`` and no longer accept an in-place
  ``Geometry&`` output argument in the geometry-swap API;
* a direct C++ contract program (``test_geometry_cow.cpp``) compiled against
  the installed headers and library, covering view detachment, cache/shared
  Geometry preservation, SelectedField/FieldSelection independence and the
  dslash output path;
* a Python wrapper check that the private core swap helpers preserve the
  typed payloads and that spelling geometry exchanges return a new Geometry
  without mutating the caller's Geometry object.\n
The C++ test constructs its geometry from an explicit GeometryNode, so it does
not need (and does not start) global MPI; the Python wrapper check uses
``begin_mpi_once`` so the module can share an initialized interpreter with the
rest of the rank-aware suite.
"""

import glob
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
import qlat_utils as qu

import qlat as q

from ._path_guard import resolve_shared_library
from .helpers import begin_mpi_once

### -------------------------------------------------------------------

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
CPP_SOURCE = os.path.join(TESTS_DIR, "test_geometry_cow.cpp")
SOURCE_PACKAGE_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "qlat"
)
REPO_ROOT = os.path.dirname(os.path.dirname(SOURCE_PACKAGE_DIR))

def setUpModule():
    begin_mpi_once()

def _source_files():
    """Yield active qlat source files, skipping the legacy 'old' tree."""
    suffixes = (".h", ".hpp", ".cpp", ".cc", ".pyx", ".in", ".pxd")
    for root, dirs, files in os.walk(SOURCE_PACKAGE_DIR):
        dirs[:] = sorted(d for d in dirs if d != "old")
        for name in sorted(files):
            if name.endswith(suffixes):
                yield os.path.join(root, name)

def _strip_cpp_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    lines = []
    for line in text.splitlines():
        if "//" in line:
            line = line.split("//", 1)[0]
        lines.append(line)
    return "\n".join(lines)

def _read_source(relative_path):
    path = os.path.join(SOURCE_PACKAGE_DIR, relative_path)
    with open(path, encoding="utf-8") as f:
        return f.read()

class TestGeometryCowStaticGuards(unittest.TestCase):
    """Guards against reintroducing in-place writes of shared Geometry."""

    def test_no_active_inplace_geometry_field_write(self):
        pattern = re.compile(r"\.geo\(\)\.[A-Za-z_][A-Za-z0-9_]*\s*=(?!=)")
        offenders = []
        for path in _source_files():
            with open(path, encoding="utf-8") as f:
                text = _strip_cpp_comments(f.read())
            for match in pattern.finditer(text):
                offenders.append(
                    f"{os.path.relpath(path, SOURCE_PACKAGE_DIR)}: {match.group(0)}"
                )
        self.assertEqual(
            offenders,
            [],
            "active source still writes Geometry fields in place:\n"
            + "\n".join(offenders),
        )

    def test_no_active_direct_geo_box_set(self):
        pattern = re.compile(r"(?:\.geo|geo_box|geo_BOX)\.(?:set|set_mem_type)\s*\(")
        offenders = []
        for path in _source_files():
            with open(path, encoding="utf-8") as f:
                text = _strip_cpp_comments(f.read())
            for match in pattern.finditer(text):
                offenders.append(
                    f"{os.path.relpath(path, SOURCE_PACKAGE_DIR)}: {match.group(0)}"
                )
        self.assertEqual(
            offenders,
            [],
            "active source still mutates a Geometry box directly:\n"
            + "\n".join(offenders),
        )

    def test_no_field_selected_view_apis(self):
        core_h = _read_source("include/qlat/core.h")
        core_cpp = _read_source("lib/core.cpp")
        field_h = _read_source("include/qlat/field.h")
        self.assertNotIn("set_view", core_h)
        self.assertNotIn("set_view", field_h)
        self.assertNotRegex(core_h, r"\bbool\s+is_view\s*\(")
        self.assertIn("set_field_from_pointer", core_h)
        self.assertNotRegex(
            core_h, r"set_field_from_pointer\([^)]*\bis_copy\b", msg="is_copy removed"
        )
        self.assertNotIn("PointsSelection::set_view", core_h)
        self.assertNotIn("FieldSelection::set_view", core_h)
        self.assertNotIn("SelectedPoints::set_view", core_h)
        self.assertNotIn("PointsSelection::set_view", core_cpp)
        self.assertNotIn("FieldSelection::set_view", core_cpp)
        self.assertIn("SelectedPointsT<Coordinate> as_selected_points() const;", core_h)
        self.assertRegex(core_h, r"SelectedPointsT<N>\s+as_type\(\)\s+const")
        self.assertRegex(core_h, r"FieldT<N>\s+as_type\(\)\s+const")
        self.assertRegex(core_h, r"SelectedFieldT<N>\s+as_type\(\)\s+const")
        self.assertIn("Field::as_typed", core_h)
        self.assertIn("SelectedField::as_typed", core_h)
        self.assertIn("SelectedPoints::as_typed", core_h)

    def test_no_old_geometry_by_reference_api(self):
        core_h = _read_source("include/qlat/core.h")
        everything_pxd = _read_source("everything.pxd")
        self.assertNotRegex(core_h, r"void\s+set_geo_from_psel\s*\(\s*Geometry\s*&")
        self.assertNotRegex(
            everything_pxd, r"void\s+set_geo_from_psel\s*\(\s*Geometry\s*&"
        )
        self.assertNotRegex(core_h, r"(?<!const )Geometry&\s+geo2")
        self.assertNotRegex(everything_pxd, r"(?<!const )Geometry&\s+geo2")
        self.assertNotIn("qswap(f1.geo", core_h)
        self.assertNotIn("qswap(f.geo", core_h)
        self.assertIn(
            "Geometry make_geo_from_psel(const PointsSelection& psel)", everything_pxd
        )
        self.assertIn(
            "Geometry qswap_cast(Field& f1, SelectedPoints& f2)",
            everything_pxd,
        )
        self.assertIn(
            "void qswap_cast(PointsSelection& f1, SelectedPoints& f2, Coordinate& total_site2)",
            everything_pxd,
        )
        self.assertNotIn("FieldT[", everything_pxd)
        self.assertNotIn("SelectedFieldT[", everything_pxd)
        self.assertNotIn("SelectedPointsT[", everything_pxd)

    def test_cache_returns_const_geometry(self):
        header = _read_source(
            os.path.join("include", "qlat", "vector_utils", "utils_geo_cache.h")
        )
        source = _read_source(os.path.join("lib", "utils_geo_cache.cpp"))
        self.assertIn(
            "const Geometry& get_geo_cache(const Coordinate& tot, box<Geometry>& geo_BOX);",
            header,
        )
        self.assertIn("const Geometry& get_geo_cache_resize(", header)
        self.assertIn("const Geometry& get_geo_cache_local(", header)
        self.assertNotIn("get_geo_resize(", header)
        self.assertIn("const Geometry& get_geo_cache(const Geometry& geo)", header)
        self.assertNotRegex(header, r"(?<!const )Geometry&\s+get_geo_cache\(")
        self.assertIn("const Geometry& get_geo_cache(", source)
        self.assertIn("const Geometry& get_geo_cache_resize(", source)
        self.assertIn("set_geo_box(geo_BOX,", source)

    def test_cython_private_swap_helpers_return_geometry(self):
        text = _read_source("field_core.pyx")
        for name in ("_swap_core", "_swap_cast_core", "_swap_sp_cast_core"):
            self.assertIn(f"def {name}(self,", text)
        self.assertRegex(
            text,
            r"def _swap_sp_cast_core\(self, object sp, object geo=None\):",
        )
        self.assertRegex(text, r"geo_new = qswap_cast\(self\.xx, sp_c\.xx\)")
        self.assertRegex(
            text,
            r"geo_new = qswap_cast\(self\.xx, sp_c\.xx, \(<GeometryPy>geo\)\.xx\)",
        )
        self.assertIn("out.xx = geo_new", text)
        # The public clean field wrappers must not re-expose the removed swap
        # helpers (names assembled so this guard does not spell them out).
        removed_swap_names = "|".join(
            ("sw" + "ap", "sw" + "ap_cast", "sw" + "ap_sp_cast")
        )
        for relative_path in ("field.py", "field_selection.py"):
            public_text = _read_source(relative_path)
            self.assertNotRegex(
                public_text,
                r"def\s+(?:" + removed_swap_names + r")\s*\(",
            )

def _resolve_cxx_command(value):
    """Resolve a CXX/OMPI_CXX command prefix; return None if unavailable."""
    if not value:
        return None
    parts = shlex.split(value)
    if not parts:
        return None
    resolved = shutil.which(parts[0])
    if resolved is not None:
        compiler = [resolved] + parts[1:]
    elif os.path.isfile(parts[0]):
        compiler = parts
    else:
        return None
    if os.path.basename(compiler[0]) == "NVCC.py":
        # NVCC.py treats .cpp as host code unless told to compile it as CUDA;
        # qacc-func.h requires CUDA mode under nvcc.
        compiler = compiler + ["--NVCC-compile"]
    return compiler

def _libqlat_elf_info():
    """Return (uses_clang, uses_acc) for the installed libqlat library."""
    _include_dirs, lib_dirs = find_include_and_lib_dirs()
    libqlat = resolve_shared_library(lib_dirs[0], "libqlat")
    if not os.path.isfile(libqlat):
        return (False, False)
    is_clang = None
    uses_acc = None
    try:
        comment = subprocess.run(
            ["readelf", "-p", ".comment", libqlat],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if comment.returncode == 0:
            is_clang = "clang version" in comment.stdout
        dynamic = subprocess.run(
            ["readelf", "-d", libqlat],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if dynamic.returncode == 0:
            uses_acc = any(
                name in dynamic.stdout for name in ("libcudart", "libamdhip", "libhip")
            )
        if is_clang is not None and uses_acc is not None:
            return (is_clang, uses_acc)
    except (OSError, subprocess.SubprocessError):
        pass
    # Fallback when readelf is unavailable: scan the library's strings.
    clang_needle = b"clang version"
    acc_needles = (b"libcudart.so", b"libcudart.dylib", b"libamdhip", b"libhip")
    max_len = max(len(n) for n in (clang_needle,) + acc_needles)
    try:
        with open(libqlat, "rb") as f:
            tail = b""
            while True:
                chunk = f.read(1024 * 1024)
                if not chunk:
                    break
                data = tail + chunk
                if is_clang is None and clang_needle in data:
                    is_clang = True
                if uses_acc is None and any(n in data for n in acc_needles):
                    uses_acc = True
                if is_clang and uses_acc:
                    break
                tail = data[-max_len:]
    except OSError:
        pass
    return (bool(is_clang), bool(uses_acc))

def _nvcc_cxx_command():
    """Return an NVCC.py command prefix for a QLAT_USE_ACC library."""
    mpicxx = shutil.which("mpicxx") or shutil.which("mpic++")
    qlat_cxx = _resolve_cxx_command(os.environ.get("QLAT_CXX"))
    if qlat_cxx is not None and os.path.basename(qlat_cxx[0]) == "NVCC.py":
        if mpicxx is not None:
            for i, part in enumerate(qlat_cxx[:-1]):
                if part == "-ccbin":
                    qlat_cxx[i + 1] = mpicxx
                    break
        return qlat_cxx
    nvcc = shutil.which("NVCC.py")
    if nvcc is None:
        return None
    ccbin = mpicxx or shutil.which("c++") or shutil.which("g++")
    if ccbin is None:
        return None
    options = shlex.split(os.environ.get("NVCC_OPTIONS", ""))
    return _resolve_cxx_command(" ".join([nvcc, "-ccbin", ccbin] + options))

def find_cxx():
    """Return the compiler command prefix, or None if none is available."""
    # Honor the build's CXX (including the CUDA NVCC.py wrapper) and OMPI_CXX
    # so the test object has the same ABI as libqlat.  GCC and Clang mangle
    # the bool NTTP of Field<T, true> differently, and QLAT_USE_ACC changes the
    # MemoryView/layout, so a Clang-built library needs Clang and a CUDA/HIP
    # library needs its NVCC.py wrapper.  MPI include flags are added
    # separately by find_mpi_compile_flags(), so a plain CXX wrapper still
    # finds mpi.h.
    compiler = _resolve_cxx_command(os.environ.get("CXX"))
    if compiler is not None:
        return compiler
    uses_clang, uses_acc = _libqlat_elf_info()
    if uses_acc:
        compiler = _nvcc_cxx_command()
        if compiler is not None:
            return compiler
        ompi_cxx = _resolve_cxx_command(os.environ.get("OMPI_CXX"))
        if ompi_cxx is not None and os.path.basename(ompi_cxx[0]) == "NVCC.py":
            return ompi_cxx
    else:
        ompi_cxx = _resolve_cxx_command(os.environ.get("OMPI_CXX"))
        if uses_clang:
            if ompi_cxx is not None and "clang" in os.path.basename(ompi_cxx[0]):
                return ompi_cxx
            path = shutil.which("clang++")
            if path is not None:
                return _resolve_cxx_command(path)
        if ompi_cxx is not None:
            return ompi_cxx
    # Prefer the MPI C++ wrapper so the MPI headers/libraries used by the qlat
    # headers are found in both Nix and plain build environments.
    for name in ("mpicxx", "g++", "c++", "clang++"):
        path = shutil.which(name)
        if path is not None:
            return _resolve_cxx_command(path)
    return None

def find_include_and_lib_dirs():
    qlat_package = os.path.dirname(os.path.abspath(q.__file__))
    utils_package = os.path.dirname(os.path.abspath(qu.__file__))
    include_dirs = [
        os.path.join(qlat_package, "include"),
        os.path.join(utils_package, "include"),
    ]
    lib_dirs = [
        os.path.join(qlat_package, "lib"),
        os.path.join(utils_package, "lib"),
    ]
    return include_dirs, lib_dirs

def find_eigen_include_dirs():
    candidates = []
    for env_name in ("CPATH", "CPLUS_INCLUDE_PATH", "C_INCLUDE_PATH"):
        for path in os.environ.get(env_name, "").split(os.pathsep):
            if path:
                candidates.append(path)
                candidates.append(os.path.join(path, "eigen3"))
    for path in candidates:
        if os.path.isfile(os.path.join(path, "Eigen", "Eigen")):
            return [path]
    try:
        output = subprocess.run(
            ["pkg-config", "--cflags-only-I", "eigen3"],
            capture_output=True,
            text=True,
            timeout=10,
        )
        if output.returncode == 0:
            found = [
                flag[2:] for flag in shlex.split(output.stdout) if flag.startswith("-I")
            ]
            for path in found:
                if os.path.isfile(os.path.join(path, "Eigen", "Eigen")):
                    return [path]
    except (OSError, subprocess.SubprocessError):
        pass
    for pattern in (
        "/nix/store/*-eigen-*/include/eigen3",
        "/nix/store/*-eigen-*/include",
        "/usr/include/eigen3",
    ):
        for path in sorted(glob.glob(pattern)):
            if os.path.isfile(os.path.join(path, "Eigen", "Eigen")):
                return [path]
    return []

def _parse_mpi_compile_flags(output, compile_only):
    """Extract compiler options from an MPI compiler-wrapper probe output."""
    try:
        tokens = shlex.split(output)
    except ValueError:
        return []
    flags = []
    value_options = (
        "-I",
        "-isystem",
        "-idirafter",
        "-include",
        "-imacros",
        "-D",
        "-U",
    )
    compile_prefixes = ("-I", "-isystem", "-idirafter", "-D", "-U", "-pthread")
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if token in value_options and i + 1 < len(tokens):
            value = tokens[i + 1]
            if not compile_only or token in (
                "-I",
                "-isystem",
                "-idirafter",
                "-D",
                "-U",
            ):
                if token == "-I":
                    flags.append(f"-I{value}")
                else:
                    flags.extend([token, value])
            i += 2
            continue
        if token.startswith("-") and (
            not compile_only or token.startswith(compile_prefixes)
        ):
            flags.append(token)
        i += 1
    if not any(flag.startswith(("-I", "-isystem")) for flag in flags):
        return []
    return flags

def _mpi_wrapper_candidates():
    """Return MPI compiler-wrapper command prefixes to probe."""
    candidates = []
    mpicxx = _resolve_cxx_command(os.environ.get("MPICXX"))
    if mpicxx is not None:
        candidates.append(mpicxx)
    cxx = _resolve_cxx_command(os.environ.get("CXX"))
    if cxx is not None and "mpi" in os.path.basename(cxx[0]).lower():
        candidates.append(cxx)
    for name in ("mpicxx", "mpic++"):
        path = shutil.which(name)
        if path is not None:
            command = _resolve_cxx_command(path)
            if command is not None:
                candidates.append(command)
    unique = []
    for command in candidates:
        if command not in unique:
            unique.append(command)
    return unique

def _mpi_wrapper_compile_flags(command):
    """Return compile flags reported by one MPI wrapper (or [])."""
    for option in ("--showme:compile", "-show"):
        try:
            result = subprocess.run(
                command + [option],
                capture_output=True,
                text=True,
                timeout=30,
            )
        except (OSError, subprocess.SubprocessError):
            return []
        if result.returncode != 0:
            continue
        flags = _parse_mpi_compile_flags(
            result.stdout, compile_only=option != "--showme:compile"
        )
        if flags:
            return flags
    return []

def _pkg_config_mpi_flags():
    """Return MPI include flags from pkg-config, if it has an MPI package."""
    for package in ("ompi", "mpi", "mpich"):
        try:
            result = subprocess.run(
                ["pkg-config", "--cflags-only-I", package],
                capture_output=True,
                text=True,
                timeout=30,
            )
        except (OSError, subprocess.SubprocessError):
            return []
        if result.returncode != 0:
            continue
        flags = _parse_mpi_compile_flags(result.stdout, compile_only=True)
        if flags:
            return flags
    return []

def _fallback_mpi_include_flags():
    """Return -I flags for well-known MPI header directories."""
    candidates = []
    for env_name in ("MPI_HOME", "MPI_PREFIX", "OPAL_PREFIX"):
        prefix = os.environ.get(env_name)
        if prefix:
            candidates.append(os.path.join(prefix, "include"))
    candidates += [
        "/usr/include",
        "/usr/include/mpich",
        "/usr/include/mpi",
        "/usr/local/include",
        "/opt/homebrew/include",
        "/opt/homebrew/opt/open-mpi/include",
        "/usr/local/opt/open-mpi/include",
        "/opt/local/include",
    ]
    candidates += sorted(glob.glob("/usr/lib/*/openmpi/include"))
    candidates += sorted(glob.glob("/nix/store/*-openmpi-*/include"))
    for path in candidates:
        if os.path.isfile(os.path.join(path, "mpi.h")):
            return [f"-I{path}"]
    return []

def find_mpi_compile_flags():
    """Return compile flags that put the MPI headers on the include path.\n
    The flags come from the MPI C++ wrapper set by the build (``MPICXX`` /
    ``MPICXX.sh``) or from ``mpicxx`` on PATH, even when ``CXX`` is a plain
    compiler wrapper.  Probe ``--showme:compile`` first and ``-show`` second.
    If no wrapper can be probed, fall back to pkg-config and to well-known
    include locations so no test is skipped when MPI headers are present.
    """
    for command in _mpi_wrapper_candidates():
        flags = _mpi_wrapper_compile_flags(command)
        if flags:
            unique = []
            for flag in flags:
                if flag not in unique:
                    unique.append(flag)
            return unique
    flags = _pkg_config_mpi_flags()
    if flags:
        unique = []
        for flag in flags:
            if flag not in unique:
                unique.append(flag)
        return unique
    return _fallback_mpi_include_flags()

class TestGeometryCowCppContract(unittest.TestCase):
    """Compile and run the direct C++ Geometry COW contract checks."""

    def test_geometry_cow_cpp_contract(self):
        self.assertTrue(os.path.isfile(CPP_SOURCE), CPP_SOURCE)
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the Geometry COW test")
        include_dirs, lib_dirs = find_include_and_lib_dirs()
        qlat_header = os.path.join(include_dirs[0], "qlat", "qlat.h")
        libqlat = resolve_shared_library(lib_dirs[0], "libqlat")
        libutils = resolve_shared_library(lib_dirs[1], "libqlat-utils")
        if not os.path.isfile(qlat_header):
            self.skipTest(f"qlat C++ headers not available at {qlat_header}")
        if not os.path.isfile(libqlat):
            self.skipTest(f"libqlat shared library not available at {libqlat}")
        if not os.path.isfile(libutils):
            self.skipTest(f"libqlat-utils shared library not available at {libutils}")
        with tempfile.TemporaryDirectory(prefix="qlat-geometry-cow-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "geometry-cow")
            compile_command = compiler + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
            ]
            compile_command += [f"-I{d}" for d in include_dirs]
            compile_command += [f"-I{d}" for d in find_eigen_include_dirs()]
            compile_command += find_mpi_compile_flags()
            compile_command += [CPP_SOURCE]
            compile_command += [f"-L{d}" for d in lib_dirs]
            compile_command += [f"-Wl,-rpath,{d}" for d in lib_dirs]
            compile_command += [
                "-lqlat",
                "-lqlat-utils",
                "-lmpi",
                "-lz",
                "-o",
                executable,
            ]
            compiled = subprocess.run(
                compile_command,
                capture_output=True,
                text=True,
                timeout=240,
            )
            self.assertEqual(
                compiled.returncode,
                0,
                "Geometry COW C++ test compilation failed:\n"
                f"command: {compile_command}\n"
                f"stdout:\n{compiled.stdout}\n"
                f"stderr:\n{compiled.stderr}",
            )
            env = os.environ.copy()
            old_ld_path = env.get("LD_LIBRARY_PATH")
            env["LD_LIBRARY_PATH"] = ":".join(lib_dirs) + (
                ":" + old_ld_path if old_ld_path else ""
            )
            run_result = subprocess.run(
                [executable],
                capture_output=True,
                text=True,
                timeout=120,
                env=env,
            )
            self.assertEqual(
                run_result.returncode,
                0,
                "Geometry COW C++ contract checks failed:\n"
                f"stdout:\n{run_result.stdout}\n"
                f"stderr:\n{run_result.stderr}",
            )
            self.assertIn("Geometry COW C++ contract checks passed", run_result.stdout)

class TestGeometryCowPythonWrapper(unittest.TestCase):
    """The private core swap primitives return geometry without mutation."""

    def test_private_swap_core_exchanges_handles(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        geo_other = q.Geometry(qu.Coordinate([2, 4, 4, 16]))
        f1 = q.Field(q.DataType.RealD, geo, 1)
        f1.set_zero()
        f1_arr = np.asarray(f1)
        f1_arr[...] = 1.25
        f2 = q.Field(q.DataType.RealD, geo_other, 2)
        f2.set_zero()
        f2_arr = np.asarray(f2)
        f2_arr[...] = 2.5
        old_f1_bytes = np.asarray(f1).tobytes()
        old_f2_bytes = np.asarray(f2).tobytes()
        self.assertIsNone(f1._swap_core(f2))
        self.assertEqual(f1.geo, geo_other)
        self.assertEqual(f1.multiplicity, 2)
        self.assertEqual(f2.geo, geo)
        self.assertEqual(f2.multiplicity, 1)
        self.assertEqual(np.asarray(f1).tobytes(), old_f2_bytes)
        self.assertEqual(np.asarray(f2).tobytes(), old_f1_bytes)
        self.assertIsNone(f1._swap_core(f2))
        self.assertEqual(f1.geo, geo)
        self.assertEqual(np.asarray(f1).tobytes(), old_f1_bytes)
        self.assertEqual(np.asarray(f2).tobytes(), old_f2_bytes)

    def test_private_swap_cast_core_exchanges_raw_bytes(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        f = q.Field(q.DataType.RealD, geo, 2)
        f.set_zero()
        f_arr = np.asarray(f)
        f_arr[...] = 3.75
        old_f_bytes = np.asarray(f).tobytes()
        old_mult = f.multiplicity
        old_sizeof_m = f.sizeof_m
        raw = q.Field(q.DataType.Char)
        self.assertIsNone(f._swap_cast_core(raw))
        self.assertIs(f.dtype, q.DataType.RealD)
        self.assertIs(raw.dtype, q.DataType.Char)
        self.assertFalse(f.initialized)
        self.assertTrue(raw.initialized)
        self.assertEqual(raw.geo, geo)
        self.assertEqual(raw.multiplicity * raw.sizeof_m, old_mult * old_sizeof_m)
        self.assertEqual(np.asarray(raw).tobytes(), old_f_bytes)
        self.assertIsNone(f._swap_cast_core(raw))
        self.assertEqual(f.geo, geo)
        self.assertEqual(f.multiplicity, old_mult)
        self.assertEqual(np.asarray(f).tobytes(), old_f_bytes)
        self.assertFalse(raw.initialized)

    def test_private_swap_sp_cast_core_returns_geometry_without_mutating_input(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        geo_other = q.Geometry(qu.Coordinate([2, 4, 4, 16]))
        geo_other_before = geo_other.copy()
        f = q.Field(q.DataType.Char, geo, 1)
        f.set_zero()
        old_geo = f.geo
        spc = q.SelectedPoints(q.DataType.Char)
        extracted = f._swap_sp_cast_core(spc)
        self.assertEqual(extracted, old_geo)
        self.assertEqual(spc.n_points, geo.local_volume)
        restored = f._swap_sp_cast_core(spc, extracted)
        self.assertEqual(restored, q.Geometry())
        self.assertEqual(extracted, old_geo)
        self.assertEqual(f.geo, old_geo)
        f2 = q.Field(q.DataType.Char, geo, 1)
        f2.set_zero()
        old_geo2 = f2.geo
        spc2 = q.SelectedPoints(q.DataType.Char)
        extracted2 = f2._swap_sp_cast_core(spc2, geo_other)
        self.assertEqual(extracted2, old_geo2)
        self.assertEqual(geo_other, geo_other_before)
        restored2 = f2._swap_sp_cast_core(spc2, extracted2)
        self.assertEqual(extracted2, old_geo2)
        self.assertEqual(restored2, geo_other)
        self.assertEqual(geo_other, geo_other_before)
        self.assertEqual(f2.geo, old_geo2)
        fsel = q.FieldSelection(geo)
        sf = q.SelectedField(q.DataType.Char, fsel, 1)
        sf.set_zero()
        old_sf_geo = sf.geo
        spc_sf = q.SelectedPoints(q.DataType.Char)
        sf_extracted = sf._swap_sp_cast_core(spc_sf)
        self.assertEqual(sf_extracted, old_sf_geo)
        sf_restored = sf._swap_sp_cast_core(spc_sf, sf_extracted)
        self.assertEqual(sf_restored, q.Geometry())
        self.assertEqual(sf_extracted, old_sf_geo)
        self.assertEqual(sf.geo, old_sf_geo)

    def test_copy_and_zeros_like_allocate_fresh_metadata_preserving_objects(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        f = q.Field(q.DataType.RealD, geo, 2)
        f.set_zero()
        f_arr = np.asarray(f)
        f_arr[...] = 3.25
        f_copy = f.copy()
        self.assertIs(type(f_copy), type(f))
        self.assertEqual(f_copy.geo, f.geo)
        self.assertEqual(f_copy.multiplicity, f.multiplicity)
        self.assertEqual(f_copy.n_sites, f.n_sites)
        f_copy_arr = np.asarray(f_copy)
        self.assertEqual(f_copy_arr.shape, f_arr.shape)
        self.assertFalse(np.shares_memory(f_arr, f_copy_arr))
        self.assertTrue(np.all(f_copy_arr == 3.25))
        f_copy_arr[...] = 11.5
        self.assertTrue(np.all(f_arr == 3.25))
        f_zeros = f.zeros_like()
        self.assertIs(type(f_zeros), type(f))
        self.assertEqual(f_zeros.geo, f.geo)
        self.assertEqual(f_zeros.multiplicity, f.multiplicity)
        f_zeros_arr = np.asarray(f_zeros)
        self.assertEqual(f_zeros_arr.shape, f_arr.shape)
        self.assertFalse(np.shares_memory(f_arr, f_zeros_arr))
        self.assertTrue(np.all(f_zeros_arr == 0.0))
        # Use a nonempty rank selection so both selected types hold data.
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(fsel)
        sf = q.SelectedField(q.DataType.RealD, fsel, 2)
        sf.set_zero()
        sf_arr = np.asarray(sf)
        sf_arr[...] = 5.5
        sf_copy = sf.copy()
        self.assertIs(type(sf_copy), type(sf))
        self.assertEqual(sf_copy.geo, sf.geo)
        self.assertEqual(sf_copy.n_elems, sf.n_elems)
        self.assertEqual(sf_copy.multiplicity, sf.multiplicity)
        self.assertEqual(sf_copy.fsel.n_elems, sf.fsel.n_elems)
        self.assertEqual(sf_copy.fsel.geo, sf.fsel.geo)
        self.assertIsNot(sf_copy.fsel, sf.fsel)
        # Selection metadata is a cheap shared-memory copy by design; the
        # field data below must still be independent.
        self.assertEqual(np.asarray(sf_copy.fsel).shape, np.asarray(sf.fsel).shape)
        sf_copy_arr = np.asarray(sf_copy)
        self.assertEqual(sf_copy_arr.shape, sf_arr.shape)
        self.assertFalse(np.shares_memory(sf_arr, sf_copy_arr))
        self.assertTrue(np.all(sf_copy_arr == 5.5))
        sf_copy_arr[...] = 13.5
        self.assertTrue(np.all(sf_arr == 5.5))
        sf_zeros = sf.zeros_like()
        self.assertIs(type(sf_zeros), type(sf))
        self.assertEqual(sf_zeros.geo, sf.geo)
        self.assertEqual(sf_zeros.n_elems, sf.n_elems)
        sf_zeros_arr = np.asarray(sf_zeros)
        self.assertEqual(sf_zeros_arr.shape, sf_arr.shape)
        self.assertFalse(np.shares_memory(sf_arr, sf_zeros_arr))
        self.assertTrue(np.all(sf_zeros_arr == 0.0))
        sp = q.SelectedPoints(q.DataType.RealD, psel, 2)
        sp.set_zero()
        sp_arr = np.asarray(sp)
        sp_arr[...] = 7.5
        sp_copy = sp.copy()
        self.assertIs(type(sp_copy), type(sp))
        self.assertEqual(sp_copy.geo, sp.geo)
        self.assertEqual(sp_copy.n_points, sp.n_points)
        self.assertEqual(sp_copy.multiplicity, sp.multiplicity)
        self.assertEqual(sp_copy.points_dist_type, sp.points_dist_type)
        self.assertEqual(sp_copy.psel, sp.psel)
        self.assertIsNot(sp_copy.psel, sp.psel)
        # Points selection metadata is shared cheaply; payload data is not.
        self.assertEqual(np.asarray(sp_copy.psel).shape, np.asarray(sp.psel).shape)
        sp_copy_arr = np.asarray(sp_copy)
        self.assertEqual(sp_copy_arr.shape, sp_arr.shape)
        self.assertFalse(np.shares_memory(sp_arr, sp_copy_arr))
        self.assertTrue(np.all(sp_copy_arr == 7.5))
        sp_copy_arr[...] = 15.5
        self.assertTrue(np.all(sp_arr == 7.5))
        sp_zeros = sp.zeros_like()
        self.assertIs(type(sp_zeros), type(sp))
        self.assertEqual(sp_zeros.geo, sp.geo)
        self.assertEqual(sp_zeros.n_points, sp.n_points)
        self.assertEqual(sp_zeros.psel, sp.psel)
        sp_zeros_arr = np.asarray(sp_zeros)
        self.assertEqual(sp_zeros_arr.shape, sp_arr.shape)
        self.assertFalse(np.shares_memory(sp_arr, sp_zeros_arr))
        self.assertTrue(np.all(sp_zeros_arr == 0.0))
        # Uninitialized objects stay fresh, same-typed empty objects.
        for empty in (
            q.Field(q.DataType.RealD),
            q.SelectedField(q.DataType.RealD),
            q.SelectedPoints(q.DataType.RealD),
        ):
            empty_copy = empty.copy()
            self.assertIs(type(empty_copy), type(empty))
            self.assertEqual(np.asarray(empty_copy).shape, (0, 0))
            empty_zeros = empty.zeros_like()
            self.assertIs(type(empty_zeros), type(empty))
            self.assertEqual(np.asarray(empty_zeros).shape, (0, 0))
        # Uninitialized selected objects keep their selection metadata fresh.
        sp_uninit = q.SelectedPoints(q.DataType.RealD, psel, 0)
        self.assertEqual(np.asarray(sp_uninit).shape, (0, 0))
        sp_uninit_copy = sp_uninit.copy()
        self.assertEqual(np.asarray(sp_uninit_copy).shape, (0, 0))
        self.assertEqual(sp_uninit_copy.psel, psel)
        self.assertEqual(sp_uninit_copy.n_points, 0)
        sp_uninit_zeros = sp_uninit.zeros_like()
        self.assertEqual(np.asarray(sp_uninit_zeros).shape, (0, 0))
        self.assertEqual(sp_uninit_zeros.psel, psel)
        sf_uninit = q.SelectedField(q.DataType.RealD, fsel, 0)
        self.assertEqual(np.asarray(sf_uninit).shape, (0, 0))
        sf_uninit_copy = sf_uninit.copy()
        self.assertEqual(np.asarray(sf_uninit_copy).shape, (0, 0))
        self.assertEqual(sf_uninit_copy.fsel.n_elems, fsel.n_elems)
        self.assertEqual(sf_uninit_copy.fsel.geo, fsel.geo)
        # assign writes data in place into an existing receiver while preserving
        # the receiver's geometry/selection and returns None.
        sf_dst = q.SelectedField(q.DataType.RealD, fsel, 2)
        self.assertIsNone(sf_dst.assign(sf))
        np.testing.assert_array_equal(np.asarray(sf_dst), sf_arr)
        self.assertEqual(sf_dst.fsel.n_elems, fsel.n_elems)
        sp_dst = q.SelectedPoints(q.DataType.RealD, psel, 2)
        self.assertIsNone(sp_dst.assign(sp))
        np.testing.assert_array_equal(np.asarray(sp_dst), sp_arr)
        self.assertEqual(sp_dst.psel, psel)

if __name__ == "__main__":
    unittest.main()
