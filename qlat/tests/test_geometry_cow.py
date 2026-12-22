"""Regression checks for Geometry copy-on-write (task-245).\n
The suite has three layers:\n
* static guards that the active sources no longer write a ``Geometry`` field
  through a shared/viewed ``box<Geometry>`` and no longer accept an in-place
  ``Geometry&`` output argument in the geometry-swap API;
* a direct C++ contract program (``test_geometry_cow.cpp``) compiled against
  the installed headers and library, covering view detachment, cache/shared
  Geometry preservation, SelectedField/FieldSelection independence and the
  dslash output path;
* a Python wrapper check that ``swap_sp_cast`` returns a new Geometry and does
  not mutate the caller's Geometry object.\n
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

    def test_geometry_helpers_exist(self):
        core_h = _read_source("include/qlat/core.h")
        self.assertIn("inline void set_geo_box(", core_h)
        self.assertIn("inline void swap_geo_boxes(", core_h)
        self.assertIn(
            "Geometry make_geo_from_psel(const PointsSelection& psel);", core_h
        )
        self.assertIn("void set_geo_from_psel(box<Geometry>& geo_box,", core_h)
        self.assertIn("void set_geo(const Geometry& geo_new)", core_h)
        self.assertIn("void set_geo_eo(const Int eo_new)", core_h)
        # The box-handle helper lives in qlat-utils.
        vector_path = os.path.join(
            REPO_ROOT,
            "qlat-utils",
            "qlat_utils",
            "include",
            "qlat-utils",
            "vector.h",
        )
        if not os.path.isfile(vector_path):
            # The qlat Nix install check builds qlat alone; the sibling
            # qlat-utils source tree is only present in a monorepo checkout.
            self.skipTest("qlat-utils source tree is not available")
        with open(vector_path, encoding="utf-8") as f:
            self.assertIn("void swap_box_handles(", f.read())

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

    def test_cython_swap_sp_cast_returns_geometry(self):
        text = _read_source("field_base.pyx")
        self.assertRegex(
            text,
            r"def swap_sp_cast\(self, SelectedPointsBase f1, Geometry geo=None\):",
        )
        self.assertIn("return geo_new", text)
        self.assertRegex(
            text,
            r"geo_new\.xx = cc\.qswap_cast\(self\.xx, f1\.xx\)",
        )

    def test_examples_rebind_swap_sp_cast_return(self):
        example = os.path.join(REPO_ROOT, "examples-py", "selected-shuffle.py")
        if not os.path.isfile(example):
            # Not part of the qlat package source used by the Nix check.
            self.skipTest("examples-py source tree is not available")
        with open(example, encoding="utf-8") as f:
            text = f.read()
        lines = [
            line
            for line in text.splitlines()
            if "swap_sp_cast(" in line and not line.lstrip().startswith("#")
        ]
        self.assertTrue(lines)
        for line in lines:
            self.assertRegex(
                line,
                r"=\s*\w+(?:\[i\])?\.swap_sp_cast\(",
                f"swap_sp_cast result is not rebound: {line}",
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
    """Return (uses_clang, uses_acc) for the installed libqlat.so."""
    _include_dirs, lib_dirs = find_include_and_lib_dirs()
    libqlat = os.path.join(lib_dirs[0], "libqlat.so")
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
    # Fallback when readelf is unavailable: scan the ELF strings.
    clang_needle = b"clang version"
    acc_needles = (b"libcudart.so", b"libamdhip", b"libhip")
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
    # library needs its NVCC.py wrapper.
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

class TestGeometryCowCppContract(unittest.TestCase):
    """Compile and run the direct C++ Geometry COW contract checks."""

    def test_geometry_cow_cpp_contract(self):
        self.assertTrue(os.path.isfile(CPP_SOURCE), CPP_SOURCE)
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the Geometry COW test")
        include_dirs, lib_dirs = find_include_and_lib_dirs()
        qlat_header = os.path.join(include_dirs[0], "qlat", "qlat.h")
        libqlat = os.path.join(lib_dirs[0], "libqlat.so")
        libutils = os.path.join(lib_dirs[1], "libqlat-utils.so")
        if not os.path.isfile(qlat_header):
            self.skipTest(f"qlat C++ headers not available at {qlat_header}")
        if not os.path.isfile(libqlat):
            self.skipTest(f"libqlat.so not available at {libqlat}")
        if not os.path.isfile(libutils):
            self.skipTest(f"libqlat-utils.so not available at {libutils}")
        with tempfile.TemporaryDirectory(prefix="qlat-geometry-cow-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "geometry-cow")
            compile_command = compiler + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
            ]
            compile_command += [f"-I{d}" for d in include_dirs]
            compile_command += [f"-I{d}" for d in find_eigen_include_dirs()]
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
    """The Cython swap_sp_cast returns geometry instead of mutating it."""

    def test_swap_sp_cast_returns_geometry_without_mutating_input(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        geo_other = q.Geometry(qu.Coordinate([2, 4, 4, 16]))
        geo_other_before = geo_other.copy()
        f = q.Field(q.ElemTypeChar, geo, 1)
        f.set_zero()
        old_geo = f.geo
        spc = q.SelectedPoints(q.ElemTypeChar)
        extracted = f.swap_sp_cast(spc)
        self.assertEqual(extracted, old_geo)
        self.assertEqual(spc.n_points, geo.local_volume)
        restored = f.swap_sp_cast(spc, extracted)
        self.assertEqual(restored, q.Geometry())
        self.assertEqual(extracted, old_geo)
        self.assertEqual(f.geo, old_geo)
        f2 = q.Field(q.ElemTypeChar, geo, 1)
        f2.set_zero()
        old_geo2 = f2.geo
        spc2 = q.SelectedPoints(q.ElemTypeChar)
        extracted2 = f2.swap_sp_cast(spc2, geo_other)
        self.assertEqual(extracted2, old_geo2)
        self.assertEqual(geo_other, geo_other_before)
        restored2 = f2.swap_sp_cast(spc2, extracted2)
        self.assertEqual(extracted2, old_geo2)
        self.assertEqual(restored2, geo_other)
        self.assertEqual(geo_other, geo_other_before)
        self.assertEqual(f2.geo, old_geo2)
        fsel = q.FieldSelection(geo)
        sf = q.SelectedField(q.ElemTypeChar, fsel, 1)
        sf.set_zero()
        old_sf_geo = sf.geo
        spc_sf = q.SelectedPoints(q.ElemTypeChar)
        sf_extracted = sf.swap_sp_cast(spc_sf)
        self.assertEqual(sf_extracted, old_sf_geo)
        sf_restored = sf.swap_sp_cast(spc_sf, sf_extracted)
        self.assertEqual(sf_restored, q.Geometry())
        self.assertEqual(sf_extracted, old_sf_geo)
        self.assertEqual(sf.geo, old_sf_geo)

    def test_copy_without_data_allocates_fresh_metadata_preserving_objects(self):
        geo = q.Geometry(qu.Coordinate([4, 4, 4, 8]))
        f = q.Field(q.ElemTypeRealD, geo, 2)
        f.set_zero()
        f_arr = np.asarray(f)
        f_arr[...] = 3.25
        f_new = f.copy(is_copying_data=False)
        self.assertIs(type(f_new), type(f))
        self.assertEqual(f_new.geo, f.geo)
        self.assertEqual(f_new.multiplicity, f.multiplicity)
        self.assertEqual(f_new.n_sites, f.n_sites)
        f_new_arr = np.asarray(f_new)
        self.assertEqual(f_new_arr.shape, f_arr.shape)
        self.assertFalse(np.shares_memory(f_arr, f_new_arr))
        f_new_arr[...] = 11.5
        self.assertTrue(np.all(f_arr == 3.25))
        f_copy = f.copy(is_copying_data=True)
        self.assertFalse(np.shares_memory(f_arr, np.asarray(f_copy)))
        self.assertTrue(np.all(np.asarray(f_copy) == 3.25))
        # Use a nonempty rank selection so both selected types hold data.
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(fsel)
        sf = q.SelectedField(q.ElemTypeRealD, fsel, 2)
        sf.set_zero()
        sf_arr = np.asarray(sf)
        sf_arr[...] = 5.5
        sf_new = sf.copy(is_copying_data=False)
        self.assertIs(type(sf_new), type(sf))
        self.assertEqual(sf_new.geo, sf.geo)
        self.assertEqual(sf_new.n_elems, sf.n_elems)
        self.assertEqual(sf_new.multiplicity, sf.multiplicity)
        self.assertEqual(sf_new.fsel.n_elems, sf.fsel.n_elems)
        self.assertEqual(sf_new.fsel.geo, sf.fsel.geo)
        self.assertIsNot(sf_new.fsel, sf.fsel)
        self.assertFalse(np.shares_memory(np.asarray(sf.fsel), np.asarray(sf_new.fsel)))
        sf_new_arr = np.asarray(sf_new)
        self.assertEqual(sf_new_arr.shape, sf_arr.shape)
        self.assertFalse(np.shares_memory(sf_arr, sf_new_arr))
        sf_new_arr[...] = 13.5
        self.assertTrue(np.all(sf_arr == 5.5))
        sf_copy = sf.copy(is_copying_data=True)
        self.assertFalse(np.shares_memory(sf_arr, np.asarray(sf_copy)))
        self.assertTrue(np.all(np.asarray(sf_copy) == 5.5))
        sp = q.SelectedPoints(q.ElemTypeRealD, psel, 2)
        sp.set_zero()
        sp_arr = np.asarray(sp)
        sp_arr[...] = 7.5
        sp_new = sp.copy(is_copying_data=False)
        self.assertIs(type(sp_new), type(sp))
        self.assertEqual(sp_new.geo, sp.geo)
        self.assertEqual(sp_new.n_points, sp.n_points)
        self.assertEqual(sp_new.multiplicity, sp.multiplicity)
        self.assertEqual(sp_new.points_dist_type, sp.points_dist_type)
        self.assertEqual(sp_new.psel, sp.psel)
        self.assertIsNot(sp_new.psel, sp.psel)
        self.assertFalse(np.shares_memory(np.asarray(sp.psel), np.asarray(sp_new.psel)))
        sp_new_arr = np.asarray(sp_new)
        self.assertEqual(sp_new_arr.shape, sp_arr.shape)
        self.assertFalse(np.shares_memory(sp_arr, sp_new_arr))
        sp_new_arr[...] = 15.5
        self.assertTrue(np.all(sp_arr == 7.5))
        sp_copy = sp.copy(is_copying_data=True)
        self.assertFalse(np.shares_memory(sp_arr, np.asarray(sp_copy)))
        self.assertTrue(np.all(np.asarray(sp_copy) == 7.5))
        # Uninitialized objects stay fresh, same-typed empty objects.
        for empty in (
            q.Field(q.ElemTypeRealD),
            q.SelectedField(q.ElemTypeRealD),
            q.SelectedPoints(q.ElemTypeRealD),
        ):
            for flag in (False, True):
                empty_copy = empty.copy(is_copying_data=flag)
                self.assertIs(type(empty_copy), type(empty))
                self.assertEqual(np.asarray(empty_copy).shape, (0, 0))
        # A SelectedPoints without psel still preserves its explicit metadata.
        sp_no_psel = q.SelectedPoints(q.ElemTypeRealD, 4, 2, "g")
        sp_no_psel.set_zero()
        sp_no_psel_arr = np.asarray(sp_no_psel)
        sp_no_psel_arr[...] = 9.5
        sp_no_psel_new = sp_no_psel.copy(is_copying_data=False)
        self.assertIs(type(sp_no_psel_new), type(sp_no_psel))
        self.assertEqual(sp_no_psel_new.n_points, sp_no_psel.n_points)
        self.assertEqual(sp_no_psel_new.multiplicity, sp_no_psel.multiplicity)
        self.assertEqual(sp_no_psel_new.points_dist_type, sp_no_psel.points_dist_type)
        self.assertIsNone(sp_no_psel_new.psel)
        sp_no_psel_new_arr = np.asarray(sp_no_psel_new)
        self.assertEqual(sp_no_psel_new_arr.shape, sp_no_psel_arr.shape)
        self.assertFalse(np.shares_memory(sp_no_psel_arr, sp_no_psel_new_arr))
        sp_no_psel_copy = sp_no_psel.copy(is_copying_data=True)
        self.assertFalse(np.shares_memory(sp_no_psel_arr, np.asarray(sp_no_psel_copy)))
        self.assertTrue(np.all(np.asarray(sp_no_psel_copy) == 9.5))

if __name__ == "__main__":
    unittest.main()
