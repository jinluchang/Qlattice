"""Direct C++ contract checks for the public ``DataView`` class.\n
The committed C++ program ``test_data_view_error_taxonomy.cpp`` needs a compiler
and the installed qlat-utils headers/library.  It is compiled into a
temporary directory and executed at test time; the Python suite otherwise
only reaches DataView through the Cython LatData binding.
"""

import os
import shlex
import shutil
import subprocess
import tempfile
import unittest

import qlat_utils as qu
from tests.helpers import PACKAGE_DIR

### -------------------------------------------------------------------

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
CPP_SOURCE = os.path.join(TESTS_DIR, "test_data_view_error_taxonomy.cpp")

def find_cxx():
    """Return the compiler command prefix, or None if none is available."""
    cxx = os.environ.get("CXX")
    if cxx:
        parts = shlex.split(cxx)
        if parts:
            resolved = shutil.which(parts[0])
            compiler = None
            if resolved is not None:
                compiler = [resolved] + parts[1:]
            elif os.path.isfile(parts[0]):
                compiler = parts
            if compiler is not None:
                if os.path.basename(compiler[0]) == "NVCC.py":
                    # NVCC.py treats .cpp as host code unless told to compile
                    # it as CUDA; qacc-func.h requires CUDA mode under nvcc.
                    compiler = compiler + ["--NVCC-compile"]
                return compiler
    for name in ("g++", "c++", "clang++"):
        path = shutil.which(name)
        if path is not None:
            return [path]
    return None

def find_include_and_lib_dirs():
    """Locate matching qlat-utils headers and libqlat-utils.so."""
    package_dir = os.path.dirname(os.path.abspath(qu.__file__))
    include_dir = os.path.join(package_dir, "include")
    if not os.path.isfile(os.path.join(include_dir, "qlat-utils", "data-view.h")):
        include_dir = os.path.join(PACKAGE_DIR, "include")
    lib_dir = os.path.join(package_dir, "lib")
    if not os.path.isfile(os.path.join(lib_dir, "libqlat-utils.so")):
        lib_dir = os.path.join(PACKAGE_DIR, "lib")
    return include_dir, lib_dir

### -------------------------------------------------------------------

class TestDataViewCppContract(unittest.TestCase):
    """Direct C++ DataView constructor/kernel/error-taxonomy checks."""

    def test_cpp_data_view_error_taxonomy(self):
        self.assertTrue(os.path.isfile(CPP_SOURCE), CPP_SOURCE)
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the DataView C++ test")
        include_dir, lib_dir = find_include_and_lib_dirs()
        header = os.path.join(include_dir, "qlat-utils", "data-view.h")
        library = os.path.join(lib_dir, "libqlat-utils.so")
        if not os.path.isfile(header):
            self.skipTest(f"qlat-utils C++ headers not available at {header}")
        if not os.path.isfile(library):
            self.skipTest(f"libqlat-utils.so not available at {library}")
        with tempfile.TemporaryDirectory(prefix="qlat-utils-dataview-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "data-view-error-taxonomy")
            # Pass -I/-L attached: the CUDA CXX wrapper (NVCC.py) reorders
            # arguments and does not pair a bare -I with its directory.
            compile_command = compiler + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
                f"-I{include_dir}",
                CPP_SOURCE,
                f"-L{lib_dir}",
                f"-Wl,-rpath,{lib_dir}",
                "-lqlat-utils",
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
                "DataView C++ test compilation failed:\n"
                f"command: {compile_command}\n"
                f"stdout:\n{compiled.stdout}\n"
                f"stderr:\n{compiled.stderr}",
            )
            env = os.environ.copy()
            old_ld_path = env.get("LD_LIBRARY_PATH")
            env["LD_LIBRARY_PATH"] = lib_dir + (
                ":" + old_ld_path if old_ld_path else ""
            )
            run_result = subprocess.run(
                [executable],
                capture_output=True,
                text=True,
                timeout=60,
                env=env,
            )
            self.assertEqual(
                run_result.returncode,
                0,
                "DataView C++ contract checks failed:\n"
                f"stdout:\n{run_result.stdout}\n"
                f"stderr:\n{run_result.stderr}",
            )
            self.assertIn("DataView C++ contract checks passed", run_result.stdout)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
