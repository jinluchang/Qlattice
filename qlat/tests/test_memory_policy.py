"""Memory-policy contract for the default Cpu model (task-18).\n
Complements ``test_mem_type_api.py`` (the Python ``set_mem_type`` /
``get_mem_type`` / ``view_count`` API surface) and the FFT/split/merge
contract in ``test_fft_cpp_contract.py`` with the pieces those modules do not
cover:\n
* a fresh Python process defaults every new memory-owning object to ``Cpu``
  (selection metadata keeps its CUDA ``Both`` / CPU-only ``Cpu`` type);
* ``q_default_mem_type`` overrides that default at process startup for
  ``cpu``/``acc``/``comm``/``comm_acc`` and rejects ``both`` plus removed or
  invalid names;
* a direct C++ probe checks the remaining C++ policy surface: cheap copies
  and erased handles preserve the memory type, host-only ``unitarize``
  preserves the caller's type, selection metadata uses
  ``selection_metadata_mem_type()``, constant/geometry boxes are ``Both``,
  ``LatData`` payloads are host-only ``Cpu``, the view-count guard raises
  ``BufferError``/allows same-type no-ops, the erased field-double wrappers
  compute on Cpu inputs, and ``glb_sum_in_place``/``bcast`` stage ``Acc`` and
  ``Both`` through owned Cpu storage without changing the container's type.\n
The C++ probe compiles against the installed headers/library, like
``test_geometry_cow.py`` and ``test_fft_cpp_contract.py``.
"""

import json
import os
import shlex
import subprocess
import sys
import tempfile
import unittest

import qlat as q

from ._path_guard import resolve_shared_library
from .helpers import begin_mpi_once
from .test_geometry_cow import (
    find_cxx,
    find_eigen_include_dirs,
    find_include_and_lib_dirs,
    find_mpi_compile_flags,
)

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(os.path.dirname(TESTS_DIR))
CPP_SOURCE = os.path.join(TESTS_DIR, "test_memory_policy.cpp")

# ``q_default_mem_type`` accepted values and the Python ``get_mem_type``
# spelling each one produces for a fresh container.
ENV_DEFAULT_CASES = (
    ("cpu", "cpu"),
    ("acc", "acc"),
    ("comm", "comm"),
    ("comm_acc", "comm_acc"),
)

# The probe prints its JSON label line with this prefix because
# ``qlat::begin`` can print debug blocks whose lines also start with ``{``
# (for example ``{ initialized = true``).
PROBE_PREFIX = "MEMTYPE_PROBE "

# The selection-metadata type is Both on CUDA/HIP builds and Cpu on CPU-only
# builds; Python has no build-flag getter, so the probe reports the observed
# pair and this test asserts the two metadata kinds agree and are one of the
# two legal values.
METADATA_TYPES = ("cpu", "both")

def _clean_subprocess_env(env_value):
    """Environment for a fresh qlat process, isolated from the source tree."""
    env = os.environ.copy()
    if env_value is None:
        env.pop("q_default_mem_type", None)
    else:
        env["q_default_mem_type"] = env_value
    # A pytest run from the qlat package directory puts unbuilt source roots
    # on PYTHONPATH; drop those so the child imports the installed package.
    entries = []
    for entry in env.get("PYTHONPATH", "").split(os.pathsep):
        if not entry:
            continue
        resolved = os.path.abspath(entry)
        if resolved == REPO_ROOT or resolved == os.path.join(REPO_ROOT, "qlat"):
            continue
        if resolved == os.path.join(REPO_ROOT, "qlat-utils"):
            continue
        entries.append(entry)
    if entries:
        env["PYTHONPATH"] = os.pathsep.join(entries)
    else:
        env.pop("PYTHONPATH", None)
    return env

_PROBE_CODE = r"""
import json
import qlat as q
q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([1, 1, 1, 1]))
psel = q.PointsSelection(geo)
fsel = q.FieldSelection(geo, 0)
objs = {
    "Field": q.Field(q.DataType.ComplexD, geo, 1),
    "SelectedField": q.SelectedField(q.DataType.ComplexD, fsel, 1),
    "SelectedPoints": q.SelectedPoints(q.DataType.ComplexD, psel, 1),
    "PointsSelection": psel,
    "FieldSelection": fsel,
}
print(
    "MEMTYPE_PROBE "
    + json.dumps({name: obj.get_mem_type() for name, obj in objs.items()})
)
"""

def _parse_probe_stdout(stdout):
    """Extract the one prefixed JSON label line from fresh-process stdout."""
    lines = [line for line in stdout.splitlines() if line.startswith(PROBE_PREFIX)]
    if len(lines) != 1:
        raise ValueError(
            f"expected one {PROBE_PREFIX!r} line, got {len(lines)} in stdout:\n{stdout}"
        )
    payload = lines[0][len(PROBE_PREFIX) :]
    labels = json.loads(payload)
    if not isinstance(labels, dict):
        raise ValueError(f"probe label payload is not a JSON object: {payload!r}")
    return labels

class TestDefaultMemoryTypeInFreshProcess(unittest.TestCase):
    """Default/new-container memory types and the env override at startup."""

    def test_probe_code_compiles(self):
        # The probe is executed with ``python3 -c`` in a fresh process, so its
        # source must be valid Python (not literal backslash-n text).
        compile(_PROBE_CODE, "qlat-mem-policy-probe", "exec")

    def _run_probe(self, env_value):
        with tempfile.TemporaryDirectory(prefix="qlat-mem-policy-") as tmpdir:
            env = _clean_subprocess_env(env_value)
            return subprocess.run(
                [sys.executable, "-c", _PROBE_CODE],
                cwd=tmpdir,
                env=env,
                capture_output=True,
                text=True,
                timeout=180,
            )

    def _labels(self, result):
        self.assertEqual(
            result.returncode,
            0,
            f"probe failed (env={result.args})\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        )
        try:
            return _parse_probe_stdout(result.stdout)
        except ValueError as e:
            self.fail(
                f"probe stdout parsing failed: {e}\n"
                f"probe stdout:\n{result.stdout}\n"
                f"probe stderr:\n{result.stderr}"
            )

    def test_default_process_uses_cpu(self):
        labels = self._labels(self._run_probe(None))
        for name in ("Field", "SelectedField", "SelectedPoints"):
            with self.subTest(name=name):
                self.assertEqual(labels[name], "cpu")
        self.assertIn(labels["PointsSelection"], METADATA_TYPES)
        self.assertIn(labels["FieldSelection"], METADATA_TYPES)
        self.assertEqual(labels["PointsSelection"], labels["FieldSelection"])

    def test_env_override_matrix(self):
        for env_value, expected in ENV_DEFAULT_CASES:
            with self.subTest(q_default_mem_type=env_value):
                result = self._run_probe(env_value)
                labels = self._labels(result)
                for name in ("Field", "SelectedField", "SelectedPoints"):
                    self.assertEqual(
                        labels[name],
                        expected,
                        f"env {env_value}: {name} default label",
                    )
                # Selection metadata ignores the payload default.
                self.assertIn(labels["PointsSelection"], METADATA_TYPES)
                self.assertEqual(labels["PointsSelection"], labels["FieldSelection"])

    def test_env_both_is_rejected(self):
        result = self._run_probe("both")
        self.assertNotEqual(result.returncode, 0)
        message = (result.stdout + result.stderr).lower()
        self.assertIn("both", message)
        self.assertTrue(
            "not supported" in message or "error" in message,
            f"unexpected rejection message:\n{result.stderr}",
        )

    def test_env_invalid_is_rejected(self):
        for env_value in ("bogus", "uvm"):
            with self.subTest(q_default_mem_type=env_value):
                result = self._run_probe(env_value)
                self.assertNotEqual(result.returncode, 0)
                message = (result.stdout + result.stderr).strip()
                self.assertTrue(
                    message != "",
                    "invalid q_default_mem_type must report an error",
                )
                if env_value == "uvm":
                    self.assertIn("invalid mem_type 'uvm'", message)
                    self.assertIn(
                        "expected one of cpu, acc, both, comm, comm_acc",
                        message,
                    )

class TestMemoryPolicyCppContract(unittest.TestCase):
    """Compile and run the direct C++ memory-policy probe."""

    def test_memory_policy_cpp_contract(self):
        compiler = find_cxx()
        self.assertIsNotNone(
            compiler,
            "no C++ compiler available for the memory-policy C++ contract test",
        )
        include_dirs, lib_dirs = find_include_and_lib_dirs()
        qlat_header = os.path.join(include_dirs[0], "qlat", "qlat.h")
        self.assertTrue(
            os.path.isfile(qlat_header),
            f"qlat header not available at {qlat_header}",
        )
        libqlat = resolve_shared_library(lib_dirs[0], "libqlat")
        libutils = resolve_shared_library(lib_dirs[1], "libqlat-utils")
        self.assertTrue(
            os.path.isfile(libqlat),
            f"libqlat shared library not available at {libqlat}",
        )
        self.assertTrue(
            os.path.isfile(libutils),
            f"libqlat-utils shared library not available at {libutils}",
        )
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
        with tempfile.TemporaryDirectory(prefix="qlat-mem-policy-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "mem-policy-contract")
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
                "memory-policy C++ contract compilation failed:\n"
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
                "memory-policy C++ contract checks failed:\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}",
            )
            self.assertIn(
                "CHECK: memory policy C++ contract passed",
                result.stdout + result.stderr,
                "missing success marker\n"
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
            )

def setUpModule():
    begin_mpi_once()

if __name__ == "__main__":
    unittest.main()
