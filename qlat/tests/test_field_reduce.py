"""Deterministic local field reductions (task-67).\n
The local sum/max/min reductions of ``Field`` (and ``get_field_max`` behind
``get_gm_force_magnitudes``) must be bit-reproducible: the result may differ
from the historical OpenMP/atomic value, but it must be the same on every run.
The host path uses a fixed number of contiguous chunks and a fixed merge
order; the CUDA/HIP path (for ``Acc``/``Both`` payloads) uses a fixed
compile-time block size and a grid that depends only on the local volume,
with a fixed per-thread visitation order and a fixed shared-memory tree.\n
The tests are rank-aware and run at one and two ranks.  ``Acc``/``Both``
fields exercise the device path when the installed ``libqlat`` links an
accelerator runtime and a GPU device is present; on a CPU-only build the same
code is a host-path test.  No test is skipped, so the install-check counts
cover the same module in every build.
"""

import functools
import json
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import qlat as q

from .helpers import begin_mpi_once, get_size_node, get_total_site
from .test_geometry_cow import _libqlat_elf_info

_ALL_DTYPES = (
    "RealD",
    "RealF",
    "ComplexD",
    "ComplexF",
    "Long",
    "Int",
    "Char",
    "ColorMatrix",
    "WilsonMatrix",
    "NonRelWilsonMatrix",
    "IsospinMatrix",
    "SpinMatrix",
    "WilsonVector",
)

_EXTREME_DTYPES = ("RealD", "RealF", "Long", "Int")

_BOTH_DTYPES = ("RealD", "ComplexD", "ColorMatrix", "Long")

#: Global marker printed by the fresh-process probe.
_PROBE_MARKER = "FIELD_REDUCE_PROBE "

#: Environment combinations for the fresh-process determinism check.
_ENV_CASES = (
    (
        "omp1_acc8",
        {"OMP_NUM_THREADS": "1", "q_num_threads": "1", "q_acc_num_threads": "8"},
    ),
    (
        "omp2_acc32",
        {"OMP_NUM_THREADS": "2", "q_num_threads": "2", "q_acc_num_threads": "32"},
    ),
    (
        "omp4_acc64",
        {"OMP_NUM_THREADS": "4", "q_num_threads": "4", "q_acc_num_threads": "64"},
    ),
)

_TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
_PACKAGE_ROOT = os.path.dirname(_TESTS_DIR)
_REPO_ROOT = os.path.dirname(_PACKAGE_ROOT)

### -------------------------------------------------------------------
### Build / device-capability helpers

@functools.lru_cache(maxsize=1)
def _libqlat_uses_acc():
    try:
        return bool(_libqlat_elf_info()[1])
    except Exception:
        return False

@functools.lru_cache(maxsize=1)
def _gpu_device_node_present():
    if any(os.path.exists(f"/dev/nvidia{i}") for i in range(8)):
        return True
    return os.path.exists("/dev/kfd")

@functools.lru_cache(maxsize=1)
def _device_path_available():
    return _libqlat_uses_acc() and _gpu_device_node_present()

def _acc_label_allowed():
    # On a CPU-only build an explicit Acc label is a host buffer; on an
    # accelerator build it needs a usable device so the allocation succeeds.
    return (not _libqlat_uses_acc()) or _gpu_device_node_present()

def _acc_mem_type():
    return "acc" if _acc_label_allowed() else "cpu"

def _both_mem_type():
    return "both" if _acc_label_allowed() else "cpu"

### -------------------------------------------------------------------
### Deterministic field patterns and reduction encodings

def _pattern_values(gidx, mult, comp_shape, dtype):
    """Small dyadic values derived from the global site index and element."""
    gidx = np.asarray(gidx, dtype=np.int64)
    ncomp = int(np.prod(comp_shape)) if comp_shape else 1
    g = gidx[:, None, None]
    m = np.arange(mult, dtype=np.int64)[None, :, None]
    c = np.arange(ncomp, dtype=np.int64)[None, None, :]
    shape = (len(gidx), mult) + tuple(comp_shape)
    if mult == 0:
        return np.empty(shape, dtype=dtype)
    if np.issubdtype(dtype, np.complexfloating):
        re = ((g * 7 + m * 11 + c * 13 + 3) % 23 - 11) / 8.0
        im = ((g * 3 + m * 5 + c * 17 + 1) % 19 - 9) / 8.0
        return (re + 1j * im).astype(dtype).reshape(shape)
    if np.issubdtype(dtype, np.integer):
        return (((g * 5 + m * 3 + 1) % 21) - 10).astype(dtype).reshape(shape)
    return (
        (((g * 7 + m * 11 + c * 13 + 3) % 23 - 11) / 8.0).astype(dtype).reshape(shape)
    )

def _local_global_indices(geo):
    total_site = [int(x) for x in geo.total_site.to_list()]
    node_site = [int(x) for x in geo.node_site.to_list()]
    coor_node = [int(x) for x in geo.coor_node.to_list()]
    lx, ly, lz, _lt = total_site
    out = np.empty(int(geo.local_volume), dtype=np.int64)
    for i in range(out.size):
        xl = geo.coordinate_from_index(i).to_list()
        x = int(xl[0]) + coor_node[0] * node_site[0]
        y = int(xl[1]) + coor_node[1] * node_site[1]
        z = int(xl[2]) + coor_node[2] * node_site[2]
        t = int(xl[3]) + coor_node[3] * node_site[3]
        out[i] = x + lx * (y + ly * (z + lz * t))
    return out

def _make_pattern_field(dtype_name, geo, mult, mem_type="cpu", global_pattern=False):
    field = q.Field(getattr(q.DataType, dtype_name), geo, mult)
    arr = np.asarray(field)
    if global_pattern:
        gidx = _local_global_indices(geo)
    else:
        gidx = np.arange(arr.shape[0], dtype=np.int64)
    vals = _pattern_values(gidx, mult, arr.shape[2:], arr.dtype)
    arr[...] = vals
    del arr
    if mem_type != "cpu":
        field.set_mem_type(mem_type)
    return field

def _global_pattern_values(geo, dtype, mult, comp_shape):
    total_site = [int(x) for x in geo.total_site.to_list()]
    total_volume = int(np.prod(total_site))
    gidx = np.arange(total_volume, dtype=np.int64)
    return _pattern_values(gidx, mult, comp_shape, dtype)

def _expected_char_glb_sum(geo, expected_global):
    """Return the expected global ``Char`` sum.\n
    The local per-rank contributions are summed modulo 256 (``int8``
    wrapping) and combined across ranks by the historical ``MPI_BXOR``
    reduction used by ``glb_sum`` for ``Char``.
    """
    total_site = [int(x) for x in geo.total_site.to_list()]
    node_site = [int(x) for x in geo.node_site.to_list()]
    total_volume = int(np.prod(total_site))
    gidx = np.arange(total_volume, dtype=np.int64)
    coords = []
    stride = 1
    for extent in total_site:
        coords.append((gidx // stride) % extent)
        stride *= extent
    rank_coords = np.stack(coords, axis=1) // np.asarray(node_site, dtype=np.int64)
    flat = np.asarray(expected_global)
    result = None
    for rank_coord in np.unique(rank_coords, axis=0):
        mask = np.all(rank_coords == rank_coord, axis=1)
        local_sum = flat[mask].sum(axis=0)
        local_sum = ((local_sum.astype(np.int64) + 128) % 256 - 128).astype(np.int8)
        result = local_sum if result is None else np.bitwise_xor(result, local_sum)
    return result

def _encoded(result):
    arr = np.asarray(result)
    return (tuple(arr.shape), arr.tobytes())

def _assert_same_encoding(test, first, later, label):
    test.assertEqual(first[0], later[0], f"{label}: shape changed")
    test.assertEqual(first[1], later[1], f"{label}: bytes changed")

### -------------------------------------------------------------------
### Fresh-process determinism probe

_CHILD_CODE = """
import json
import os
import struct\n
import numpy as np\n
import qlat as q\n
MARKER = "FIELD_REDUCE_PROBE "
USE_ACC = os.environ.get("QLAT_TEST_FIELD_REDUCE_ACC", "0") == "1"\n
def _pattern_values(gidx, mult, comp_shape, dtype):
    gidx = np.asarray(gidx, dtype=np.int64)
    ncomp = int(np.prod(comp_shape)) if comp_shape else 1
    g = gidx[:, None, None]
    m = np.arange(mult, dtype=np.int64)[None, :, None]
    c = np.arange(ncomp, dtype=np.int64)[None, None, :]
    shape = (len(gidx), mult) + tuple(comp_shape)
    if np.issubdtype(dtype, np.complexfloating):
        re = ((g * 7 + m * 11 + c * 13 + 3) % 23 - 11) / 8.0
        im = ((g * 3 + m * 5 + c * 17 + 1) % 19 - 9) / 8.0
        return (re + 1j * im).astype(dtype).reshape(shape)
    if np.issubdtype(dtype, np.integer):
        return (((g * 5 + m * 3 + 1) % 21) - 10).astype(dtype).reshape(shape)
    return (((g * 7 + m * 11 + c * 13 + 3) % 23 - 11) / 8.0).astype(dtype).reshape(shape)\n
def _encoded(result):
    a = np.asarray(result)
    return {"shape": list(a.shape), "hex": a.tobytes().hex()}\n
def _make(name, geo, mult, mem):
    f = q.Field(getattr(q.DataType, name), geo, mult)
    a = np.asarray(f)
    vals = _pattern_values(np.arange(a.shape[0], dtype=np.int64), mult, a.shape[2:], a.dtype)
    a[...] = vals
    del a
    if mem != "cpu":
        f.set_mem_type(mem)
    return f\n
def _run(geo, cases):
    out = {}
    mems = ("cpu", "acc") if USE_ACC else ("cpu",)
    for mem in mems:
        for (name, mult, kinds) in cases:
            f = _make(name, geo, mult, mem)
            for kind in kinds:
                if kind == "sum":
                    r = f.glb_sum()
                elif kind == "max":
                    r = f.glb_max()
                elif kind == "min":
                    r = f.glb_min()
                elif kind == "tslice":
                    r = f.glb_sum_tslice()
                else:
                    raise ValueError(kind)
                out[f"{mem}:{name}:{mult}:{kind}"] = _encoded(r)
            out[f"{mem}:{name}:{mult}:mem_type"] = f.get_mem_type()
    return out\n
q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 4]))
small = [
    ("RealD", 2, ("sum", "max", "min", "tslice")),
    ("RealF", 2, ("sum", "max", "min")),
    ("ComplexD", 2, ("sum", "tslice")),
    ("ColorMatrix", 2, ("sum",)),
    ("Long", 2, ("sum", "max", "min")),
    ("Int", 2, ("sum",)),
    ("Char", 2, ("sum",)),
    ("WilsonMatrix", 1, ("sum",)),
]
data = {"small": _run(geo, small)}
large_geo = q.Geometry(q.Coordinate([8, 8, 8, 8]))
large = [("RealD", 2, ("sum", "max", "min")), ("RealF", 2, ("sum", "max", "min"))]
data["large"] = _run(large_geo, large)
gm = q.GaugeMomentum(geo)
gm.set_rand(q.RngState("field-reduce-probe"), 0.4)
mag = q.get_gm_force_magnitudes(gm, 4)
data["gm_max"] = struct.pack(">d", float(mag[-1])).hex()
print(MARKER + json.dumps(data))
"""

def _clean_subprocess_env(extra):
    env = os.environ.copy()
    for key in (
        "q_default_mem_type",
        "q_num_threads",
        "OMP_NUM_THREADS",
        "q_acc_num_threads",
    ):
        env.pop(key, None)
    entries = []
    for entry in env.get("PYTHONPATH", "").split(os.pathsep):
        if not entry:
            continue
        resolved = os.path.abspath(entry)
        if resolved in (
            _REPO_ROOT,
            os.path.join(_REPO_ROOT, "qlat"),
            os.path.join(_REPO_ROOT, "qlat-utils"),
        ):
            continue
        entries.append(entry)
    if entries:
        env["PYTHONPATH"] = os.pathsep.join(entries)
    else:
        env.pop("PYTHONPATH", None)
    env.update(extra)
    env["QLAT_TEST_FIELD_REDUCE_ACC"] = "1" if _acc_label_allowed() else "0"
    return env

def setUpModule():
    begin_mpi_once()

### -------------------------------------------------------------------

class TestFieldReduceDeterminism(unittest.TestCase):
    """Host determinism, device-path determinism and value agreement."""

    def setUp(self):
        self.geo = q.Geometry(q.Coordinate(list(get_total_site())))

    ### repeated in-process bit-exactness ---

    def test_host_reductions_repeated_bit_exact(self):
        for name in _ALL_DTYPES:
            kinds = ("sum", "max", "min") if name in _EXTREME_DTYPES else ("sum",)
            with self.subTest(dtype=name):
                for kind in kinds:
                    f = _make_pattern_field(name, self.geo, 2)
                    fn = getattr(f, f"glb_{kind}")
                    first = _encoded(fn())
                    for _ in range(4):
                        _assert_same_encoding(
                            self, first, _encoded(fn()), f"{name}/{kind}"
                        )
        for name in ("RealD", "ComplexD"):
            with self.subTest(dtype=name, kind="sum_tslice"):
                f = _make_pattern_field(name, self.geo, 2)
                for t_dir in (0, 3):
                    first = _encoded(f.glb_sum_tslice(t_dir=t_dir))
                    for _ in range(4):
                        _assert_same_encoding(
                            self,
                            first,
                            _encoded(f.glb_sum_tslice(t_dir=t_dir)),
                            f"{name}/sum_tslice/t_dir={t_dir}",
                        )

    def test_acc_reductions_bit_exact_and_match_host(self):
        mem = _acc_mem_type()
        for name in _ALL_DTYPES:
            kinds = ("sum", "max", "min") if name in _EXTREME_DTYPES else ("sum",)
            with self.subTest(dtype=name):
                for kind in kinds:
                    f_cpu = _make_pattern_field(name, self.geo, 2, "cpu")
                    f_acc = _make_pattern_field(name, self.geo, 2, mem)
                    fn_cpu = getattr(f_cpu, f"glb_{kind}")
                    fn_acc = getattr(f_acc, f"glb_{kind}")
                    first = _encoded(fn_cpu())
                    if mem == "acc":
                        self.assertEqual(f_acc.get_mem_type(), "acc")
                    for _ in range(4):
                        _assert_same_encoding(
                            self, first, _encoded(fn_acc()), f"{name}/{kind}/acc"
                        )
                        if mem == "acc":
                            self.assertEqual(f_acc.get_mem_type(), "acc")
        with self.subTest(kind="sum_tslice"):
            f_cpu = _make_pattern_field("ComplexD", self.geo, 2, "cpu")
            f_acc = _make_pattern_field("ComplexD", self.geo, 2, mem)
            first = _encoded(f_cpu.glb_sum_tslice())
            for _ in range(4):
                _assert_same_encoding(
                    self, first, _encoded(f_acc.glb_sum_tslice()), "ComplexD/tslice/acc"
                )

    def test_both_mem_type_reductions_bit_exact(self):
        mem = _both_mem_type()
        for name in _BOTH_DTYPES:
            kinds = ("sum", "max", "min") if name in _EXTREME_DTYPES else ("sum",)
            with self.subTest(dtype=name):
                for kind in kinds:
                    f_cpu = _make_pattern_field(name, self.geo, 2, "cpu")
                    f_both = _make_pattern_field(name, self.geo, 2, mem)
                    fn_cpu = getattr(f_cpu, f"glb_{kind}")
                    fn_both = getattr(f_both, f"glb_{kind}")
                    first = _encoded(fn_cpu())
                    if mem == "both":
                        self.assertEqual(f_both.get_mem_type(), "both")
                    for _ in range(4):
                        _assert_same_encoding(
                            self, first, _encoded(fn_both()), f"{name}/{kind}/both"
                        )
                        if mem == "both":
                            self.assertEqual(f_both.get_mem_type(), "both")

    ### values against the global field ---

    def test_reductions_match_global_pattern(self):
        for name in _ALL_DTYPES:
            dtype = getattr(q.DataType, name)
            field = q.Field(dtype, self.geo, 2)
            arr = np.asarray(field)
            comp_shape = arr.shape[2:]
            gidx = _local_global_indices(self.geo)
            vals = _pattern_values(gidx, 2, comp_shape, arr.dtype)
            arr[...] = vals
            expected_global = _global_pattern_values(self.geo, arr.dtype, 2, comp_shape)
            del arr
            with self.subTest(dtype=name, kind="sum"):
                got = np.asarray(field.glb_sum())
                if expected_global.dtype == np.int8:
                    exp = _expected_char_glb_sum(self.geo, expected_global)
                else:
                    exp = expected_global.sum(axis=0)
                self.assertEqual(got.shape, (1,) + exp.shape)
                np.testing.assert_array_equal(got[0], exp)
            if name in _EXTREME_DTYPES:
                for kind in ("max", "min"):
                    with self.subTest(dtype=name, kind=kind):
                        got = np.asarray(getattr(field, f"glb_{kind}")())
                        exp = getattr(expected_global, kind)(axis=0)
                        self.assertEqual(got.shape, (1,) + exp.shape)
                        np.testing.assert_array_equal(got[0], exp)

    def test_sum_tslice_matches_global_pattern(self):
        for name in ("RealD", "ComplexD", "ColorMatrix"):
            dtype = getattr(q.DataType, name)
            field = q.Field(dtype, self.geo, 2)
            arr = np.asarray(field)
            comp_shape = arr.shape[2:]
            gidx = _local_global_indices(self.geo)
            arr[...] = _pattern_values(gidx, 2, comp_shape, arr.dtype)
            expected_global = _global_pattern_values(self.geo, arr.dtype, 2, comp_shape)
            del arr
            total_site = [int(x) for x in self.geo.total_site.to_list()]
            lx, ly, lz, lt = total_site
            reshaped = expected_global.reshape((lt, lz, ly, lx, 2) + tuple(comp_shape))
            exp = reshaped.sum(axis=(1, 2, 3))
            with self.subTest(dtype=name, kind="sum_tslice"):
                got = np.asarray(field.glb_sum_tslice())
                self.assertEqual(got.shape, exp.shape)
                np.testing.assert_array_equal(got, exp)

    ### NaN and signed-zero comparator ---

    def _special_field(self, name, geo, mem_type):
        dtype = np.dtype(np.float64 if name == "RealD" else np.float32)
        field = q.Field(getattr(q.DataType, name), geo, 6)
        arr = np.asarray(field)
        n = arr.shape[0]
        if dtype in (np.dtype(np.float64), np.dtype(np.float32)):
            arr[:, 0] = np.where(np.arange(n) % 2 == 0, -0.0, 0.0)
            arr[:, 1] = -0.0
            arr[:, 2] = 0.0
            arr[:, 3] = ((np.arange(n) * 7) % 23 - 11) / 8.0
            arr[0, 3] = np.nan
            arr[:, 4] = np.where(np.arange(n) % 2 == 0, np.inf, -np.inf)
            arr[:, 5] = np.nan
        else:
            raise AssertionError(f"unsupported dtype {dtype}")
        del arr
        if mem_type != "cpu":
            field.set_mem_type(mem_type)
        return field

    def _check_special_field(self, field, label):
        got_max = np.asarray(field.glb_max())[0]
        got_min = np.asarray(field.glb_min())[0]
        got_sum = np.asarray(field.glb_sum())[0]
        # m=0: both +0 and -0 present.
        self.assertEqual(got_max[0], 0)
        self.assertEqual(got_min[0], 0)
        self.assertFalse(bool(np.signbit(got_max[0])))
        self.assertTrue(bool(np.signbit(got_min[0])))
        # m=1: only -0 -> both results keep -0.
        self.assertTrue(bool(np.signbit(got_max[1])))
        self.assertTrue(bool(np.signbit(got_min[1])))
        # m=2: only +0 -> both results keep +0.
        self.assertFalse(bool(np.signbit(got_max[2])))
        self.assertFalse(bool(np.signbit(got_min[2])))
        # m=3: one NaN -> max/min return the canonical quiet NaN.
        self.assertTrue(np.isnan(got_max[3]))
        self.assertTrue(np.isnan(got_min[3]))
        self.assertFalse(bool(np.signbit(got_max[3])))
        self.assertFalse(bool(np.signbit(got_min[3])))
        self.assertTrue(np.isnan(got_sum[3]))
        self.assertTrue(np.isnan(got_sum[5]))
        # m=4: +inf and -inf.
        self.assertTrue(np.isposinf(got_max[4]))
        self.assertTrue(np.isneginf(got_min[4]))
        # Repeatability of every result, including the NaN sum.
        for kind in ("max", "min", "sum"):
            first = _encoded(getattr(field, f"glb_{kind}")())
            for _ in range(3):
                _assert_same_encoding(
                    self,
                    first,
                    _encoded(getattr(field, f"glb_{kind}")()),
                    f"{label}/{kind}",
                )
        return got_max, got_min

    def test_nan_and_signed_zero_comparator(self):
        for name in ("RealD", "RealF"):
            with self.subTest(dtype=name, mem="cpu"):
                field = self._special_field(name, self.geo, "cpu")
                self._check_special_field(field, f"{name}/cpu")
            with self.subTest(dtype=name, mem="acc"):
                field = self._special_field(name, self.geo, _acc_mem_type())
                _got_max, _got_min = self._check_special_field(field, f"{name}/acc")
                if _acc_mem_type() == "acc":
                    self.assertEqual(field.get_mem_type(), "acc")

    ### edge geometries ---

    def test_single_site_local_geometry(self):
        size_node = get_size_node()
        geo = q.Geometry(q.Coordinate([int(x) for x in size_node]))
        self.assertEqual(int(geo.local_volume), 1)
        for name in ("RealD", "RealF", "ComplexD", "Long", "Int"):
            for mem in ("cpu", _acc_mem_type()):
                with self.subTest(dtype=name, mem=mem):
                    field = q.Field(getattr(q.DataType, name), geo, 2)
                    arr = np.asarray(field)
                    vals = _pattern_values(np.arange(1), 2, arr.shape[2:], arr.dtype)
                    arr[0, :] = vals[0]
                    del arr
                    if mem != "cpu":
                        field.set_mem_type(mem)
                    got_sum = np.asarray(field.glb_sum())[0]
                    exp_sum = vals[0] * int(q.get_num_node())
                    np.testing.assert_array_equal(got_sum, exp_sum)
                    if name in _EXTREME_DTYPES:
                        got_max = np.asarray(field.glb_max())[0]
                        got_min = np.asarray(field.glb_min())[0]
                        np.testing.assert_array_equal(got_max, vals[0])
                        np.testing.assert_array_equal(got_min, vals[0])

    def test_large_local_volume_block_cap(self):
        size_node = [int(x) for x in get_size_node()]
        local_site = 17
        geo = q.Geometry(q.Coordinate([local_site * s for s in size_node]))
        self.assertEqual(int(geo.local_volume), local_site**4)
        for name in ("RealD", "RealF"):
            for mem in ("cpu", _acc_mem_type()):
                with self.subTest(dtype=name, mem=mem):
                    field = _make_pattern_field(name, geo, 1, mem)
                    first = _encoded(field.glb_sum())
                    for _ in range(2):
                        _assert_same_encoding(
                            self, first, _encoded(field.glb_sum()), f"{name}/{mem}/sum"
                        )
                    first_max = _encoded(field.glb_max())
                    _assert_same_encoding(
                        self, first_max, _encoded(field.glb_max()), f"{name}/{mem}/max"
                    )
                    first_min = _encoded(field.glb_min())
                    _assert_same_encoding(
                        self, first_min, _encoded(field.glb_min()), f"{name}/{mem}/min"
                    )

    ### fresh processes over environment matrix ---

    def test_fresh_process_environment_invariance(self):
        results = {}
        env_cases = []
        for label, extra in _ENV_CASES:
            env_cases.append((label, _clean_subprocess_env(extra)))
        for label, env in env_cases:
            with self.subTest(env=label):
                with tempfile.TemporaryDirectory(prefix="qlat-field-reduce-") as tmpdir:
                    proc = subprocess.run(
                        [sys.executable, "-c", _CHILD_CODE],
                        cwd=tmpdir,
                        capture_output=True,
                        text=True,
                        env=env,
                        timeout=300,
                    )
                self.assertEqual(
                    proc.returncode,
                    0,
                    f"fresh process failed ({label})\n"
                    f"stdout:\n{proc.stdout[-4000:]}\nstderr:\n{proc.stderr[-4000:]}",
                )
                lines = [
                    line[len(_PROBE_MARKER) :]
                    for line in proc.stdout.splitlines()
                    if line.startswith(_PROBE_MARKER)
                ]
                self.assertEqual(len(lines), 1, f"missing probe line ({label})")
                results[label] = json.loads(lines[0])
        labels = list(results)
        for label in labels[1:]:
            self.assertEqual(
                results[label],
                results[labels[0]],
                f"fresh-process results differ: {labels[0]} vs {label}",
            )
        if _acc_label_allowed():
            data = results[labels[0]]
            for key, val in data["small"].items():
                if key.startswith("acc:") and key.endswith(":mem_type"):
                    self.assertEqual(val, "acc")
            for key, val in data["large"].items():
                if key.startswith("acc:") and key.endswith(":mem_type"):
                    self.assertEqual(val, "acc")

### -------------------------------------------------------------------

class TestGetFieldMaxDeterminism(unittest.TestCase):
    """``get_gm_force_magnitudes`` paths through deterministic max reduction."""

    def setUp(self):
        self.geo = q.Geometry(q.Coordinate(list(get_total_site())))

    def _gm(self):
        gm = q.GaugeMomentum(self.geo)
        gm.set_rand(q.RngState("field-reduce-gm-seed"), 0.5)
        return gm

    def test_get_gm_force_magnitudes_repeated_bit_exact(self):
        gm = self._gm()
        for n_elems in (4, 10):
            with self.subTest(n_elems=n_elems):
                first = q.get_gm_force_magnitudes(gm, n_elems)
                self.assertTrue(np.isfinite(first[-1]))
                self.assertGreaterEqual(first[-1], 0.0)
                self.assertGreaterEqual(first[-1], first[0])
                for _ in range(4):
                    later = q.get_gm_force_magnitudes(gm, n_elems)
                    self.assertEqual(
                        np.asarray(later, dtype=np.float64).tobytes(),
                        np.asarray(first, dtype=np.float64).tobytes(),
                    )

if __name__ == "__main__":
    unittest.main()
