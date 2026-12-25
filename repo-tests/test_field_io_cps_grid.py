"""Frozen CPS/Grid propagator format compatibility tests.\n
These run the CPS/Grid wrappers in subprocesses so global Grid/QMP
initialization cannot leak into the main qlat test process.  Fixture bytes
under qlat/tests/fixtures/field-io are old-code standalone evidence and are
never regenerated here.  This repository-level test requires all packages to
be installed and never skips when a package or source tree is missing.
"""

import hashlib
import importlib.util
import inspect
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

import qlat as q

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _repo_helpers import REPO_ROOT

FIXTURES = REPO_ROOT / "qlat" / "tests" / "fixtures" / "field-io"
MANIFEST = json.loads((FIXTURES / "manifest.json").read_text())

def new_io_available():
    field_cls = getattr(q, "Field", None)
    try:
        sig = inspect.signature(field_cls.save)
    except (AttributeError, TypeError, ValueError):
        return False
    return "skip_if_exists" in sig.parameters and "new_size_node" in sig.parameters

def expected_values(entry):
    meta = entry["values"]
    arr = np.empty(meta["shape"], dtype=np.dtype(meta["numpy_dtype"]))
    flat = arr.reshape(-1)
    idx = np.arange(flat.size, dtype=np.int64) + int(meta["offset"])
    vals = (0.25 * (idx % 17) - 1.0) + 1j * (0.125 * (idx % 13) - 0.5)
    flat[...] = vals.astype(arr.dtype)
    return arr

def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

CPS_SCRIPT = r"""
import sys
import json
import re
import numpy as np
import qlat_cps as q
from pathlib import Path
fixture = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
entry_json = json.loads(sys.argv[3])
total_site = entry_json["geometry"]["total_site"]
sys.argv = [sys.argv[0], "-qmp-geom", "1", "1", "1", "1"] + sys.argv[1:]
q.begin_with_cps(q.Coordinate(total_site))
geo = q.Geometry(q.Coordinate(total_site))
prop = q.Prop(geo)
arr = np.asarray(prop)
idx = np.arange(arr.size, dtype=np.int64)
vals = (0.25 * (idx % 17) - 1.0) + 1j * (0.125 * (idx % 13) - 0.5)
arr.reshape(-1)[...] = vals.astype(arr.dtype)
# A live host view pins the destination slot; release it before the loader
# replaces the whole field.
del arr
q.load_cps_prop_double(prop, str(fixture))
expected = np.empty(entry_json["values"]["shape"], dtype=np.dtype(entry_json["values"]["numpy_dtype"]))
flat = expected.reshape(-1)
vals2 = (0.25 * (idx % 17) - 1.0) + 1j * (0.125 * (idx % 13) - 0.5)
flat[...] = vals2.astype(flat.dtype)
loaded = np.asarray(prop)
assert np.array_equal(loaded, expected)
del loaded
out = out_dir / "cps_prop_double.out"
q.save_cps_prop_double(prop, str(out))
def canonical_bytes(data):
    return re.sub(rb"<(date|created|creation_date|archive_date|creator(?:_[A-Za-z0-9_]+)?)>[^<]*</\1>", rb"<\1></\1>", data)
assert canonical_bytes(out.read_bytes()) == canonical_bytes(fixture.read_bytes())
q.end_with_cps()
print("CPS_PROP_OK")
"""

GRID_SCRIPT = r"""
import sys
import json
import re
import numpy as np
import qlat_grid as q
from pathlib import Path
entry_json = json.loads(sys.argv[1])
fixture = Path(sys.argv[2])
out_dir = Path(sys.argv[3])
total_site = entry_json["geometry"]["total_site"]
q.begin_with_grid()
geo = q.Geometry(q.Coordinate(total_site))
prop = q.Prop(geo)
arr = np.asarray(prop)
idx = np.arange(arr.size, dtype=np.int64)
vals = (0.25 * (idx % 17) - 1.0) + 1j * (0.125 * (idx % 13) - 0.5)
arr.reshape(-1)[...] = vals.astype(arr.dtype)
# A live host view pins the destination slot; release it before the loader
# replaces the whole field.
del arr
kind = entry_json["id"].rsplit("_", 1)[-1]
save_fn = getattr(q, "save_grid_prop_" + kind)
load_fn = getattr(q, "load_grid_prop_" + kind)
load_fn(prop, str(fixture))
expected = np.empty(entry_json["values"]["shape"], dtype=np.dtype(entry_json["values"]["numpy_dtype"]))
flat = expected.reshape(-1)
flat[...] = vals.astype(flat.dtype)
loaded = np.asarray(prop)
assert np.array_equal(loaded, expected)
del loaded
out = out_dir / ("grid_prop_" + kind + ".out")
save_fn(prop, str(out))
def _grid_records(data):
    out = []
    pos = 0
    while pos < len(data):
        assert data[pos:pos + 4] == b"Eg\x89\xab"
        length = int.from_bytes(data[pos + 12:pos + 16], "big")
        header = bytearray(data[pos:pos + 144])
        header[12:16] = b"\0\0\0\0"
        body = data[pos + 144:pos + 144 + length]
        out.append((bytes(header), body))
        nxt = (pos + 144 + length + 7) // 8 * 8
        pos = len(data) if nxt > len(data) else nxt
    return out
def canonical_bytes(data):
    out = []
    for header, body in _grid_records(data):
        if body.lstrip().startswith(b"<?xml"):
            body = re.sub(
                rb"<(date|created|creation_date|archive_date|creator(?:_[A-Za-z0-9_]+)?)>[^<]*</\1>",
                rb"<\1></\1>",
                body,
            )
        out.append((header, body))
    return out
assert canonical_bytes(out.read_bytes()) == canonical_bytes(fixture.read_bytes())
q.end_with_grid()
print("GRID_PROP_OK")
"""

class CpsGridPropFormatTest(unittest.TestCase):
    def setUp(self):
        if not new_io_available():
            self.fail(
                "new erased Field I/O API is not available; repo-tests require the installed qlat API"
            )
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-cps-grid-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _run(self, script_text, args, module_name):
        if importlib.util.find_spec(module_name) is None:
            self.fail(
                f"{module_name} is not installed; repo-tests require all packages installed"
            )
        script = self.tmp / (module_name + "_check.py")
        script.write_text(script_text)
        proc = subprocess.run(
            [sys.executable, str(script)] + [str(a) for a in args],
            capture_output=True,
            text=True,
            env=__import__("os").environ,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"{module_name} compatibility subprocess failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )

    def test_cps_prop_double_read_old_write_identical(self):
        entry = next(e for e in MANIFEST["fixtures"] if e["id"] == "cps_prop_double")
        fixture = FIXTURES / entry["files"][0]["path"]
        self.assertEqual(sha256_file(fixture), entry["files"][0]["sha256"])
        self._run(
            CPS_SCRIPT,
            [
                fixture,
                self.tmp,
                json.dumps(entry, sort_keys=True),
            ],
            "qlat_cps",
        )

    def test_grid_prop_float_double_read_old_write_identical(self):
        for entry in MANIFEST["fixtures"]:
            if entry["category"] != "grid_prop":
                continue
            with self.subTest(fixture=entry["id"]):
                fixture = FIXTURES / entry["files"][0]["path"]
                self.assertEqual(sha256_file(fixture), entry["files"][0]["sha256"])
                self._run(
                    GRID_SCRIPT,
                    [
                        json.dumps(entry, sort_keys=True),
                        fixture,
                        self.tmp,
                    ],
                    "qlat_grid",
                )

if __name__ == "__main__":
    unittest.main()
