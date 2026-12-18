"""
CLI regression tests for ``python3 -m qlat_utils`` subcommands.\n
These run the real CLI entry point in a subprocess against the same installed
``qlat_utils`` package as the test process, so they cover dispatch and
exit-status behaviour as well as the script logic.\n
"""

import os
import subprocess
import sys
import tempfile
import unittest

import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase

### -------------------------------------------------------------------

def run_cli(args, cwd):
    """Run ``python3 -m qlat_utils <args>`` against the tested package."""
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(qu.__file__)))
    env = os.environ.copy()
    pythonpath = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = package_parent + (os.pathsep + pythonpath if pythonpath else "")
    return subprocess.run(
        [sys.executable, "-m", "qlat_utils", *args],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

class TestLatDataDiffCli(QlatUtilsTestCase):
    """The ``lat-data-diff`` CLI must fail cleanly on differing dtypes."""

    def test_inferred_dtypes_differ_clean_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            first = os.path.join(tmpdir, "complex.lat")
            second = os.path.join(tmpdir, "real.lat")
            with open(first, "wb") as fp:
                fp.write(qu.LatData(dtype=qu.DataType.ComplexD).save_str())
            with open(second, "wb") as fp:
                fp.write(qu.LatData(dtype=qu.DataType.RealD).save_str())
            result = run_cli(["lat-data-diff", first, second], tmpdir)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout, "")
        self.assertEqual(
            result.stderr,
            "lat-data-diff: inferred dtypes differ: "
            f"'{first}' is ComplexD, '{second}' is RealD; "
            "convert one file explicitly with astype(dtype) before comparing\n",
        )
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("AttributeError", result.stderr)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
