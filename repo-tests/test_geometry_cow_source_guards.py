"""Repository-level Geometry COW source guards.\n
These guards inspect sibling source trees (qlat-utils and examples-py) in
addition to the qlat sources, so they live in repo-tests/ and require the full
checkout.  They are moved from qlat/tests/test_geometry_cow.py.
"""

import glob
import os
import re
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _repo_helpers import REPO_ROOT

SOURCE_PACKAGE_DIR = str(REPO_ROOT / "qlat" / "qlat")

def _read_source(relative_path):
    path = os.path.join(SOURCE_PACKAGE_DIR, relative_path)
    with open(path, encoding="utf-8") as f:
        return f.read()

class TestGeometryCowStaticGuards(unittest.TestCase):
    """Guards against reintroducing in-place writes of shared Geometry."""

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
            str(REPO_ROOT),
            "qlat-utils",
            "qlat_utils",
            "include",
            "qlat-utils",
            "vector.h",
        )
        self.assertTrue(
            os.path.isfile(vector_path),
            f"qlat-utils source header is missing: {vector_path}",
        )
        with open(vector_path, encoding="utf-8") as f:
            self.assertIn("void swap_box_handles(", f.read())

    def test_examples_use_clean_assign_rebind_not_swap(self):
        examples_dir = os.path.join(str(REPO_ROOT), "examples-py")
        self.assertTrue(
            os.path.isdir(examples_dir),
            f"examples-py source tree is missing: {examples_dir}",
        )
        offenders = []
        for path in sorted(glob.glob(os.path.join(examples_dir, "*.py"))):
            with open(path, encoding="utf-8") as f:
                for lineno, line in enumerate(f, 1):
                    code = line.split("#", 1)[0]
                    removed_swap_names = "|".join(
                        ("sw" + "ap", "sw" + "ap_cast", "sw" + "ap_sp_cast")
                    )
                    if re.search(r"\.(?:" + removed_swap_names + r")\s*\(", code):
                        offenders.append(
                            f"{os.path.relpath(path, str(REPO_ROOT))}:{lineno}: "
                            f"{line.strip()}"
                        )
        self.assertEqual(
            offenders,
            [],
            "examples-py must use assign/rebind, not the removed public swap "
            "APIs:\n" + "\n".join(offenders),
        )

if __name__ == "__main__":
    unittest.main()
