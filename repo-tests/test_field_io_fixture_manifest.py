"""Repository-level check that the existing qlat-utils LatData fixture corpus is unchanged.\n
The fixture corpus itself lives in the qlat-utils sibling tree, so this check
moved from qlat/tests/test_field_io_format.py to repo-tests/ and runs only in
a full checkout with every package installed.
"""

import hashlib
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _repo_helpers import REPO_ROOT

FIXTURES = REPO_ROOT / "qlat" / "tests" / "fixtures" / "field-io"
MANIFEST = json.loads((FIXTURES / "manifest.json").read_text())

def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

class FixtureIntegrityTest(unittest.TestCase):
    def test_existing_latdata_fixture_manifest_is_unchanged(self):
        entry = MANIFEST["existing_lat_fixtures"]
        lat_manifest = REPO_ROOT / entry["path"] / "manifest.json"
        self.assertTrue(
            lat_manifest.is_file(),
            f"sibling qlat-utils LatData fixture manifest is missing: {lat_manifest}",
        )
        self.assertEqual(sha256_file(lat_manifest), entry["manifest_sha256"])

if __name__ == "__main__":
    unittest.main()
