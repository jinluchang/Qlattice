"""Frozen old-code QAR/LatData format evidence tests.\n
QAR and LatData formats are unchanged by the typed-I/O removal; old fixture
bytes are standalone evidence and are never regenerated with new code.
"""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase

DATA = Path(__file__).resolve().parent / "data"
QAR_FIXTURES = DATA / "io_format_fixtures"
LAT_FIXTURES = DATA / "lat_fixtures"

def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

class QarFormatFreezeTest(QlatUtilsTestCase):
    def setUp(self):
        self.addCleanup(qu.clear_all_caches)

    def test_qar_fixture_manifest_and_hashes(self):
        manifest = json.loads((QAR_FIXTURES / "manifest.json").read_text())
        self.assertTrue(manifest["frozen"])
        self.assertEqual(
            manifest["old_commit"], "6c185ae3c8d79294c8f77205e23e750abb388821"
        )
        for fixture in manifest["fixtures"]:
            p = QAR_FIXTURES / fixture["path"]
            self.assertTrue(p.is_file())
            self.assertEqual(p.stat().st_size, fixture["size"])
            self.assertEqual(sha256_file(p), fixture["sha256"])

    def test_qar_old_fixture_read_and_byte_identical_new_write(self):
        manifest = json.loads((QAR_FIXTURES / "manifest.json").read_text())
        fixture = manifest["fixtures"][0]
        old_path = QAR_FIXTURES / fixture["path"]
        qar = qu.open_qar(str(old_path), "r")
        try:
            self.assertEqual(qar.list(), fixture["list"])
            for rec in fixture["records"]:
                self.assertEqual(qar.has(rec["fn"]), True)
                self.assertEqual(qar.read_data_bytes(rec["fn"]), rec["data"].encode())
                self.assertEqual(qar.read_info(rec["fn"]), rec["info"].encode())
        finally:
            qar.close()
        with tempfile.TemporaryDirectory() as tmpdir:
            new_path = Path(tmpdir) / "qar_basic.qar"
            qar = qu.open_qar(str(new_path), "w")
            try:
                qar.write("fn-a", "info-a", [b"first-record-payload"])
                qar.write("fn-b", "info-b", [b"second"])
                qar.write("fn-skip", "info-skip", [b"skip-payload"])
                ret = qar.write("fn-skip", "info-skip", [b"other"], skip_if_exist=True)
                self.assertEqual(ret, 0)
            finally:
                qar.close()
            self.assertEqual(sha256_file(new_path), sha256_file(old_path))
            self.assertEqual(new_path.read_bytes(), old_path.read_bytes())

    def test_existing_latdata_frozen_fixtures_unchanged(self):
        manifest = json.loads((LAT_FIXTURES / "manifest.json").read_text())
        self.assertTrue(manifest["frozen"])
        count = 0
        for entry in manifest["files"]:
            p = LAT_FIXTURES / entry["path"]
            self.assertTrue(p.is_file(), entry["path"])
            self.assertEqual(p.stat().st_size, entry["size"], entry["path"])
            self.assertEqual(sha256_file(p), entry["sha256"], entry["path"])
            count += 1
        self.assertEqual(count, 99)

if __name__ == "__main__":
    unittest.main()
