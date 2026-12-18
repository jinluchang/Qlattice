"""
``.lat`` serialization, the frozen fixture corpus and versioned pickle
state for the single-class :class:`qlat_utils.LatData`.\n
The fixture corpus under ``tests/data/lat_fixtures/`` is **read-only** (frozen by
P1-01).  Tests here never regenerate or rewrite it: the manifest hashes/sizes
are asserted first, the five normative golden byte strings are checked
byte-for-byte against the new writer, every accepted old-writer fixture is
loaded through the current ``.lat`` parser and compared with the manifest's
``expected_new`` record, and every invalid fixture (plus the manifest's derived
trailing-bytes and synthetic limit cases) is rejected with ``ValueError``.\n
The format is the unversioned ``.lat`` format (r5 §7.1; same bytes as earlier releases): element-kind
header line, text metadata, CRC-32 of the little-endian payload in the header
field, ``END_HEADER``, then payload; there is no magic/version/state field and
no trailer CRC.  Pickles use the versioned v1 tuple state; old pickle states
(the 5-element list, old typed-class states, pre-version dict states, and
canonical-string dtype states) are **not** supported and are rejected
explicitly.
"""

import hashlib
import json
import os
import pathlib
import pickle
import tempfile
import unittest
import zlib

import numpy as np
import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase

### -------------------------------------------------------------------

FIXTURE_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "data", "lat_fixtures"
)

ELEMENT_HEADER_LINES = {
    "real_d": "#!/usr/bin/env lat-io-glimpse\n",
    "real_f": "#!/usr/bin/env lat-io-real-f-glimpse\n",
    "int": "#!/usr/bin/env lat-io-int-glimpse\n",
    "long": "#!/usr/bin/env lat-io-long-glimpse\n",
}

DTYPE_TO_HEADER_FAMILY = {
    qu.DataType.ComplexD: "real_d",
    qu.DataType.RealD: "real_d",
    qu.DataType.ComplexF: "real_f",
    qu.DataType.RealF: "real_f",
    qu.DataType.Long: "long",
    qu.DataType.Int: "int",
}

CANONICAL_DTYPES = (
    qu.DataType.ComplexD,
    qu.DataType.RealD,
    qu.DataType.ComplexF,
    qu.DataType.RealF,
    qu.DataType.Long,
    qu.DataType.Int,
)

### -------------------------------------------------------------------

def npdtype(dtype):
    if isinstance(dtype, qu.DataType):
        return dtype.to_numpy()
    return np.dtype(dtype)

def as_datatype(dtype):
    if isinstance(dtype, qu.DataType):
        return dtype
    return qu.DataType.from_numpy(np.dtype(dtype))

def load_manifest():
    with open(os.path.join(FIXTURE_DIR, "manifest.json"), encoding="utf-8") as fp:
        return json.load(fp)

def fixture_bytes(rel_path):
    with open(os.path.join(FIXTURE_DIR, rel_path), "rb") as fp:
        return fp.read()

def golden_object(name):
    """Return the normative r5 §7.1 object for a golden file stem."""
    if name == "D":
        return qu.LatData()
    if name == "S":
        return qu.mk_lat_data([], dtype=qu.DataType.Int)
    if name == "E":
        return qu.mk_lat_data([["t", 0]], dtype=qu.DataType.RealD)
    if name == "R1":
        ld = qu.mk_lat_data([["t", 2, ["t0", "t1"]]], dtype=qu.DataType.Int)
        ld.from_list([1, -2])
        return ld
    if name == "R2":
        ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.ComplexF)
        ld.from_list([1 + 2j, -3 + 4j])
        return ld
    raise AssertionError(f"unknown golden object {name}")

def expected_array(expected):
    """Build the NumPy array described by a manifest ``expected_new`` dict."""
    dtype = np.dtype(expected["dtype"])
    shape = tuple(expected["shape"])
    values = expected["values"]
    if len(values) == 0:
        return np.zeros(shape, dtype=dtype)
    if dtype.kind == "c":
        flat = [complex(v[0], v[1]) for v in values]
    else:
        flat = list(values)
    arr = np.asarray(flat, dtype=dtype)
    return arr.reshape(shape)

def assert_lat_data_matches(test, ld, expected):
    test.assertEqual(ld.dtype, qu.DataType.from_numpy(np.dtype(expected["dtype"])))
    test.assertEqual(ld.shape, tuple(expected["shape"]))
    test.assertEqual(ld.info(), expected["info"])
    np.testing.assert_array_equal(ld.to_numpy(), expected_array(expected))

def make_saved_bytes(dtype, shape=("t", 2), values=(1, 2), labels=None):
    """Return ``.lat`` bytes for a small object of ``dtype``."""
    info = []
    if shape is not None:
        dim = [shape[0], shape[1]]
        if labels is not None:
            dim.append(labels)
        info.append(dim)
    dt = as_datatype(dtype)
    ld = qu.mk_lat_data(info, dtype=dt)
    if shape is not None:
        ld.from_list(list(values))
    else:
        ld.from_numpy(np.asarray(values, dtype=dt.to_numpy()))
    return ld.save_str()

def header_bytes(family="real_d", dim_lines=(), data_size=0, crc_field=None):
    """Assemble a ``.lat`` header from already-rendered dimension lines."""
    parts = [ELEMENT_HEADER_LINES[family]]
    parts.append(f"data_size\n{data_size}\n")
    parts.append(f"ndim: {len(dim_lines)}\n")
    parts.extend(dim_lines)
    crc_field = 0 if crc_field is None else crc_field
    parts.append(f"crc32: {crc_field:08X}\n")
    parts.append("END_HEADER\n")
    return "".join(parts).encode("utf-8")

def dim_line(name, size, labels=(), raw_labels=None):
    head = f'"{name}"[{size}]:'
    if raw_labels is not None:
        return head + raw_labels + "\n"
    if not labels:
        return head + "\n"
    return head + " " + " ".join(f'"{label}"' for label in labels) + "\n"

### -------------------------------------------------------------------

class TestLatFixtureCorpus(QlatUtilsTestCase):
    """Integrity of the frozen P1-01 corpus (read-only; never regenerated)."""

    @classmethod
    def setUpClass(cls):
        cls.manifest = load_manifest()

    def test_manifest_schema_and_counts(self):
        self.assertEqual(self.manifest["schema"], "qlat-lat-fixtures-v1")
        self.assertTrue(self.manifest["frozen"])
        self.assertEqual(len(self.manifest["files"]), 99)
        by_cat = {}
        for entry in self.manifest["files"]:
            by_cat.setdefault(entry["category"], []).append(entry)
        self.assertEqual(len(by_cat["golden"]), 5)
        self.assertEqual(len(by_cat["old-writer"]), 63)
        self.assertEqual(len(by_cat["invalid"]), 31)

    def test_every_fixture_matches_manifest_size_and_sha256(self):
        for entry in self.manifest["files"]:
            with self.subTest(path=entry["path"]):
                data = fixture_bytes(entry["path"])
                self.assertEqual(len(data), entry["size"])
                self.assertEqual(hashlib.sha256(data).hexdigest(), entry["sha256"])

    def test_known_answers(self):
        known = self.manifest["known_answers"]
        self.assertEqual(zlib.crc32(b"123456789") & 0xFFFFFFFF, 0xCBF43926)
        self.assertEqual(known["crc32_123456789"], "CBF43926")
        self.assertEqual(known["element_kind_headers"], ELEMENT_HEADER_LINES)
        for stem, golden in known["golden"].items():
            with self.subTest(stem=stem):
                data = fixture_bytes(golden["path"])
                self.assertEqual(len(data), golden["size"])
                self.assertEqual(hashlib.sha256(data).hexdigest(), golden["sha256"])
                header_line = golden["element_kind_header"] + "\n"
                self.assertTrue(data.startswith(header_line.encode("utf-8")))
                self.assertIn(
                    f"\ncrc32: {golden['crc32_field']}\nEND_HEADER\n".encode(),
                    data,
                )
                self.assertNotIn(b"trailer", data)

    def test_golden_header_data_size_and_no_trailer(self):
        known = self.manifest["known_answers"]["golden"]
        for stem, golden in known.items():
            with self.subTest(stem=stem):
                data = fixture_bytes(golden["path"])
                marker = b"data_size\n"
                start = data.index(marker) + len(marker)
                end = data.index(b"\n", start)
                self.assertEqual(int(data[start:end]), golden["data_size"])
                self.assertIn(b"END_HEADER\n", data)
                header_end = data.index(b"END_HEADER\n") + len(b"END_HEADER\n")
                self.assertEqual(len(data) - header_end, golden["data_size"])

### -------------------------------------------------------------------

class TestLatGoldenFiles(QlatUtilsTestCase):
    """The five normative r5 §7.1 byte strings."""

    def test_save_str_reproduces_golden_bytes(self):
        known = load_manifest()["known_answers"]["golden"]
        for stem in ("D", "S", "E", "R1", "R2"):
            with self.subTest(stem=stem):
                expected = fixture_bytes(known[f"{stem}.lat"]["path"])
                ld = golden_object(stem)
                self.assertEqual(ld.save_str(), expected)

    def test_save_and_save_node_write_the_golden_bytes(self):
        known = load_manifest()["known_answers"]["golden"]
        for stem in ("D", "S", "E", "R1", "R2"):
            with self.subTest(stem=stem):
                expected = fixture_bytes(known[f"{stem}.lat"]["path"])
                ld = golden_object(stem)
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, f"{stem}.lat")
                    self.assertIsNone(ld.save_node(path))
                    with open(path, "rb") as fp:
                        self.assertEqual(fp.read(), expected)
                    path2 = os.path.join(tmpdir, "sub", f"{stem}.lat")
                    self.assertIsNone(ld.save(path2))
                    with open(path2, "rb") as fp:
                        self.assertEqual(fp.read(), expected)

    def test_golden_files_load_through_all_transports(self):
        known = load_manifest()["known_answers"]["golden"]
        for stem in ("D", "S", "E", "R1", "R2"):
            with self.subTest(stem=stem):
                expected = known[f"{stem}.lat"]
                data = fixture_bytes(expected["path"])
                expected_ld = {
                    "status": "accepted",
                    "dtype": expected["dtype"],
                    "shape": expected["shape"],
                    "info": expected["info"],
                    "values": expected["values"],
                }
                loaded = qu.LatData()
                returned = loaded.load_str(data)
                self.assertIs(returned, loaded)
                assert_lat_data_matches(self, loaded, expected_ld)
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "fixture.lat")
                    with open(path, "wb") as fp:
                        fp.write(data)
                    local = qu.LatData()
                    self.assertIs(local.load_node(path), local)
                    assert_lat_data_matches(self, local, expected_ld)
                    collective = qu.LatData()
                    self.assertIs(collective.load(path), collective)
                    assert_lat_data_matches(self, collective, expected_ld)
                    module_ld = qu.load_lat_data(path)
                    self.assertIs(type(module_ld), qu.LatData)
                    assert_lat_data_matches(self, module_ld, expected_ld)

    def test_golden_shape_categories(self):
        d = golden_object("D")
        self.assertTrue(d.is_scalar())
        self.assertFalse(d.is_empty())
        self.assertEqual(d.shape, ())
        self.assertEqual(d.to_list(), [0j])
        self.assertEqual(d.info(), [])
        s = golden_object("S")
        self.assertTrue(s.is_scalar())
        self.assertIs(s.dtype, qu.DataType.Int)
        self.assertEqual(s.to_list(), [0])
        e = golden_object("E")
        self.assertTrue(e.is_empty())
        self.assertFalse(e.is_scalar())
        self.assertEqual(e.shape, (0,))
        self.assertEqual(e.to_list(), [])
        self.assertEqual(e.info(), [["t", 0, []]])
        r1 = golden_object("R1")
        self.assertFalse(r1.is_scalar())
        self.assertFalse(r1.is_empty())
        self.assertEqual(r1.info(), [["t", 2, ["t0", "t1"]]])
        self.assertEqual(r1.to_list(), [1, -2])
        r2 = golden_object("R2")
        self.assertIs(r2.dtype, qu.DataType.ComplexF)
        self.assertEqual(r2.to_list(), [1 + 2j, -3 + 4j])

    def test_save_of_empty_payload_has_zero_crc_and_empty_payload(self):
        data = golden_object("E").save_str()
        self.assertIn(b"crc32: 00000000\n", data)
        self.assertTrue(data.endswith(b"END_HEADER\n"))
        self.assertIn(b"data_size\n0\n", data)

### -------------------------------------------------------------------

class TestLatCorpusLoad(QlatUtilsTestCase):
    """Load every accepted fixture and reject every invalid one."""

    @classmethod
    def setUpClass(cls):
        cls.manifest = load_manifest()

    def accepted_entries(self):
        return [
            entry
            for entry in self.manifest["files"]
            if entry["expected_new"]["status"] == "accepted"
        ]

    def invalid_entries(self):
        return [
            entry
            for entry in self.manifest["files"]
            if entry["expected_new"]["status"] == "rejected"
        ]

    def test_all_accepted_fixtures_load_with_expected_result(self):
        for entry in self.accepted_entries():
            with self.subTest(path=entry["path"]):
                data = fixture_bytes(entry["path"])
                ld = qu.LatData()
                loaded = ld.load_str(data)
                self.assertIs(loaded, ld)
                assert_lat_data_matches(self, ld, entry["expected_new"])
                # The loaded object is valid in memory and round-trips through
                # the new writer and loader.
                reloaded = qu.LatData().load_str(ld.save_str())
                assert_lat_data_matches(self, reloaded, entry["expected_new"])

    def test_old_writer_fixtures_load_with_all_transports(self):
        # file transports on a representative subset covering all four element
        # headers and all three shape categories (plus a non-zero root check is
        # in the qlat suite).
        paths = [
            "old-writer/real_d-default-scalar-real.lat",
            "old-writer/real_d-regular-labels.lat",
            "old-writer/real_d-empty-0x2-complex.lat",
            "old-writer/real_f-regular-complex-labels.lat",
            "old-writer/int-regular-labels.lat",
            "old-writer/long-empty-0.lat",
            "old-writer/meta-tilde-name.lat",
        ]
        entries = {entry["path"]: entry for entry in self.manifest["files"]}
        for rel in paths:
            entry = entries[rel]
            with self.subTest(path=rel):
                data = fixture_bytes(rel)
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "fixture.lat")
                    with open(path, "wb") as fp:
                        fp.write(data)
                    local = qu.LatData()
                    local.load_node(path)
                    assert_lat_data_matches(self, local, entry["expected_new"])
                    collective = qu.LatData()
                    collective.load(path)
                    assert_lat_data_matches(self, collective, entry["expected_new"])
                    module_ld = qu.load_lat_data(path)
                    assert_lat_data_matches(self, module_ld, entry["expected_new"])

    def test_old_bare_defaults_infer_real_scalar_dtypes(self):
        by_path = {entry["path"]: entry for entry in self.manifest["files"]}
        for rel, dtype in (
            ("old-writer/real_d-default-scalar-real.lat", "float64"),
            ("old-writer/real_f-default-scalar-real.lat", "float32"),
            ("old-writer/int-default-scalar-real.lat", "int32"),
            ("old-writer/long-default-scalar-real.lat", "int64"),
        ):
            with self.subTest(path=rel):
                ld = qu.LatData().load_str(fixture_bytes(rel))
                self.assertIs(ld.dtype, as_datatype(dtype))
                self.assertTrue(ld.is_scalar())
                self.assertEqual(ld.shape, ())
                self.assertEqual(ld.to_list(), [0])
                self.assertEqual(by_path[rel]["expected_new"]["dtype"], dtype)

    def test_all_invalid_fixtures_are_rejected_as_value_error(self):
        for entry in self.invalid_entries():
            with self.subTest(path=entry["path"]):
                data = fixture_bytes(entry["path"])
                ld = qu.LatData(dtype=qu.DataType.RealD)
                ld.set_info([["keep", 2]])
                before = ld.copy()
                with self.assertRaises(ValueError):
                    ld.load_str(data)
                self.assertEqual(ld.dtype, before.dtype)
                self.assertEqual(ld.info(), before.info())
                self.assertEqual(ld.to_list(), before.to_list())
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "bad.lat")
                    with open(path, "wb") as fp:
                        fp.write(data)
                    with self.assertRaises(ValueError):
                        ld.load_node(path)
                    self.assertEqual(ld.info(), before.info())
                    with self.assertRaises(ValueError):
                        qu.load_lat_data(path)
                    with self.assertRaises(ValueError):
                        qu.LatData().load(path)

    def test_empty_and_headerless_content_is_rejected(self):
        for content in (b"", b"\n", b"garbage", b"#!"):
            with self.subTest(content=content):
                ld = qu.LatData()
                before = ld.copy()
                with self.assertRaises(ValueError):
                    ld.load_str(content)
                self.assertEqual(ld.info(), before.info())
                self.assertEqual(ld.to_list(), before.to_list())

    def test_each_element_kind_header_infers_its_six_dtypes(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                ld = qu.mk_lat_data([["t", 2]], dtype=dtype)
                ld.from_list([1, 2])
                data = ld.save_str()
                family = DTYPE_TO_HEADER_FAMILY[dtype]
                self.assertTrue(
                    data.startswith(ELEMENT_HEADER_LINES[family].encode("utf-8"))
                )
                reloaded = qu.LatData().load_str(data)
                self.assertIs(reloaded.dtype, as_datatype(dtype))
                self.assertEqual(reloaded.info(), [["t", 2, []]])
                self.assertEqual(reloaded.to_list(), ld.to_list())

    def test_old_complex_int_and_long_headers_are_rejected(self):
        # Already covered by the corpus fixtures, pinned explicitly alongside
        # the dtype mapping table.
        for rel in (
            "invalid/complex-int-header.lat",
            "invalid/complex-long-header.lat",
        ):
            with self.subTest(path=rel), self.assertRaises(ValueError):
                qu.LatData().load_str(fixture_bytes(rel))

### -------------------------------------------------------------------

class TestLatDerivedAndSynthetic(QlatUtilsTestCase):
    """Trailing bytes, synthetic limit cases and representability rules."""

    @classmethod
    def setUpClass(cls):
        cls.manifest = load_manifest()

    def test_derived_valid_trailing_bytes_are_ignored(self):
        for case in self.manifest["derived_valid_cases"]:
            with self.subTest(name=case["name"]):
                base = fixture_bytes(case["base"])
                append = bytes.fromhex(case["append_hex"])
                self.assertEqual(append, case["append_bytes"].encode("utf-8"))
                data = base + append
                ld = qu.LatData().load_str(data)
                assert_lat_data_matches(self, ld, case["expected_new"])
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "trailing.lat")
                    with open(path, "wb") as fp:
                        fp.write(data)
                    node = qu.LatData().load_node(path)
                    assert_lat_data_matches(self, node, case["expected_new"])

    def test_synthetic_labels_per_dim_over_limit_is_rejected(self):
        labels_text = " " + " ".join('""' for _ in range(1000001))
        line = dim_line("a", 1000002, raw_labels=labels_text)
        data = header_bytes("real_d", [line], data_size=0, crc_field=0)
        with self.assertRaises(ValueError):
            qu.LatData().load_str(data)

    def test_synthetic_total_labels_over_limit_is_rejected(self):
        # Four dims at the per-dim cap (4,000,000 labels) plus one more label:
        # total exceeds the 4,000,000 cap.
        one_million_empty = " " + " ".join('""' for _ in range(1000000))
        lines = [dim_line("a", 1000000, raw_labels=one_million_empty) for _ in range(4)]
        lines.append(dim_line("e", 1, labels=("x",)))
        data = header_bytes("real_d", lines, data_size=0, crc_field=0)
        with self.assertRaises(ValueError):
            qu.LatData().load_str(data)

    def test_synthetic_header_over_64_mib_is_rejected(self):
        # 70,000 labels of 1024 bytes on a dim of size 70,000 exceeds the
        # 64 MiB header limit while staying inside per-dim/total label caps.
        label = "a" * 1024
        chunk = ('"' + label + '" ').encode("utf-8")
        head = (
            ELEMENT_HEADER_LINES["real_d"] + "data_size\n0\nndim: 1\n" + '"a"[70000]: '
        ).encode("utf-8")
        tail = b"\ncrc32: 00000000\nEND_HEADER\n"
        data = head + chunk * 70000 + tail
        self.assertGreater(len(data), 64 * 1024 * 1024)
        with self.assertRaises(ValueError):
            qu.LatData().load_str(data)

    def test_synthetic_dimension_product_overflow_is_rejected(self):
        lines = [dim_line("d%d" % i, 2147483647) for i in range(32)]
        data = header_bytes("real_d", lines, data_size=0, crc_field=0)
        with self.assertRaises(ValueError):
            qu.LatData().load_str(data)

    def test_unrepresentable_metadata_is_rejected_on_save(self):
        bad_names = ['a"b', "a\nb", "a\x00b"]
        for bad in bad_names:
            with self.subTest(kind="name", bad=bad):
                ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.RealD)
                ld.set_info([[bad, 2]])
                info_before = ld.info()
                with self.assertRaises(ValueError):
                    ld.save_str()
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "bad-name.lat")
                    with self.assertRaises(ValueError):
                        ld.save_node(path)
                    self.assertFalse(os.path.exists(path))
                    with self.assertRaises(ValueError):
                        ld.save(path)
                    self.assertFalse(os.path.exists(path))
                self.assertEqual(ld.info(), info_before)
                self.assertEqual(ld.to_list(), [0.0, 0.0])
        for bad in bad_names:
            with self.subTest(kind="label", bad=bad):
                ld = qu.mk_lat_data([["t", 2, [bad, "ok"]]], dtype=qu.DataType.RealD)
                info_before = ld.info()
                with self.assertRaises(ValueError):
                    ld.save_str()
                with tempfile.TemporaryDirectory() as tmpdir:
                    path = os.path.join(tmpdir, "bad-label.lat")
                    with self.assertRaises(ValueError):
                        ld.save_node(path)
                    self.assertFalse(os.path.exists(path))
                self.assertEqual(ld.info(), info_before)

    def test_last_public_re_im_rule(self):
        # A non-complex object whose last public dim is named "re-im" is not
        # representable; a complex one is (hidden re-im appended after it);
        # "~" names and non-trailing re-im are `.lat`-safe.
        non_complex = qu.mk_lat_data([["re-im", 2]], dtype=qu.DataType.RealD)
        with self.assertRaises(ValueError):
            non_complex.save_str()
        self.assertEqual(non_complex.info(), [["re-im", 2, []]])
        complex_ld = qu.mk_lat_data([["re-im", 2]], dtype=qu.DataType.ComplexD)
        data = complex_ld.save_str()
        self.assertIn(b'\n"re-im"[2]:\n"re-im"[2]: "re" "im"\n', data)
        self.assertEqual(qu.LatData().load_str(data).info(), [["re-im", 2, []]])
        middle = qu.mk_lat_data([["re-im", 2], ["t", 2]], dtype=qu.DataType.RealD)
        self.assertEqual(
            qu.LatData().load_str(middle.save_str()).info(),
            [["re-im", 2, []], ["t", 2, []]],
        )
        tilde = qu.mk_lat_data([["~foo", 2]], dtype=qu.DataType.RealD)
        self.assertEqual(
            qu.LatData().load_str(tilde.save_str()).info(), [["~foo", 2, []]]
        )

### -------------------------------------------------------------------

class TestLatConversionAndPaths(QlatUtilsTestCase):
    """Explicit dtype conversion, target adoption and file/path contracts."""

    def test_explicit_dtype_conversion_matrix(self):
        for src in CANONICAL_DTYPES:
            content = make_saved_bytes(src, values=(1, 2))
            for dst in CANONICAL_DTYPES:
                with self.subTest(src=src, dst=dst):
                    target = qu.LatData(dtype=qu.DataType.RealD)
                    target.set_info([["keep", 3]])
                    before = target.copy()
                    allowed = np.can_cast(
                        npdtype(src), npdtype(dst), casting="same_kind"
                    )
                    if allowed:
                        returned = target.load_str(content, dtype=dst)
                        self.assertIs(returned, target)
                        self.assertIs(target.dtype, dst)
                        self.assertEqual(target.info(), [["t", 2, []]])
                        expected = np.asarray([1, 2], dtype=npdtype(src)).astype(
                            npdtype(dst)
                        )
                        np.testing.assert_array_equal(target.to_numpy(), expected)
                    else:
                        with self.assertRaises(TypeError):
                            target.load_str(content, dtype=dst)
                        self.assertEqual(target.dtype, before.dtype)
                        self.assertEqual(target.info(), before.info())
                        self.assertEqual(target.to_list(), before.to_list())

    def test_invalid_dtype_argument_and_content_types(self):
        ld = qu.LatData()
        content = golden_object("R1").save_str()
        with self.assertRaises(TypeError):
            ld.load_str(content, dtype="float16")
        with self.assertRaises(TypeError):
            ld.load_str(content, dtype=5)
        for bad in ("text", bytearray(content), memoryview(content), 5):
            with self.subTest(bad=type(bad).__name__):
                with self.assertRaises(TypeError):
                    ld.load_str(bad)
        for bad_path in (5, None, ["path"]):
            with self.subTest(path=bad_path):
                with self.assertRaises(TypeError):
                    ld.load_node(bad_path)
                with self.assertRaises(TypeError):
                    ld.save_node(bad_path)
                with self.assertRaises(TypeError):
                    ld.load(bad_path)
                with self.assertRaises(TypeError):
                    qu.load_lat_data(bad_path)

    def test_target_adoption_through_load_str_and_node(self):
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype):
                src = qu.mk_lat_data([["t", 2, ["a", "b"]]], dtype=dtype)
                src.from_list([3, 4])
                content = src.save_str()
                target = qu.LatData(dtype=qu.DataType.Int)
                target.set_info([["old", 4]])
                returned = target.load_str(content)
                self.assertIs(returned, target)
                self.assertIs(target.dtype, dtype)
                self.assertEqual(target.info(), [["t", 2, ["a", "b"]]])
                self.assertEqual(target.to_list(), src.to_list())
                # Array -> scalar and array -> empty adoption.
                scalar_content = qu.mk_lat_data([], dtype=dtype).save_str()
                target.load_str(scalar_content)
                self.assertTrue(target.is_scalar())
                self.assertEqual(target.info(), [])
                empty_content = qu.mk_lat_data([["e", 0]], dtype=dtype).save_str()
                target.load_str(empty_content)
                self.assertTrue(target.is_empty())
                self.assertEqual(target.info(), [["e", 0, []]])

    def test_file_paths_transports_and_parent_creation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            src = qu.mk_lat_data([["t", 2, ["t0", "t1"]]], dtype=qu.DataType.RealD)
            src.from_numpy(np.array([1.5, -2.5]))
            for path_arg in (
                os.path.join(tmpdir, "a.lat"),
                os.path.join(tmpdir, "b.lat").encode("utf-8"),
                pathlib.Path(tmpdir) / "c.lat",
            ):
                with self.subTest(path=str(path_arg)):
                    self.assertIsNone(src.save_node(path_arg))
                    loaded = qu.LatData()
                    self.assertIs(loaded.load_node(path_arg), loaded)
                    self.assertEqual(loaded.to_list(), src.to_list())
                    self.assertEqual(loaded.info(), src.info())
                    collective = qu.LatData()
                    self.assertIs(collective.load(path_arg), collective)
                    self.assertEqual(collective.to_list(), src.to_list())
                    module_ld = qu.load_lat_data(path_arg)
                    self.assertIs(type(module_ld), qu.LatData)
                    self.assertEqual(module_ld.to_list(), src.to_list())
            # save creates missing parent directories.
            deep = os.path.join(tmpdir, "a", "b", "c.lat")
            self.assertIsNone(src.save(deep))
            self.assertTrue(os.path.isfile(deep))
            self.assertEqual(qu.load_lat_data(deep).to_list(), src.to_list())
            # Atomic replace: an existing file is replaced with the new content.
            src2 = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.RealD)
            src2.from_list([9.0, 10.0])
            src2.save_node(os.path.join(tmpdir, "a.lat"))
            self.assertEqual(
                qu.LatData().load_node(os.path.join(tmpdir, "a.lat")).to_list(),
                [9.0, 10.0],
            )
            # Missing files propagate FileNotFoundError/OSError.
            missing = os.path.join(tmpdir, "missing.lat")
            with self.assertRaises(FileNotFoundError):
                qu.LatData().load_node(missing)
            with self.assertRaises(FileNotFoundError):
                qu.LatData().load(missing)
            with self.assertRaises(FileNotFoundError):
                qu.load_lat_data(missing)

    def test_module_factory_load_lat_data_dtype_conversion(self):
        content = make_saved_bytes("int32", values=(5, -7))
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ints.lat")
            with open(path, "wb") as fp:
                fp.write(content)
            auto = qu.load_lat_data(path)
            self.assertIs(auto.dtype, qu.DataType.Int)
            self.assertEqual(auto.to_list(), [5, -7])
            converted = qu.load_lat_data(path, dtype=qu.DataType.RealD)
            self.assertIs(converted.dtype, qu.DataType.RealD)
            self.assertEqual(converted.to_list(), [5.0, -7.0])
            # int32 -> complex is same_kind (allowed); int32 -> int64 is also
            # allowed by NumPy same_kind; an unsupported dtype value is a
            # ValueError.
            with self.assertRaises(ValueError):
                qu.load_lat_data(path, dtype="float16")
            complex_content = make_saved_bytes("complex128", values=(1, 2))
            path2 = os.path.join(tmpdir, "complex.lat")
            with open(path2, "wb") as fp:
                fp.write(complex_content)
            with self.assertRaises(TypeError):
                qu.load_lat_data(path2, dtype=qu.DataType.RealD)
            with self.assertRaises(TypeError):
                qu.LatData().load(path2, dtype=qu.DataType.Int)

### -------------------------------------------------------------------

class TestLatLoadFileErrors(QlatUtilsTestCase):
    """r5 §6 file-error mapping: missing/unreadable/directory paths.\n
    The unreadable and directory-path cases are expected to pass only in the
    post-fix lockstep build (qar.cpp / load_node error handling fixes run
    separately); they must raise the documented error and must never crash the
    interpreter.
    """

    def make_valid_file(self, tmpdir, name="valid.lat"):
        path = os.path.join(tmpdir, name)
        with open(path, "wb") as fp:
            fp.write(golden_object("R1").save_str())
        return path

    def test_missing_file_raises_file_not_found_everywhere(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing = os.path.join(tmpdir, "missing.lat")
            with self.assertRaises(FileNotFoundError):
                qu.LatData().load_node(missing)
            with self.assertRaises(FileNotFoundError):
                qu.LatData().load(missing)
            with self.assertRaises(FileNotFoundError):
                qu.load_lat_data(missing)
            with self.assertRaises(FileNotFoundError):
                qu.load_lat_data(missing, dtype=qu.DataType.RealD)

    def test_unreadable_existing_file_raises_os_error_without_crash(self):
        # A chmod-000 file is unreadable for a normal user; root bypasses the
        # permission bits, so in that environment the check degrades to a skip
        # (it cannot be exercised without a privileged-independent mechanism).
        with tempfile.TemporaryDirectory() as tmpdir:
            path = self.make_valid_file(tmpdir, "unreadable.lat")
            os.chmod(path, 0)
            try:
                if os.geteuid() == 0 or os.access(path, os.R_OK):
                    self.skipTest(
                        "permission bits do not deny reads in this environment"
                    )
                for label, action in (
                    ("load_node", lambda: qu.LatData().load_node(path)),
                    ("load", lambda: qu.LatData().load(path)),
                    ("load_lat_data", lambda: qu.load_lat_data(path)),
                ):
                    with self.subTest(method=label):
                        with self.assertRaises(
                            (FileNotFoundError, PermissionError, OSError)
                        ):
                            action()
                # The interpreter is still alive and usable after each error.
                self.assertIsInstance(qu.LatData(), qu.LatData)
            finally:
                os.chmod(path, 0o600)

    def test_directory_path_raises_value_error_consistently(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for label, action in (
                ("load_node", lambda: qu.LatData().load_node(tmpdir)),
                ("load", lambda: qu.LatData().load(tmpdir)),
                ("load_lat_data", lambda: qu.load_lat_data(tmpdir)),
            ):
                with self.subTest(method=label):
                    with self.assertRaises(ValueError):
                        action()
                    # The target stays unchanged after the failure.
                    target = qu.LatData(dtype=qu.DataType.RealD)
                    target.set_info([["keep", 2]])
                    with self.assertRaises(ValueError):
                        target.load_node(tmpdir)
                    self.assertEqual(target.info(), [["keep", 2, []]])

    def test_invalid_dtype_category_divergence_local_vs_collective(self):
        # r5 §7.3: local load_node/load_str/mk_lat_data validate dtype locally
        # and raise TypeError for a wrong Python type, while the collective
        # load/load_lat_data route dtype validation through the Cython
        # preflight and surface ValueError on all ranks.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = self.make_valid_file(tmpdir, "dtype.lat")
            content = golden_object("R1").save_str()
            with self.assertRaises(TypeError):
                qu.LatData().load_node(path, dtype=5)
            with self.assertRaises(TypeError):
                qu.LatData().load_str(content, dtype=5)
            with self.assertRaises(TypeError):
                qu.mk_lat_data([["t", 1]], dtype=5)
            target = qu.LatData(dtype=qu.DataType.RealD)
            target.set_info([["keep", 2]])
            with self.assertRaises(ValueError):
                target.load(path, dtype=5)
            self.assertEqual(target.info(), [["keep", 2, []]])
            with self.assertRaises(ValueError):
                qu.load_lat_data(path, dtype=5)
            # Non-DataType values are local TypeErrors on the local loaders
            # and collective ValueErrors through the Cython preflight.
            with self.assertRaises(TypeError):
                qu.LatData().load_node(path, dtype="float16")
            with self.assertRaises(TypeError):
                qu.LatData().load_str(content, dtype="float16")
            with self.assertRaises(ValueError):
                qu.LatData().load(path, dtype="float16")
            with self.assertRaises(ValueError):
                qu.load_lat_data(path, dtype="float16")

### -------------------------------------------------------------------

class _OldLatDataPickle:
    """Pickle-reduce shim that produces a LatData with an arbitrary state."""

    def __init__(self, state):
        self.state = state

    def __reduce__(self):
        return (qu.LatData, (), self.state)

class TestPickleState(QlatUtilsTestCase):
    """Versioned ``"v1"`` tuple pickle state (no legacy state reader)."""

    def test_state_schema_and_version(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name, builder in (
                ("scalar", lambda: qu.LatData(dtype=dtype)),
                ("empty", lambda: qu.mk_lat_data([["t", 0]], dtype=dtype)),
                (
                    "regular",
                    lambda: qu.mk_lat_data([["t", 2, ["a", "b"]]], dtype=dtype),
                ),
            ):
                with self.subTest(dtype=dtype, shape=shape_name):
                    ld = builder()
                    if shape_name == "regular":
                        ld.from_list([1, 2])
                    state = ld.__getstate__()
                    self.assertIsInstance(state, tuple)
                    self.assertEqual(len(state), 4)
                    self.assertEqual(state[0], "v1")
                    self.assertEqual(state[1], dtype.to_str())
                    self.assertEqual(state[2], ld.info())
                    data = state[3]
                    if ld.is_empty():
                        self.assertIsNone(data)
                    else:
                        self.assertIs(type(data), np.ndarray)
                        self.assertEqual(data.dtype, npdtype(dtype).newbyteorder("<"))
                        self.assertEqual(data.shape, ld.shape)
                        self.assertTrue(data.flags.c_contiguous)
                        self.assertTrue(data.flags.owndata)
                        np.testing.assert_array_equal(data, ld.to_numpy())
                    self.assertNotIsInstance(state, dict)

    def test_golden_pickle_states_for_golden_objects(self):
        state = golden_object("R1").__getstate__()
        self.assertEqual(state[0], "v1")
        self.assertEqual(state[1], "Int")
        self.assertEqual(state[2], [["t", 2, ["t0", "t1"]]])
        self.assertIs(type(state[3]), np.ndarray)
        self.assertEqual(state[3].dtype, np.dtype("<i4"))
        self.assertEqual(state[3].shape, (2,))
        self.assertEqual(state[3].tolist(), [1, -2])
        self.assertTrue(state[3].flags.c_contiguous)
        r2 = golden_object("R2").__getstate__()
        self.assertEqual(r2[1], "ComplexF")
        self.assertEqual(r2[2], [["t", 2, []]])
        self.assertEqual(r2[3].dtype, np.dtype("<c8"))
        self.assertEqual(r2[3].shape, (2,))
        d = golden_object("D").__getstate__()
        self.assertEqual(d[1], "ComplexD")
        self.assertEqual(d[2], [])
        self.assertEqual(d[3].dtype, np.dtype("<c16"))
        self.assertEqual(d[3].shape, ())
        self.assertEqual(d[3][()], 0)
        e = golden_object("E").__getstate__()
        self.assertEqual(e[1], "RealD")
        self.assertEqual(e[2], [["t", 0, []]])
        self.assertIsNone(e[3])

    def test_state_data_is_owned_snapshot_and_state_is_independent(self):
        ld = golden_object("R1")
        state = ld.__getstate__()
        data = state[3]
        self.assertIsNone(data.base)
        data[0] = 123
        self.assertEqual(ld.to_list(), [1, -2])
        ld.from_list([7, 8])
        self.assertEqual(data.tolist(), [123, -2])
        self.assertEqual(ld.to_list(), [7, 8])

    def test_getstate_allowed_while_viewed(self):
        ld = golden_object("R2")
        arr = np.asarray(ld)
        try:
            state = ld.__getstate__()
            self.assertEqual(state[0], "v1")
            self.assertEqual(state[1], "ComplexF")
            self.assertEqual(state[3].tolist(), [1 + 2j, -3 + 4j])
            with self.assertRaises(BufferError):
                ld.__setstate__(ld.__getstate__())
        finally:
            del arr
            import gc
            #
            gc.collect()
        self.assertEqual(ld.view_count, 0)

    def test_setstate_is_guarded_and_atomic(self):
        ld = golden_object("R1")
        before = ld.copy()
        arr = np.asarray(ld)
        try:
            with self.assertRaises(BufferError):
                ld.__setstate__(golden_object("D").__getstate__())
        finally:
            del arr
            import gc
            #
            gc.collect()
        self.assertEqual(ld.info(), before.info())
        self.assertEqual(ld.to_list(), before.to_list())
        target = qu.LatData(dtype=qu.DataType.Int)
        target.set_info([["keep", 2]])
        target_before = target.copy()
        base = golden_object("D").__getstate__()
        bad_states = [
            ("not a tuple", b"v1"),
            (None,),
            (base[0], base[1], base[2]),
            (1, base[1], base[2], base[3]),
            ("V1", base[1], base[2], base[3]),
            ("v2", base[1], base[2], base[3]),
            ("", base[1], base[2], base[3]),
            ("v1", "complex128", base[2], base[3]),
            ("v1", "int32", base[2], base[3]),
            ("v1", "None", base[2], base[3]),
            ("v1", 5, base[2], base[3]),
            ("v1", base[1], "not a list", base[3]),
            ("v1", base[1], [["t"]], base[3]),
            ("v1", base[1], [["t", 1, "labels"]], base[3]),
            ("v1", base[1], [[5, 1, []]], base[3]),
            ("v1", base[1], [["t", -1, []]], base[3]),
            ("v1", base[1], base[2], None),
            ("v1", base[1], base[2], b"not ndarray"),
            ("v1", base[1], base[2], []),
            ("v1", base[1], base[2], np.zeros((), dtype=np.int32)),
            ("v1", base[1], base[2], np.zeros((1,), dtype=np.dtype("<c16"))),
            ("v1", base[1], base[2], np.zeros((), dtype=np.dtype(">c16"))),
        ]
        for bad in bad_states:
            with self.subTest(bad=repr(bad)[:80]):
                with self.assertRaises((ValueError, TypeError)):
                    target.__setstate__(bad)
                self.assertEqual(target.dtype, target_before.dtype)
                self.assertEqual(target.info(), target_before.info())
                self.assertEqual(target.to_list(), target_before.to_list())
        # A non-contiguous ndarray is rejected even when dtype/shape match.
        reg = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
        reg.from_list([1, 2])
        reg_state = reg.__getstate__()
        noncontig = np.zeros((4,), dtype=np.dtype("<i4"))[::2]
        bad_noncontig = (reg_state[0], reg_state[1], reg_state[2], noncontig)
        with self.assertRaises(ValueError):
            target.__setstate__(bad_noncontig)
        self.assertEqual(target.to_list(), target_before.to_list())
        # Empty/huge-empty states must carry data=None.
        empty = qu.mk_lat_data([["t", 0]], dtype=qu.DataType.RealD)
        empty_state = empty.__getstate__()
        bad_empty = (
            empty_state[0],
            empty_state[1],
            empty_state[2],
            np.zeros((0,), dtype=np.dtype("<f8")),
        )
        with self.assertRaises(ValueError):
            target.__setstate__(bad_empty)
        self.assertEqual(target.to_list(), target_before.to_list())
        # The valid state itself is accepted and replaces the target atomically.
        target.__setstate__(base)
        self.assertEqual(target.dtype, qu.DataType.ComplexD)
        self.assertEqual(target.info(), base[2])
        self.assertEqual(target.shape, ())

    def test_old_pickle_states_are_rejected(self):
        old_list = [False, [["t", 2]], ["t"], ["t0", "t1"], np.zeros(2)]
        old_typed_state = {
            "is_complex": False,
            "dim_sizes": [2],
            "dim_names": ["t"],
            "dim_indices": [["t0", "t1"]],
            "data_arr": np.zeros(2),
        }
        old_v1_dict = golden_object("R1").__getstate__()
        # Simulate the removed pre-version dict state.
        old_v1_dict = {
            "format": "qlat.latdata",
            "version": 1,
            "dtype": old_v1_dict[1],
            "dims": old_v1_dict[2],
            "payload": b"",
            "payload_len": 0,
            "payload_crc32": 0,
        }
        for bad in (old_list, old_typed_state, old_v1_dict, True, None, "old"):
            with self.subTest(bad=repr(bad)[:40]):
                target = qu.LatData()
                before = target.copy()
                with self.assertRaises(TypeError):
                    target.__setstate__(bad)
                self.assertEqual(target.info(), before.info())
        # The old unversioned 3-tuple (dtype, dims, data) is not supported.
        state = golden_object("D").__getstate__()
        unversioned = state[1:]
        target = qu.LatData()
        with self.assertRaises(ValueError):
            target.__setstate__(unversioned)
        # Old canonical-string dtype states (pre-member-name pickle) are
        # rejected cleanly even when wrapped in the new v1 tuple.
        for old_dtype, dt in (
            ("complex128", qu.DataType.ComplexD),
            ("float64", qu.DataType.RealD),
            ("complex64", qu.DataType.ComplexF),
            ("float32", qu.DataType.RealF),
            ("int64", qu.DataType.Long),
            ("int32", qu.DataType.Int),
        ):
            with self.subTest(old_dtype=old_dtype):
                old_state = (state[0], old_dtype, state[2], state[3])
                old_blob = pickle.dumps(
                    _OldLatDataPickle(old_state), protocol=pickle.DEFAULT_PROTOCOL
                )
                with self.assertRaisesRegex(ValueError, "invalid pickle dtype"):
                    pickle.loads(old_blob)
                target = qu.LatData(dtype=dt)
                before = target.copy()
                with self.assertRaisesRegex(ValueError, "invalid pickle dtype"):
                    target.__setstate__(old_state)
                self.assertEqual(target.dtype, before.dtype)
                self.assertEqual(target.info(), before.info())

    def test_pickle_protocols_and_round_trip_across_shapes(self):
        for dtype in CANONICAL_DTYPES:
            for shape_name, builder in (
                ("scalar", lambda: qu.LatData(dtype=dtype)),
                ("empty", lambda: qu.mk_lat_data([["t", 0]], dtype=dtype)),
                (
                    "regular",
                    lambda: qu.mk_lat_data([["t", 2, ["a", "b"]]], dtype=dtype),
                ),
            ):
                ld = builder()
                if shape_name == "regular":
                    ld.from_list([1, 2])
                for protocol in range(6):
                    with self.subTest(dtype=dtype, shape=shape_name, protocol=protocol):
                        restored = pickle.loads(pickle.dumps(ld, protocol=protocol))
                        self.assertIs(type(restored), qu.LatData)
                        self.assertEqual(restored.dtype, ld.dtype)
                        self.assertEqual(restored.info(), ld.info())
                        self.assertEqual(restored.to_list(), ld.to_list())
                        self.assertEqual(restored.shape, ld.shape)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
