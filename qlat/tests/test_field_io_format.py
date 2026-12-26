"""Frozen on-disk format compatibility tests.\n
The fixture bytes under ``fixtures/field-io`` are standalone old-code evidence
generated before the erased I/O rewrite.  Tests read them with the new public
API and require byte-identical equivalent writes; they never regenerate the
fixtures and never use the old typed I/O oracle.
"""

import hashlib
import inspect
import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

import qlat as q

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "field-io"
MANIFEST = json.loads((FIXTURES / "manifest.json").read_text())
TOTAL_SITE = MANIFEST["total_site"]
POINTS = [[0, 0, 0, 0], [1, 0, 1, 1], [1, 1, 2, 0]]

def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()

def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())

def normalize_nersc_archive_date(data):
    """Return NERSC bytes with only the wall-clock ARCHIVE_DATE line canonical."""
    return b"\n".join(
        b"ARCHIVE_DATE = <DATE>" if line.startswith(b"ARCHIVE_DATE = ") else line
        for line in data.split(b"\n")
    )

def canonical_sha256_file(path):
    return sha256_bytes(normalize_nersc_archive_date(Path(path).read_bytes()))

def split_nersc_file(data):
    """Return the header (through END_HEADER) and the binary payload."""
    marker = b"END_HEADER\n"
    end = data.index(marker) + len(marker)
    return data[:end], data[end:]

def parse_nersc_header(header):
    """Return the key/value fields of a NERSC gauge-field header."""
    fields = {}
    for line in header.decode("ascii").splitlines():
        if " = " in line:
            key, value = line.split(" = ", 1)
            fields[key] = value
    return fields

def normalize_nersc_header(header):
    """Blank the date and data-dependent header lines for structural checks."""
    volatile = (
        b"ARCHIVE_DATE = ",
        b"LINK_TRACE = ",
        b"PLAQUETTE = ",
        b"CHECKSUM = ",
        b"CRC32HASH = ",
    )
    return b"\n".join(
        b"<VOLATILE>" if line.startswith(volatile) else line
        for line in header.split(b"\n")
    )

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
    if arr.dtype.kind == "c":
        vals = (0.25 * (idx % 17) - 1.0) + 1j * (0.125 * (idx % 13) - 0.5)
    elif arr.dtype.kind == "f":
        vals = 0.125 * (idx % 37) - 2.0
    elif arr.dtype.kind in "iu":
        vals = (idx * 7 - 11) % 97 - 48
    else:
        raise TypeError(arr.dtype)
    flat[...] = vals.astype(arr.dtype)
    return arr

def expected_loaded_values(entry):
    arr = expected_values(entry)
    meta = entry.get("new_load", {})
    if meta.get("precision") == "float":
        if arr.dtype.kind == "c":
            arr = (
                arr.real.astype(np.float32) + 1j * arr.imag.astype(np.float32)
            ).astype(arr.dtype)
        else:
            arr = arr.astype(np.float32).astype(arr.dtype)
    return arr

def _normalize_complex3(vec):
    """Normalize three complex values in the old unitarize summation order."""
    norm = 0.0
    for z in vec:
        norm += z.real * z.real
        norm += z.imag * z.imag
    if norm != 1.0:
        scale = 1.0 / np.sqrt(norm)
        vec = np.array(
            [complex(z.real * scale, z.imag * scale) for z in vec],
            dtype=np.complex128,
        )
    return vec

def expected_nersc_loaded_values(entry):
    """Reference old 2-row NERSC load: unitarize the manifest synthetic rows."""
    raw = expected_values(entry).reshape(-1, 9)[:, :6].astype(np.complex128)
    out = np.zeros((raw.shape[0], 9), dtype=np.complex128)
    for i in range(raw.shape[0]):
        p1 = _normalize_complex3(raw[i, 0:3].copy())
        c = 0.0 + 0.0j
        for k in range(3):
            c += np.conj(p1[k]) * raw[i, 3 + k]
        p2 = raw[i, 3:6].copy()
        if c != 0.0:
            for k in range(3):
                p2[k] -= c * p1[k]
        p2 = _normalize_complex3(p2)
        p3 = np.empty(3, dtype=np.complex128)
        p3[0] = np.conj(p1[1] * p2[2] - p1[2] * p2[1])
        p3[1] = np.conj(p1[2] * p2[0] - p1[0] * p2[2])
        p3[2] = np.conj(p1[0] * p2[1] - p1[1] * p2[0])
        out[i, 0:3] = p1
        out[i, 3:6] = p2
        out[i, 6:9] = p3
    return out.reshape(entry["old_loaded_values"]["shape"])

def dtype_of(entry):
    return getattr(q.DataType, entry["dtype"])

def make_psel(entry):
    total_site = entry.get("geometry", {}).get("total_site", TOTAL_SITE)
    selection = entry.get("selection")
    points = selection.get("points") if isinstance(selection, dict) else None
    return q.PointsSelection(q.Coordinate(total_site), points or POINTS)

def make_fsel(entry):
    return q.FieldSelection(make_psel(entry))

def io_kwargs(meta):
    kw = {}
    if "precision" in meta:
        kw["precision"] = meta["precision"]
    if "endian" in meta:
        kw["endian"] = meta["endian"]
    if meta.get("new_size_node") is not None:
        kw["new_size_node"] = list(meta["new_size_node"])
    return kw

def make_field(entry, initialized=False):
    dtype = dtype_of(entry)
    if initialized:
        geo = q.Geometry(q.Coordinate(entry["geometry"]["total_site"]))
        return q.Field(dtype, geo=geo, multiplicity=entry["multiplicity"])
    return q.Field(dtype)

def make_selected_field(entry):
    return q.SelectedField(
        dtype_of(entry),
        fsel=make_fsel(entry),
        multiplicity=entry["multiplicity"],
    )

def fill_object(obj, entry):
    arr = np.asarray(obj)
    expected = expected_values(entry)
    if arr.shape != expected.shape:
        raise AssertionError(f"fill shape {arr.shape} != {expected.shape}")
    arr[...] = expected

def tree_hashes(path):
    root = Path(path)
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            out[p.relative_to(root).as_posix()] = (
                p.stat().st_size,
                sha256_file(p),
            )
    return out

def fixture_tree_hashes(rel_root):
    root = FIXTURES / rel_root
    return {
        p.relative_to(root).as_posix(): (p.stat().st_size, sha256_file(p))
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }

class FixtureIntegrityTest(unittest.TestCase):
    def test_manifest_file_hashes_and_sizes(self):
        count = 0
        for entry in MANIFEST["fixtures"]:
            for f in entry.get("files", []):
                p = FIXTURES / f["path"]
                self.assertTrue(p.is_file(), f["path"])
                self.assertEqual(p.stat().st_size, f["size"], f["path"])
                self.assertEqual(sha256_file(p), f["sha256"], f["path"])
                count += 1
        for archive in MANIFEST["archives"]:
            for f in archive["files"]:
                p = FIXTURES / f["path"]
                self.assertEqual(p.stat().st_size, f["size"], f["path"])
                self.assertEqual(sha256_file(p), f["sha256"], f["path"])
                count += 1
        for sel in MANIFEST["selection_files"]:
            p = FIXTURES / sel["path"]
            self.assertEqual(sha256_file(p), sel["sha256"], sel["path"])
            count += 1
        self.assertGreater(count, 100)

class FieldIoFormatTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not q.is_initialized():
            q.begin_with_mpi([[1, 1, 1, 1]])

    def setUp(self):
        if not new_io_available():
            self.skipTest("new erased Field/SelectedField I/O API not integrated yet")
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-field-io-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    # --- Field local -----------------------------------------------------

    def test_field_local_read_old_and_write_identical(self):
        entries = [e for e in MANIFEST["fixtures"] if e["category"] == "field_local"]
        self.assertGreater(len(entries), 20)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                f = make_field(entry)
                ret = f.load(
                    FIXTURES / entry["files"][0]["path"], **io_kwargs(entry["new_load"])
                )
                self.assertIsInstance(ret, int)
                self.assertEqual(f.dtype, dtype_of(entry))
                self.assertEqual(
                    list(f.total_site),
                    entry["geometry"]["total_site"],
                )
                self.assertEqual(int(f.multiplicity), entry["multiplicity"])
                np.testing.assert_array_equal(
                    np.asarray(f), expected_loaded_values(entry)
                )
                out = self.tmp / (entry["id"] + ".out")
                ret = f.save(out, **io_kwargs(entry["new_save"]))
                self.assertIsInstance(ret, int)
                self.assertEqual(sha256_file(out), entry["files"][0]["sha256"])
                self.assertEqual(out.stat().st_size, entry["files"][0]["size"])
                # Also load into an already initialized receiver.
                f2 = make_field(entry, initialized=True)
                f2.load(
                    FIXTURES / entry["files"][0]["path"], **io_kwargs(entry["new_load"])
                )
                np.testing.assert_array_equal(
                    np.asarray(f2), expected_loaded_values(entry)
                )

    def test_field_local_new_size_node_directory(self):
        entry = next(
            e for e in MANIFEST["fixtures"] if e["id"] == "field_RealD_direct_nsn"
        )
        f = make_field(entry)
        ret = f.load(
            FIXTURES / entry["files"][0]["path"], **io_kwargs(entry["new_load"])
        )
        self.assertIsInstance(ret, int)
        np.testing.assert_array_equal(np.asarray(f), expected_values(entry))
        out = self.tmp / "nsn_out"
        f.save(out, **io_kwargs(entry["new_save"]))
        self.assertEqual(
            tree_hashes(out),
            fixture_tree_hashes(entry["files"][0]["path"].rsplit("/", 2)[0]),
        )

    # --- SelectedField local --------------------------------------------

    def test_selected_field_local_read_old_and_write_identical(self):
        entries = [
            e
            for e in MANIFEST["fixtures"]
            if e["category"] in ("selected_field_local", "selected_field_cpp_nsn")
        ]
        self.assertGreater(len(entries), 20)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                sf = make_selected_field(entry)
                ret = sf.load(
                    FIXTURES / entry["files"][0]["path"],
                    **io_kwargs(entry["new_load"]),
                )
                self.assertIsInstance(ret, int)
                self.assertEqual(sf.dtype, dtype_of(entry))
                self.assertEqual(int(sf.multiplicity), entry["multiplicity"])
                np.testing.assert_array_equal(
                    np.asarray(sf), expected_loaded_values(entry)
                )
                out = self.tmp / (entry["id"] + ".sfield")
                sf.save(out, **io_kwargs(entry["new_save"]))
                self.assertEqual(sha256_file(out), entry["files"][0]["sha256"])

    # --- SelectedPoints own format --------------------------------------

    def test_selected_points_own_path_and_bytes(self):
        entries = [
            e for e in MANIFEST["fixtures"] if e["category"] == "selected_points_own"
        ]
        self.assertEqual(len(entries), 4)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                sp = q.SelectedPoints(
                    dtype_of(entry),
                    psel=make_psel(entry),
                    multiplicity=entry["multiplicity"],
                )
                sp.load(FIXTURES / entry["files"][0]["path"])
                np.testing.assert_array_equal(np.asarray(sp), expected_values(entry))
                out = self.tmp / (entry["id"] + ".lat")
                sp.save(out)
                self.assertEqual(sha256_file(out), entry["files"][0]["sha256"])
                sp2 = q.SelectedPoints(
                    dtype_of(entry),
                    psel=make_psel(entry),
                    multiplicity=entry["multiplicity"],
                )
                sp2.from_bytes(sp.to_bytes())
                np.testing.assert_array_equal(np.asarray(sp2), expected_values(entry))
        bytes_entries = [
            e
            for e in MANIFEST["fixtures"]
            if e["category"] == "selected_points_own_bytes"
        ]
        self.assertEqual(len(bytes_entries), 4)
        for entry in bytes_entries:
            with self.subTest(fixture=entry["id"]):
                dtype_name = entry["dtype"]
                sp_entry = next(e for e in entries if e["dtype"] == dtype_name)
                sp = q.SelectedPoints(
                    dtype_of(sp_entry),
                    psel=make_psel(sp_entry),
                    multiplicity=sp_entry["multiplicity"],
                )
                old_bytes = (FIXTURES / entry["files"][0]["path"]).read_bytes()
                sp.load(FIXTURES / sp_entry["files"][0]["path"])
                new_bytes = sp.to_bytes()
                self.assertEqual(sha256_bytes(new_bytes), entry["files"][0]["sha256"])
                sp2 = q.SelectedPoints(
                    dtype_of(sp_entry),
                    psel=make_psel(sp_entry),
                    multiplicity=sp_entry["multiplicity"],
                )
                sp2.from_bytes(old_bytes)
                np.testing.assert_array_equal(
                    np.asarray(sp2), expected_values(sp_entry)
                )

    # --- LatData 12-type policy -----------------------------------------

    def test_latdata_12_types_read_old_write_identical(self):
        entries = [
            e
            for e in MANIFEST["fixtures"]
            if e["category"] == "latdata_selected_points"
        ]
        self.assertEqual(len(entries), 12)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                lat_path = FIXTURES / next(
                    f["path"] for f in entry["files"] if f["path"].endswith(".lat")
                )
                latstr_path = FIXTURES / next(
                    f["path"] for f in entry["files"] if f["path"].endswith(".latstr")
                )
                ld = q.load_lat_data(str(lat_path))
                sp = q.SelectedPoints(
                    dtype_of(entry),
                    psel=make_psel(entry),
                    multiplicity=entry["multiplicity"],
                )
                sp.from_lat_data(ld)
                np.testing.assert_array_equal(np.asarray(sp), expected_values(entry))
                ld2 = sp.to_lat_data()
                out = self.tmp / (entry["id"] + ".lat")
                ld2.save(str(out))
                self.assertEqual(sha256_file(out), sha256_file(lat_path))
                self.assertEqual(sha256_bytes(ld2.save_str()), sha256_file(latstr_path))

    # --- Shuffled archives ----------------------------------------------

    def _new_object(self, record):
        if "selection" in record:
            return q.SelectedField(
                getattr(q.DataType, record["dtype"]),
                fsel=make_fsel(record),
                multiplicity=record["multiplicity"],
            )
        return q.Field(
            getattr(q.DataType, record["dtype"]),
            geo=q.Geometry(q.Coordinate(TOTAL_SITE)),
            multiplicity=record["multiplicity"],
        )

    def _write_archive_from_manifest(self, archive, out):
        writer = q.open_fields(str(out), "w", q.Coordinate(archive["new_size_node"]))
        for record in archive["entries"]:
            fn = record["field_name"]
            if "n_bytes_skipped" in record:
                first = self._new_object(record)
                fill_object(first, record)
                first.save(writer, field_name=fn, precision=None, endian="auto")
                skipped = self._new_object(record)
                fill_object(skipped, record)
                ret = skipped.save(
                    writer,
                    field_name=fn,
                    precision="float",
                    endian="auto",
                    skip_if_exists=True,
                )
                self.assertEqual(ret, 0)
            else:
                obj = self._new_object(record)
                fill_object(obj, record)
                meta = dict(record["new_save"])
                kw = io_kwargs(meta)
                obj.save(writer, field_name=fn, **kw)
        writer.flush()
        writer.close()

    def test_archive_read_old_and_write_identical(self):
        self.assertEqual(len(MANIFEST["archives"]), 2)
        for archive in MANIFEST["archives"]:
            with self.subTest(archive=archive["id"]):
                src = FIXTURES / archive["path"]
                sfr = q.open_fields(
                    str(src), "r", q.Coordinate(archive["new_size_node"])
                )
                self.assertEqual(sfr.list(), archive["list"])
                for record in archive["entries"]:
                    fn = record["field_name"]
                    if "n_bytes_skipped" in record:
                        # First value must win; the skipped write left bytes untouched.
                        if "selection" in record:
                            sf = q.SelectedField(
                                getattr(q.DataType, record["dtype"]),
                                fsel=None,
                            )
                            sf.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                            np.testing.assert_array_equal(
                                np.asarray(sf), expected_values(record)
                            )
                        else:
                            f = q.Field(getattr(q.DataType, record["dtype"]))
                            f.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                            np.testing.assert_array_equal(
                                np.asarray(f), expected_values(record)
                            )
                        continue
                    if "selection" in record:
                        # Uninitialized receiver selection: archive recovers it.
                        sf = q.SelectedField(
                            getattr(q.DataType, record["dtype"]), fsel=None
                        )
                        sf.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                        np.testing.assert_array_equal(
                            np.asarray(sf), expected_loaded_values(record)
                        )
                        self.assertIsNotNone(sf.fsel)
                        expected_fsel = make_fsel(record)
                        if hasattr(q, "is_matching_fsel"):
                            self.assertTrue(q.is_matching_fsel(sf.fsel, expected_fsel))
                        # Receiver with fsel set keeps it and reads the same values.
                        sf2 = q.SelectedField(
                            getattr(q.DataType, record["dtype"]),
                            fsel=expected_fsel,
                            multiplicity=record["multiplicity"],
                        )
                        sf2.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                        np.testing.assert_array_equal(
                            np.asarray(sf2), expected_loaded_values(record)
                        )
                    else:
                        f = q.Field(getattr(q.DataType, record["dtype"]))
                        f.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                        np.testing.assert_array_equal(
                            np.asarray(f), expected_loaded_values(record)
                        )
                sfr.close()
                # read_raw must preserve old read_as_char type/sparse/byte behavior.
                if archive["read_as_char_expected"]:
                    sfr = q.open_fields(
                        str(src), "r", q.Coordinate(archive["new_size_node"])
                    )
                    for fn, expected in archive["read_as_char_expected"].items():
                        obj = sfr.read_raw(fn)
                        self.assertEqual(type(obj).__name__, expected["class"])
                        arr = np.asarray(obj)
                        self.assertEqual(arr.dtype.str, expected["numpy_dtype"])
                        self.assertEqual(list(arr.shape), expected["shape"])
                        self.assertEqual(
                            sha256_bytes(arr.tobytes()), expected["data_sha256"]
                        )
                        self.assertEqual(
                            bool(sfr.is_sparse_field(fn)), expected["is_sparse"]
                        )
                    sfr.close()
                # Equivalent new archive must be byte-identical (whole tree).
                out = self.tmp / ("archive_" + archive["id"])
                self._write_archive_from_manifest(archive, out)
                self.assertEqual(
                    tree_hashes(out),
                    fixture_tree_hashes(archive["path"]),
                )

    # --- NERSC / CPS gauge formats --------------------------------------

    def test_nersc_gauge_field_read_old_write_identical(self):
        entry = next(e for e in MANIFEST["fixtures"] if e["id"] == "gauge_field_nersc")
        geo = q.Geometry(q.Coordinate(entry["geometry"]["total_site"]))
        fixture = FIXTURES / entry["files"][0]["path"]
        loaded_fixture = FIXTURES / entry["old_load_save_file"]["path"]
        # Saving the original synthetic field reproduces the old NERSC file
        # modulo the wall-clock ARCHIVE_DATE line.
        gf_save = q.GaugeField(geo)
        fill_object(gf_save, entry)
        out = self.tmp / "gauge_field_nersc_save"
        gf_save.save_nersc(str(out))
        self.assertEqual(
            canonical_sha256_file(out),
            entry["files"][0]["canonical_sha256_ignoring_archive_date"],
        )
        self.assertEqual(
            normalize_nersc_archive_date(out.read_bytes()),
            normalize_nersc_archive_date(fixture.read_bytes()),
        )
        # Old load_gauge_field unitarizes the 2-row 4D_SU3_GAUGE file, so
        # load()->save() differs from the raw synthetic save.  Check the old
        # loaded values against an independent manifest-based reference with a
        # tight tolerance: the last bits of the computed doubles depend on the
        # toolchain's libgcc/libstdc++ (Nix and pip builds differ), not on qlat.
        gf = q.GaugeField(geo)
        gf.load_nersc(str(fixture))
        arr = np.asarray(gf)
        self.assertEqual(arr.shape, tuple(entry["old_loaded_values"]["shape"]))
        expected = expected_nersc_loaded_values(entry)
        np.testing.assert_allclose(arr, expected, rtol=1e-12, atol=1e-12)
        # The loaded->save path must serialize the loaded values' first two
        # rows in the old NERSC layout.  Recompute the exact payload from the
        # loaded array (independent of the toolchain's last bits) and compare
        # the data-dependent header lines and payload against the old fixture
        # with a tight tolerance instead of a fixed byte hash.
        out = self.tmp / "gauge_field_nersc"
        gf.save_nersc(str(out))
        saved_header, saved_payload = split_nersc_file(out.read_bytes())
        old_header, old_payload = split_nersc_file(loaded_fixture.read_bytes())
        self.assertEqual(
            normalize_nersc_header(saved_header),
            normalize_nersc_header(old_header),
        )
        saved_fields = parse_nersc_header(saved_header)
        old_fields = parse_nersc_header(old_header)
        self.assertIn("ARCHIVE_DATE", saved_fields)
        self.assertRegex(saved_fields["CHECKSUM"], r"^[0-9a-f]{8}$")
        self.assertRegex(saved_fields["CRC32HASH"], r"^[0-9a-f]{8}$")
        for key in ("LINK_TRACE", "PLAQUETTE"):
            self.assertAlmostEqual(
                float(saved_fields[key]), float(old_fields[key]), delta=1e-9
            )
        payload_shape = tuple(entry["old_loaded_values"]["shape"][:2]) + (6,)
        self.assertEqual(len(saved_payload), len(old_payload))
        saved_arr = np.frombuffer(saved_payload, dtype=">c16").astype(np.complex128)
        old_arr = np.frombuffer(old_payload, dtype=">c16").astype(np.complex128)
        np.testing.assert_allclose(
            saved_arr.reshape(payload_shape),
            old_arr.reshape(payload_shape),
            rtol=1e-12,
            atol=1e-12,
        )
        expected_payload = (
            np.ascontiguousarray(arr)[..., :2, :]
            .reshape(payload_shape)
            .astype(">c16")
            .tobytes()
        )
        self.assertEqual(
            saved_payload,
            expected_payload,
        )

    def test_cps_gauge_transform_and_generic_read_old_write_identical(self):
        cps_entry = next(
            e for e in MANIFEST["fixtures"] if e["id"] == "gauge_transform_cps"
        )
        gt = q.GaugeTransform(
            q.Geometry(q.Coordinate(cps_entry["geometry"]["total_site"]))
        )
        gt.load_cps(str(FIXTURES / cps_entry["files"][0]["path"]))
        np.testing.assert_array_equal(np.asarray(gt), expected_values(cps_entry))
        out = self.tmp / "gauge_transform_cps"
        gt.save_cps(str(out))
        self.assertEqual(sha256_file(out), cps_entry["files"][0]["sha256"])
        generic_entry = next(
            e for e in MANIFEST["fixtures"] if e["id"] == "gauge_transform_double"
        )
        gt2 = q.GaugeTransform(
            q.Geometry(q.Coordinate(generic_entry["geometry"]["total_site"]))
        )
        gt2.load(
            FIXTURES / generic_entry["files"][0]["path"],
            **io_kwargs(generic_entry["new_load"]),
        )
        np.testing.assert_array_equal(np.asarray(gt2), expected_values(generic_entry))
        out = self.tmp / "gauge_transform_double"
        gt2.save(out, **io_kwargs(generic_entry["new_save"]))
        self.assertEqual(sha256_file(out), generic_entry["files"][0]["sha256"])

    # --- Error taxonomy / option compatibility --------------------------

    def test_option_errors_and_skip_semantics(self):
        archive = MANIFEST["archives"][0]
        src = FIXTURES / archive["path"]
        entry = next(e for e in MANIFEST["fixtures"] if e["id"] == "field_RealD_direct")
        f = make_field(entry, initialized=True)
        out = self.tmp / "err.field"
        with self.assertRaises((ValueError, TypeError)):
            f.save(out, skip_if_exists=True)
        sf = q.SelectedField(
            q.DataType.RealD, fsel=make_fsel(entry), multiplicity=entry["multiplicity"]
        )
        with self.assertRaises((ValueError, TypeError)):
            sf.save(out, skip_if_exists=True)
        writer = q.open_fields(
            str(self.tmp / "err_archive"), "w", q.Coordinate([1, 1, 1, 1])
        )
        try:
            with self.assertRaises((ValueError, TypeError)):
                f.save(writer, field_name="f", new_size_node=[1, 1, 1, 2])
            with self.assertRaises((ValueError, TypeError)):
                sf.save(writer, field_name="sf", new_size_node=[1, 1, 1, 2])
        finally:
            writer.close()
        sfr = q.open_fields(str(src), "r", q.Coordinate(archive["new_size_node"]))
        try:
            with self.assertRaises((ValueError, TypeError)):
                f.load(
                    sfr, field_name="field_real_d_direct", new_size_node=[1, 1, 1, 2]
                )
            with self.assertRaises((ValueError, TypeError)):
                sf.load(sfr, field_name="sf_reald_direct", new_size_node=[1, 1, 1, 2])
        finally:
            sfr.close()
        sp = q.SelectedPoints(
            q.DataType.RealD, psel=make_psel(entry), multiplicity=entry["multiplicity"]
        )
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, precision="float")
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, new_size_node=[1, 1, 1, 2])
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, skip_if_exists=True)
        # skip_if_exists on an absent entry writes normally; existing entry returns 0.
        writer = q.open_fields(
            str(self.tmp / "skip_archive"), "w", q.Coordinate([1, 1, 1, 1])
        )
        try:
            fill_object(f, entry)
            n = f.save(
                writer,
                field_name="f",
                precision=None,
                endian="auto",
                skip_if_exists=True,
            )
            self.assertGreater(n, 0)
            writer.flush()
            before = tree_hashes(self.tmp / "skip_archive")
            n2 = f.save(
                writer,
                field_name="f",
                precision=None,
                endian="auto",
                skip_if_exists=True,
            )
            self.assertEqual(n2, 0)
            writer.flush()
            self.assertEqual(tree_hashes(self.tmp / "skip_archive"), before)
        finally:
            writer.close()

    def test_coordinate_coordinate_d_generic_io_capability(self):
        """New generic I/O supports all 23 field dtypes; old writers had no
        Coordinate/CoordinateD layout baseline. Verify round-trip and
        structural bytes against the existing generic layout (no dtype tag)."""
        geo = q.Geometry(q.Coordinate(TOTAL_SITE))
        for dtype_name in ("Coordinate", "CoordinateD"):
            with self.subTest(dtype=dtype_name):
                f = q.Field(getattr(q.DataType, dtype_name), geo=geo, multiplicity=1)
                arr = np.asarray(f)
                vals = np.arange(arr.size, dtype=np.int64).astype(arr.dtype)
                arr[...] = vals.reshape(arr.shape)
                out = self.tmp / (dtype_name + ".field")
                f.save(out, precision=None, endian="native")
                self.assertEqual(out.read_bytes()[:19], b"BEGIN_FIELD_HEADER\n")
                self.assertNotIn(b"dtype", out.read_bytes()[:1024].lower())
                f2 = q.Field(getattr(q.DataType, dtype_name))
                f2.load(out, precision=None, endian="native")
                self.assertEqual(f2.dtype, f.dtype)
                np.testing.assert_array_equal(np.asarray(f2), arr)
                # SelectedField generic I/O is also representable for these
                # dtypes; no old baseline exists, so verify round-trip and
                # structural header (no dtype tag).
                fsel = q.FieldSelection(make_psel({}))
                sf = q.SelectedField(
                    getattr(q.DataType, dtype_name), fsel=fsel, multiplicity=1
                )
                sarr = np.asarray(sf)
                sarr[...] = (
                    np.arange(sarr.size, dtype=np.int64)
                    .astype(sarr.dtype)
                    .reshape(sarr.shape)
                )
                sout = self.tmp / (dtype_name + ".sfield")
                sf.save(sout, precision=None, endian="native")
                self.assertNotIn(b"dtype", sout.read_bytes()[:1024].lower())
                sf2 = q.SelectedField(
                    getattr(q.DataType, dtype_name), fsel=fsel, multiplicity=1
                )
                sf2.load(sout, precision=None, endian="native")
                np.testing.assert_array_equal(np.asarray(sf2), np.asarray(sf))
        # New generic I/O also supports these dtypes through shuffled archives;
        # no old archive baseline exists, so check new write/read round-trip.
        archive = self.tmp / "coord_archive"
        writer = q.open_fields(str(archive), "w", q.Coordinate([1, 1, 1, 1]))
        fsel = q.FieldSelection(make_psel({}))
        for dtype_name in ("Coordinate", "CoordinateD"):
            f = q.Field(getattr(q.DataType, dtype_name), geo=geo, multiplicity=1)
            arr = (
                np.arange(np.asarray(f).size, dtype=np.int64)
                .astype(np.asarray(f).dtype)
                .reshape(np.asarray(f).shape)
            )
            np.asarray(f)[...] = arr
            f.save(
                writer, field_name=dtype_name + "_field", precision=None, endian="auto"
            )
            sf = q.SelectedField(
                getattr(q.DataType, dtype_name), fsel=fsel, multiplicity=1
            )
            sarr = (
                np.arange(np.asarray(sf).size, dtype=np.int64)
                .astype(np.asarray(sf).dtype)
                .reshape(np.asarray(sf).shape)
            )
            np.asarray(sf)[...] = sarr
            sf.save(
                writer, field_name=dtype_name + "_sf", precision=None, endian="auto"
            )
        writer.close()
        reader = q.open_fields(str(archive), "r", q.Coordinate([1, 1, 1, 1]))
        for dtype_name in ("Coordinate", "CoordinateD"):
            f = q.Field(getattr(q.DataType, dtype_name))
            f.load(
                reader, field_name=dtype_name + "_field", precision=None, endian="auto"
            )
            expected = (
                np.arange(np.asarray(f).size, dtype=np.int64)
                .astype(np.asarray(f).dtype)
                .reshape(np.asarray(f).shape)
            )
            np.testing.assert_array_equal(np.asarray(f), expected)
            sf = q.SelectedField(getattr(q.DataType, dtype_name), fsel=None)
            sf.load(
                reader, field_name=dtype_name + "_sf", precision=None, endian="auto"
            )
            expected_sf = (
                np.arange(np.asarray(sf).size, dtype=np.int64)
                .astype(np.asarray(sf).dtype)
                .reshape(np.asarray(sf).shape)
            )
            np.testing.assert_array_equal(np.asarray(sf), expected_sf)
        reader.close()

    def test_synthetic_old_header_array_field_reads(self):
        """Old array-field headers (multiplicity/component split) stay readable.\n
        These are synthetic header transforms of new-format files, not new
        fixtures: only the header ``multiplicity`` and ``sizeof(M)`` lines are
        rewritten to the old array-field split while the data bytes stay
        identical.  The erased loader must recover the same element values and
        byte order in the new Field representation.
        """
        geo = q.Geometry(q.Coordinate(TOTAL_SITE))
        #
        def patch_header(path, old_mult, old_size, new_mult, new_size):
            raw = path.read_bytes()
            idx = raw.index(b"END_HEADER\n") + len(b"END_HEADER\n")
            head, data = raw[:idx], raw[idx:]
            old_m = f"multiplicity = {old_mult}\n".encode()
            old_s = f"sizeof(M) = {old_size}\n".encode()
            self.assertEqual(head.count(old_m), 1)
            self.assertEqual(head.count(old_s), 1)
            head = head.replace(old_m, f"multiplicity = {new_mult}\n".encode(), 1)
            head = head.replace(old_s, f"sizeof(M) = {new_size}\n".encode(), 1)
            path.write_bytes(head + data)
            return data
        #
        # (a) old (multiplicity=1, sizeof(M)=64) -> new FieldM<RealD,8>
        #     representation (multiplicity=8, sizeof(M)=8).
        f = q.Field(q.DataType.RealD, geo=geo, multiplicity=8)
        arr = np.asarray(f)
        arr[...] = np.arange(arr.size, dtype=np.float64).reshape(arr.shape)
        path = self.tmp / "synthetic-arr64.field"
        f.save(path, precision=None, endian="native")
        data = patch_header(path, 8, 8, 1, 64)
        f2 = q.Field(q.DataType.RealD, multiplicity=8)
        f2.load(path, precision=None, endian="native")
        self.assertEqual(list(f2.total_site), list(TOTAL_SITE))
        self.assertEqual(int(f2.multiplicity), 8)
        np.testing.assert_array_equal(np.asarray(f2), arr)
        self.assertEqual(np.asarray(f2).tobytes(), arr.tobytes())
        self.assertEqual(path.read_bytes().split(b"END_HEADER\n", 1)[1], data)
        # (b) old dynamic (M, 2*sizeof(ColorMatrix)) -> new FieldT<ColorMatrix>
        #     (2*M, 144) representation, M=12 and M=18.
        for m in (12, 18):
            with self.subTest(mult=m):
                fm = q.Field(q.DataType.ColorMatrix, geo=geo, multiplicity=2 * m)
                fm_arr = np.asarray(fm)
                base = np.arange(fm_arr.size, dtype=np.float64)
                fm_arr[...] = (base + 0.5j * base).reshape(fm_arr.shape)
                path = self.tmp / f"synthetic-cm-{m}.field"
                fm.save(path, precision=None, endian="native")
                data = patch_header(path, 2 * m, 144, m, 2 * 144)
                fm2 = q.Field(q.DataType.ColorMatrix, multiplicity=2 * m)
                fm2.load(path, precision=None, endian="native")
                self.assertEqual(list(fm2.total_site), list(TOTAL_SITE))
                self.assertEqual(int(fm2.multiplicity), 2 * m)
                np.testing.assert_array_equal(np.asarray(fm2), fm_arr)
                self.assertEqual(np.asarray(fm2).tobytes(), fm_arr.tobytes())
                self.assertEqual(path.read_bytes().split(b"END_HEADER\n", 1)[1], data)

    def test_selected_points_capability_matrix(self):
        """SelectedPoints own format supports all 23 field dtypes using the
        generic LatData mapping m=multiplicity, v=sizeof(M)/itemsize(base):
        Coordinate->Int v=4, CoordinateD->RealD v=4, new Adjoint/*F types map
        to their base LatData scalar dtype. Generic Field/SelectedField
        options are explicitly unsupported on SelectedPoints."""
        psel = make_psel({})
        all_dtypes = [
            "RealD",
            "RealF",
            "ComplexD",
            "ComplexF",
            "Long",
            "Int",
            "Char",
            "CoordinateD",
            "Coordinate",
            "ColorMatrix",
            "ColorMatrixF",
            "AdjointColorMatrix",
            "AdjointColorMatrixF",
            "WilsonMatrix",
            "WilsonMatrixF",
            "NonRelWilsonMatrix",
            "NonRelWilsonMatrixF",
            "IsospinMatrix",
            "IsospinMatrixF",
            "SpinMatrix",
            "SpinMatrixF",
            "WilsonVector",
            "WilsonVectorF",
        ]
        latdata_dtype = {
            "RealD": "RealD",
            "RealF": "RealF",
            "ComplexD": "ComplexD",
            "ComplexF": "ComplexF",
            "Long": "Long",
            "Int": "Int",
            "Char": "Char",
            "CoordinateD": "RealD",
            "Coordinate": "Int",
            "ColorMatrix": "ComplexD",
            "ColorMatrixF": "ComplexF",
            "AdjointColorMatrix": "RealD",
            "AdjointColorMatrixF": "RealF",
            "WilsonMatrix": "ComplexD",
            "WilsonMatrixF": "ComplexF",
            "NonRelWilsonMatrix": "ComplexD",
            "NonRelWilsonMatrixF": "ComplexF",
            "IsospinMatrix": "ComplexD",
            "IsospinMatrixF": "ComplexF",
            "SpinMatrix": "ComplexD",
            "SpinMatrixF": "ComplexF",
            "WilsonVector": "ComplexD",
            "WilsonVectorF": "ComplexF",
        }
        components = {
            "ColorMatrix": 9,
            "ColorMatrixF": 9,
            "AdjointColorMatrix": 64,
            "AdjointColorMatrixF": 64,
            "WilsonMatrix": 144,
            "WilsonMatrixF": 144,
            "NonRelWilsonMatrix": 36,
            "NonRelWilsonMatrixF": 36,
            "IsospinMatrix": 4,
            "IsospinMatrixF": 4,
            "SpinMatrix": 16,
            "SpinMatrixF": 16,
            "WilsonVector": 12,
            "WilsonVectorF": 12,
            "CoordinateD": 4,
            "Coordinate": 4,
        }
        n_points = len(make_psel({}))
        for dtype_name in all_dtypes:
            with self.subTest(dtype=dtype_name):
                sp = q.SelectedPoints(
                    getattr(q.DataType, dtype_name), psel=psel, multiplicity=2
                )
                arr = np.asarray(sp)
                arr[...] = (
                    np.arange(arr.size, dtype=np.int64)
                    .astype(arr.dtype)
                    .reshape(arr.shape)
                )
                out = self.tmp / (dtype_name + ".sp")
                sp.save(out)
                sp2 = q.SelectedPoints(
                    getattr(q.DataType, dtype_name), psel=psel, multiplicity=2
                )
                sp2.load(out)
                np.testing.assert_array_equal(np.asarray(sp2), np.asarray(sp))
                content = sp.to_bytes()
                sp3 = q.SelectedPoints(
                    getattr(q.DataType, dtype_name), psel=psel, multiplicity=2
                )
                sp3.from_bytes(content)
                np.testing.assert_array_equal(np.asarray(sp3), np.asarray(sp))
                # LatData conversion for all 23 field dtypes uses the generic
                # mapping m=multiplicity, v=sizeof(element)/itemsize(base):
                # Coordinate->Int v=4, CoordinateD->RealD v=4, and the eight
                # new field-only types map to their base RealD/RealF/ComplexF.
                ld = sp.to_lat_data()
                self.assertEqual(
                    ld.dtype, getattr(q.DataType, latdata_dtype[dtype_name])
                )
                self.assertEqual(ld.dim_names(), ["idx", "m", "v"])
                self.assertEqual(
                    ld.dim_sizes(),
                    [n_points, 2, components.get(dtype_name, 1)],
                )
                sp4 = q.SelectedPoints(
                    getattr(q.DataType, dtype_name), psel=None, multiplicity=0
                )
                sp4.from_lat_data(ld)
                np.testing.assert_array_equal(np.asarray(sp4), np.asarray(sp))
        # Old Coordinate/CoordinateD shape m=multiplicity*4, v=1 is rejected
        # (final ruling: generic m=multiplicity, v=4 only; no fallback).
        for dtype_name, bad_np_dtype in (
            ("CoordinateD", np.float64),
            ("Coordinate", np.int32),
        ):
            with self.subTest(bad_shape=dtype_name):
                bad = q.LatData().from_numpy(
                    np.zeros((n_points, 2 * 4, 1), dtype=bad_np_dtype),
                    dim_names=["idx", "m", "v"],
                )
                sp_bad = q.SelectedPoints(
                    getattr(q.DataType, dtype_name), psel=psel, multiplicity=2
                )
                with self.assertRaises(ValueError):
                    sp_bad.from_lat_data(bad)
        # Generic field-format options stay explicitly unsupported.
        sp = q.SelectedPoints(q.DataType.RealD, psel=psel, multiplicity=1)
        with self.assertRaises((TypeError, ValueError)):
            sp.save(self.tmp / "sp_opt.sp", precision="float")
        with self.assertRaises((TypeError, ValueError)):
            sp.save(self.tmp / "sp_opt_nsn.sp", new_size_node=[1, 1, 1, 2])

class StaticNoTypedIOTest(unittest.TestCase):
    def test_new_field_io_public_header_is_handle_only(self):
        repo = Path(__file__).resolve().parents[2]
        p = repo / "qlat" / "qlat" / "include" / "qlat" / "field-io-ops.h"
        if not p.exists():
            self.skipTest("new field-io-ops.h not present in this tree")
        text = p.read_text()
        self.assertNotIn("template", text)
        self.assertNotRegex(text, r"\b(FieldT|SelectedFieldT|SelectedPointsT)\s*<")

    def test_owned_cython_io_files_have_no_typed_io_wrappers(self):
        repo = Path(__file__).resolve().parents[2]
        for rel in ("qlat/qlat/field_core.pxd", "qlat/qlat/field_core.pyx"):
            p = repo / rel
            if not p.exists():
                continue
            text = p.read_text()
            self.assertNotIn("fused_type", text, rel)
            self.assertNotRegex(
                text, r"\b(FieldT|SelectedFieldT|SelectedPointsT)\s*<", rel
            )

    def test_final_tree_has_no_typed_io_implementations(self):
        """Final gate: after old typed I/O removal, no typed/templated I/O
        entry points or kernels may remain.  Skipped only while the new public
        I/O API has not yet been integrated into the tree."""
        if not new_io_available():
            self.skipTest(
                "new erased I/O not integrated yet; final removal guard pending"
            )
        repo = Path(__file__).resolve().parents[2]
        io_headers = [
            "qlat/qlat/include/qlat/field-io-ops.h",
            "qlat/qlat/include/qlat/field-io.h",
            "qlat/qlat/include/qlat/field-any.h",
            "qlat/qlat/include/qlat/fields-io.h",
            "qlat/qlat/include/qlat/field-serial-io.h",
            "qlat/qlat/include/qlat/field-dist-io.h",
            "qlat/qlat/include/qlat/selected-field-io.h",
            "qlat-utils/qlat_utils/include/qlat-utils/qar.h",
            "qlat-utils/qlat_utils/include/qlat-utils/utils-io.h",
            "qlat-cps/qlat_cps/include/qlat-cps/qlat-cps.h",
            "qlat-grid/qlat_grid/include/qlat-grid/qlat-grid.h",
        ]
        patterns = [
            r"template\s*<[^>]*>\s*[^;{]*\b(write_field|read_field|write_selected_field|read_selected_field)\b",
            r"\b(write_field|read_field|write_selected_field|read_selected_field)\s*\([^)]*(FieldT\s*<|SelectedFieldT\s*<)",
            r"\b(save|load)_(cps|grid)_prop_(float|double)\s*\([^)]*FieldT\s*<",
            r"template\s*<[^>]*>\s*[^;{]*\bq(write|read)_data(_all)?\b",
        ]
        hits = []
        for rel in io_headers:
            p = repo / rel
            if not p.exists():
                continue
            text = p.read_text()
            for pat in patterns:
                for m in re.finditer(pat, text):
                    line = text.count("\n", 0, m.start()) + 1
                    hits.append(f"{rel}:{line}: {pat}")
        # Cython pxds/pyx must not declare templated/fused typed I/O wrappers.
        for p in sorted((repo / "qlat" / "qlat").glob("*.pxd")) + sorted(
            (repo / "qlat" / "qlat").glob("*.pyx")
        ):
            text = p.read_text(errors="ignore")
            if re.search(
                r"(cppclass|fused_type).*\b(FieldT|SelectedFieldT|SelectedPointsT)\b",
                text,
            ):
                hits.append(f"{p.relative_to(repo)}: typed/fused cppclass")
        self.assertEqual(hits, [], "typed/templated I/O remains:\n" + "\n".join(hits))

if __name__ == "__main__":
    unittest.main()
