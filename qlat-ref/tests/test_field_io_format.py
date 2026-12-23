"""
Frozen qlat field I/O format oracle tests for :mod:`qlat_ref`.\n
The fixture bytes under ``tests/fixtures/field-io`` are a read-only copy of
the qlat field-io baseline.  The tests check the pure-Python reference codec
against those bytes and against the value recipe in the manifest: every
fixture read must produce the exact expected values, and every equivalent
write must reproduce the fixture bytes (or the complete archive/QAR tree).
No test imports qlat and no test regenerates a fixture.
"""

import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import qlat_ref as q

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "field-io"
MANIFEST = json.loads((FIXTURES / "manifest.json").read_text())
TOTAL_SITE = MANIFEST["total_site"]
POINTS = [[0, 0, 0, 0], [1, 0, 1, 1], [1, 1, 2, 0]]

def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()

def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())

def normalize_nersc_archive_date(data):
    return b"\n".join(
        b"ARCHIVE_DATE = <DATE>" if line.startswith(b"ARCHIVE_DATE = ") else line
        for line in data.split(b"\n")
    )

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
    if entry.get("new_load", {}).get("precision") == "float":
        if arr.dtype.kind == "c":
            arr = (
                arr.real.astype(np.float32) + 1j * arr.imag.astype(np.float32)
            ).astype(arr.dtype)
        else:
            arr = arr.astype(np.float32).astype(arr.dtype)
    return arr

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
    return {
        p.relative_to(root).as_posix(): (p.stat().st_size, sha256_file(p))
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }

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

class DataTypeAndLatDataTest(unittest.TestCase):
    def test_data_type_catalog(self):
        names = [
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
        self.assertEqual(list(q.data_type._DATA_TYPE_CANONICAL_NAMES), names)
        for name in names:
            with self.subTest(dtype=name):
                dt = getattr(q.DataType, name)
                self.assertEqual(dt.to_str(), name)
                self.assertIs(q.DataType.from_str(name), dt)
                self.assertEqual(
                    dt.byte_size,
                    int(np.dtype(dt.to_numpy()).itemsize)
                    * (int(np.prod(dt.element_shape)) if dt.element_shape else 1),
                )
                if name in (
                    "ComplexD",
                    "ComplexF",
                    "RealD",
                    "RealF",
                    "Long",
                    "Int",
                    "Char",
                ):
                    self.assertIs(q.DataType.from_numpy(dt.to_numpy()), dt)
        self.assertIs(q.get_dtype("ComplexD"), q.DataType.ComplexD)
        self.assertIs(q.get_dtype(np.dtype("<c16")), q.DataType.ComplexD)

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

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-ref-latdata-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

class FieldIoFormatTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-ref-field-io-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    # --- Field local -----------------------------------------------------

    def test_field_local_read_old_and_write_identical(self):
        entries = [e for e in MANIFEST["fixtures"] if e["category"] == "field_local"]
        self.assertEqual(len(entries), 28)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                f = make_field(entry)
                ret = f.load(
                    FIXTURES / entry["files"][0]["path"], **io_kwargs(entry["new_load"])
                )
                self.assertIsInstance(ret, int)
                self.assertEqual(f.dtype, dtype_of(entry))
                self.assertEqual(
                    f.total_site.to_tuple(), tuple(entry["geometry"]["total_site"])
                )
                self.assertEqual(f.multiplicity, entry["multiplicity"])
                np.testing.assert_array_equal(
                    np.asarray(f), expected_loaded_values(entry)
                )
                out = self.tmp / (entry["id"] + ".out")
                ret = f.save(out, **io_kwargs(entry["new_save"]))
                self.assertIsInstance(ret, int)
                self.assertEqual(sha256_file(out), entry["files"][0]["sha256"])
                self.assertEqual(out.stat().st_size, entry["files"][0]["size"])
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
        rel_dir = "files/field_RealD_direct_nsn"
        for loader_path in (
            FIXTURES / rel_dir,
            FIXTURES / entry["files"][0]["path"],
        ):
            with self.subTest(path=str(loader_path)):
                f = make_field(entry)
                ret = f.load(loader_path, **io_kwargs(entry["new_load"]))
                self.assertIsInstance(ret, int)
                np.testing.assert_array_equal(np.asarray(f), expected_values(entry))
        out = self.tmp / "nsn_out"
        f.save(out, **io_kwargs(entry["new_save"]))
        self.assertEqual(tree_hashes(out), fixture_tree_hashes(rel_dir))

    # --- SelectedField local --------------------------------------------

    def test_selected_field_local_read_old_and_write_identical(self):
        entries = [
            e
            for e in MANIFEST["fixtures"]
            if e["category"] in ("selected_field_local", "selected_field_cpp_nsn")
        ]
        self.assertEqual(len(entries), 21)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                sf = make_selected_field(entry)
                ret = sf.load(
                    FIXTURES / entry["files"][0]["path"],
                    **io_kwargs(entry["new_load"]),
                )
                self.assertIsInstance(ret, int)
                self.assertEqual(sf.dtype, dtype_of(entry))
                self.assertEqual(sf.multiplicity, entry["multiplicity"])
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
                sp_entry = next(e for e in entries if e["dtype"] == entry["dtype"])
                sp = q.SelectedPoints(
                    dtype_of(sp_entry),
                    psel=make_psel(sp_entry),
                    multiplicity=sp_entry["multiplicity"],
                )
                old_bytes = (FIXTURES / entry["files"][0]["path"]).read_bytes()
                sp.load(FIXTURES / sp_entry["files"][0]["path"])
                self.assertEqual(
                    sha256_bytes(sp.to_bytes()), entry["files"][0]["sha256"]
                )
                sp2 = q.SelectedPoints(
                    dtype_of(sp_entry),
                    psel=make_psel(sp_entry),
                    multiplicity=sp_entry["multiplicity"],
                )
                sp2.from_bytes(old_bytes)
                np.testing.assert_array_equal(
                    np.asarray(sp2), expected_values(sp_entry)
                )

    # --- Selections ------------------------------------------------------

    def test_selection_files_roundtrip(self):
        psel_path = FIXTURES / "selections/psel.lati"
        fsel_path = FIXTURES / "selections/fsel.field"
        psel = q.load_points_selection(str(psel_path))
        self.assertEqual(psel.size(), 3)
        out = self.tmp / "psel.lati"
        q.save_points_selection(psel, str(out))
        self.assertEqual(sha256_file(out), sha256_file(psel_path))
        fsel = q.FieldSelection(psel)
        fsel2 = q.FieldSelection()
        fsel2.load(fsel_path)
        self.assertTrue(q.is_matching_fsel(fsel, fsel2))
        out2 = self.tmp / "fsel.field"
        fsel.save(str(out2))
        self.assertEqual(sha256_file(out2), sha256_file(fsel_path))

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
                obj.save(writer, field_name=fn, **io_kwargs(record["new_save"]))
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
                        if "selection" in record:
                            sf = q.SelectedField(
                                getattr(q.DataType, record["dtype"]), fsel=None
                            )
                        else:
                            sf = q.Field(getattr(q.DataType, record["dtype"]))
                        sf.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                        np.testing.assert_array_equal(
                            np.asarray(sf), expected_values(record)
                        )
                        continue
                    if "selection" in record:
                        sf = q.SelectedField(
                            getattr(q.DataType, record["dtype"]), fsel=None
                        )
                        sf.load(sfr, field_name=fn, **io_kwargs(record["new_load"]))
                        np.testing.assert_array_equal(
                            np.asarray(sf), expected_loaded_values(record)
                        )
                        self.assertIsNotNone(sf.fsel)
                        expected_fsel = make_fsel(record)
                        self.assertTrue(q.is_matching_fsel(sf.fsel, expected_fsel))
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
                if archive.get("read_as_char_expected"):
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
                out = self.tmp / ("archive_" + archive["id"])
                self._write_archive_from_manifest(archive, out)
                self.assertEqual(tree_hashes(out), fixture_tree_hashes(archive["path"]))

class GaugeFormatTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-ref-gauge-io-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_nersc_gauge_field(self):
        entry = next(e for e in MANIFEST["fixtures"] if e["id"] == "gauge_field_nersc")
        geo = q.Geometry(q.Coordinate(entry["geometry"]["total_site"]))
        fixture = FIXTURES / entry["files"][0]["path"]
        loaded_fixture = FIXTURES / entry["old_load_save_file"]["path"]
        gf_save = q.GaugeField(geo)
        fill_object(gf_save, entry)
        out = self.tmp / "gauge_field_nersc_save"
        gf_save.save_nersc(str(out))
        self.assertEqual(
            sha256_bytes(normalize_nersc_archive_date(out.read_bytes())),
            entry["files"][0]["canonical_sha256_ignoring_archive_date"],
        )
        self.assertEqual(
            normalize_nersc_archive_date(out.read_bytes()),
            normalize_nersc_archive_date(fixture.read_bytes()),
        )
        gf = q.GaugeField(geo)
        gf.load_nersc(str(fixture))
        arr = np.asarray(gf)
        self.assertEqual(arr.shape, (32, 4, 3, 3))
        # The pure-Python Gram-Schmidt unitarization differs from the old C++
        # FMA arithmetic in the last bits; all matrix values are close and the
        # first two stored rows match the old loaded fixture to ~1e-15.
        _header, off = q.field._read_gauge_field_header(str(loaded_fixture))
        raw_loaded = (loaded_fixture).read_bytes()[off:]
        old_rows = (
            np.frombuffer(raw_loaded, dtype=">c16")
            .astype(np.complex128)
            .reshape(32, 4, 6)
        )
        np.testing.assert_allclose(
            arr[..., 0, :], old_rows[..., :3], rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(
            arr[..., 1, :], old_rows[..., 3:], rtol=0, atol=1e-13
        )
        self.assertLessEqual(q.get_unitarity_error(gf), 1e-13)
        # Header observables match the old loaded file, and save/load roundtrip
        # preserves the field.
        old_header, _ = q.field._read_gauge_field_header(str(loaded_fixture))
        out2 = self.tmp / "gauge_field_nersc_loaded"
        gf.save_nersc(str(out2))
        saved_header, _ = q.field._read_gauge_field_header(str(out2))
        self.assertEqual(saved_header["LINK_TRACE"], old_header["LINK_TRACE"])
        self.assertEqual(saved_header["PLAQUETTE"], old_header["PLAQUETTE"])
        gf2 = q.GaugeField(geo)
        gf2.load_nersc(str(out2))
        np.testing.assert_allclose(np.asarray(gf2), arr, rtol=0, atol=1e-13)

    def test_cps_gauge_transform_and_generic(self):
        entry = next(
            e for e in MANIFEST["fixtures"] if e["category"] == "cps_gauge_transform"
        )
        gt = q.GaugeTransform(q.Geometry(q.Coordinate(entry["geometry"]["total_site"])))
        gt.load_cps(str(FIXTURES / entry["files"][0]["path"]))
        np.testing.assert_array_equal(np.asarray(gt), expected_values(entry))
        out = self.tmp / "gauge_transform_cps"
        gt.save_cps(str(out))
        self.assertEqual(sha256_file(out), entry["files"][0]["sha256"])
        generic_entry = next(
            e
            for e in MANIFEST["fixtures"]
            if e["category"] == "gauge_transform_generic"
        )
        gt2 = q.GaugeTransform(
            q.Geometry(q.Coordinate(generic_entry["geometry"]["total_site"]))
        )
        gt2.load(
            FIXTURES / generic_entry["files"][0]["path"],
            **io_kwargs(generic_entry["new_load"]),
        )
        np.testing.assert_array_equal(np.asarray(gt2), expected_values(generic_entry))
        out2 = self.tmp / "gauge_transform_double"
        gt2.save(out2, **io_kwargs(generic_entry["new_save"]))
        self.assertEqual(sha256_file(out2), generic_entry["files"][0]["sha256"])

class CpsGridPropTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-ref-cps-grid-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_cps_prop_double(self):
        entry = next(e for e in MANIFEST["fixtures"] if e["category"] == "cps_prop")
        geo = q.Geometry(q.Coordinate(entry["geometry"]["total_site"]))
        prop = q.Field(q.DataType.WilsonMatrix, geo=geo, multiplicity=1)
        fixture = FIXTURES / entry["files"][0]["path"]
        q.load_cps_prop_double(prop, str(fixture))
        np.testing.assert_array_equal(np.asarray(prop), expected_values(entry))
        out = self.tmp / "cps_prop_double.out"
        q.save_cps_prop_double(prop, str(out))
        self.assertEqual(out.read_bytes(), fixture.read_bytes())

    def test_grid_prop_float_and_double(self):
        entries = [e for e in MANIFEST["fixtures"] if e["category"] == "grid_prop"]
        self.assertEqual(len(entries), 2)
        for entry in entries:
            with self.subTest(fixture=entry["id"]):
                geometry = entry["geometry"]
                geo = q.Geometry(q.Coordinate(geometry["total_site"]))
                prop = q.Field(q.DataType.WilsonMatrix, geo=geo, multiplicity=1)
                fixture = FIXTURES / entry["files"][0]["path"]
                kind = entry["id"].rsplit("_", 1)[-1]
                load_fn = getattr(q, "load_grid_prop_" + kind)
                save_fn = getattr(q, "save_grid_prop_" + kind)
                load_fn(prop, str(fixture))
                np.testing.assert_array_equal(np.asarray(prop), expected_values(entry))
                out = self.tmp / ("grid_prop_" + kind + ".out")
                save_fn(prop, str(out))
                self.assertEqual(out.read_bytes(), fixture.read_bytes())

class OptionErrorAndCapabilityTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="qlat-ref-options-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_option_errors_and_skip_semantics(self):
        archive = MANIFEST["archives"][0]
        src = FIXTURES / archive["path"]
        entry = next(e for e in MANIFEST["fixtures"] if e["category"] == "field_local")
        f = make_field(entry, initialized=True)
        fill_object(f, entry)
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
        psel = make_psel(entry)
        sp = q.SelectedPoints(
            q.DataType.RealD, psel=psel, multiplicity=entry["multiplicity"]
        )
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, precision="float")
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, new_size_node=[1, 1, 1, 2])
        with self.assertRaises((ValueError, TypeError)):
            sp.save(out, skip_if_exists=True)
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

    def test_coordinate_and_coordinate_d_generic_io(self):
        geo = q.Geometry(q.Coordinate(TOTAL_SITE))
        for dtype_name in ("Coordinate", "CoordinateD"):
            with self.subTest(dtype=dtype_name):
                f = q.Field(getattr(q.DataType, dtype_name), geo=geo, multiplicity=1)
                arr = np.asarray(f)
                vals = np.arange(arr.size, dtype=np.int64).astype(arr.dtype)
                arr[...] = vals.reshape(arr.shape)
                out = self.tmp / (dtype_name + ".field")
                f.save(out, precision=None, endian="native")
                raw = out.read_bytes()
                self.assertEqual(raw[:19], b"BEGIN_FIELD_HEADER\n")
                self.assertNotIn(b"dtype", raw[:1024].lower())
                f2 = q.Field(getattr(q.DataType, dtype_name))
                f2.load(out, precision=None, endian="native")
                self.assertEqual(f2.dtype, f.dtype)
                np.testing.assert_array_equal(np.asarray(f2), arr)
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

    def test_selected_points_capability_matrix(self):
        psel = make_psel({})
        all_dtypes = list(q.data_type._DATA_TYPE_CANONICAL_NAMES)
        latdata_dtype = {
            "ColorMatrix": "ComplexD",
            "WilsonMatrix": "ComplexD",
            "NonRelWilsonMatrix": "ComplexD",
            "IsospinMatrix": "ComplexD",
            "SpinMatrix": "ComplexD",
            "WilsonVector": "ComplexD",
            "ComplexD": "ComplexD",
            "ComplexF": "ComplexF",
            "RealD": "RealD",
            "RealF": "RealF",
            "Long": "Long",
            "Int": "Int",
            "Char": "Char",
            "Coordinate": "Int",
            "CoordinateD": "RealD",
            "AdjointColorMatrix": "RealD",
            "ColorMatrixF": "ComplexF",
            "WilsonMatrixF": "ComplexF",
            "NonRelWilsonMatrixF": "ComplexF",
            "IsospinMatrixF": "ComplexF",
            "SpinMatrixF": "ComplexF",
            "WilsonVectorF": "ComplexF",
            "AdjointColorMatrixF": "RealF",
        }
        components = {
            "ColorMatrix": 9,
            "WilsonMatrix": 144,
            "NonRelWilsonMatrix": 36,
            "IsospinMatrix": 4,
            "SpinMatrix": 16,
            "WilsonVector": 12,
            "AdjointColorMatrix": 64,
            "ColorMatrixF": 9,
            "WilsonMatrixF": 144,
            "NonRelWilsonMatrixF": 36,
            "IsospinMatrixF": 4,
            "SpinMatrixF": 16,
            "WilsonVectorF": 12,
            "AdjointColorMatrixF": 64,
            "Coordinate": 4,
            "CoordinateD": 4,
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
                ld = sp.to_lat_data()
                if dtype_name == "Char":
                    # Frozen authoritative qlat-utils Char .latc format/header.
                    self.assertEqual(q.lat_data.LAT_DATA_EXTENSIONS["Char"], ".latc")
                    latc = self.tmp / "char_probe.latc"
                    ld.save(str(latc))
                    self.assertTrue(
                        latc.read_bytes().startswith(
                            b"#!/usr/bin/env lat-io-char-glimpse\n"
                        )
                    )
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

    def test_appended_data_type_metadata(self):
        expected = {
            "AdjointColorMatrix": ("float64", 8, "d", (8, 8), 512, 8),
            "AdjointColorMatrixF": ("float32", 4, "f", (8, 8), 256, 4),
            "ColorMatrixF": ("complex64", 8, "Zf", (3, 3), 72, 4),
            "WilsonMatrixF": ("complex64", 8, "Zf", (12, 12), 1152, 4),
            "NonRelWilsonMatrixF": ("complex64", 8, "Zf", (6, 6), 288, 4),
            "IsospinMatrixF": ("complex64", 8, "Zf", (2, 2), 32, 4),
            "SpinMatrixF": ("complex64", 8, "Zf", (4, 4), 128, 4),
            "WilsonVectorF": ("complex64", 8, "Zf", (12,), 96, 4),
        }
        for name, (leaf, itemsize, fmt, shape, byte_size, word) in expected.items():
            with self.subTest(dtype=name):
                dt = getattr(q.DataType, name)
                self.assertIs(q.DataType.from_str(name), dt)
                self.assertEqual(dt.to_numpy(), np.dtype(leaf))
                self.assertEqual(dt.to_itemsize(), itemsize)
                self.assertEqual(dt.to_format(), fmt)
                self.assertEqual(dt.element_shape, shape)
                self.assertEqual(dt.byte_size, byte_size)
                self.assertEqual(dt.storage_word_size, word)
                self.assertFalse(dt.is_lat_data_scalar)
                self.assertIs(q.get_dtype(name), dt)
        for name in ("AdjointColorMatrix", "AdjointColorMatrixF"):
            self.assertFalse(getattr(q.DataType, name).is_complex)
        for name in (
            "ColorMatrixF",
            "WilsonMatrixF",
            "NonRelWilsonMatrixF",
            "IsospinMatrixF",
            "SpinMatrixF",
            "WilsonVectorF",
        ):
            self.assertTrue(getattr(q.DataType, name).is_complex)
        # Existing DataType members and their leaf mappings are unchanged.
        self.assertEqual(q.DataType.ComplexD.to_numpy(), np.dtype("complex128"))
        self.assertEqual(q.DataType.ComplexF.to_numpy(), np.dtype("complex64"))
        self.assertEqual(q.DataType.ColorMatrix.to_numpy(), np.dtype("complex128"))
        self.assertIs(q.DataType.from_numpy(np.dtype("complex64")), q.DataType.ComplexF)

    def test_new_data_types_field_and_selected_io(self):
        geo = q.Geometry(q.Coordinate((2, 2, 2, 2)))
        psel = make_psel({})
        fsel = q.FieldSelection(psel)
        new_names = (
            "AdjointColorMatrix",
            "ColorMatrixF",
            "WilsonMatrixF",
            "NonRelWilsonMatrixF",
            "IsospinMatrixF",
            "SpinMatrixF",
            "WilsonVectorF",
            "AdjointColorMatrixF",
        )
        for name in new_names:
            with self.subTest(dtype=name):
                dt = getattr(q.DataType, name)
                f = q.Field(dt, geo=geo, multiplicity=1)
                arr = np.asarray(f)
                arr[...] = (np.arange(arr.size) % 7).reshape(arr.shape)
                path = self.tmp / f"new_{name}.field"
                f.save(path, precision=None, endian="native")
                f2 = q.Field(dt)
                f2.load(path, precision=None, endian="native")
                np.testing.assert_array_equal(np.asarray(f2), arr)
                sf = q.SelectedField(dt, fsel=fsel, multiplicity=1)
                np.asarray(sf)[...] = arr[: psel.n_points]
                spath = self.tmp / f"new_{name}.sfield"
                sf.save(spath, precision=None, endian="native")
                sf2 = q.SelectedField(dt, fsel=fsel, multiplicity=1)
                sf2.load(spath, precision=None, endian="native")
                np.testing.assert_array_equal(np.asarray(sf2), np.asarray(sf))
                sp = q.SelectedPoints(dt, psel=psel, multiplicity=1)
                np.asarray(sp)[...] = arr[: psel.n_points]
                sp_path = self.tmp / f"new_{name}.sp"
                sp.save(sp_path)
                sp2 = q.SelectedPoints(dt, psel=psel, multiplicity=1)
                sp2.load(sp_path)
                np.testing.assert_array_equal(np.asarray(sp2), np.asarray(sp))
                ld = sp.to_lat_data()
                sp3 = q.SelectedPoints(dt, psel=None, multiplicity=0)
                sp3.from_lat_data(ld)
                np.testing.assert_array_equal(np.asarray(sp3), np.asarray(sp))
                f.set_rand(q.RngState("new-dtype-" + name), upper=1.0, lower=0.0)
                self.assertEqual(
                    np.asarray(f.qnorm_field()).shape, (geo.local_volume, 1)
                )
                self.assertGreater(f.qnorm(), 0.0)
                sig = f.get_data_sig(q.RngState("new-dtype-sig-" + name))
                if dt.is_complex:
                    self.assertIsInstance(sig, complex)
                else:
                    self.assertIsInstance(sig, float)

    def test_selection_random_and_hash_helpers(self):
        geo = q.Geometry(q.Coordinate((4, 4, 4, 4)))
        psel = q.PointsSelection()
        self.assertIsNone(psel.set_rand(geo.total_site, 3, q.RngState("psel-rand")))
        self.assertEqual(psel.size(), 3)
        self.assertEqual(psel.points_dist_type, "g")
        self.assertIsInstance(psel.hash_sha256(), str)
        self.assertEqual(len(psel.hash_sha256()), 64)
        self.assertEqual(psel.hash_sha256(), psel.copy().hash_sha256())
        fsel = q.FieldSelection()
        self.assertIsNone(fsel.set_rand(geo.total_site, 2, q.RngState("fsel-rand")))
        self.assertEqual(fsel.total_site.to_tuple(), (4, 4, 4, 4))
        self.assertEqual(fsel.n_elems, 4 * 2)
        for t in range(4):
            self.assertEqual(
                int(
                    np.sum(
                        np.asarray(
                            [
                                fsel.coordinate_from_idx(i)[3]
                                for i in range(fsel.n_elems)
                            ]
                        )
                        == t
                    )
                ),
                2,
            )
        psel2 = make_psel({})
        fsel2 = q.FieldSelection()
        self.assertIsNone(
            fsel2.set_rand_psel(geo.total_site, 1, q.RngState("fsel-rand-psel"), psel2)
        )
        self.assertTrue(fsel2.is_containing_psel(psel2))

    def test_field_api_helpers(self):
        geo = q.Geometry(q.Coordinate((2, 2, 2, 2)))
        f = q.Field(q.DataType.RealD, geo=geo, multiplicity=2)
        np.asarray(f)[...] = np.arange(32, dtype=np.float64).reshape(16, 2)
        self.assertEqual(f.n_sites, 16)
        self.assertEqual(f.sizeof_m, 8)
        self.assertTrue(np.all(np.asarray(f.zeros_like()) == 0.0))
        c = f.astype(q.DataType.ComplexD)
        self.assertEqual(c.dtype, q.DataType.ComplexD)
        np.testing.assert_array_equal(np.asarray(c), np.asarray(f) + 0j)
        r = c.reinterpret(q.DataType.RealD)
        self.assertEqual(r.dtype, q.DataType.RealD)
        self.assertEqual(r.multiplicity, 4)
        g = q.Field(q.DataType.RealD)
        g.assign(f)
        self.assertEqual(g.total_site.to_tuple(), (2, 2, 2, 2))
        self.assertEqual(g.multiplicity, 2)
        np.testing.assert_array_equal(np.asarray(g), np.asarray(f))
        sq = f.sqrt()
        self.assertEqual(sq.dtype, q.DataType.RealD)
        np.testing.assert_array_equal(np.asarray(sq), np.sqrt(np.asarray(f)))
        with self.assertRaises(ValueError):
            c.sqrt()

if __name__ == "__main__":
    unittest.main()
