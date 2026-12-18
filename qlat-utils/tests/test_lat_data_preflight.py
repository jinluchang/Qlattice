"""Single-rank checks for the Cython LatData preflight contract."""

import gc
import os
import tempfile
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import PACKAGE_DIR

### -------------------------------------------------------------------

class TestLatDataPreflightStaticGuard(unittest.TestCase):
    """Removed public local-status helpers and the new preflight surface."""

    def read_source(self, rel_path):
        with open(os.path.join(PACKAGE_DIR, rel_path), encoding="utf-8") as fp:
            return fp.read()

    def test_public_local_status_helpers_are_removed(self):
        header = self.read_source("include/qlat-utils/lat-data-func.h")
        pxd = self.read_source("everything.pxd")
        pyx = self.read_source("lat_data.pyx")
        mpi_cpp = self.read_source("lib/lat-data-mpi.cpp")
        sources = (
            ("lat-data-func.h", header),
            ("everything.pxd", pxd),
            ("lat_data.pyx", pyx),
            ("lat-data-mpi.cpp", mpi_cpp),
        )
        for name, text in sources:
            for token in ("bcast_with_local_status", "load_with_local_status"):
                with self.subTest(file=name, token=token):
                    self.assertNotIn(token, text)
        self.assertIn("API Int bcast(LatData& ld, const Int root);", header)
        self.assertIn("API Int glb_sum_in_place(LatData& ld);", header)
        for removed in (
            "LatDataMpiStatus",
            "LatDataErrorKind",
            "LatDataInvalidArgument",
            "LatDataRuntimeError",
            "LatDataCollectiveError",
        ):
            with self.subTest(removed=removed):
                self.assertNotIn(removed, header)
                self.assertNotIn(removed, pxd)
                self.assertNotIn(removed, pyx)
        self.assertIn(
            "API std::string check_consistency(const LatInfo& info, const DataType dtype);",
            header,
        )
        self.assertIn("std_string check_consistency(", pxd)
        self.assertIn("cc.check_consistency(", pyx)
        for text, label in ((header, "header"), (pxd, "pxd"), (pyx, "pyx")):
            with self.subTest(file=label):
                self.assertNotIn("check_logical_metadata", text)
        for token in (
            "std::invalid_argument",
            "std::runtime_error",
            "std::exception",
            "qlat_latdata_set_error_from_tag",
            "PyExc_FileNotFoundError",
            "PyExc_BufferError",
            "PyExc_TypeError",
        ):
            with self.subTest(handler_token=token):
                self.assertIn(token, pxd)
        lat_data_path = os.path.join(
            os.path.dirname(os.path.dirname(PACKAGE_DIR)),
            "examples-cpp",
            "lat-data",
            "main.cpp",
        )
        if os.path.isfile(lat_data_path):
            with open(lat_data_path, encoding="utf-8") as fp:
                lat_data_text = fp.read()
            for removed in (
                "LatDataMpiStatus",
                "LatDataErrorKind",
                "LatDataInvalidArgument",
                "LatDataRuntimeError",
                "LatDataCollectiveError",
                "check_logical_metadata",
                "from_payload",
                "element_to_data_type",
            ):
                with self.subTest(lat_data_removed=removed):
                    self.assertNotIn(removed, lat_data_text)
            self.assertIn("check_consistency", lat_data_text)
        self.assertIn("mpi_auto_error", pxd)
        self.assertIn("cc.mpi_auto_error", pyx)
        self.assertIn("_preflight_raise_if_error", pyx)
        for token in (
            "TypeError",
            "ValueError",
            "BufferError",
            "FileNotFoundError",
            "OSError",
            "RuntimeError",
        ):
            with self.subTest(token=token):
                self.assertIn(f'"{token}"', pyx)
        self.assertNotIn("set_local_override", mpi_cpp)
        self.assertIn("bcast_core", mpi_cpp)
        self.assertIn("load_core", mpi_cpp)

    def test_qassert_dataview_and_cython_tag_static_guards(self):
        qassert_header = self.read_source("include/qlat-utils/qassert.h")
        self.assertNotIn("throw std::string", qassert_header)
        for token in (
            "#include <stdexcept>",
            "#include <string>",
            "std::invalid_argument",
            "std::runtime_error",
            '"ValueError: "',
            '"RuntimeError: "',
            "const std::string qlat_qerr_msg = str;",
            "QLAT_IN_ACC",
            "assert(false)",
            "SKIP_ASSERT",
        ):
            with self.subTest(qassert_token=token):
                self.assertIn(token, qassert_header)
        self.assertIn(
            'throw std::runtime_error("RuntimeError: " + qlat_qerr_msg);',
            qassert_header,
        )
        dataview_source = self.read_source("lib/data-view.cpp")
        for token in (
            "ValueError: DataView: invalid dtype",
            "ValueError: DataView: shape ndim exceeds the LatData limit of 32",
            "ValueError: DataView: dimension size is negative",
            "ValueError: DataView: dimension size exceeds the LatData limit of ",
            "ValueError: DataView: shape product overflows signed Long",
        ):
            with self.subTest(dataview_token=token):
                self.assertIn(token, dataview_source)
        self.assertNotIn('throw std::invalid_argument("DataView:', dataview_source)
        package_root = os.path.dirname(os.path.dirname(PACKAGE_DIR))
        pxd_paths = (
            os.path.join(PACKAGE_DIR, "everything.pxd"),
            os.path.join(package_root, "qlat", "qlat", "everything.pxd"),
            os.path.join(package_root, "qlat", "qlat", "gauge_fixing.pxd"),
            os.path.join(package_root, "qlat-grid", "qlat_grid", "everything.pxd"),
            os.path.join(package_root, "qlat-cps", "qlat_cps", "everything.pxd"),
        )
        for path in pxd_paths:
            if not os.path.isfile(path):
                continue
            with open(path, encoding="utf-8") as fp:
                text = fp.read()
            with self.subTest(pxd=path):
                bad_lines = [
                    line.strip()
                    for line in text.splitlines()
                    if "except +" in line and "except +qlat_latdata_handler" not in line
                ]
                self.assertEqual(bad_lines, [])
        with open(pxd_paths[0], encoding="utf-8") as fp:
            utils_pxd = fp.read()
        self.assertLess(
            utils_pxd.index("static inline void qlat_latdata_handler()"),
            utils_pxd.index("except +qlat_latdata_handler"),
        )

### -------------------------------------------------------------------

class TestLatDataPreflightSingleRank(unittest.TestCase):
    """Tag mapping, messages, and local precedence at one rank."""

    def test_bcast_root_preflight_taxonomy_and_messages(self):
        ld = qu.mk_lat_data([["keep", 2]], dtype=qu.DataType.Int)
        ld.from_list([3, 4])
        before = ld.save_str()
        bad_roots = (
            (True, TypeError, "bcast: root must be an integer, not bool"),
            (np.bool_(True), TypeError, "bcast: root must be an integer, not bool"),
            (np.array(0), TypeError, "bcast: root must be an integer, not an array"),
            (np.array([0]), TypeError, "bcast: root must be an integer, not an array"),
            ("0", TypeError, "bcast: root must be an integer; got str"),
            (1.5, TypeError, "bcast: root must be an integer; got float"),
            (None, TypeError, "bcast: root must be an integer; got NoneType"),
            (-1, ValueError, "bcast: root is outside [0, num_node)."),
            (1, ValueError, "bcast: root is outside [0, num_node)."),
            (999, ValueError, "bcast: root is outside [0, num_node)."),
            (np.int64(-1), ValueError, "bcast: root is outside [0, num_node)."),
            (
                2**31,
                ValueError,
                "bcast: root 2147483648 is outside [0, num_node).",
            ),
            (
                2**100,
                ValueError,
                "bcast: root 1267650600228229401496703205376 is outside [0, num_node).",
            ),
        )
        for root, exc_type, message in bad_roots:
            with self.subTest(root=repr(root)):
                with self.assertRaises(exc_type) as cm:
                    ld.bcast(root)
                self.assertEqual(str(cm.exception), message)
                self.assertEqual(ld.save_str(), before)

    def test_load_preflight_taxonomy_messages_and_precedence(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "src.lat")
            missing = os.path.join(tmpdir, "missing.lat")
            src = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
            src.from_list([1, 2])
            src.save_node(path)
            target = qu.LatData(dtype=qu.DataType.Int)
            target.set_info([["keep", 2]])
            before = target.save_str()
            with self.assertRaises(TypeError) as cm:
                target.load(5)
            self.assertEqual(
                str(cm.exception),
                "load: path must be a str, bytes, or os.PathLike; got int",
            )
            with self.assertRaises(TypeError):
                qu.load_lat_data(5)
            for bad in (5, "float16"):
                with self.subTest(dtype=bad):
                    with self.assertRaises(ValueError) as cm:
                        target.load(path, dtype=bad)
                    self.assertIn("dtype must be a DataType value", str(cm.exception))
                    self.assertEqual(target.save_str(), before)
            with self.assertRaises(FileNotFoundError):
                target.load(missing)
            # Local loaders keep their local validation categories.
            with self.assertRaises(TypeError):
                qu.LatData().load_node(5)
            with self.assertRaises(TypeError):
                qu.LatData().load_str(src.save_str(), dtype=5)
            live = np.asarray(target)
            try:
                # Retained path/dtype errors (priority 4) beat the view (3).
                with self.assertRaises(TypeError):
                    target.load(5)
                with self.assertRaises(ValueError):
                    target.load(path, dtype=5)
                # A view beats the standard file check (new preflight
                # precedence) and the target/values stay unchanged.
                with self.assertRaises(BufferError) as cm:
                    target.load(path)
                self.assertEqual(
                    str(cm.exception),
                    "load: cannot load while a buffer view is alive",
                )
                with self.assertRaises(BufferError):
                    target.load(missing)
                self.assertEqual(target.view_count, 1)
                self.assertEqual(target.save_str(), before)
            finally:
                del live
                gc.collect()
            self.assertEqual(target.view_count, 0)
            with self.assertRaises(FileNotFoundError):
                target.load(missing)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
