"""Static guards for the read-only ``get_data_const`` C++ contract.\n
``get_data_const`` returns a ``ConstVector`` view for every const input that
``get_data`` accepts, including the raw-byte ``DataView`` and string
overloads.  The mutable ``get_data`` overloads stay unchanged so existing
write paths keep their ``Vector`` views.
"""

import os
import re
import unittest

from tests.helpers import PACKAGE_DIR

### -------------------------------------------------------------------

class TestGetDataConstStaticGuard(unittest.TestCase):
    """Pin the read-only get_data_const declarations and definitions."""

    def read_source(self, rel_path):
        with open(os.path.join(PACKAGE_DIR, rel_path), encoding="utf-8") as fp:
            return fp.read()

    def test_utils_const_overloads(self):
        header = self.read_source("include/qlat-utils/utils.h")
        const_overloads = [
            "ConstVector<M> get_data_const(const M& x)",
            "ConstVector<M> get_data_const(const array<M, N>& arr)",
            "ConstVector<M> get_data_const(const std::array<M, N>& arr)",
            "ConstVector<M> get_data_const(const Vector<M>& vec)",
            "ConstVector<M> get_data_const(const Array<M, N>& arr)",
            "ConstVector<M> get_data_const(const std::vector<M>& vec)",
            "ConstVector<M> get_data_const(const Handle<M>& h)",
            "ConstVector<M> get_data_const(const ConstHandle<M>& h)",
            "ConstVector<M> get_data_const(const Vector<M>& vec, const Long size)",
            "ConstVector<char> get_data_const(const std::string& str)",
            "ConstVector<Char> get_data_const(const DataView& view)",
        ]
        for signature in const_overloads:
            with self.subTest(signature=signature):
                self.assertIn(signature, header)
        mutable_overloads = [
            "Vector<M> get_data(const M& x)",
            "Vector<M> get_data(const array<M, N>& arr)",
            "Vector<M> get_data(const std::array<M, N>& arr)",
            "Vector<M> get_data(const std::vector<M>& vec)",
            "Vector<M> get_data(Vector<M> vec)",
            "Vector<M> get_data(Array<M, N> arr)",
            "Vector<M> get_data(Handle<M> h)",
            "Vector<M> get_data(ConstHandle<M> h)",
            "Vector<M> get_data(Vector<M> vec, const Long size)",
            "Vector<char> get_data(const std::string& str)",
            "Vector<Char> get_data(const DataView& view)",
        ]
        for signature in mutable_overloads:
            with self.subTest(signature=signature):
                self.assertIn(signature, header)
        self.assertIn(
            "ConstVector<M> get_data_const(const M& x)",
            header,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"(?<!Const)Vector<Char>\s+get_data_const\s*\(\s*"
                    r"const\s+DataView&",
                    header,
                )
            ),
            0,
        )
        utils_cpp = self.read_source("lib/utils.cpp")
        self.assertIn(
            "ConstVector<char> get_data_const(const std::string& str)",
            utils_cpp,
        )
        self.assertIn(
            "ConstVector<Char> get_data_const(const DataView& view)",
            utils_cpp,
        )
        self.assertIn(
            "Vector<char> get_data(const std::string& str)",
            utils_cpp,
        )
        self.assertIn(
            "Vector<Char> get_data(const DataView& view)",
            utils_cpp,
        )

    def test_vector_and_crc32_const_overloads(self):
        vector = self.read_source("include/qlat-utils/vector.h")
        self.assertIn("ConstVector<M> get_data_const(const vector<M>& v)", vector)
        self.assertIn("ConstVector<M> get_data_const(const box<M>& v)", vector)
        self.assertIn("Vector<M> get_data(const vector<M>& v)", vector)
        self.assertIn("Vector<M> get_data(const box<M>& v)", vector)
        crc32 = self.read_source("include/qlat-utils/crc32.h")
        for signature in (
            "crc32_t crc32(const crc32_t initial, const ConstVector<M> v)",
            "crc32_t crc32(const ConstVector<M> v)",
            "crc32_t crc32_par(const ConstVector<M> v)",
            "crc32_t crc32_par(const crc32_t initial, const ConstVector<M> v)",
        ):
            with self.subTest(signature=signature):
                self.assertIn(signature, crc32)
        utils_vec = self.read_source("include/qlat-utils/utils-vec.h")
        self.assertIn(
            "RealD qnorm_double(const ConstVector<T>& m1, const ConstVector<T>& m2)",
            utils_vec,
        )

    def test_lat_data_const_overload(self):
        header = self.read_source("include/qlat-utils/lat-data-func.h")
        self.assertIn("ConstVector<T> get_data_const(const LatDataT<T>& ld);", header)
        self.assertIn("Vector<T> get_data(const LatDataT<T>& ld);", header)
        impl = self.read_source("lib/lat-data-templates-impl.h")
        self.assertIn("ConstVector<T> get_data_const(const LatDataT<T>& ld)", impl)
        self.assertIn("return get_data_const(ld.res);", impl)
        self.assertIn("Vector<T> get_data(const LatDataT<T>& ld)", impl)
        cpp = self.read_source("lib/lat-data-templates.cpp")
        self.assertIn(
            "template ConstVector<T> get_data_const<T>(const LatDataT<T>&);",
            cpp,
        )
        self.assertIn(
            "template Vector<T> get_data<T>(const LatDataT<T>&);",
            cpp,
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
