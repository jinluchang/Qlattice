"""
Static conformance and migration checks for the single-class
:class:`qlat_utils.LatData` Python API.\n
The legacy Python compatibility shims are removed: no typed shim classes
(``LatDataComplexD``/``LatDataRealD``/``LatDataComplexF``/``LatDataRealF``/
``LatDataInt``/``LatDataLong``), no ``mk_lat_data_*`` factories and no
``load_lat_data_*`` loaders remain.  Only the dtype-based ``LatData`` class,
``DEFAULT_DTYPE``/``SUPPORTED_DTYPES``, ``mk_lat_data(..., dtype=...)`` and
``load_lat_data(..., dtype=...)`` are kept.  dtypes are ``qlat_utils.DataType``
singleton values; the old alias-string dtype input table is removed.\n
This module holds the static checks asserting that removed state/unshaped API,
old typed Cython classes and the shim identifiers are absent, plus the
migration-table cases from r5 §8.2.  The C++ API uses the element-tagged
`LatDataT<T>` containers directly; the six old concrete C++ struct names and
the `LatDataTypedView` wrapper are gone.
"""

import os
import re
import unittest
import warnings

import numpy as np
import qlat_utils as qu
from tests.helpers import PACKAGE_DIR, QlatUtilsTestCase

### -------------------------------------------------------------------

LEGACY_SHIM_CLASSES = (
    "LatDataComplexD",
    "LatDataRealD",
    "LatDataComplexF",
    "LatDataRealF",
    "LatDataInt",
    "LatDataLong",
)

LEGACY_SHIM_FACTORIES = (
    "mk_lat_data_complex_d",
    "mk_lat_data_real_d",
    "mk_lat_data_complex_f",
    "mk_lat_data_real_f",
    "mk_lat_data_int",
    "mk_lat_data_long",
)

LEGACY_SHIM_LOADERS = (
    "load_lat_data_complex_d",
    "load_lat_data_real_d",
    "load_lat_data_complex_f",
    "load_lat_data_real_f",
    "load_lat_data_int",
    "load_lat_data_long",
)

def strip_cython_comments_and_strings(text):
    """Blank out comments and string literals while preserving line numbers."""
    out = []
    i = 0
    n = len(text)
    quote = None
    triple = False
    while i < n:
        ch = text[i]
        if quote is not None:
            if ch == "\\":
                if i + 1 < n and text[i + 1] == "\n":
                    out.append(" \n")
                    i += 2
                else:
                    out.append("  "[: min(2, n - i)])
                    i += min(2, n - i)
                continue
            if triple and text.startswith(quote * 3, i):
                out.append("   ")
                i += 3
                quote = None
                triple = False
                continue
            if not triple and ch == quote:
                out.append(" ")
                i += 1
                quote = None
                continue
            if triple or ch != "\n":
                out.append("\n" if ch == "\n" else " ")
                i += 1
                continue
            quote = None
            out.append("\n")
            i += 1
            continue
        if ch == "#":
            while i < n and text[i] != "\n":
                out.append(" ")
                i += 1
            continue
        if text.startswith('"""', i) or text.startswith("'''", i):
            quote = ch
            triple = True
            out.append("   ")
            i += 3
            continue
        if ch in ('"', "'"):
            quote = ch
            triple = False
            out.append(" ")
            i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)

def latdata_declaration_blocks(text):
    """Return the LatData-related Cython extern blocks from everything.pxd."""
    pattern = re.compile(
        r'(?ms)^cdef extern from "qlat-utils/'
        r'(?:data-type|data-view|lat-data-func|lat-data)\.h"[^\n]*:\n'
        r"(?:(?:[ \t][^\n]*)?\n)*"
    )
    return pattern.findall(text)

### -------------------------------------------------------------------

class TestShimRemoval(QlatUtilsTestCase):
    """Legacy Python shim classes/factories/loaders are fully removed."""

    def read_source(self, rel_path):
        with open(os.path.join(PACKAGE_DIR, rel_path), encoding="utf-8") as fp:
            return fp.read()

    def test_all_legacy_shim_classes_are_absent(self):
        for name in LEGACY_SHIM_CLASSES:
            with self.subTest(name=name):
                self.assertFalse(hasattr(qu, name))
                self.assertFalse(hasattr(qu.lat_data, name))
                self.assertNotIn(name, qu.lat_data.__all__)
        self.assertFalse(hasattr(qu, "LatDataState"))
        self.assertIs(qu.DEFAULT_DTYPE, qu.DataType.ComplexD)

    def test_all_legacy_shim_factories_and_loaders_are_absent(self):
        for name in LEGACY_SHIM_FACTORIES + LEGACY_SHIM_LOADERS:
            with self.subTest(name=name):
                self.assertFalse(hasattr(qu, name))
                self.assertFalse(hasattr(qu.lat_data, name))
                self.assertNotIn(name, qu.lat_data.__all__)

    def test_legacy_removed_names_are_not_in_c_exports(self):
        text = self.read_source("c.py")
        for name in (
            LEGACY_SHIM_CLASSES
            + LEGACY_SHIM_FACTORIES
            + LEGACY_SHIM_LOADERS
            + ("LatDataState",)
        ):
            with self.subTest(name=name):
                self.assertNotIn(f'"{name}"', text)

    def test_shim_identifiers_are_absent_from_latdata_sources(self):
        names = (
            LEGACY_SHIM_CLASSES
            + LEGACY_SHIM_FACTORIES
            + LEGACY_SHIM_LOADERS
            + ("LatDataState",)
        )
        for rel in ("lat_data.pyx", "lat_data.pxd", "everything.pxd", "c.py"):
            text = self.read_source(rel)
            for name in names:
                with self.subTest(file=rel, name=name):
                    self.assertNotIn(name, text)

    def test_new_api_rejects_is_complex_keyword(self):
        with self.assertRaises(TypeError):
            qu.mk_lat_data([["t", 2]], is_complex=True)
        with self.assertRaises(TypeError):
            qu.LatData().from_list([1, 2], is_complex=True)
        with self.assertRaises(TypeError):
            qu.LatData().from_numpy(np.zeros(2), is_complex=False)
        with self.assertRaises(TypeError):
            qu.LatData().set_info([["t", 2]], is_complex=True)
        with self.assertRaises(TypeError):
            qu.LatData().set_dim_sizes([2], is_complex=True)
        with self.assertRaises(TypeError):
            qu.LatData().load_str(b"", is_complex=True)
        with self.assertRaises(TypeError):
            qu.LatData().astype(qu.DataType.RealD, is_complex=True)

### -------------------------------------------------------------------

class TestMigrationMapping(QlatUtilsTestCase):
    """Representative r5 §8.2 old->new migration cases, using DataType."""

    def test_correlator_astype_and_adoption(self):
        ld = qu.mk_lat_data([["t", 3, ["t0", "t1", "t2"]]], dtype=qu.DataType.ComplexD)
        ld.from_list([1 + 1j, 2 + 2j, 3 + 3j])
        single = ld.astype(qu.DataType.ComplexF)
        self.assertIs(single.dtype, qu.DataType.ComplexF)
        self.assertEqual(single.info(), ld.info())
        ld @= single
        self.assertIs(ld.dtype, qu.DataType.ComplexF)
        self.assertEqual(ld.to_list(), [1 + 1j, 2 + 2j, 3 + 3j])
        # Explicit load conversion is the dtype-safe alternative.
        content = qu.LatData(dtype=qu.DataType.ComplexD).save_str()
        target = qu.LatData(dtype=qu.DataType.RealD)
        with self.assertRaises(TypeError):
            target.load_str(content, dtype=qu.DataType.RealD)

    def test_datatype_member_names_workflow(self):
        ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.RealD)
        self.assertIs(ld.dtype, qu.DataType.RealD)
        self.assertFalse(ld.is_complex())
        cd = ld.astype(qu.DataType.ComplexD)
        self.assertIs(cd.dtype, qu.DataType.ComplexD)
        self.assertTrue(cd.is_complex())
        # The old string spellings are no longer dtype= inputs; member names
        # are DataType tokens via DataType.from_str / DataType.<name>.
        for spelling in (
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
            "Int",
            "Long",
            "complex128",
            "float64",
            "f4",
            "<f8",
        ):
            with self.subTest(spelling=spelling), self.assertRaises(TypeError):
                qu.mk_lat_data([["t", 2]], dtype=spelling)
        self.assertIs(qu.DataType.from_str("RealD"), qu.DataType.RealD)
        self.assertEqual(
            qu.mk_lat_data([["t", 2]], dtype=qu.DataType.RealF).dtype,
            qu.DataType.RealF,
        )

    def test_real_f_complex_f_member_workflow(self):
        rf = qu.LatData(dtype=qu.DataType.ComplexF)
        rf.from_numpy(np.array([1 + 2j], dtype=np.complex128))
        self.assertIs(rf.dtype, qu.DataType.ComplexF)
        self.assertIs(rf.astype(qu.DataType.ComplexF).dtype, qu.DataType.ComplexF)
        with self.assertRaises(TypeError):
            rf.astype(qu.DataType.RealF)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.assertIs(
                rf.astype(qu.DataType.RealF, casting="unsafe").dtype,
                qu.DataType.RealF,
            )
        self.assertIs(qu.LatData(dtype=qu.DataType.RealF).dtype, qu.DataType.RealF)
        self.assertIs(
            qu.LatData(dtype=qu.DataType.ComplexF).dtype, qu.DataType.ComplexF
        )

    def test_shape_lifecycle_documented_cases(self):
        # A shape-() scalar is the initial shape: an initializer may establish
        # shape and dtype; once non-scalar the dtype is fixed for mutation.
        ld = qu.LatData(dtype=qu.DataType.ComplexD)
        self.assertTrue(ld.is_scalar())
        ld.set_info([["t", 4]])
        self.assertEqual(ld.shape, (4,))
        self.assertIs(ld.dtype, qu.DataType.ComplexD)
        with self.assertRaises(ValueError):
            ld.set_info([["t", 4]], dtype=qu.DataType.RealD)
        ld2 = qu.LatData()
        ld2.from_list([1, 2, 3], dtype=qu.DataType.RealF)
        self.assertIs(ld2.dtype, qu.DataType.RealF)
        self.assertEqual(ld2.shape, (3,))
        # Whole-object copy adopts dtype, metadata, shape and values.
        copy_ld = qu.LatData(dtype=qu.DataType.Long)
        copy_ld @= ld2
        self.assertIs(copy_ld.dtype, qu.DataType.RealF)
        self.assertEqual(copy_ld.info(), ld2.info())
        self.assertEqual(copy_ld.to_list(), ld2.to_list())

    def test_no_unshaped_or_state_behavior(self):
        for shape_name in ("scalar", "empty", "regular"):
            with self.subTest(shape=shape_name):
                if shape_name == "scalar":
                    ld = qu.LatData(dtype=qu.DataType.Int)
                elif shape_name == "empty":
                    ld = qu.mk_lat_data([["t", 0]], dtype=qu.DataType.Int)
                else:
                    ld = qu.mk_lat_data([["t", 2]], dtype=qu.DataType.Int)
                for attr in ("state", "is_shaped", "unshaped"):
                    self.assertFalse(hasattr(ld, attr))
                self.assertIsInstance(ld.is_scalar(), bool)
                self.assertIsInstance(ld.is_empty(), bool)
        with self.assertRaises(TypeError):
            qu.LatData(state="unshaped")
        with self.assertRaises(TypeError):
            qu.LatData(is_shaped=True)
        with self.assertRaises(TypeError):
            qu.mk_lat_data([["t", 2]], state="scalar")

### -------------------------------------------------------------------

class TestStaticConformance(QlatUtilsTestCase):
    """r5 §10.3 conformance checks over the source implementation."""

    def read_source(self, rel_path):
        with open(os.path.join(PACKAGE_DIR, rel_path), encoding="utf-8") as fp:
            return fp.read()

    def test_type_traits_header_contract(self):
        header = self.read_source("include/qlat-utils/type-traits.h")
        complex_header = self.read_source("include/qlat-utils/complex.h")
        self.assertIn("#pragma once", header)
        self.assertIn("#include <qlat-utils/qacc.h>", header)
        self.assertIn("#include <cstdint>", header)
        self.assertIn("#include <string>", header)
        self.assertIn("#include <type_traits>", header)
        self.assertIn("namespace qlat", header)
        self.assertIn("enum class DataType : std::uint32_t;", header)
        self.assertNotIn("#include <qlat-utils/data-type.h>", header)
        self.assertNotIn("#include <qlat-utils/complex.h>", header)
        self.assertNotIn("#include <qlat-utils/types.h>", header)
        self.assertIn(
            "#define QLAT_ENABLE_IF(X) std::enable_if_t<(X), bool> = true",
            header,
        )
        self.assertIn(
            "#define QLAT_ENABLE_IF_ND(X) std::enable_if_t<(X), bool>",
            header,
        )
        self.assertNotIn("is_same", header)
        self.assertNotIn("MPI_Datatype", header)
        self.assertNotIn("#include <mpi.h>", header)
        for primary in (
            "IsBasicDataType",
            "IsDataValueType",
            "IsDataVectorType",
            "IsGetDataType",
            "IsDataContainerType",
            "IsBasicLatDataType",
        ):
            self.assertIn(f"struct {primary} {{", header)
        self.assertNotIn("GetBasicDataType", header)
        self.assertIn(
            "struct IsDataContainerType {\n  static constexpr bool value = false;",
            header,
        )
        self.assertIn(
            "template <typename M>\n"
            "struct IsBasicLatDataType {\n"
            "  static constexpr bool value = false;\n"
            "  static constexpr bool is_complex = false;\n"
            "  static constexpr DataType dtype = DataType{};\n"
            "  using ElementaryType = typename IsBasicDataType<M>::ElementaryType;\n"
            '  static std::string get_type_name() { return "unknown_type"; }\n'
            "};",
            header,
        )
        self.assertNotIn("template <typename T>\nstruct IsBasicLatDataType", header)
        self.assertEqual(header.count("struct IsBasicLatDataType<"), 0)
        self.assertIn(
            "static constexpr bool value = IsBasicDataType<BasicDataType>::value;",
            header,
        )
        self.assertIn(
            "static constexpr bool value = IsDataValueType<DataType>::value;",
            header,
        )
        self.assertIn(
            "static constexpr bool value = IsDataVectorType<M>::value;",
            header,
        )
        self.assertIn("#include <qlat-utils/type-traits.h>", complex_header)
        self.assertNotIn("#define QLAT_ENABLE_IF", complex_header)
        self.assertNotIn("qacc constexpr bool is_same()", complex_header)
        self.assertNotIn("qlat::" + "is_same", complex_header)
        self.assertIn("#include <type_traits>", complex_header)
        self.assertIn("std::is_same_v<M, RealD>", complex_header)
        utils_header = self.read_source("include/qlat-utils/utils.h")
        self.assertIn("#include <type_traits>", utils_header)
        self.assertNotIn("qlat::" + "is_same", utils_header)
        self.assertNotIn("struct IsDataVectorType {", utils_header)
        self.assertNotIn("struct IsGetDataType {", utils_header)
        self.assertEqual(utils_header.count("struct IsDataVectorType<"), 8)
        self.assertEqual(utils_header.count("struct IsGetDataType<"), 0)
        self.assertIn("struct IsDataVectorType<ConstVector<M>> {", utils_header)
        self.assertIn("struct IsDataVectorType<ConstArray<M, N>> {", utils_header)
        vector_header = self.read_source("include/qlat-utils/vector.h")
        self.assertEqual(vector_header.count("struct IsDataVectorType<"), 2)
        types_header = self.read_source("include/qlat-utils/types.h")
        self.assertIn("#include <type_traits>", types_header)
        self.assertNotIn("qlat::" + "is_same", types_header)
        self.assertIn("#include <qlat-utils/type-traits.h>", types_header)
        self.assertNotIn("#include <qlat-utils/data-type.h>", types_header)
        self.assertNotIn("struct IsBasicDataType {", types_header)
        self.assertNotIn("struct IsDataValueType {", types_header)
        self.assertEqual(types_header.count("struct IsBasicDataType<"), 37)
        self.assertEqual(types_header.count("struct IsDataValueType<"), 2)
        for basic in ("ComplexD", "ColorMatrixD", "WilsonMatrixD"):
            self.assertIn(f"struct IsBasicDataType<{basic}> {{", types_header)
        self.assertIn("struct IsBasicDataType<WilsonVectorT<T>> {", types_header)
        self.assertNotIn("struct IsBasicDataType<long double> {", types_header)
        handle_header = self.read_source("include/qlat-utils/handle.h")
        self.assertIn("#include <qlat-utils/type-traits.h>", handle_header)
        for generic in (
            "HandleGeneric",
            "ConstHandleGeneric",
            "VectorGeneric",
            "ConstVectorGeneric",
            "ArrayGeneric",
            "ConstArrayGeneric",
        ):
            self.assertIn(f"struct API {generic}", handle_header)
        for public, base in (
            ("Handle", "HandleGeneric"),
            ("ConstHandle", "ConstHandleGeneric"),
            ("Vector", "VectorGeneric"),
            ("ConstVector", "ConstVectorGeneric"),
            ("Array", "ArrayGeneric"),
            ("ConstArray", "ConstArrayGeneric"),
        ):
            self.assertIn(f"struct API {public} : {base}", handle_header)
        self.assertIn("QLAT_ENABLE_IF(IsDataValueType<M>::value)", handle_header)
        self.assertIn("QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B", handle_header)
        vector_header = self.read_source("include/qlat-utils/vector.h")
        for generic in ("vectorGeneric", "boxGeneric"):
            self.assertIn(f"struct API {generic}", vector_header)
        self.assertIn("struct API vector : vectorGeneric<M>", vector_header)
        self.assertIn("struct API box : boxGeneric<M>", vector_header)
        self.assertIn("QLAT_ENABLE_IF(IsDataValueType<M>::value)", vector_header)
        matvec_header = self.read_source("include/qlat-utils/mat-vec.h")
        matvec_norm = re.sub(r"\s+", " ", matvec_header)
        self.assertIn(
            "template <Int DIMN, typename T, "
            "QLAT_ENABLE_IF(IsMatrixVectorElementType<T>::value)> "
            "struct API QLAT_ALIGN(sizeof(T) * DIMN * DIMN) MatrixT {",
            matvec_norm,
        )
        self.assertIn(
            "template <Int DIMN, typename T, "
            "QLAT_ENABLE_IF(IsMatrixVectorElementType<T>::value)> "
            "struct API QLAT_ALIGN(sizeof(T) * DIMN) MvectorT {",
            matvec_norm,
        )
        for elem in ("RealD", "RealF", "ComplexD", "ComplexF"):
            self.assertIn(f"struct IsMatrixVectorElementType<{elem}> {{", matvec_header)
        self.assertNotIn("struct IsMatrixVectorElementType<RealDD>", matvec_header)
        self.assertNotIn("struct IsBasicDataType<ColorMatrixT<RealDD>>", types_header)
        dtype_header = self.read_source("include/qlat-utils/data-type.h")
        self.assertIn("#include <type_traits>", dtype_header)
        self.assertNotIn("qlat::" + "is_same", dtype_header)
        sprng_header = self.read_source("include/qlat-utils/sprng-sha256.h")
        self.assertIn("#include <type_traits>", sprng_header)
        self.assertIn(
            "QLAT_ENABLE_IF((!std::is_same_v<Sseq, SprngSha256>))",
            sprng_header,
        )
        self.assertNotIn("qlat::" + "is_same", sprng_header)

    def test_removed_state_and_unshaped_identifiers_are_absent(self):
        removed = ("LatDataState", "is_shaped", "unshaped", "Unshaped")
        files = [
            "lat_data.pyx",
            "lat_data.pxd",
            "c.py",
            "everything.pxd",
        ]
        for rel in files:
            text = self.read_source(rel)
            for token in removed:
                with self.subTest(file=rel, token=token):
                    self.assertNotIn(token, text)

    def test_old_typed_cython_classes_are_absent(self):
        pxd = self.read_source("lat_data.pxd")
        pyx = self.read_source("lat_data.pyx")
        cdef_classes = re.findall(r"^cdef class (\w+)", pxd, re.MULTILINE)
        self.assertEqual(cdef_classes, ["LatData"])
        for old_name in LEGACY_SHIM_CLASSES + ("LatDataState",):
            with self.subTest(name=old_name):
                # Old typed Cython classes must not be part of either the
                # exported Cython ABI (lat_data.pxd) or the implementation.
                self.assertNotIn(f"cdef class {old_name}", pxd)
                self.assertNotIn(f"cdef class {old_name}", pyx)
        # No legacy shim class is declared in the Cython implementation.
        self.assertEqual(
            re.findall(r"^cdef class (\w+)", pyx, re.MULTILINE), ["LatData"]
        )

    def test_dataview_cpp_surface_with_latdata_handle(self):
        # The Cython binding sees only the runtime-typed LatData handle and
        # the non-template DataView public-field struct.  Element-tagged
        # LatDataT<T> containers remain C++ internals for qlat C++ wrappers.
        text = self.read_source("everything.pxd")
        self.assertIn(
            'cdef extern from "qlat-utils/data-view.h" namespace "qlat":',
            text,
        )
        self.assertRegex(text, r"(?m)^    cdef cppclass DataView:")
        self.assertRegex(text, r"(?m)^    cdef cppclass LatData:")
        self.assertRegex(
            text,
            r"(?m)^        DataView view\(\) except \+qlat_latdata_handler$",
        )
        self.assertRegex(
            text,
            r"(?m)^        void set_info_in_place\(const LatInfo& info\) "
            r"except \+qlat_latdata_handler$",
        )
        for field in (
            "DataType dtype",
            "const void* data",
            "void* data_mut",
            "size_t element_count",
            "size_t itemsize",
            "std_vector[Long] shape",
            "std_vector[Long] strides",
            "std_string format",
        ):
            with self.subTest(field=field):
                self.assertIn(field, text)
        self.assertIn(
            'cdef extern from "qlat-utils/data-type.h" namespace "qlat":',
            text,
        )
        self.assertRegex(text, r"(?m)^    cdef enum class DataType:")
        self.assertNotIn('namespace "qlat::latdata"', text)
        dtype_header = self.read_source("include/qlat-utils/data-type.h")
        self.assertNotIn("namespace latdata", dtype_header)

    def test_cpp_concrete_latdata_structs_are_fully_removed(self):
        # FULL C++ removal: no concrete LatData* struct/name may survive in
        # qlat-utils C++ or Cython sources; LatDataT<T> is the only container
        # spelling.  Historical names in the frozen lat_fixtures corpus and in
        # negative test assertions are outside this source scan.
        concrete = (
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
        )
        removed_helpers = (
            "LatDataTypedView",
            "IsConcreteLatData",
            "ConcreteLatDataFromElement",
            "AlwaysFalse",
            "LatDataElementReturn",
        )
        cpp_suffixes = (".h", ".hpp", ".cpp", ".cc", ".cxx")
        scanned = []
        for dirpath, dirnames, filenames in os.walk(PACKAGE_DIR):
            dirnames[:] = [
                name for name in dirnames if name not in ("__pycache__", ".git", "lib")
            ]
            # lib/ is also scanned explicitly below.
            if os.path.basename(dirpath) == "lib":
                for filename in filenames:
                    if filename.endswith(cpp_suffixes):
                        scanned.append(os.path.join(dirpath, filename))
                continue
            for filename in filenames:
                if filename.endswith(cpp_suffixes):
                    scanned.append(os.path.join(dirpath, filename))
        # Explicitly include the implementation directory.
        libdir = os.path.join(PACKAGE_DIR, "lib")
        if os.path.isdir(libdir):
            for filename in os.listdir(libdir):
                if filename.endswith(cpp_suffixes):
                    path = os.path.join(libdir, filename)
                    if path not in scanned:
                        scanned.append(path)
        self.assertTrue(scanned)
        for path in scanned:
            with open(path, encoding="utf-8") as fp:
                text = fp.read()
            rel = os.path.relpath(path, PACKAGE_DIR)
            for name in concrete + removed_helpers:
                with self.subTest(file=rel, name=name):
                    self.assertNotRegex(text, rf"\b{re.escape(name)}\b")
        # The Cython files are also clean (the binding never sees elements).
        for rel in ("lat_data.pyx", "lat_data.pxd", "everything.pxd"):
            text = self.read_source(rel)
            for name in concrete + removed_helpers:
                with self.subTest(file=rel, name=name):
                    self.assertNotRegex(text, rf"\b{re.escape(name)}\b")
        lat_data = self.read_source("include/qlat-utils/lat-data.h")
        for elem in ("RealD", "RealF", "ComplexD", "ComplexF", "Long", "Int", "Char"):
            with self.subTest(elem=elem):
                self.assertIn(f"LatDataT<{elem}>", lat_data)
        self.assertRegex(
            lat_data,
            r"using LatDataPayload =\s*std::variant<LatDataT<ComplexD>,\s*"
            r"LatDataT<RealD>,\s*LatDataT<ComplexF>,\s*"
            r"LatDataT<RealF>,\s*LatDataT<Long>,\s*LatDataT<Int>,\s*"
            r"LatDataT<Char>>;",
        )
        self.assertRegex(
            lat_data, r"static LatData from_typed\(const LatDataT<T>& ld\);"
        )
        self.assertRegex(lat_data, r"LatDataT<T>& as_typed\(\);")
        self.assertRegex(lat_data, r"const LatDataT<T>& as_typed\(\) const;")
        # The LatData element predicate/mapping is the IsBasicLatDataType
        # trait in data-type.h; the old helper function pair, the
        # LatDataElementTraits surface, the LatDataElementReturn alias and the
        # unused IsLatDataElement/is_lat_data_element_v aliases are removed.
        lat_data_func = self.read_source("include/qlat-utils/lat-data-func.h")
        lat_data_impl = self.read_source("lib/lat-data-templates-impl.h")
        lat_data_cpp = self.read_source("lib/lat-data-templates.cpp")
        lat_data_io = self.read_source("lib/lat-data.cpp")
        lat_data_internal_h = self.read_source("lib/lat-data-internal.h")
        lat_data_internal_cpp = self.read_source("lib/lat-data-internal.cpp")
        lat_data_file = self.read_source("lib/lat-data-file.cpp")
        dtype_header = self.read_source("include/qlat-utils/data-type.h")
        type_traits_header = self.read_source("include/qlat-utils/type-traits.h")
        self.assertEqual(
            lat_data.count(
                "template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>"
            ),
            1,
        )
        self.assertIn("struct API LatDataT {", lat_data)
        self.assertIn("static_assert(IsBasicLatDataType<T>::value,", lat_data)
        # The payload is the MemoryView-backed qlat::vector, with FieldT-like
        # shared copy construction and deep copy assignment.
        self.assertIn("vector<T> res;", lat_data)
        self.assertNotIn("std::vector<T> res;", lat_data)
        self.assertIn("LatDataT(const LatDataT&) = default;", lat_data)
        self.assertIn("LatDataT& operator=(const LatDataT& other);", lat_data)
        self.assertIn(
            "info = other.info;\n"
            "    if (res.get_memory_index() < 0) {\n"
            "      res.resize(other.res.size(), MemType::Cpu);\n"
            "    } else if (res.get_mem_type() != MemType::Cpu) {\n"
            "      // LatData payloads are host-only Cpu storage.\n"
            "      res.set_mem_type(MemType::Cpu);\n"
            "    }\n"
            "    // Deep copy preserves the destination Cpu type and stages a legacy\n"
            "    // non-Cpu source from its host side.\n"
            "    res = other.res;",
            lat_data_impl,
        )
        self.assertIn("#include <qlat-utils/type-traits.h>", lat_data)
        self.assertIn("#include <qlat-utils/complex.h>", dtype_header)
        self.assertIn("#include <qlat-utils/type-traits.h>", dtype_header)
        self.assertIn("#include <qlat-utils/types.h>", dtype_header)
        self.assertIn("#include <qlat-utils/type-traits.h>", lat_data_func)
        self.assertNotIn("is_supported_element_by_lat_data", dtype_header)
        self.assertNotIn("data_type_from_element", dtype_header)
        self.assertIn("struct IsBasicLatDataType {", type_traits_header)
        self.assertNotIn("struct IsBasicLatDataType {", dtype_header)
        self.assertNotIn("struct IsBasicLatDataType<", type_traits_header)
        self.assertIn("#define QLAT_BASIC_LAT_DATA_TYPE(M, NAME)", dtype_header)
        self.assertIn("#define QLAT_BASIC_FIELD_TYPE(M, NAME)", dtype_header)
        self.assertEqual(dtype_header.count("QLAT_BASIC_LAT_DATA_TYPE("), 8)
        self.assertIn("#define QLAT_DATA_TYPE_TUPLE(X, SEP)", dtype_header)
        self.assertIn("QLAT_DATA_TYPE_TUPLE(QLAT_BASIC_FIELD_TYPE_MEMBER", dtype_header)
        self.assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)
        self.assertNotIn("QLAT_INTERNAL_FLOAT_FIELD_TYPE", dtype_header)
        for elem in (
            "RealD",
            "RealF",
            "ComplexD",
            "ComplexF",
            "Long",
            "Int",
            "Char",
        ):
            with self.subTest(elem=elem):
                self.assertIn(
                    f"QLAT_BASIC_LAT_DATA_TYPE({elem}, {elem});",
                    dtype_header,
                )
        canonical_names = (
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
        )
        tuple_block = dtype_header[
            dtype_header.index(
                "#define QLAT_DATA_TYPE_TUPLE(X, SEP)"
            ) : dtype_header.index("#define QLAT_DATA_TYPE_ENUM_MEMBER")
        ]
        found = re.findall(r"X\(([A-Za-z0-9_]+)\)", tuple_block)
        self.assertEqual(tuple(found), canonical_names)
        self.assertNotIn(
            "=", dtype_header.split("enum class DataType", 1)[1].split("};", 1)[0]
        )
        self.assertNotIn("static_cast<std::uint32_t>(DataType", dtype_header)
        self.assertNotIn("underlying_type<DataType>", dtype_header)
        for declaration in (
            "API bool is_valid_dtype(const DataType dtype) noexcept;",
            "API bool dtype_is_complex(const DataType dtype) noexcept;",
            "API bool dtype_is_integer(const DataType dtype) noexcept;",
            "API std::string dtype_name(const DataType dtype);",
            "API DataType dtype_from_name(const std::string& name) noexcept;",
            "API bool can_cast(const DataType from, const DataType to,",
        ):
            with self.subTest(declaration=declaration):
                self.assertIn(declaration, dtype_header)
                self.assertNotIn(declaration, lat_data_func)
        self.assertNotIn("bool dtype_from_name", dtype_header)
        self.assertNotIn("bool dtype_from_name", lat_data_func)
        self.assertNotIn(
            "dtype_from_name(const std::string& name, DataType&", dtype_header
        )
        self.assertNotIn("LatDataElementTraits", dtype_header)
        self.assertNotIn("LatDataElementTraits", lat_data_func)
        self.assertNotIn("LatDataElementReturn", lat_data_func)
        self.assertNotIn("LatDataElementReturn", lat_data_impl)
        self.assertEqual(lat_data_func.count("QLAT_ENABLE_IF("), 3)
        self.assertEqual(lat_data_impl.count("QLAT_ENABLE_IF("), 0)
        self.assertEqual(lat_data_func.count("QLAT_ENABLE_IF_ND("), 0)
        self.assertEqual(
            lat_data_impl.count("QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B"),
            8,
        )
        self.assertEqual(lat_data_impl.count("QLAT_ENABLE_IF_ND(is_complex<T>()) B"), 3)
        self.assertNotIn("std::enable_if_t", lat_data_impl)
        self.assertIn("IsBasicLatDataType<T>::value", lat_data_impl)
        self.assertIn("IsBasicLatDataType<T>::dtype", lat_data_impl)
        self.assertIn("IsBasicLatDataType<T>::value", lat_data_func)
        self.assertIn("IsBasicLatDataType<T>::value", lat_data)
        self.assertNotIn("is_supported_element_by_lat_data", lat_data_impl)
        self.assertNotIn("data_type_from_element", lat_data_impl)
        self.assertNotIn("is_supported_element_by_lat_data", lat_data_func)
        self.assertNotIn("data_type_from_element", lat_data_func)
        self.assertNotIn("is_supported_element_by_lat_data", lat_data)
        self.assertNotIn("data_type_from_element", lat_data)
        for declaration in (
            "bool is_initialized(const LatDataT<T>& ld);",
            "void clear(LatDataT<T>& ld);",
            "Long lat_data_size(const LatDataT<T>& ld, const Int level = 0);",
            "bool is_zero(const LatDataT<T>& ld);",
            "Vector<T> get_data(const LatDataT<T>& ld);",
            "void set_zero(LatDataT<T>& ld);",
            "bool is_matching(const LatDataT<T>& ld1, const LatDataT<T>& ld2);",
            "Vector<T> lat_data_get(LatDataT<T>& ld);",
            "ConstVector<T> lat_data_get_const(const LatDataT<T>& ld);",
        ):
            with self.subTest(declaration=declaration):
                self.assertIn(declaration, lat_data_func)
        for definition in (
            "LatDataT<T, B>::LatDataT()",
            "void LatDataT<T, B>::init()",
            "Int LatDataT<T, B>::ndim() const",
            "T* LatDataT<T, B>::data()",
            "const T* LatDataT<T, B>::data() const",
            "bool is_initialized(const LatDataT<T>& ld)",
            "void clear(LatDataT<T>& ld)",
            "Long lat_data_size(const LatDataT<T>& ld, const Int level)",
            "bool is_zero(const LatDataT<T>& ld)",
            "Vector<T> get_data(const LatDataT<T>& ld)",
            "void set_zero(LatDataT<T>& ld)",
            "bool is_matching(const LatDataT<T>& ld1, const LatDataT<T>& ld2)",
            "Vector<T> lat_data_get(LatDataT<T>& ld)",
            "ConstVector<T> lat_data_get_const(const LatDataT<T>& ld)",
            "LatDataT<T>& LatData::as_typed()",
            "const LatDataT<T>& LatData::as_typed() const",
            "LatData LatData::from_typed(const LatDataT<T>& ld)",
        ):
            with self.subTest(definition=definition):
                self.assertIn(definition, lat_data_impl)
        self.assertNotIn("LatDataT<T, B>::", lat_data_func)
        self.assertNotIn("LatDataT<T>& LatData::as_typed()", lat_data_func)
        self.assertNotIn("const LatDataT<T>& LatData::as_typed() const", lat_data_func)
        self.assertNotIn(
            "LatData LatData::from_typed(const LatDataT<T>& ld)", lat_data_func
        )
        self.assertIn("template struct LatDataT<T>;", lat_data_cpp)
        self.assertIn("LatData::as_typed<T>", lat_data_cpp)
        self.assertIn("LatData::from_typed<T>", lat_data_cpp)
        self.assertIn("QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE", lat_data_cpp)
        self.assertEqual(
            lat_data_cpp.count("QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE("), 3
        )
        self.assertEqual(lat_data_cpp.count("<T, true>"), 3)
        self.assertIn("QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE", lat_data_internal_h)
        self.assertEqual(
            lat_data_internal_h.count("QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE("), 8
        )
        self.assertIn("QLAT_LAT_DATA_EXTERN_TEMPLATE", lat_data_internal_h)
        self.assertEqual(lat_data_internal_h.count("QLAT_LAT_DATA_EXTERN_TEMPLATE("), 8)
        self.assertNotIn("QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE", lat_data_func)
        self.assertNotIn("QLAT_LAT_DATA_EXTERN_TEMPLATE", lat_data_func)
        self.assertEqual(lat_data_cpp.count("QLAT_LAT_DATA_MOVED_INSTANTIATE("), 8)
        for declaration in (
            "API Long lat_info_size(const LatInfo& info, const Int level = 0);",
            "API Long lat_dim_idx(const LatDim& dim, const Long& idx);",
            "API std::string idx_name(const LatDim& dim, const Long idx);",
            "API bool operator==(const LatDim& d1, const LatDim& d2);",
            "API bool operator!=(const LatDim& d1, const LatDim& d2);",
        ):
            with self.subTest(declaration=declaration):
                self.assertIn(declaration, lat_data_func)
        for definition in (
            "API Long lat_info_size(const LatInfo& info, const Int level)",
            "API Long lat_dim_idx(const LatDim& dim, const Long& idx)",
            "API std::string idx_name(const LatDim& dim, const Long idx)",
            "API bool operator==(const LatDim& d1, const LatDim& d2)",
            "API bool operator!=(const LatDim& d1, const LatDim& d2)",
        ):
            with self.subTest(definition=definition):
                self.assertIn(definition, lat_data_io)
        # Internal-only LatData declarations live in the private header, not the
        # installed lat-data-func.h; all four .lat header constants are hidden
        # and defined in the .lat codec.
        for declaration in (
            "LatDim read_lat_dim(const std::string& str);",
            "LatInfo read_lat_info(const std::string& str);",
            "std::string show(const LatDim& dim);",
            "std::string show(const LatInfo& info);",
            "extern const std::string lat_data_header;",
            "extern const std::string lat_data_int_header;",
            "extern const std::string lat_data_long_header;",
            "extern const std::string lat_data_real_f_header;",
        ):
            self.assertIn(declaration, lat_data_internal_h)
        self.assertIn("QLAT_LAT_DATA_INTERNAL_HIDDEN", lat_data_internal_h)
        self.assertIn('visibility("hidden")', lat_data_internal_h)
        for name in (
            "read_lat_dim",
            "read_lat_info",
            "show(const LatDim&",
            "show(const LatInfo&",
            "lat_data_header",
            "lat_data_int_header",
            "lat_data_long_header",
            "lat_data_real_f_header",
        ):
            self.assertNotIn(name, lat_data_func)
        # No public file-header constant remains; all four definitions live in
        # the .lat codec, not in lib/lat-data.cpp.
        self.assertNotIn("#!/usr/bin/env lat-io-glimpse", lat_data_func)
        self.assertNotIn("#!/usr/bin/env lat-io-int-glimpse", lat_data_func)
        self.assertNotIn("#!/usr/bin/env lat-io-long-glimpse", lat_data_func)
        self.assertNotIn("#!/usr/bin/env lat-io-real-f-glimpse", lat_data_func)
        self.assertNotIn("API extern const", lat_data_func)
        for name in (
            "lat_data_header",
            "lat_data_int_header",
            "lat_data_long_header",
            "lat_data_real_f_header",
        ):
            self.assertNotIn(name, lat_data_io)
        self.assertIn("const std::string lat_data_header =", lat_data_file)
        self.assertIn("const std::string lat_data_int_header =", lat_data_file)
        self.assertIn("const std::string lat_data_long_header =", lat_data_file)
        self.assertIn("const std::string lat_data_real_f_header =", lat_data_file)
        self.assertIn("#!/usr/bin/env lat-io-glimpse\\n", lat_data_file)
        self.assertIn("#!/usr/bin/env lat-io-int-glimpse\\n", lat_data_file)
        self.assertIn("#!/usr/bin/env lat-io-long-glimpse\\n", lat_data_file)
        self.assertIn("#!/usr/bin/env lat-io-real-f-glimpse\\n", lat_data_file)
        # External examples must not use the private header constants.
        lat_data_path = os.path.join(
            os.path.dirname(os.path.dirname(PACKAGE_DIR)),
            "examples-cpp",
            "lat-data",
            "main.cpp",
        )
        if os.path.isfile(lat_data_path):
            with open(lat_data_path, encoding="utf-8") as fp:
                lat_data_text = fp.read()
            for name in (
                "lat_data_header",
                "lat_data_int_header",
                "lat_data_long_header",
                "lat_data_real_f_header",
            ):
                self.assertNotIn(name, lat_data_text)
        # Public error enums/structs and their out-of-line constructors are gone;
        # the private error category lives only in the non-installed header and
        # public failures use standard exceptions with tagged messages.
        pxd = self.read_source("everything.pxd")
        for name in (
            "LatDataMpiStatus",
            "LatDataErrorKind",
            "LatDataInvalidArgument",
            "LatDataRuntimeError",
            "LatDataCollectiveError",
        ):
            with self.subTest(name=name):
                self.assertNotIn(name, lat_data_func)
                self.assertNotIn(name, pxd)
        for definition in (
            "LatDataInvalidArgument::LatDataInvalidArgument(",
            "LatDataRuntimeError::LatDataRuntimeError(",
            "LatDataCollectiveError::LatDataCollectiveError(",
        ):
            self.assertNotIn(definition, lat_data_internal_cpp)
        self.assertIn(
            "enum class LatDataErrorKind : std::uint8_t {", lat_data_internal_h
        )
        self.assertIn(
            "API std::string check_consistency(const LatInfo& info, const DataType dtype);",
            lat_data_func,
        )
        for declaration in (
            "API Int bcast(LatData& ld, const Int root);",
            "API Int glb_sum_in_place(LatData& ld);",
            "API LatData glb_sum(const LatData& ld);",
        ):
            with self.subTest(declaration=declaration):
                self.assertIn(declaration, lat_data_func)
        self.assertNotIn("Int glb_sum(LatDataT<T>& ld);", lat_data_func)
        self.assertNotIn("Int glb_sum_in_place(LatDataT<T>& ld)", lat_data_func)
        self.assertNotIn("Int bcast(LatDataT<T>& ld", lat_data_func)
        self.assertNotIn("Int glb_sum_in_place(LatDataT<T>& ld)", lat_data_impl)
        self.assertNotIn("Int bcast(LatDataT<T>& ld", lat_data_impl)
        self.assertNotIn("Int glb_sum(LatDataT<T>& ld)", lat_data_impl)
        self.assertNotIn(
            "extern template Int glb_sum_in_place<T>(LatDataT<T>&);",
            lat_data_internal_h,
        )
        self.assertNotIn(
            "template Int glb_sum_in_place<T>(LatDataT<T>&);",
            lat_data_cpp,
        )
        self.assertNotIn(
            "extern template Int bcast<T>(LatDataT<T>&, const Int);",
            lat_data_internal_h,
        )
        self.assertNotIn(
            "template Int bcast<T>(LatDataT<T>&, const Int);",
            lat_data_cpp,
        )
        self.assertNotIn("from_payload", lat_data_func)
        self.assertNotIn("from_payload", pxd)
        self.assertNotIn("from_payload", self.read_source("lat_data.pyx"))
        self.assertIn("Int glb_sum_in_place(LatData& ld)", pxd)
        self.assertIn("Int bcast(LatData& ld, const Int root)", pxd)
        # The canonical payload codec is private (non-installed internal header,
        # hidden visibility) and has no public C++/Cython declaration.
        for codec in ("encode_payload", "decode_payload"):
            with self.subTest(private_codec=codec):
                self.assertNotIn(codec, lat_data_func)
                self.assertNotIn(codec, pxd)
        self.assertRegex(
            lat_data_internal_h,
            r"encode_payload\(\s*const LatData& ld\)",
        )
        self.assertRegex(
            lat_data_internal_h,
            r"decode_payload\(\s*const LatInfo& info,\s*const DataType dtype,\s*"
            r"const std::string& payload\)",
        )
        self.assertNotIn("check_logical_metadata", lat_data_func)
        self.assertNotIn("check_logical_metadata", pxd)
        for text in (lat_data_impl, lat_data_io, lat_data_file, lat_data_internal_cpp):
            self.assertIn('#include "lat-data-internal.h"', text)
        self.assertNotIn("inline ", lat_data_func)
        self.assertIn(
            "LatDim lat_dim_string(const std::string& name, const VecS& indices)",
            lat_data_func,
        )
        self.assertIn(
            "Long lat_info_offset(const LatInfo& info, const VecS& idx)",
            lat_data_func,
        )
        self.assertIn(
            "Long lat_data_offset(const LatDataT<T>& ld, const VecS& idx)",
            lat_data_func,
        )
        self.assertIn(
            "Vector<T> lat_data_get(LatDataT<T>& ld, const VecS& idx)",
            lat_data_func,
        )
        self.assertIn(
            "ConstVector<T> lat_data_get_const(const LatDataT<T>& ld, const VecS& idx)",
            lat_data_func,
        )
        self.assertIn(
            "const LatDataT<T>& operator*=(LatDataT<T>& ld, const ComplexD& factor);",
            lat_data_func,
        )
        self.assertIn(
            "LatDataT<T> operator*(const LatDataT<T>& ld, const ComplexD& factor);",
            lat_data_func,
        )
        self.assertIn(
            "LatDataT<T> operator*(const ComplexD& factor, const LatDataT<T>& ld);",
            lat_data_func,
        )
        # The three complex-factor operators are guarded declarations in the
        # public header; their definitions and explicit instantiations are
        # private.  Invalid element types fail overload resolution (the
        # static_assert is removed).
        self.assertEqual(lat_data_func.count("QLAT_ENABLE_IF(is_complex<T>())"), 3)
        self.assertNotIn("static_assert(is_complex<T>()", lat_data_func)
        self.assertNotIn("static_assert(is_complex<T>()", lat_data_impl)
        self.assertNotIn("c_factor", lat_data_func)
        for definition in (
            "const LatDataT<T>& operator*=(LatDataT<T>& ld, const ComplexD& factor)",
            "LatDataT<T> operator*(const LatDataT<T>& ld, const ComplexD& factor)",
            "LatDataT<T> operator*(const ComplexD& factor, const LatDataT<T>& ld)",
        ):
            self.assertIn(definition, lat_data_impl)
        self.assertIn("ld.res[(size_t)i] *= c_factor;", lat_data_impl)
        self.assertIn("ret.res[(size_t)i] *= c_factor;", lat_data_impl)
        self.assertIn("return ld * factor;", lat_data_impl)
        self.assertNotIn("array<Int, 0> idx;", lat_data_func)
        self.assertEqual(lat_data_impl.count("array<Int, 0> idx;"), 2)
        for removed in (
            "IsLatDataElement",
            "is_lat_data_element_v",
            "IsDataVectorType<LatDataT",
        ):
            self.assertNotIn(removed, lat_data)
        # DataType ordering comes from the canonical name list; no explicit
        # numeric enum assignments or numeric contract pins.
        self.assertIn("enum class DataType : std::uint32_t", dtype_header)
        tuple_block = dtype_header[
            dtype_header.index(
                "#define QLAT_DATA_TYPE_TUPLE(X, SEP)"
            ) : dtype_header.index("#define QLAT_DATA_TYPE_ENUM_MEMBER")
        ]
        canonical = re.findall(r"X\(([A-Za-z0-9_]+)\)", tuple_block)
        expected = [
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
        self.assertEqual(canonical, expected)
        enum_body = dtype_header.split("enum class DataType", 1)[1].split("};", 1)[0]
        self.assertIn("None", enum_body)
        self.assertNotIn("=", enum_body)
        self.assertNotIn("static_cast<std::uint32_t>(DataType", dtype_header)
        # Cython's extern enum declaration follows the same canonical member
        # order (None is C++-only and is not exposed as a Python member).
        enum_blocks = [
            block
            for block in latdata_declaration_blocks(self.read_source("everything.pxd"))
            if "cdef enum class DataType:" in block
        ]
        self.assertEqual(len(enum_blocks), 1)
        enum_text = enum_blocks[0]
        self.assertIn("RealD\n", enum_text)
        for member in canonical:
            with self.subTest(cython_member=member):
                self.assertIn(member, enum_text)
        self.assertNotIn("None", enum_text)
        cython_order = [m for m in canonical if re.search(r"\b" + m + r"\b", enum_text)]
        self.assertEqual(cython_order, canonical)

    def test_frozen_latdata_mpi_wire_code_map(self):
        """MPI wire dtype bytes are a frozen mapping independent of DataType.\n
        Measured pre-decoupling on-wire bytes (the old DataType enum values):
        ComplexD=1, RealD=2, ComplexF=3, RealF=4, Long=5, Int=6, Char=13; 0 is
        the descriptor/target sentinel.  The .lat textual headers are a
        separate frozen format (Char uses the .latc header string).
        """
        mpi_source = self.read_source("lib/lat-data-mpi.cpp")
        expected = {
            "ComplexD": "1",
            "RealD": "2",
            "ComplexF": "3",
            "RealF": "4",
            "Long": "5",
            "Int": "6",
            "Char": "13",
        }
        for name, code in expected.items():
            with self.subTest(wire_dtype=name):
                self.assertRegex(
                    mpi_source,
                    r"case DataType::" + name + r":\s*return\s+" + code + r";",
                )
                self.assertRegex(
                    mpi_source,
                    r"case\s+" + code + r":\s*return\s+DataType::" + name + r";",
                )
        self.assertIn("case DataType::None:", mpi_source)
        self.assertIn("case 0:", mpi_source)
        self.assertIn("lat_data_mpi_wire_code(dtype)", mpi_source)
        self.assertIn("blob.push_back((char)lat_data_mpi_wire_code(dtype))", mpi_source)
        self.assertIn("lat_data_mpi_wire_dtype(dtype_code)", mpi_source)
        for forbidden in (
            "(std::uint8_t)dtype",
            "(DataType)dtype_code",
            "(DataType)descs",
            "(DataType)root_desc",
            "dtype_code < 1",
            "static_cast<DataType>",
        ):
            with self.subTest(forbidden=forbidden):
                self.assertNotIn(forbidden, mpi_source)
        # The .lat textual headers remain a separate frozen format.
        file_source = self.read_source("lib/lat-data-file.cpp")
        self.assertIn(r'"#!/usr/bin/env lat-io-glimpse\n"', file_source)
        self.assertIn(r'"#!/usr/bin/env lat-io-char-glimpse\n"', file_source)
        self.assertIn(r'"#!/usr/bin/env lat-io-int-glimpse\n"', file_source)
        self.assertIn(r'"#!/usr/bin/env lat-io-long-glimpse\n"', file_source)
        self.assertIn(r'"#!/usr/bin/env lat-io-real-f-glimpse\n"', file_source)

    def test_latdata_cython_cpp_contexts_have_no_element_types(self):
        # Scope: C++ element-type mentions in LatData Cython declarations.
        # The old Python shim classes are removed, so all six legacy shim
        # names are banned here too.  The DataType enum member names/uses
        # (DataType.ComplexD/RealD/...) are the dtype API and are explicitly
        # allowed; standalone element tokens, cc./cqlat_utils.-qualified
        # element tokens, and C++ element-type declarations remain banned.
        # qlat-utils field/matrix declarations elsewhere in everything.pxd
        # (e.g. ColorMatrix using ComplexD) are not LatData element types and
        # remain allowed.
        def mask_data_type_member_uses(text):
            return re.sub(
                r"\bDataType\.(?:ComplexD|RealD|ComplexF|RealF|Int|Long)\b",
                "DataType",
                text,
            )
        #
        full_tokens = (
            "LatDataT",
            "LatDataTypedView",
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
            "Int",
            "Long",
        )
        pxd = strip_cython_comments_and_strings(self.read_source("lat_data.pxd"))
        for token in full_tokens:
            with self.subTest(file="lat_data.pxd", token=token):
                self.assertNotRegex(pxd, rf"\b{re.escape(token)}\b")
        pyx = mask_data_type_member_uses(
            strip_cython_comments_and_strings(self.read_source("lat_data.pyx"))
        )
        pyx_forbidden = (
            "LatDataT",
            "LatDataTypedView",
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
            "Int",
            "Long",
        )
        for token in pyx_forbidden:
            with self.subTest(file="lat_data.pyx", token=token):
                self.assertNotRegex(pyx, rf"\b{re.escape(token)}\b")
        qualified = re.compile(
            r"\b(?:cc|cqlat_utils)\."
            r"(?:LatDataT|LatDataTypedView|LatDataComplexD|LatDataRealD|"
            r"LatDataComplexF|LatDataRealF|LatDataInt|LatDataLong|"
            r"ComplexD|RealD|ComplexF|RealF|Int|Long)\b"
        )
        self.assertNotRegex(pyx, qualified)
        text = self.read_source("everything.pxd")
        blocks = latdata_declaration_blocks(text)
        self.assertTrue(blocks)
        enum_blocks = [
            block for block in blocks if "cdef enum class DataType:" in block
        ]
        self.assertTrue(enum_blocks)
        enum_text = "\n".join(enum_blocks)
        for member in ("ComplexD", "RealD", "ComplexF", "RealF", "Long", "Int"):
            with self.subTest(file="everything.pxd DataType enum", member=member):
                self.assertIn(member, enum_text)
        # The enum members themselves are the allowed DataType vocabulary;
        # scan the remaining LatData blocks for element-type access.
        block_text = mask_data_type_member_uses(
            "\n".join(
                block for block in blocks if "cdef enum class DataType:" not in block
            )
        )
        # The consolidated type-erased qnorm returns RealD.  It is the one
        # approved element-type name in this otherwise type-erased surface.
        self.assertEqual(block_text.count("RealD qnorm(const LatData& ld)"), 1)
        block_text = block_text.replace("RealD qnorm(const LatData& ld)", "")
        for token in (
            "LatDataT",
            "LatDataTypedView",
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
        ):
            with self.subTest(file="everything.pxd LatData blocks", token=token):
                self.assertNotRegex(block_text, rf"\b{re.escape(token)}\b")
        for token in ("from_typed", "as_typed"):
            with self.subTest(file="everything.pxd LatData blocks", token=token):
                self.assertNotIn(token, block_text)
        # Non-LatData field/matrix declarations stay available to qlat Cython.
        self.assertIn("ComplexD", text)

    def test_removed_latdata_cpp_helpers_are_absent_from_bindings(self):
        # These general-API helpers were replaced by element-typed access and
        # the type-erased LatData wrapper; only the .lat codec keeps
        # its private trailing re-im translation.
        removed = (
            "lat_data_cget",
            "lat_data_cget_const",
            "lat_dim_re_im",
            "is_lat_info_complex",
            "show_real",
            "show_complex",
            "ElementKind",
            "from_logical_payload",
        )
        for rel in ("lat_data.pyx", "lat_data.pxd", "everything.pxd"):
            text = self.read_source(rel)
            for token in removed:
                with self.subTest(file=rel, token=token):
                    self.assertNotRegex(text, rf"\b{re.escape(token)}\b")

    def test_qnorm_public_and_cython_surface_is_approximate_only(self):
        header = self.read_source("include/qlat-utils/lat-data-func.h")
        self.assertNotIn("namespace latdata", header)
        self.assertIn("API RealD qnorm(const LatData& ld);", header)
        source = self.read_source("lib/lat-data-any.cpp")
        self.assertIn("RealD qnorm(const LatData& ld)", source)
        pxd = self.read_source("everything.pxd")
        self.assertIn("RealD qnorm(const LatData& ld)", pxd)
        pyx = self.read_source("lat_data.pyx")
        self.assertIn("return float(cc.qnorm(self.xx))", pyx)
        for removed in ("qnorm_double", "qnorm_int_limbs", "qnorm_int_decimal"):
            with self.subTest(token=removed):
                self.assertNotIn(removed, header)
                self.assertNotIn(removed, source)
                self.assertNotIn(removed, pxd)
                self.assertNotIn(removed, pyx)

    def test_datatype_cython_and_python_surface_declared(self):
        types_pxd = self.read_source("types.pxd")
        self.assertRegex(types_pxd, r"(?m)^cdef class DataType:")
        for decl in (
            "cdef cqlat_utils.DataType value",
            "cdef DataType from_enum(cqlat_utils.DataType value)",
            "cdef cqlat_utils.DataType to_enum(self)",
            "cdef inline cqlat_utils.DataType data_type_to_enum(DataType dt)",
            "cdef inline DataType data_type_from_enum(cqlat_utils.DataType value)",
        ):
            with self.subTest(decl=decl):
                self.assertIn(decl, types_pxd)
        types_pyx = self.read_source("types.pyx")
        for decl in (
            "cdef class DataType:",
            "def from_str(cls, value):",
            "def from_numpy(cls, value):",
            "def to_str(self):",
            "def to_numpy(self):",
            "def __reduce__(self):",
        ):
            with self.subTest(decl=decl):
                self.assertIn(decl, types_pyx)
        for old_member in (
            "Complex128",
            "Float64",
            "Complex64",
            "Float32",
            "Int32",
            "Int64",
        ):
            with self.subTest(old_member=old_member):
                self.assertNotRegex(types_pyx, rf"\b{re.escape(old_member)}\b")
                self.assertNotRegex(
                    self.read_source("include/qlat-utils/data-type.h"),
                    rf"\b{re.escape(old_member)}\b",
                )
        self.assertNotIn("_DTYPE_ALIASES", self.read_source("lat_data.pyx"))
        self.assertNotIn("_DTYPE_ALIASES", self.read_source("lat_data.pxd"))
        self.assertNotIn("_DTYPE_ALIASES", self.read_source("c.py"))
        # C++ and Cython sources use only the renamed enum members.
        for rel in ("lat_data.pyx", "everything.pxd"):
            text = self.read_source(rel)
            for old_member in (
                "Complex128",
                "Float64",
                "Complex64",
                "Float32",
                "Int32",
                "Int64",
            ):
                with self.subTest(file=rel, old_member=old_member):
                    self.assertNotRegex(text, rf"\b{re.escape(old_member)}\b")

    def test_complex_latdatat_collective_overloads_present(self):
        # Generic LatDataT<T> glb_sum/bcast must cover all six element types,
        # including the two complex ones, via the real byte reductions.
        header = self.read_source("include/qlat-utils/mpi-auto.h")
        source = self.read_source("lib/mpi-auto.cpp")
        for decl in (
            "Int glb_sum_vec(Vector<ComplexD> vec);",
            "Int glb_sum_vec(Vector<ComplexF> vec);",
            "Int glb_sum_val(ComplexD& x);",
            "Int glb_sum_val(ComplexF& x);",
            "Int bcast_vec(Vector<ComplexD> vec, const Int root);",
            "Int bcast_vec(Vector<ComplexF> vec, const Int root);",
            "Int bcast_val(std::vector<ComplexD>& data, const Int root);",
            "Int bcast_val(std::vector<ComplexF>& data, const Int root);",
        ):
            with self.subTest(decl=decl):
                self.assertIn(decl, header)
        for impl in (
            "Int glb_sum_vec(Vector<ComplexD> vec)",
            "Int glb_sum_vec(Vector<ComplexF> vec)",
            "Int glb_sum_val(ComplexD& x)",
            "Int glb_sum_val(ComplexF& x)",
            "Int bcast_vec(Vector<ComplexD> vec, const Int root)",
            "Int bcast_vec(Vector<ComplexF> vec, const Int root)",
            "Int bcast_val(std::vector<ComplexD>& data, const Int root)",
            "Int bcast_val(std::vector<ComplexF>& data, const Int root)",
        ):
            with self.subTest(impl=impl):
                self.assertIn(impl, source)
        self.assertIn("return glb_sum_real_d_vec(vec.data(), vec.data_size());", source)
        self.assertIn("return glb_sum_real_f_vec(vec.data(), vec.data_size());", source)

    def test_canonical_numpy_dtype_strings_are_numpy_interface_only(self):
        # Canonical NumPy dtype names belong to the to_numpy()/from_numpy()
        # bridge in types.pyx; runtime diagnostics, pickle encoding, scripts,
        # and C++ helpers use DataType member names instead.
        canonical = re.compile(
            r"""["'](?:complex128|float64|complex64|float32|int32|int64)["']"""
        )
        types_text = self.read_source("types.pyx")
        mapping_start = types_text.index("_DATA_TYPE_BY_NUMPY_NAME = {")
        mapping_end = (
            types_text.index("}", types_text.index("_DATA_TYPE_TO_NUMPY = {")) + 1
        )
        self.assertNotRegex(types_text[:mapping_start], canonical)
        self.assertNotRegex(types_text[mapping_end:], canonical)
        for rel in (
            "lat_data.pyx",
            "__main__.py",
            "scripts/lat_data_diff.py",
            "scripts/lat_data_glimpse.py",
            "include/qlat-utils/lat-data.h",
            "include/qlat-utils/lat-data-func.h",
            "include/qlat-utils/data-view.h",
            "lib/lat-data-internal.cpp",
            "lib/lat-data-metadata.cpp",
            "lib/lat-data-any.cpp",
            "lib/data-view.cpp",
        ):
            with self.subTest(rel=rel):
                self.assertNotRegex(self.read_source(rel), canonical)
        # The C++ dtype helper vocabulary is also member-name based and is
        # derived from the canonical macro list rather than a numeric/string
        # duplication.
        internal = self.read_source("lib/lat-data-internal.cpp")
        metadata = self.read_source("lib/lat-data-metadata.cpp")
        dtype_header = self.read_source("include/qlat-utils/data-type.h")
        self.assertIn("QLAT_DATA_TYPE_TUPLE(QLAT_DTYPE_NAME_CASE", internal)
        self.assertIn("return #NAME;", internal)
        self.assertIn("QLAT_DATA_TYPE_TUPLE(QLAT_DTYPE_FROM_NAME", metadata)
        self.assertIn("name == #NAME", metadata)
        for name in (
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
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
        ):
            with self.subTest(cpp_name=name):
                self.assertIn(f"X({name})", dtype_header)
        self.assertNotIn('name == "int64"', metadata)
        self.assertNotIn('name == "int32"', metadata)

    def test_c_exports_the_single_class(self):
        text = self.read_source("c.py")
        for name in (
            "DataType",
            "LatData",
            "DEFAULT_DTYPE",
            "SUPPORTED_DTYPES",
            "mk_lat_data",
            "load_lat_data",
        ):
            with self.subTest(name=name):
                self.assertIn(f'"{name}"', text)
        for old_name in (
            LEGACY_SHIM_CLASSES
            + LEGACY_SHIM_FACTORIES
            + LEGACY_SHIM_LOADERS
            + ("LatDataState",)
        ):
            self.assertNotIn(old_name, text)

    def test_no_old_typed_cpp_file_serialization_in_lat_data_binding(self):
        # The Cython binding exposes the LatData C++ wrapper (save/load via
        # the .lat codec), not the old typed helpers.
        for rel in ("lat_data.pyx", "everything.pxd"):
            text = self.read_source(rel)
            for token in (
                "lat_data_save_info",
                "lat_data_load_sync_node",
                "lat_data_load_but_not_sync_node",
            ):
                with self.subTest(file=rel, token=token):
                    self.assertNotIn(token, text)

    def test_elemtype_is_not_in_the_dtype_alias_table(self):
        self.assertTrue(hasattr(qu, "lat_data"))
        self.assertFalse(hasattr(qu.lat_data, "_DTYPE_ALIASES"))
        self.assertFalse(hasattr(qu, "_DTYPE_ALIASES"))
        for elem_name in ("ElemTypeRealD", "ElemTypeComplexD", "ElemTypeInt"):
            with self.subTest(name=elem_name):
                self.assertFalse(hasattr(qu, elem_name))
        # DataType member names are conversion tokens, never dtype= inputs.
        for member in ("ComplexD", "RealD", "ComplexF", "RealF", "Long", "Int"):
            with self.subTest(member=member):
                self.assertIs(
                    qu.DataType.from_str(member), getattr(qu.DataType, member)
                )
                with self.assertRaises(TypeError):
                    qu.LatData(dtype=member)

    def test_new_api_has_no_is_complex_keyword_in_source(self):
        # The removed compatibility factories used `is_complex=`; the single
        # dtype-based API has no method or factory with that keyword.
        pyx = self.read_source("lat_data.pyx")
        new_api_methods = re.findall(
            r"^    def (\w+)\((.*?)\):", pyx, re.MULTILINE | re.DOTALL
        )
        for method, params in new_api_methods:
            with self.subTest(method=method):
                self.assertNotIn("is_complex", params)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
