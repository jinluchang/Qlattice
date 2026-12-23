"""
Single-class ``LatData`` integration, MPI collectives and selected-points
adapter tests for :mod:`qlat`.\n
The suite is rank-aware: every method runs at one rank and at two ranks
(``mpiexec -n 2 ... python3 -m pytest -n 0 tests``), branching on
``q.get_num_node()`` instead of skipping.  ``setUpModule`` uses
:func:`tests.helpers.begin_mpi_once`; there is no ``tearDownModule`` (a
begin -> end -> begin cycle aborts in the C++ layer).\n
What is pinned here
-------------------
* Generic collectives ``q.bcast_lat_data`` / ``bcast_lat_data_in_place`` and
  ``q.glb_sum_lat_data`` / ``glb_sum_lat_data_in_place`` / ``q.glb_sum`` /
  ``q.glb_sum_np`` across all seven LatData base dtypes and scalar/empty/regular
  shapes: dtype/shape/metadata preservation, copy vs in-place semantics,
  non-zero root, root/receiver view guards, root validation (bool/non-int
  ``TypeError`` and out-of-range int ``ValueError`` collectively via the
  Cython preflight), exact
  int64 (not via float), default typed C++/MPI integer sums (no overflow wrap
  emulation), labels ignored for ``glb_sum`` and mismatch/name-size errors
  without hang (``RuntimeError``).
* Collective ``LatData.load`` / ``q.load_lat_data``: old ``.lat``
  fixtures, dtype conversion, target adoption/replacement, node-0 file reads,
  missing/corrupt file error propagation on all ranks, target view guard,
  dtype-request disagreement and illegal conversion.
* ``PointsSelection.to_lat_data``/``from_lat_data``, ``bcast_via_ld``
  (including a non-zero root), node-0 ``LatData`` bytes broadcast,
  ``.lati`` reads, and clean Python-level validation.
* The selected-points ``LatData`` adapter for every canonical ``DataType``:
  the explicit dtype and ``v``-component mapping (``ComplexD``/matrices ->
  ``complex128``, ``RealD`` -> ``float64``, ``Coordinate`` -> ``Int``,
  ``CoordinateD`` -> ``RealD`` with generic ``m=multiplicity, v=4`` dims,
  ``Char`` -> ``Char``; the eight new field-only types map to their base
  ``RealD``/``RealF``/``ComplexF`` payloads),
  round-trips, ``.lat`` reads, and validation categories.  All 23 field
  dtypes support the conversion; the clean ``Field``/``SelectedField``/
  ``SelectedPoints`` API is DataType-only.
* ``contract_pion_field`` / ``contract_chvp3_field`` wrap the element-typed C++
  return in a base ``LatData`` with the correct logical dtype/shape, plus the
  ``FieldSelection``/``SelProp`` integration path.\n
* The ``DataType`` re-export, member/numpy order and bridge expectations, v1
  pickle member-name states (old canonical-string v1 states are rejected), and
  static guards for DataType-only qlat source and NumPy-interface string policy.
The deprecated typed Python shim classes, factories and loaders are removed
from ``qlat_utils``; qlat uses only the single ``LatData`` dtype API and the
clean DataType-only field classes.
"""

import gc
import os
import pickle
import re
import unittest
import zlib

import numpy as np
import qlat_utils as qu

import qlat as q

from .helpers import (
    begin_mpi_once,
    collective_tmp_path,
    get_total_site,
    remove_tmp_dir,
)

### -------------------------------------------------------------------

CANONICAL_DTYPES = (
    "float64",
    "float32",
    "complex128",
    "complex64",
    "int64",
    "int32",
    "int8",
)

SHAPE_NAMES = ("scalar", "empty", "regular")

# Static guard for the Cython boundary: only the type-erased C++ ``LatData``
# handle is exposed to qlat Cython.  qlat field/matrix element types such as
# ``ComplexD`` are a different vocabulary and remain allowed.
LATDATA_ELEMENT_TYPE_RE = re.compile(
    r"\bLatData(?:TypedView|ComplexD|RealD|ComplexF|RealF|Long|Int|T)\b"
)
LATDATA_TYPED_HELPER_RE = re.compile(
    r"\blatdata_(?:as_lat_data_[A-Za-z0-9_]+"
    r"|lat_data_[A-Za-z0-9_]+_ptr"
    r"|any_from_lat_data_[A-Za-z0-9_]+)"
)
QLAT_CYTHON_SUFFIXES = (".pyx", ".pxd")

# Static guard for the C++ boundary: the six concrete LatData struct names,
# LatDataTypedView, and the old DataType enum names are removed.  C++ uses
# ``LatDataT<Element>`` and ``DataType::ComplexD/...`` directly.
LATDATA_REMOVED_CPP_RE = re.compile(
    r"\bLatData(?:ComplexD|RealD|ComplexF|RealF|Int|Long|TypedView)\b"
    r"|\b(?:IsConcreteLatData|ConcreteLatDataFromElement|AlwaysFalse)\b"
)
LATDATA_OLD_DATATYPE_RE = re.compile(
    r"\bDataType::(?:Complex128|Float64|Complex64|Float32|Int32|Int64)\b"
)
QLAT_CPP_SUFFIXES = (".h", ".hpp", ".cpp", ".cc", ".cxx")

# Static guard for the DataType-only qlat Python/Cython boundary: no quoted
# LatData dtype= spellings, no np.dtype ``.dtype.name`` lookups, and no removed
# DataType member names.
QLAT_LATDATA_DTYPE_STRING_RE = re.compile(r"\bLatData\(\s*dtype\s*=\s*[rfb]?[\"']")
QLAT_DTYPE_NAME_ATTR_RE = re.compile(r"\.dtype\.name\b")
QLAT_DATATYPE_OLD_MEMBER_RE = re.compile(
    r"\bDataType\.(?:Complex128|Float64|Complex64|Float32|Int32|Int64)\b"
)
# Canonical NumPy dtype names are allowed only at the to_numpy()/from_numpy()
# bridge and NumPy-facing test fixtures; qlat source uses DataType members.
QLAT_CANONICAL_DTYPE_STRING_RE = re.compile(
    r"""["'](?:complex128|float64|complex64|float32|int32|int64)["']"""
)
QLAT_PYTHON_SOURCE_SUFFIXES = (
    ".py",
    ".pyx",
    ".pxd",
)

#: Frozen r5 §7.1 golden bytes (int32, shape (2,), labels t0/t1, values 1,-2).
LAT_R1_BYTES = (
    b"#!/usr/bin/env lat-io-int-glimpse\n"
    b"data_size\n8\n"
    b"ndim: 1\n"
    b'"t"[2]: "t0" "t1"\n'
    b"crc32: CF8F9871\n"
    b"END_HEADER\n"
    b"\x01\x00\x00\x00\xfe\xff\xff\xff"
)

#: Frozen r5 §7.1 golden bytes (complex128 shape-() scalar zero).
LAT_D_BYTES = (
    b"#!/usr/bin/env lat-io-glimpse\n"
    b"data_size\n16\n"
    b"ndim: 1\n"
    b'"re-im"[2]: "re" "im"\n'
    b"crc32: ECBB4B55\n"
    b"END_HEADER\n" + b"\x00" * 16
)

#: Frozen r5 §7.1 golden bytes (float64 empty shape (0,)).
LAT_E_BYTES = (
    b"#!/usr/bin/env lat-io-glimpse\n"
    b"data_size\n0\n"
    b"ndim: 1\n"
    b'"t"[0]:\n'
    b"crc32: 00000000\n"
    b"END_HEADER\n"
)

#: Selected-points adapter mapping: DataType member -> (dtype, v components).
#: The dtype names are canonical NumPy fixture selectors for the NumPy bridge
#: and helpers; qlat dtype arguments are converted with ``as_datatype()``.
#: The selected-points mapping covers all 23 field DataTypes in the canonical
#: DataType order; every type uses the generic multiplicity/components layout
#: (m=mult, v=sizeof(element base scalar)) including Coordinate/CoordinateD and
#: the eight new field-only types.
SELECTED_POINTS_MAPPING = (
    ("RealD", "float64", 1),
    ("RealF", "float32", 1),
    ("ComplexD", "complex128", 1),
    ("ComplexF", "complex64", 1),
    ("Long", "int64", 1),
    ("Int", "int32", 1),
    ("Char", "int8", 1),
    ("CoordinateD", "float64", 4),
    ("Coordinate", "int32", 4),
    ("ColorMatrix", "complex128", 9),
    ("ColorMatrixF", "complex64", 9),
    ("AdjointColorMatrix", "float64", 64),
    ("AdjointColorMatrixF", "float32", 64),
    ("WilsonMatrix", "complex128", 144),
    ("WilsonMatrixF", "complex64", 144),
    ("NonRelWilsonMatrix", "complex128", 36),
    ("NonRelWilsonMatrixF", "complex64", 36),
    ("IsospinMatrix", "complex128", 4),
    ("IsospinMatrixF", "complex64", 4),
    ("SpinMatrix", "complex128", 16),
    ("SpinMatrixF", "complex64", 16),
    ("WilsonVector", "complex128", 12),
    ("WilsonVectorF", "complex64", 12),
)

#: DataType member -> LatData dtype used by SelectedPoints.to_lat_data().
SELECTED_POINTS_LATDATA_DTYPE = {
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

def selected_points_latdata_m_v(dtype_name, multiplicity, v):
    """Return the ``(m, v)`` LatData dims for a selected-points dtype."""
    return multiplicity, v

### -------------------------------------------------------------------

def setUpModule():
    begin_mpi_once()

def npdtype(dtype):
    """Return the NumPy dtype for a DataType or NumPy dtype-like value."""
    if isinstance(dtype, q.DataType):
        return dtype.to_numpy()
    return np.dtype(dtype)

def as_datatype(dtype):
    """Return a DataType from a DataType or canonical NumPy dtype-like test input."""
    if isinstance(dtype, q.DataType):
        return dtype
    return q.DataType.from_numpy(npdtype(dtype))

def dtype_label(dtype):
    """Return the DataType member name for subtest labels."""
    return as_datatype(dtype).to_str()

def is_complex_dtype(dtype):
    return npdtype(dtype).kind == "c"

def is_integer_dtype(dtype):
    return npdtype(dtype).kind in ("i", "u")

def case_shape(shape_name):
    return {
        "scalar": (),
        "empty": (0,),
        "regular": (2, 3),
    }[shape_name]

def regular_values(dtype):
    base = np.array([[0.5, -1.0, 2.5], [3.0, -4.5, 6.0]], dtype=np.float64)
    if is_complex_dtype(dtype):
        return (base + 1j * (base + 0.25)).astype(npdtype(dtype))
    if is_integer_dtype(dtype):
        return np.array([[1, -2, 3], [4, -5, 6]], dtype=npdtype(dtype))
    return base.astype(npdtype(dtype))

def scalar_value(dtype, rank=0):
    dt = npdtype(dtype)
    if is_complex_dtype(dtype):
        return dt.type(1.5 + 2.5j + (rank + 1) * (1.0 + 1.0j))
    if is_integer_dtype(dtype):
        return dt.type(7 * (rank + 1))
    return dt.type(1.5 * (rank + 1))

def make_lat(dtype, shape_name):
    """Return a deterministic LatData of ``dtype`` in ``shape_name``."""
    dt = as_datatype(dtype)
    if shape_name == "scalar":
        ld = q.LatData(dtype=dt)
        ld.from_numpy(np.asarray(scalar_value(dt, 0), dtype=npdtype(dt)))
        return ld
    if shape_name == "empty":
        return q.mk_lat_data([["t", 0]], dtype=dt)
    if shape_name == "regular":
        ld = q.mk_lat_data([["t", 2, ["t0", "t1"]], ["p", 3]], dtype=dt)
        ld.from_numpy(regular_values(dt))
        return ld
    raise AssertionError(shape_name)

def make_arbitrary_receiver(dtype, shape_name):
    """Return a pre-existing object of a different dtype/shape for bcast."""
    dt = as_datatype(dtype)
    if shape_name == "scalar":
        return q.mk_lat_data([["pre", 4, ["x"]]], dtype=q.DataType.RealD)
    if shape_name == "empty":
        return q.mk_lat_data([["pre", 2], ["q", 2]], dtype=q.DataType.Int)
    other = q.DataType.Long if dt is not q.DataType.Long else q.DataType.ComplexF
    ld = q.mk_lat_data([["u", 3]], dtype=other)
    ld.from_list([1, 2, 3])
    return ld

def local_sum_array(dtype, shape_name, rank):
    """Per-rank contribution used by the glb_sum matrix."""
    factor = rank + 1
    if shape_name == "scalar":
        return np.asarray(scalar_value(dtype, rank), dtype=npdtype(dtype))
    if shape_name == "empty":
        return np.zeros((0,), dtype=npdtype(dtype))
    base = regular_values(dtype)
    if is_complex_dtype(dtype):
        return (base * factor).astype(npdtype(dtype))
    if is_integer_dtype(dtype):
        return (base * factor).astype(npdtype(dtype))
    return (base * factor).astype(npdtype(dtype))

def expected_sum_array(dtype, shape_name, num_node):
    """Expected glb_sum result of local_sum_array over ``num_node`` ranks."""
    arrs = [local_sum_array(dtype, shape_name, rank) for rank in range(num_node)]
    shape = case_shape(shape_name)
    if shape_name == "empty":
        return np.zeros(shape, dtype=npdtype(dtype))
    if npdtype(dtype) == np.dtype("int8"):
        # Char glb_sum keeps the historical bitwise-XOR MPI reduction.
        total = np.asarray(arrs[0], dtype=np.int8).copy()
        for arr in arrs[1:]:
            total = np.bitwise_xor(total, np.asarray(arr, dtype=np.int8))
        return total.reshape(shape)
    if is_integer_dtype(dtype):
        stacked = np.stack([np.asarray(a).reshape(-1) for a in arrs])
        flat = [sum(int(x) for x in stacked[:, i]) for i in range(stacked.shape[1])]
        return np.asarray(flat, dtype=npdtype(dtype)).reshape(shape)
    total = sum(
        np.asarray(a, dtype=np.complex128 if is_complex_dtype(dtype) else np.float64)
        for a in arrs
    )
    return np.asarray(total, dtype=npdtype(dtype)).reshape(shape)

def make_points_selection(total_site=(4, 4, 4, 8), points=None):
    if points is None:
        points = [[0, 0, 0, 0], [1, 2, 0, 0], [0, 0, 0, 3]]
    return q.PointsSelection(q.Coordinate(list(total_site)), points)

def write_on_rank0(path, data):
    if q.get_id_node() == 0:
        with open(path, "wb") as fp:
            fp.write(data)
    q.get_comm().Barrier()

def lat_bytes(header_line, dim_lines, payload):
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    head = (
        header_line
        + f"data_size\n{len(payload)}\n"
        + f"ndim: {len(dim_lines)}\n"
        + "".join(dim_lines)
        + f"crc32: {crc:08X}\nEND_HEADER\n"
    )
    return head.encode("utf-8") + payload

def psel_lati_bytes(total_site, points):
    rows = [list(total_site)] + [list(p) for p in points]
    payload = np.asarray(rows, dtype="<i4").tobytes()
    dims = [
        f'"idx"[{len(points) + 1}]: "total_site"\n',
        '"mu"[4]:\n',
    ]
    return lat_bytes("#!/usr/bin/env lat-io-int-glimpse\n", dims, payload)

def selected_points_bytes(dtype, values):
    """Build selected-points ``.lat`` bytes for a real or complex group."""
    arr = np.asarray(values)
    n_points, multiplicity, v = arr.shape
    dims = [
        f'"idx"[{n_points}]:\n',
        f'"m"[{multiplicity}]:\n',
        f'"v"[{v}]:\n',
    ]
    if is_complex_dtype(dtype):
        dims.append('"re-im"[2]: "re" "im"\n')
        payload = np.asarray(arr, dtype="<c16").tobytes()
    else:
        payload = np.asarray(arr, dtype="<f8").tobytes()
    return lat_bytes("#!/usr/bin/env lat-io-glimpse\n", dims, payload)

def assert_lat_equal(test, left, right, eps=0.0):
    test.assertIsInstance(left, q.LatData)
    test.assertEqual(left.dtype, right.dtype)
    test.assertEqual(left.shape, right.shape)
    test.assertEqual(left.info(), right.info())
    left_arr = left.to_numpy()
    right_arr = right.to_numpy()
    if left_arr.size == 0:
        test.assertEqual(left_arr.shape, right_arr.shape)
        return
    if eps == 0.0:
        np.testing.assert_array_equal(left_arr, right_arr)
    else:
        np.testing.assert_allclose(left_arr, right_arr, rtol=eps, atol=eps)

def fill_selected_points(sp, dtype):
    arr = np.asarray(sp)
    base = np.arange(arr.size, dtype=np.float64).reshape(arr.shape)
    if is_complex_dtype(dtype):
        vals = (base + 1j * (base + 0.25)).astype(arr.dtype)
    else:
        vals = base.astype(arr.dtype)
    arr[...] = vals
    return arr.copy()

def set_lat_values(ld, values):
    """Write ``values`` into ``ld``'s buffer, preserving its shape/dtype."""
    arr = np.asarray(ld)
    arr[...] = np.asarray(values, dtype=arr.dtype).reshape(arr.shape)

def expected_scalar_sum(dtype, num_node):
    """Expected glb_sum of ``scalar_value(dtype, rank)`` over all ranks."""
    if npdtype(dtype) == np.dtype("int8"):
        # Char glb_sum keeps the historical bitwise-XOR MPI reduction.
        total = np.int8(scalar_value(dtype, 0))
        for rank in range(1, num_node):
            total = np.bitwise_xor(total, np.int8(scalar_value(dtype, rank)))
        return total
    if is_integer_dtype(dtype):
        return sum(int(scalar_value(dtype, r)) for r in range(num_node))
    total = sum(scalar_value(dtype, r) for r in range(num_node))
    return npdtype(dtype).type(total)

### -------------------------------------------------------------------

class TestLatDataExports(unittest.TestCase):
    """The single-class exports arrive through ``qlat``'s qlat_utils re-export."""

    def test_new_exports_are_visible(self):
        self.assertIs(q.LatData, qu.LatData)
        self.assertIs(q.DataType, qu.DataType)
        for name in (
            "DataType",
            "LatData",
            "DEFAULT_DTYPE",
            "SUPPORTED_DTYPES",
            "mk_lat_data",
            "load_lat_data",
        ):
            with self.subTest(name=name):
                self.assertTrue(hasattr(q, name))
        self.assertIs(q.DEFAULT_DTYPE, q.DataType.ComplexD)
        # LatData scalar payloads follow the canonical DataType order.
        expected_supported = (
            q.DataType.RealD,
            q.DataType.RealF,
            q.DataType.ComplexD,
            q.DataType.ComplexF,
            q.DataType.Long,
            q.DataType.Int,
            q.DataType.Char,
        )
        self.assertEqual(
            q.SUPPORTED_DTYPES,
            expected_supported,
        )
        self.assertEqual(
            tuple(dt.to_str() for dt in q.SUPPORTED_DTYPES),
            ("RealD", "RealF", "ComplexD", "ComplexF", "Long", "Int", "Char"),
        )

    def test_removed_python_shims_are_absent(self):
        removed_names = (
            "LatDataComplexD",
            "LatDataRealD",
            "LatDataComplexF",
            "LatDataRealF",
            "LatDataInt",
            "LatDataLong",
            "mk_lat_data_real_f",
            "mk_lat_data_int",
            "mk_lat_data_long",
            "load_lat_data_real_f",
            "load_lat_data_int",
            "load_lat_data_long",
        )
        for name in removed_names:
            with self.subTest(name=name):
                self.assertFalse(hasattr(q, name))
                self.assertFalse(hasattr(qu, name))

    def test_char_latc_extension_and_header(self):
        self.assertEqual(q.lat_data.LAT_DATA_EXTENSIONS["Char"], ".latc")
        self.assertEqual(q.DataType.Char.to_itemsize(), 1)
        self.assertEqual(q.DataType.Char.byte_size, 1)
        self.assertFalse(q.DataType.Char.is_complex)
        ld = q.mk_lat_data([["a", 2]], dtype=q.DataType.Char)
        ld.from_list([-1, 2])
        content = ld.save_str()
        self.assertTrue(content.startswith(b"#!/usr/bin/env lat-io-char-glimpse\n"))
        self.assertNotIn(b".latb", content)
        ld2 = q.LatData().load_str(content)
        self.assertEqual(ld2.dtype, q.DataType.Char)
        self.assertEqual(ld2.to_numpy().tolist(), [-1, 2])

    def test_extended_field_data_types_metadata(self):
        """The new field-only DataTypes expose the public metadata contract."""
        cases = (
            ("ColorMatrixF", "(3, 3)", 8, 72, "Zf", True, "complex64"),
            ("AdjointColorMatrix", "(8, 8)", 8, 512, "d", False, "float64"),
            ("AdjointColorMatrixF", "(8, 8)", 4, 256, "f", False, "float32"),
            ("WilsonMatrixF", "(12, 12)", 8, 1152, "Zf", True, "complex64"),
            ("NonRelWilsonMatrixF", "(6, 6)", 8, 288, "Zf", True, "complex64"),
            ("IsospinMatrixF", "(2, 2)", 8, 32, "Zf", True, "complex64"),
            ("SpinMatrixF", "(4, 4)", 8, 128, "Zf", True, "complex64"),
            ("WilsonVectorF", "(12,)", 8, 96, "Zf", True, "complex64"),
        )
        for (
            name,
            shape,
            itemsize,
            byte_size,
            fmt,
            is_complex,
            leaf_numpy,
        ) in cases:
            with self.subTest(name=name):
                self.assertTrue(hasattr(q.DataType, name))
                dtype = getattr(q.DataType, name)
                self.assertEqual(dtype.to_str(), name)
                self.assertEqual(str(dtype.to_shape()), shape)
                self.assertEqual(dtype.to_itemsize(), itemsize)
                self.assertEqual(dtype.byte_size, byte_size)
                self.assertEqual(dtype.to_format(), fmt)
                self.assertIs(dtype.is_complex, is_complex)
                self.assertIs(dtype.is_integer, False)
                self.assertIs(dtype.is_lat_data_scalar, False)
                self.assertIs(dtype.supports_precision_io, True)
                self.assertEqual(dtype.leaf_numpy_dtype, np.dtype(leaf_numpy))

    def test_no_old_state_api_and_old_field_selectors_are_removed(self):
        ld = q.LatData()
        for name in ("state", "is_shaped", "unshaped"):
            with self.subTest(name=name):
                self.assertFalse(hasattr(ld, name))
        # The clean field API is DataType-only: the old per-element selector
        # constants, the old base classes and the ``ctype`` attribute are
        # gone from both qlat and qlat_utils.  The old names are assembled
        # here so this removal guard does not itself spell them out.
        old_selector_prefix = "Elem" + "Type"
        for suffix in (
            "ColorMatrix",
            "WilsonMatrix",
            "NonRelWilsonMatrix",
            "IsospinMatrix",
            "SpinMatrix",
            "WilsonVector",
            "ComplexD",
            "ComplexF",
            "RealD",
            "RealF",
            "Long",
            "Int64t",
            "Int",
            "Int32t",
            "Int8t",
            "Char",
            "Coordinate",
            "CoordinateD",
        ):
            with self.subTest(name=suffix):
                old_name = old_selector_prefix + suffix
                self.assertFalse(hasattr(q, old_name))
                self.assertFalse(hasattr(qu, old_name))
        for module in (q, qu):
            with self.subTest(module=module.__name__):
                leaked = sorted(
                    name for name in dir(module) if name.startswith(old_selector_prefix)
                )
                self.assertEqual(leaked, [])
        for old_base in (
            "Field" + "Base",
            "SelectedField" + "Base",
            "SelectedPoints" + "Base",
        ):
            with self.subTest(name=old_base):
                self.assertFalse(hasattr(q, old_base))
                self.assertFalse(hasattr(qu, old_base))
        geo = q.Geometry(q.Coordinate([4, 4, 4, 4]))
        f = q.Field(q.DataType.ComplexD, geo, 1)
        self.assertIs(f.dtype, q.DataType.ComplexD)
        self.assertFalse(hasattr(f, "c" + "type"))
        self.assertIs(q.LatData(dtype=q.DataType.ComplexD).dtype, q.DataType.ComplexD)

### -------------------------------------------------------------------

class TestBcastLatData(unittest.TestCase):
    """``q.bcast_lat_data*`` at one and two ranks."""

    def test_bcast_in_place_all_dtypes_and_shapes(self):
        num_node = q.get_num_node()
        root = num_node - 1
        for dtype in CANONICAL_DTYPES:
            for shape_name in SHAPE_NAMES:
                with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                    expected = make_lat(dtype, shape_name)
                    if q.get_id_node() == root:
                        target = make_lat(dtype, shape_name)
                    else:
                        target = make_arbitrary_receiver(dtype, shape_name)
                    returned = q.bcast_lat_data_in_place(target, root)
                    self.assertIs(returned, target)
                    assert_lat_equal(self, target, expected)

    def test_bcast_copy_all_dtypes_and_shapes(self):
        num_node = q.get_num_node()
        root = num_node - 1
        for dtype in CANONICAL_DTYPES:
            for shape_name in SHAPE_NAMES:
                with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                    expected = make_lat(dtype, shape_name)
                    if q.get_id_node() == root:
                        local = make_lat(dtype, shape_name)
                    else:
                        local = make_arbitrary_receiver(dtype, shape_name)
                    before = local.copy()
                    result = q.bcast_lat_data(local, root)
                    self.assertIsInstance(result, q.LatData)
                    assert_lat_equal(self, result, expected)
                    # The caller's object is not modified by the copying form.
                    assert_lat_equal(self, local, before)

    def test_bcast_root_zero_and_nonzero_roots(self):
        num_node = q.get_num_node()
        roots = [0] if num_node == 1 else [0, num_node - 1]
        for root in roots:
            with self.subTest(root=root):
                expected = q.mk_lat_data([["t", 2, ["a", "b"]]], dtype=q.DataType.Int)
                expected.from_list([11, -22])
                if q.get_id_node() == root:
                    target = expected.copy()
                else:
                    target = q.mk_lat_data([["other", 1]], dtype=q.DataType.RealD)
                returned = q.bcast_lat_data_in_place(target, root)
                self.assertIs(returned, target)
                assert_lat_equal(self, target, expected)
                # An integer-like NumPy scalar root is accepted as 0.
                if root == 0:
                    data = make_lat("float64", "scalar")
                    returned = q.bcast_lat_data_in_place(data, np.int64(0))
                    self.assertIs(returned, data)
                    assert_lat_equal(self, data, make_lat("float64", "scalar"))

    def test_bcast_root_view_is_allowed(self):
        root = 0
        expected = make_lat("complex128", "regular")
        if q.get_id_node() == root:
            target = expected.copy()
            live = np.asarray(target)
            try:
                self.assertEqual(target.view_count, 1)
                returned = q.bcast_lat_data_in_place(target, root)
                self.assertIs(returned, target)
                assert_lat_equal(self, target, expected)
            finally:
                del live
            import gc
            #
            gc.collect()
            self.assertEqual(target.view_count, 0)
        else:
            target = make_arbitrary_receiver("complex128", "regular")
            returned = q.bcast_lat_data_in_place(target, root)
            self.assertIs(returned, target)
            assert_lat_equal(self, target, expected)

    def test_bcast_receiver_view_guard_raises_on_all_ranks(self):
        num_node = q.get_num_node()
        root = 0
        target = make_lat("int32", "regular")
        if num_node > 1:
            receiver = q.get_id_node() != root
            live = np.asarray(target) if receiver else None
            try:
                with self.assertRaises(BufferError):
                    q.bcast_lat_data_in_place(target, root)
                if receiver:
                    self.assertEqual(target.view_count, 1)
                    assert_lat_equal(self, target, make_lat("int32", "regular"))
            finally:
                if live is not None:
                    del live
                    import gc
                    #
                    gc.collect()
            self.assertEqual(target.view_count, 0)
        else:
            # Single rank: there is no receiver; a root view is allowed.
            live = np.asarray(target)
            try:
                returned = q.bcast_lat_data_in_place(target, root)
                self.assertIs(returned, target)
            finally:
                del live
            self.assertEqual(target.view_count, 0)
            assert_lat_equal(self, target, make_lat("int32", "regular"))

    def test_bcast_root_type_validation_is_collective(self):
        num_node = q.get_num_node()
        ld = make_lat("float64", "regular")
        before = ld.copy()
        bad_roots = (
            True,
            False,
            np.bool_(True),
            1.5,
            "0",
            None,
            [0],
            (0,),
            np.array(0),
            np.array([0]),
        )
        for bad in bad_roots:
            with self.subTest(bad=repr(bad)):
                with self.assertRaises(TypeError):
                    q.bcast_lat_data_in_place(ld, bad)
                with self.assertRaises(TypeError):
                    q.bcast_lat_data(ld, bad)
                assert_lat_equal(self, ld, before)
        if num_node > 1:
            # Rank-divergent root types are agreed by preflight, so a valid
            # peer does not enter the standard collective and hang.
            bad_root = "bad" if q.get_id_node() == 0 else 0
            with self.assertRaises(TypeError) as cm:
                q.bcast_lat_data_in_place(ld, bad_root)
            self.assertEqual(
                str(cm.exception), "bcast: root must be an integer; got str"
            )
            assert_lat_equal(self, ld, before)
        # The session is still healthy after collective validation failures.
        root = num_node - 1
        returned = q.bcast_lat_data_in_place(ld, root)
        self.assertIs(returned, ld)
        assert_lat_equal(self, ld, before)

    def test_bcast_out_of_range_roots_raise_collectively(self):
        num_node = q.get_num_node()
        ld = make_lat("int32", "regular")
        before = ld.copy()
        for bad in (-1, num_node, num_node + 1, 999, 2**31, 2**100, np.int64(-1)):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    q.bcast_lat_data_in_place(ld, bad)
                assert_lat_equal(self, ld, before)
        with self.assertRaises(ValueError):
            q.bcast_lat_data(ld, -1)
        # Root disagreement across ranks is a collective RuntimeError.
        if num_node > 1:
            with self.assertRaises(RuntimeError):
                q.bcast_lat_data_in_place(ld, q.get_id_node() % num_node)
            assert_lat_equal(self, ld, before)
        else:
            self.assertTrue(ld.is_match(before))

    def test_bcast_preflight_priority_over_receiver_view(self):
        num_node = q.get_num_node()
        if num_node == 1:
            target = make_lat("int32", "regular")
            before = target.copy()
            with self.assertRaises(TypeError) as cm:
                q.bcast_lat_data_in_place(target, "bad")
            self.assertEqual(
                str(cm.exception), "bcast: root must be an integer; got str"
            )
            assert_lat_equal(self, target, before)
            with self.assertRaises(ValueError) as cm:
                q.bcast_lat_data_in_place(target, 1)
            self.assertEqual(str(cm.exception), "bcast: root is outside [0, num_node).")
            assert_lat_equal(self, target, before)
            return
        rank = q.get_id_node()
        # Priority 4 invalid root type beats priority 3 receiver view.
        root_target = make_lat("int32", "regular")
        receiver_target = make_lat("int32", "regular")
        target = root_target if rank == 0 else receiver_target
        before = target.copy()
        live = np.asarray(receiver_target) if rank == 1 else None
        try:
            bad_root = "bad" if rank == 0 else 0
            with self.assertRaises(TypeError) as cm:
                q.bcast_lat_data_in_place(target, bad_root)
            self.assertEqual(
                str(cm.exception), "bcast: root must be an integer; got str"
            )
            assert_lat_equal(self, target, before)
            if rank == 1:
                self.assertEqual(receiver_target.view_count, 1)
        finally:
            if live is not None:
                del live
                gc.collect()
        # Priority 4 out-of-range root beats priority 3 receiver view.
        root_target = make_lat("int32", "regular")
        receiver_target = make_lat("int32", "regular")
        target = root_target if rank == 0 else receiver_target
        before = target.copy()
        live = np.asarray(receiver_target) if rank == 1 else None
        try:
            bad_root = num_node if rank == 0 else 0
            with self.assertRaises(ValueError) as cm:
                q.bcast_lat_data_in_place(target, bad_root)
            self.assertEqual(str(cm.exception), "bcast: root is outside [0, num_node).")
            assert_lat_equal(self, target, before)
            if rank == 1:
                self.assertEqual(receiver_target.view_count, 1)
        finally:
            if live is not None:
                del live
                gc.collect()
        self.assertEqual(receiver_target.view_count, 0)

### -------------------------------------------------------------------

class TestGlbSumLatData(unittest.TestCase):
    """``q.glb_sum_lat_data*``, ``q.glb_sum`` and ``q.glb_sum_np``."""

    def test_glb_sum_in_place_all_dtypes_and_shapes(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        for dtype in CANONICAL_DTYPES:
            for shape_name in SHAPE_NAMES:
                with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                    expected = expected_sum_array(dtype, shape_name, num_node)
                    local = make_lat(dtype, shape_name)
                    set_lat_values(local, local_sum_array(dtype, shape_name, rank))
                    returned = q.glb_sum_lat_data_in_place(local)
                    self.assertIs(returned, local)
                    self.assertEqual(local.dtype, as_datatype(dtype))
                    self.assertEqual(local.shape, case_shape(shape_name))
                    np.testing.assert_array_equal(local.to_numpy(), expected)

    def test_glb_sum_copy_all_dtypes_and_shapes(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        for dtype in CANONICAL_DTYPES:
            for shape_name in SHAPE_NAMES:
                with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                    local = make_lat(dtype, shape_name)
                    set_lat_values(local, local_sum_array(dtype, shape_name, rank))
                    before = local.copy()
                    result = q.glb_sum_lat_data(local)
                    self.assertIsInstance(result, q.LatData)
                    self.assertIsNot(result, local)
                    expected = expected_sum_array(dtype, shape_name, num_node)
                    np.testing.assert_array_equal(result.to_numpy(), expected)
                    # Source is unchanged by the copying form.
                    assert_lat_equal(self, local, before)
                    # q.glb_sum dispatches a LatData to .glb_sum().
                    dispatched = q.glb_sum(local)
                    self.assertIsInstance(dispatched, q.LatData)
                    np.testing.assert_array_equal(dispatched.to_numpy(), expected)
                    assert_lat_equal(self, local, before)

    def test_glb_sum_method_preserves_source(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype_label(dtype), shape="regular"):
                local = make_lat(dtype, "regular")
                set_lat_values(local, local_sum_array(dtype, "regular", rank))
                before = local.copy()
                result = local.glb_sum()
                self.assertIsInstance(result, q.LatData)
                self.assertIsNot(result, local)
                expected = expected_sum_array(dtype, "regular", num_node)
                np.testing.assert_array_equal(result.to_numpy(), expected)
                # The direct C++ glb_sum(const LatData&) must reduce a deep
                # working copy and leave the source payload untouched.
                assert_lat_equal(self, local, before)

    def test_glb_sum_scalar_and_empty_preserve_metadata(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        scalar = q.LatData(dtype=q.DataType.ComplexF)
        scalar.from_numpy(
            np.asarray(scalar_value("complex64", rank), dtype="complex64")
        )
        result = q.glb_sum_lat_data(scalar)
        expected = np.dtype("complex64").type(
            sum(scalar_value("complex64", r) for r in range(num_node))
        )
        self.assertTrue(result.is_scalar())
        self.assertEqual(result.info(), [])
        self.assertEqual(result.dtype, q.DataType.ComplexF)
        self.assertEqual(result.to_list(), [expected])
        empty = q.mk_lat_data([["t", 0, []]], dtype=q.DataType.RealD)
        empty_result = q.glb_sum_lat_data(empty)
        self.assertTrue(empty_result.is_empty())
        self.assertEqual(empty_result.info(), [["t", 0, []]])
        self.assertEqual(empty_result.to_list(), [])

    def test_glb_sum_ignores_labels(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        for dtype, shape_name in (
            ("complex128", "regular"),
            ("int64", "regular"),
            ("float64", "scalar"),
            ("int32", "empty"),
        ):
            with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                if shape_name == "regular":
                    info = [["t", 2, ["r0", "r1"]], ["p", 3, ["c%d" % rank]]]
                elif shape_name == "scalar":
                    info = []
                else:
                    info = [["t", 0, []]]
                local = q.mk_lat_data(info, dtype=as_datatype(dtype))
                if shape_name == "regular":
                    set_lat_values(local, local_sum_array(dtype, shape_name, rank))
                elif shape_name == "scalar":
                    local.from_numpy(
                        np.asarray(
                            local_sum_array(dtype, shape_name, rank),
                            dtype=dtype,
                        )
                    )
                expected = expected_sum_array(dtype, shape_name, num_node)
                result = q.glb_sum_lat_data(local)
                self.assertEqual(result.dim_names(), local.dim_names())
                self.assertEqual(result.dim_sizes(), local.dim_sizes())
                self.assertEqual(result.dtype, as_datatype(dtype))
                np.testing.assert_array_equal(result.to_numpy(), expected)
                # In-place keeps this rank's own labels (labels are ignored in
                # the comparison but are not an error).
                local_copy = local.copy()
                q.glb_sum_lat_data_in_place(local_copy)
                np.testing.assert_array_equal(local_copy.to_numpy(), expected)
                self.assertEqual(local_copy.dim_names(), local.dim_names())
                self.assertEqual(local_copy.dim_sizes(), local.dim_sizes())

    def test_glb_sum_int64_is_exact_not_via_float(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        base = (1 << 53) + 1
        # Values around 2^53 whose sums are not representable in float64.
        local_val = base + rank
        scalar = q.LatData(dtype=q.DataType.Long)
        scalar.from_numpy(np.asarray(local_val, dtype="int64"))
        result = q.glb_sum_lat_data(scalar)
        expected = sum(base + r for r in range(num_node))
        self.assertEqual(result.to_list(), [expected])
        self.assertGreater(abs(expected), 1 << 53)
        # The same check through the Python dispatch (np.integer -> glb_sum_long)
        # and through the array helper.
        self.assertEqual(int(q.glb_sum(np.int64(local_val))), expected)
        arr = np.asarray([local_val, base + 2 * rank], dtype=np.int64)
        arr_result = q.glb_sum_np(arr)
        self.assertEqual(arr_result.dtype, np.dtype("int64"))
        expected_arr = np.asarray(
            [
                sum(base + r for r in range(num_node)),
                sum(base + 2 * r for r in range(num_node)),
            ],
            dtype="int64",
        )
        np.testing.assert_array_equal(arr_result, expected_arr)

    def test_glb_sum_np_all_dtypes_shapes_and_layouts(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        for dtype in CANONICAL_DTYPES:
            with self.subTest(dtype=dtype_label(dtype)):
                base = np.arange(6, dtype=np.float64).reshape(2, 3)
                if is_complex_dtype(dtype):
                    base = base + 1j * (base + 0.5)
                local = (base * (rank + 1)).astype(dtype)
                before = local.copy()
                result = q.glb_sum_np(local)
                self.assertEqual(result.dtype, np.dtype(dtype))
                self.assertEqual(result.shape, local.shape)
                if np.dtype(dtype) == np.dtype("int8"):
                    # Char glb_sum keeps the historical bitwise-XOR reduction.
                    assert_expected = np.bitwise_xor.reduce(
                        np.stack(
                            [
                                (base * (rank + 1)).astype(dtype)
                                for rank in range(num_node)
                            ]
                        ),
                        axis=0,
                    )
                else:
                    assert_expected = base * ((num_node * (num_node + 1)) // 2)
                if is_integer_dtype(dtype) and np.dtype(dtype) != np.dtype("int8"):
                    flat = [int(x) for x in assert_expected.astype(np.int64).ravel()]
                    assert_expected = np.asarray(flat, dtype=dtype).reshape(2, 3)
                elif not is_integer_dtype(dtype):
                    assert_expected = assert_expected.astype(dtype)
                np.testing.assert_array_equal(result, assert_expected)
                np.testing.assert_array_equal(local, before)
                # Array dispatch through q.glb_sum has the same result.
                dispatched = q.glb_sum(local)
                np.testing.assert_array_equal(dispatched, assert_expected)
                # 0-d and empty arrays.
                scalar_arr = np.asarray(scalar_value(dtype, rank), dtype=dtype)
                scalar_result = q.glb_sum_np(scalar_arr)
                self.assertEqual(scalar_result.shape, ())
                self.assertEqual(scalar_result.dtype, np.dtype(dtype))
                scalar_expected = expected_scalar_sum(dtype, num_node)
                self.assertEqual(scalar_result.tolist(), scalar_expected)
                empty_arr = np.zeros((0,), dtype=dtype)
                empty_result = q.glb_sum_np(empty_arr)
                self.assertEqual(empty_result.shape, (0,))
                self.assertEqual(empty_result.dtype, np.dtype(dtype))
                # Non-contiguous input is accepted and summed correctly.
                noncontig = local[:, ::2]
                self.assertFalse(noncontig.flags.c_contiguous)
                noncontig_result = q.glb_sum_np(noncontig)
                self.assertEqual(noncontig_result.shape, noncontig.shape)
                self.assertEqual(noncontig_result.dtype, np.dtype(dtype))
                if np.dtype(dtype) == np.dtype("int8"):
                    # Char glb_sum keeps the historical bitwise-XOR reduction.
                    noncontig_sum = np.bitwise_xor.reduce(
                        np.stack(
                            [
                                (base[:, ::2] * (r + 1)).astype(dtype)
                                for r in range(num_node)
                            ]
                        ),
                        axis=0,
                    )
                else:
                    noncontig_sum = base[:, ::2] * ((num_node * (num_node + 1)) // 2)
                if is_integer_dtype(dtype) and np.dtype(dtype) != np.dtype("int8"):
                    flat = [int(x) for x in noncontig_sum.astype(np.int64).ravel()]
                    noncontig_sum = np.asarray(flat, dtype=dtype).reshape(
                        noncontig.shape
                    )
                elif not is_integer_dtype(dtype):
                    noncontig_sum = noncontig_sum.astype(dtype)
                np.testing.assert_array_equal(noncontig_result, noncontig_sum)

    def test_glb_sum_np_validation(self):
        for bad in ([1, 2], 1, 1.0, None, "x"):
            with self.subTest(bad=type(bad).__name__):
                with self.assertRaises(TypeError):
                    q.glb_sum_np(bad)
        for dtype in ("float16", "uint8", "bool"):
            with self.subTest(dtype=dtype):
                arr = np.zeros((2,), dtype=dtype)
                with self.assertRaises(ValueError):
                    q.glb_sum_np(arr)

    def test_glb_sum_mismatch_errors_without_hang(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        cases = [
            ("dtype", "int32", "int64", [["t", 2]], [["t", 2]]),
            ("name", "int32", "int32", [["t", 2]], [["u", 2]]),
            ("size", "int32", "int32", [["t", 2]], [["t", 3]]),
            ("ndim", "int32", "int32", [["t", 2]], [["t", 2], ["p", 2]]),
        ]
        for label, dtype0, dtype1, info0, info1 in cases:
            with self.subTest(case=label):
                if num_node > 1:
                    if rank == 0:
                        dtype, info = dtype0, info0
                    else:
                        dtype, info = dtype1, info1
                    ld = q.mk_lat_data(info, dtype=as_datatype(dtype))
                    set_lat_values(
                        ld,
                        np.arange(int(np.prod(ld.shape)), dtype=dtype).reshape(
                            ld.shape
                        ),
                    )
                    with self.assertRaises(RuntimeError):
                        q.glb_sum_lat_data_in_place(ld)
                    with self.assertRaises(RuntimeError):
                        q.glb_sum_lat_data(ld)
                else:
                    # Single rank cannot mismatch; verify the matching case
                    # still works and the collective state is healthy.
                    ld = q.mk_lat_data([["t", 2]], dtype=q.DataType.Int)
                    ld.from_list([1, 2])
                    result = q.glb_sum_lat_data(ld)
                    self.assertEqual(result.to_list(), [1, 2])

    def test_glb_sum_np_dispatch_integers(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        value = (1 << 53) + 3 + rank
        result = q.glb_sum(np.int64(value))
        expected64 = ((1 << 53) + 3) * num_node + (num_node * (num_node - 1)) // 2
        self.assertEqual(result, expected64)
        self.assertGreater(abs(expected64), 1 << 53)
        result32 = q.glb_sum(np.int32(7 + rank))
        self.assertEqual(result32, 7 * num_node + (num_node * (num_node - 1)) // 2)

### -------------------------------------------------------------------

class TestCollectiveLoad(unittest.TestCase):
    """Collective ``LatData.load`` / ``q.load_lat_data`` at 1 and 2 ranks."""

    def test_collective_load_all_dtypes_and_shapes(self):
        q.get_num_node()
        directory, _ = collective_tmp_path("load-matrix")
        self.addCleanup(remove_tmp_dir, directory)
        for dtype in CANONICAL_DTYPES:
            for shape_name in SHAPE_NAMES:
                with self.subTest(dtype=dtype_label(dtype), shape=shape_name):
                    src = make_lat(dtype, shape_name)
                    ext = ".latc" if dtype == "int8" else ".lat"
                    path = os.path.join(
                        directory, f"{dtype_label(dtype)}-{shape_name}{ext}"
                    )
                    write_on_rank0(path, src.save_str())
                    target = q.mk_lat_data([["old", 2]], dtype=q.DataType.RealD)
                    returned = target.load(path)
                    self.assertIs(returned, target)
                    assert_lat_equal(self, target, src)
                    module_ld = q.load_lat_data(path)
                    self.assertIs(type(module_ld), q.LatData)
                    assert_lat_equal(self, module_ld, src)

    def test_collective_load_old_writer_fixtures(self):
        directory, _ = collective_tmp_path("load-lat")
        self.addCleanup(remove_tmp_dir, directory)
        cases = [
            ("D.lat", LAT_D_BYTES, "complex128", (), []),
            ("E.lat", LAT_E_BYTES, "float64", (0,), [["t", 0, []]]),
            (
                "R1.lat",
                LAT_R1_BYTES,
                "int32",
                (2,),
                [["t", 2, ["t0", "t1"]]],
            ),
        ]
        for name, content, dtype, shape, info in cases:
            with self.subTest(name=name):
                path = os.path.join(directory, name)
                write_on_rank0(path, content)
                for label, action in (
                    ("load", lambda p=path: q.LatData().load(p)),
                    ("load_lat_data", lambda p=path: q.load_lat_data(p)),
                ):
                    with self.subTest(method=label):
                        ld = action()
                        self.assertEqual(ld.dtype, as_datatype(dtype))
                        self.assertEqual(ld.shape, shape)
                        self.assertEqual(ld.info(), info)
                        if name == "R1.lat":
                            self.assertEqual(ld.to_list(), [1, -2])
                        elif name == "D.lat":
                            self.assertTrue(ld.is_scalar())
                            self.assertEqual(ld.to_list(), [0j])
                        else:
                            self.assertTrue(ld.is_empty())
                            self.assertEqual(ld.to_list(), [])

    def test_collective_load_explicit_dtype_conversion(self):
        directory, _ = collective_tmp_path("load-convert")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "ints.lat")
        src = q.mk_lat_data([["t", 2, ["a", "b"]]], dtype=q.DataType.Int)
        src.from_list([5, -7])
        write_on_rank0(path, src.save_str())
        # Allowed conversion (Int -> RealD/ComplexD, same_kind).
        target = q.LatData()
        target.load(path, dtype=q.DataType.RealD)
        self.assertEqual(target.dtype, q.DataType.RealD)
        self.assertEqual(target.to_list(), [5.0, -7.0])
        self.assertEqual(target.info(), src.info())
        converted = q.load_lat_data(path, dtype=q.DataType.ComplexD)
        self.assertEqual(converted.dtype, q.DataType.ComplexD)
        self.assertEqual(converted.to_list(), [5 + 0j, -7 + 0j])
        # The source file is untouched.
        self.assertEqual(q.load_lat_data(path).dtype, q.DataType.Int)
        # Char payloads round-trip through the same collective load and can be
        # explicitly cast to wider integer LatData targets.
        char_path = os.path.join(directory, "chars.latc")
        char_src = q.mk_lat_data([["t", 2, ["a", "b"]]], dtype=q.DataType.Char)
        char_src.from_list([5, -7])
        write_on_rank0(char_path, char_src.save_str())
        char_target = q.LatData()
        char_target.load(char_path, dtype=q.DataType.Int)
        self.assertEqual(char_target.dtype, q.DataType.Int)
        self.assertEqual(char_target.to_list(), [5, -7])
        char_converted = q.load_lat_data(char_path, dtype=q.DataType.Long)
        self.assertEqual(char_converted.dtype, q.DataType.Long)
        self.assertEqual(char_converted.to_list(), [5, -7])
        self.assertEqual(q.load_lat_data(char_path).dtype, q.DataType.Char)

    def test_collective_load_illegal_conversion_and_invalid_dtype(self):
        directory, _ = collective_tmp_path("load-illegal")
        self.addCleanup(remove_tmp_dir, directory)
        complex_src = q.mk_lat_data([["t", 2]], dtype=q.DataType.ComplexD)
        complex_src.from_list([1 + 1j, 2 - 2j])
        path = os.path.join(directory, "complex.lat")
        write_on_rank0(path, complex_src.save_str())
        target = q.mk_lat_data([["keep", 2]], dtype=q.DataType.RealD)
        before = target.copy()
        with self.assertRaises(TypeError):
            target.load(path, dtype=q.DataType.RealD)
        assert_lat_equal(self, target, before)
        with self.assertRaises(TypeError):
            q.load_lat_data(path, dtype=q.DataType.Int)
        # A non-DataType dtype input is surfaced as ValueError on all ranks
        # through the Cython preflight; local load_node/load_str/mk_lat_data
        # raise TypeError.  This divergence is pinned in the qlat-utils suite
        # and again here for the collective path.
        for bad in ("complex128", "ComplexD", np.dtype("complex128"), 5):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    target.load(path, dtype=bad)
                assert_lat_equal(self, target, before)
                with self.assertRaises(ValueError):
                    q.load_lat_data(path, dtype=bad)
        with self.assertRaises(TypeError):
            q.LatData(dtype="complex128")
        with self.assertRaises(TypeError):
            q.mk_lat_data([["t", 2]], dtype=np.dtype("complex128"))

    def test_collective_load_missing_and_corrupt_file_errors(self):
        directory, _ = collective_tmp_path("load-errors")
        self.addCleanup(remove_tmp_dir, directory)
        missing = os.path.join(directory, "missing.lat")
        with self.assertRaises(FileNotFoundError):
            q.LatData().load(missing)
        with self.assertRaises(FileNotFoundError):
            q.load_lat_data(missing)
        # Corrupt file: rank 0 writes garbage, every rank gets ValueError.
        bad_path = os.path.join(directory, "corrupt.lat")
        write_on_rank0(bad_path, b"not a .lat file")
        target = q.mk_lat_data([["keep", 2]], dtype=q.DataType.RealD)
        before = target.copy()
        with self.assertRaises(ValueError):
            target.load(bad_path)
        assert_lat_equal(self, target, before)
        with self.assertRaises(ValueError):
            q.load_lat_data(bad_path)
        # Truncated payload is also rejected collectively.
        trunc_path = os.path.join(directory, "truncated.lat")
        write_on_rank0(trunc_path, LAT_R1_BYTES[:-2])
        with self.assertRaises(ValueError):
            q.LatData().load(trunc_path)
        with self.assertRaises(ValueError):
            q.load_lat_data(trunc_path)
        # A successful load afterwards shows the collective state is healthy.
        good_path = os.path.join(directory, "good.lat")
        write_on_rank0(good_path, LAT_R1_BYTES)
        good = q.LatData()
        good.load(good_path)
        self.assertEqual(good.to_list(), [1, -2])

    def test_collective_load_target_view_guard(self):
        num_node = q.get_num_node()
        directory, _ = collective_tmp_path("load-view")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "r1.lat")
        write_on_rank0(path, LAT_R1_BYTES)
        target = q.LatData(dtype=q.DataType.Int)
        target.set_info([["keep", 2]])
        before = target.copy()
        # At two ranks only rank 1 has a live view; every rank must still see
        # the collective BufferError from the Cython preflight.
        has_view = (num_node == 1) or (q.get_id_node() == num_node - 1)
        live = np.asarray(target) if has_view else None
        try:
            with self.assertRaises(BufferError):
                target.load(path)
            if has_view:
                self.assertEqual(target.view_count, 1)
            assert_lat_equal(self, target, before)
        finally:
            if live is not None:
                del live
                import gc
                #
                gc.collect()
        self.assertEqual(target.view_count, 0)
        # Once the view is gone the load succeeds.
        target.load(path)
        self.assertEqual(target.to_list(), [1, -2])
        self.assertEqual(target.info(), [["t", 2, ["t0", "t1"]]])

    def test_collective_load_dtype_request_disagreement(self):
        num_node = q.get_num_node()
        directory, _ = collective_tmp_path("load-disagree")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "ints.lat")
        src = q.mk_lat_data([["t", 2]], dtype=q.DataType.Int)
        src.from_list([3, 4])
        write_on_rank0(path, src.save_str())
        if num_node > 1:
            rank = q.get_id_node()
            target = q.LatData()
            req = q.DataType.RealD if rank == 0 else q.DataType.ComplexD
            with self.assertRaises(RuntimeError):
                target.load(path, dtype=req)
            # After the disagreement the collective state is still healthy.
            target.load(path, dtype=q.DataType.RealD)
            self.assertEqual(target.to_list(), [3.0, 4.0])
            with self.assertRaises(RuntimeError):
                q.load_lat_data(path, dtype=req)
            ok = q.load_lat_data(path, dtype=q.DataType.ComplexD)
            self.assertEqual(ok.to_list(), [3 + 0j, 4 + 0j])
        else:
            target = q.LatData()
            target.load(path, dtype=q.DataType.RealD)
            self.assertEqual(target.dtype, q.DataType.RealD)
            self.assertEqual(target.to_list(), [3.0, 4.0])
            self.assertEqual(
                q.load_lat_data(path, dtype=q.DataType.ComplexD).to_list(),
                [3 + 0j, 4 + 0j],
            )

    def test_collective_load_preflight_path_dtype_and_tie(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        directory, _ = collective_tmp_path("load-preflight")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "src.lat")
        src = q.mk_lat_data([["t", 2]], dtype=q.DataType.Int)
        src.from_list([1, 2])
        write_on_rank0(path, src.save_str())
        target = q.LatData(dtype=q.DataType.Int)
        target.set_info([["keep", 2]])
        before = target.copy()
        # Rank 0 has a bad path; the other ranks have a valid path.
        with self.assertRaises(TypeError) as cm:
            target.load(5 if rank == 0 else path)
        self.assertEqual(
            str(cm.exception),
            "load: path must be a str, bytes, or os.PathLike; got int",
        )
        assert_lat_equal(self, target, before)
        # Rank 0 has a bad dtype; the other ranks use the default dtype.
        with self.assertRaises(ValueError) as cm:
            target.load(path, dtype=5 if rank == 0 else None)
        self.assertIn("dtype must be a DataType value", str(cm.exception))
        assert_lat_equal(self, target, before)
        # Equal priority (path vs dtype): lowest rank's tag/message wins.
        if num_node > 1:
            path_arg = 5 if rank == 0 else path
            dtype_arg = 5 if rank == 1 else None
            with self.assertRaises(TypeError) as cm:
                target.load(path_arg, dtype=dtype_arg)
            self.assertEqual(
                str(cm.exception),
                "load: path must be a str, bytes, or os.PathLike; got int",
            )
        else:
            with self.assertRaises(TypeError) as cm:
                target.load(5)
            self.assertEqual(
                str(cm.exception),
                "load: path must be a str, bytes, or os.PathLike; got int",
            )
        assert_lat_equal(self, target, before)
        target.load(path)
        self.assertEqual(target.to_list(), [1, 2])
        self.assertEqual(target.info(), [["t", 2, []]])

    def test_collective_load_preflight_view_precedence(self):
        num_node = q.get_num_node()
        rank = q.get_id_node()
        directory, _ = collective_tmp_path("load-preflight-view")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "src.lat")
        missing = os.path.join(directory, "missing.lat")
        src = q.mk_lat_data([["t", 2]], dtype=q.DataType.Int)
        src.from_list([1, 2])
        write_on_rank0(path, src.save_str())
        target = q.LatData(dtype=q.DataType.Int)
        target.set_info([["keep", 2]])
        before = target.copy()
        has_view = (num_node == 1) or (rank == 1)
        live = np.asarray(target) if has_view else None
        try:
            if num_node > 1:
                # Dtype (priority 4) beats the view (priority 3).
                dtype_arg = 5 if rank == 0 else None
                with self.assertRaises(ValueError) as cm:
                    target.load(path, dtype=dtype_arg)
                self.assertIn("dtype must be a DataType value", str(cm.exception))
            else:
                with self.assertRaises(ValueError) as cm:
                    target.load(path, dtype=5)
                self.assertIn("dtype must be a DataType value", str(cm.exception))
            assert_lat_equal(self, target, before)
            if has_view:
                self.assertEqual(target.view_count, 1)
            # The view (priority 3) now preempts the standard file check.
            with self.assertRaises(BufferError) as cm:
                target.load(missing)
            self.assertEqual(
                str(cm.exception),
                "load: cannot load while a buffer view is alive",
            )
            assert_lat_equal(self, target, before)
            if has_view:
                self.assertEqual(target.view_count, 1)
        finally:
            if live is not None:
                del live
                gc.collect()
        self.assertEqual(target.view_count, 0)
        with self.assertRaises(FileNotFoundError):
            target.load(missing)
        target.load(path)
        self.assertEqual(target.to_list(), [1, 2])

    def test_collective_save_is_rank0_only(self):
        directory, _ = collective_tmp_path("save-rank0")
        self.addCleanup(remove_tmp_dir, directory)
        path = os.path.join(directory, "saved.lat")
        rank = q.get_id_node()
        local = q.mk_lat_data([["t", 2, ["a", "b"]]], dtype=q.DataType.RealD)
        local.from_list([10.0 * (rank + 1), -20.0 * (rank + 1)])
        returned = local.save(path)
        self.assertIsNone(returned)
        q.get_comm().Barrier()
        # All ranks can load the node-0 content.
        loaded = q.LatData()
        loaded.load(path)
        self.assertEqual(loaded.dtype, q.DataType.RealD)
        self.assertEqual(loaded.to_list(), [10.0, -20.0])
        self.assertEqual(loaded.info(), [["t", 2, ["a", "b"]]])

### -------------------------------------------------------------------

class TestPointsSelectionAdapter(unittest.TestCase):
    """``PointsSelection`` selected-points adapter and node-0 contracts."""

    def test_to_lat_data_layout_and_round_trip(self):
        total_site = (4, 4, 4, 8)
        points = [[0, 0, 0, 0], [1, 2, 0, 0], [0, 0, 0, 3]]
        psel = make_points_selection(total_site, points)
        ld = psel.to_lat_data()
        self.assertIs(type(ld), q.LatData)
        self.assertEqual(ld.dtype, q.DataType.Int)
        self.assertEqual(ld.shape, (4, 4))
        self.assertEqual(
            ld.info(),
            [["idx", 4, ["total_site"]], ["mu", 4, []]],
        )
        expected = np.asarray([list(total_site)] + points, dtype=np.int32)
        np.testing.assert_array_equal(ld.to_numpy(), expected)
        # The .lat bytes identify the int32 element-kind header.
        content = ld.save_str()
        self.assertTrue(content.startswith(b"#!/usr/bin/env lat-io-int-glimpse\n"))
        loaded = q.LatData().load_str(content)
        np.testing.assert_array_equal(loaded.to_numpy(), expected)
        # Round-trip back into a new PointsSelection.
        psel2 = q.PointsSelection()
        returned = psel2.from_lat_data(ld)
        self.assertIsNone(returned)
        np.testing.assert_array_equal(
            np.asarray(psel2.xg_arr, dtype=np.int32), np.asarray(points, np.int32)
        )
        self.assertEqual(psel2.total_site.to_list(), list(total_site))
        self.assertEqual(psel2.n_points, 3)
        self.assertEqual(psel2.points_dist_type, "g")
        # Round-trip through .lat bytes as well.
        psel3 = q.PointsSelection()
        psel3.from_lat_data(loaded)
        np.testing.assert_array_equal(
            np.asarray(psel3.xg_arr, dtype=np.int32), np.asarray(points, np.int32)
        )

    def test_points_selection_bcast_via_ld(self):
        num_node = q.get_num_node()
        total_site = (4, 4, 4, 8)
        points = [[0, 0, 0, 0], [1, 2, 0, 0], [0, 0, 0, 3]]
        roots = [0] if num_node == 1 else [0, num_node - 1]
        for root in roots:
            with self.subTest(root=root):
                if q.get_id_node() == root:
                    psel = make_points_selection(total_site, points)
                else:
                    psel = q.PointsSelection()
                returned = psel.bcast_via_ld(root)
                self.assertIs(returned, psel)
                if num_node == 1:
                    # No-op on one node; the object is preserved.
                    self.assertEqual(psel.n_points, 3)
                else:
                    self.assertEqual(psel.n_points, 3)
                    self.assertEqual(psel.total_site.to_list(), list(total_site))
                    np.testing.assert_array_equal(
                        np.asarray(psel.xg_arr, dtype=np.int32),
                        np.asarray(points, np.int32),
                    )

    def test_points_selection_lat_bytes_broadcast_and_validation(self):
        total_site = (4, 4, 4, 8)
        points = [[0, 0, 0, 0], [1, 2, 0, 0], [0, 0, 0, 3]]
        psel = make_points_selection(total_site, points)
        ld = psel.to_lat_data()
        # LatData.save_str() is non-collective and has bytes on every rank;
        # the PointsSelection.save_str() wrapper is the rank0-only path.
        full_content = ld.save_str()
        self.assertIsInstance(full_content, bytes)
        self.assertTrue(full_content.startswith(b"#!/usr/bin/env lat-io-int-glimpse\n"))
        content = psel.save_str()
        if q.get_id_node() == 0:
            self.assertEqual(content, full_content)
        else:
            self.assertEqual(content, b"")
        ld2 = q.LatData(dtype=q.DataType.Int)
        if q.get_id_node() == 0:
            ld2.load_str(content)
        ld2.bcast()
        psel2 = q.PointsSelection()
        psel2.from_lat_data(ld2)
        np.testing.assert_array_equal(
            np.asarray(psel2.xg_arr, dtype=np.int32),
            np.asarray(points, np.int32),
        )
        self.assertEqual(psel2.total_site.to_list(), list(total_site))
        # A log-sized .lat stream with the wrong logical shape is broadcast and
        # then fails cleanly on every rank in from_lat_data.
        wrong_shape = q.mk_lat_data([["t", 2]], dtype=q.DataType.Int)
        wrong_shape.from_list([1, -2])
        bad_content = wrong_shape.save_str()
        bad_ld = q.LatData(dtype=q.DataType.Int)
        if q.get_id_node() == 0:
            bad_ld.load_str(bad_content)
        bad_ld.bcast()
        psel3 = q.PointsSelection()
        with self.assertRaises(ValueError):
            psel3.from_lat_data(bad_ld)

    def test_points_selection_save_load_lati_and_lat_read(self):
        directory, _ = collective_tmp_path("psel-lati")
        self.addCleanup(remove_tmp_dir, directory)
        total_site = (4, 4, 4, 8)
        points = [[0, 0, 0, 0], [1, 2, 0, 0], [0, 0, 0, 3]]
        psel = make_points_selection(total_site, points)
        path = os.path.join(directory, "psel.lati")
        psel.save(path)
        q.get_comm().Barrier()
        psel2 = q.PointsSelection()
        psel2.load(path)
        np.testing.assert_array_equal(
            np.asarray(psel2.xg_arr, dtype=np.int32),
            np.asarray(points, np.int32),
        )
        self.assertEqual(psel2.total_site.to_list(), list(total_site))
        # Independent hand-built .lati bytes are readable by every rank.
        lat_path = os.path.join(directory, "hand-built.lati")
        lat_points = [[0, 0, 0, 1], [2, 0, 0, 0]]
        write_on_rank0(
            lat_path,
            psel_lati_bytes(total_site, lat_points),
        )
        psel3 = q.PointsSelection()
        psel3.load(lat_path)
        np.testing.assert_array_equal(
            np.asarray(psel3.xg_arr, dtype=np.int32),
            np.asarray(lat_points, np.int32),
        )
        self.assertEqual(psel3.total_site.to_list(), list(total_site))
        # A malformed .lati dtype/shape is rejected cleanly (the C++
        # selected-points loader currently surfaces RuntimeError; ValueError is
        # equally acceptable if it is later converted to Python validation).
        # This is only exercised at one rank: the current C++ node-0
        # load_points_selection_info path parses before its bcast and has no
        # collective error status, so a node-0 parse failure at >1 rank would
        # leave the other ranks waiting in bcast.  The from_lat_data Python
        # validation (which happens after the broadcast) is covered at every
        # rank in test_points_selection_from_lat_data_validation.
        bad_path = os.path.join(directory, "bad-dtype.lati")
        bad_bytes = selected_points_bytes(
            "float64", np.zeros((2, 1, 1), dtype=np.float64)
        )
        write_on_rank0(bad_path, bad_bytes)
        if q.get_num_node() == 1:
            with self.assertRaises((ValueError, RuntimeError)):
                q.PointsSelection().load(bad_path)
        else:
            self.assertIsInstance(bad_bytes, bytes)

    def test_points_selection_from_lat_data_validation(self):
        total_site = (4, 4, 4, 8)
        psel = make_points_selection(total_site, [[0, 0, 0, 0]])
        snapshot = np.asarray(psel.xg_arr, dtype=np.int32).copy()
        bad_inputs = [
            (None, TypeError),
            (3, TypeError),
            ([["idx", 2]], TypeError),
            (np.zeros((2, 2), dtype=np.int32), TypeError),
        ]
        for bad, exc in bad_inputs:
            with self.subTest(bad=type(bad).__name__):
                with self.assertRaises(exc):
                    psel.from_lat_data(bad)
        wrong_dtype = [
            q.mk_lat_data(
                [["idx", 2, ["total_site"]], ["mu", 4]], dtype=q.DataType.RealD
            ),
            q.mk_lat_data(
                [["idx", 2, ["total_site"]], ["mu", 4]], dtype=q.DataType.Long
            ),
            q.mk_lat_data(
                [["idx", 2, ["total_site"]], ["mu", 4]], dtype=q.DataType.ComplexD
            ),
        ]
        for ld in wrong_dtype:
            with self.subTest(dtype=ld.dtype.to_str()):
                with self.assertRaises(ValueError):
                    psel.from_lat_data(ld)
        malformed = [
            q.mk_lat_data([["idx", 2, ["total_site"]]], dtype=q.DataType.Int),
            q.mk_lat_data([["x", 2, ["total_site"]], ["mu", 4]], dtype=q.DataType.Int),
            q.mk_lat_data([["idx", 2, ["total_site"]], ["x", 4]], dtype=q.DataType.Int),
            q.mk_lat_data([["idx", 0], ["mu", 4]], dtype=q.DataType.Int),
            q.mk_lat_data([["idx", 2], ["mu", 3]], dtype=q.DataType.Int),
            q.mk_lat_data([["idx", 2], ["mu", 4]], dtype=q.DataType.Int),
            q.mk_lat_data([["idx", 2, ["wrong"]], ["mu", 4]], dtype=q.DataType.Int),
            q.mk_lat_data(
                [["idx", 2, ["total_site"]], ["mu", 4], ["v", 2]],
                dtype=q.DataType.Int,
            ),
        ]
        for ld in malformed:
            with self.subTest(info=ld.info()):
                with self.assertRaises(ValueError):
                    psel.from_lat_data(ld)
        # Validation happens before any C++ helper call: the target is intact.
        np.testing.assert_array_equal(np.asarray(psel.xg_arr, dtype=np.int32), snapshot)

### -------------------------------------------------------------------

class TestSelectedPointsAdapter(unittest.TestCase):
    """Selected-points <-> LatData adapter for every canonical DataType."""

    def psel(self):
        return make_points_selection(
            (4, 4, 4, 8),
            [[0, 0, 0, 0], [1, 2, 0, 3]],
        )

    def test_pselprop_default_multiplicity_advanced_setitem(self):
        psel = self.psel()
        sp_fu1 = q.SelectedPoints(q.DataType.ComplexD, psel, 12)
        values = np.arange(np.asarray(sp_fu1).size, dtype=np.float64).reshape(
            np.asarray(sp_fu1).shape
        )
        np.asarray(sp_fu1)[:] = values
        sp_prop_src = q.PselProp(psel)
        self.assertIsInstance(sp_prop_src, q.PselProp)
        self.assertEqual(sp_prop_src.multiplicity, 1)
        self.assertEqual(np.asarray(sp_prop_src).shape, (psel.n_points, 1, 12, 12))
        sp_prop_src.set_zero()
        idx = np.arange(12)
        sp_prop_src[:, :, idx, idx] = sp_fu1[:, None, idx]
        target = np.asarray(sp_prop_src)
        for k in range(12):
            np.testing.assert_array_equal(target[:, 0, k, k], values[:, k])
        off_diagonal = ~np.eye(12, dtype=bool)
        self.assertTrue(np.all(target[:, 0][:, off_diagonal] == 0))

    def test_explicit_dtype_mapping_all_groups(self):
        psel = self.psel()
        multiplicity = 2
        for name, dtype_name, v in SELECTED_POINTS_MAPPING:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                sp = q.SelectedPoints(dtype, psel, multiplicity)
                self.assertIs(sp.dtype, dtype)
                data = fill_selected_points(sp, dtype_name)
                ld = sp.to_lat_data()
                self.assertIs(type(ld), q.LatData)
                expected_dtype = getattr(
                    q.DataType, SELECTED_POINTS_LATDATA_DTYPE[name]
                )
                self.assertEqual(ld.dtype, expected_dtype)
                m_dim, v_dim = selected_points_latdata_m_v(name, multiplicity, v)
                self.assertEqual(ld.shape, (2, m_dim, v_dim))
                self.assertEqual(
                    ld.info(),
                    [
                        ["idx", 2, []],
                        ["m", m_dim, []],
                        ["v", v_dim, []],
                    ],
                )
                self.assertEqual(ld.is_complex(), is_complex_dtype(dtype_name))
                expected = np.asarray(data).reshape(2, m_dim, v_dim)
                if is_complex_dtype(dtype_name) or is_integer_dtype(dtype_name):
                    np.testing.assert_array_equal(
                        ld.to_numpy(), expected.astype(dtype_name)
                    )
                else:
                    np.testing.assert_allclose(
                        ld.to_numpy(), expected.astype(dtype_name), rtol=1e-6
                    )
                # Round-trip through from_lat_data.
                sp2 = q.SelectedPoints(dtype, psel, multiplicity)
                returned = sp2.from_lat_data(ld)
                self.assertIsNone(returned)
                target = np.asarray(sp2)
                if is_complex_dtype(dtype_name) or is_integer_dtype(dtype_name):
                    np.testing.assert_array_equal(target, data)
                else:
                    np.testing.assert_allclose(target, data, rtol=1e-6, atol=1e-6)

    def test_all_canonical_dtypes_have_conversion_methods(self):
        psel = self.psel()
        for name, dtype_name, _v in SELECTED_POINTS_MAPPING:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                sp = q.SelectedPoints(dtype, psel, 2)
                self.assertIs(sp.dtype, dtype)
                self.assertTrue(callable(getattr(sp, "to_lat_data", None)))
                self.assertTrue(callable(getattr(sp, "from_lat_data", None)))
                data = fill_selected_points(sp, dtype_name)
                ld = sp.to_lat_data()
                sp2 = q.SelectedPoints(dtype, psel, 2)
                self.assertIsNone(sp2.from_lat_data(ld))
                np.testing.assert_array_equal(np.asarray(sp2), data)

    def test_from_lat_data_validation_categories_per_group(self):
        psel = self.psel()
        multiplicity = 2
        for name, dtype_name, v in SELECTED_POINTS_MAPPING:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                sp = q.SelectedPoints(dtype, psel, multiplicity)
                zeros = np.asarray(sp).copy()
                expected_dtype = getattr(
                    q.DataType, SELECTED_POINTS_LATDATA_DTYPE[name]
                )
                m_dim, v_dim = selected_points_latdata_m_v(name, multiplicity, v)
                # Non-LatData input -> TypeError.
                for bad in (None, 3, "x", np.zeros((2, 2, v))):
                    with self.assertRaises(TypeError):
                        sp.from_lat_data(bad)
                # Wrong dtype -> ValueError.
                wrong_dtype = (
                    q.DataType.RealD
                    if expected_dtype is not q.DataType.RealD
                    else q.DataType.Int
                )
                ld_wrong_dtype = q.mk_lat_data(
                    [["idx", 2], ["m", m_dim], ["v", v_dim]],
                    dtype=wrong_dtype,
                )
                with self.assertRaises(ValueError):
                    sp.from_lat_data(ld_wrong_dtype)
                # Wrong logical shape / names / v size -> ValueError.
                bad_lds = [
                    q.mk_lat_data(
                        [["idx", 2], ["m", m_dim], ["v", v_dim + 1]],
                        dtype=expected_dtype,
                    ),
                    q.mk_lat_data(
                        [["idx", 2], ["m", m_dim]],
                        dtype=expected_dtype,
                    ),
                    q.mk_lat_data(
                        [["x", 2], ["m", m_dim], ["v", v_dim]],
                        dtype=expected_dtype,
                    ),
                    q.mk_lat_data(
                        [["idx", 2], ["m", m_dim], ["x", v_dim]],
                        dtype=expected_dtype,
                    ),
                ]
                for ld in bad_lds:
                    with self.subTest(info=ld.info()):
                        with self.assertRaises(ValueError):
                            sp.from_lat_data(ld)
                # Validation happens before the C++ call: the data is intact.
                np.testing.assert_array_equal(np.asarray(sp), zeros)

    def test_selected_points_lat_read(self):
        psel = self.psel()
        multiplicity = 2
        # RealD (float64) ``.lat`` bytes, shape (idx=2, m=2, v=1).
        real_values = np.asarray([[[1.5], [-2.5]], [[3.0], [4.5]]], dtype=np.float64)
        real_bytes = selected_points_bytes("float64", real_values)
        real_ld = q.LatData().load_str(real_bytes)
        self.assertEqual(real_ld.dtype, q.DataType.RealD)
        self.assertEqual(real_ld.shape, (2, multiplicity, 1))
        self.assertEqual(
            real_ld.info(),
            [["idx", 2, []], ["m", multiplicity, []], ["v", 1, []]],
        )
        sp_real = q.SelectedPoints(q.DataType.RealD, psel, multiplicity)
        sp_real.from_lat_data(real_ld)
        np.testing.assert_array_equal(np.asarray(sp_real).reshape(2, 2, 1), real_values)
        # ComplexD (complex128) ``.lat`` bytes with hidden re-im dim.
        complex_values = np.asarray(
            [[[1.5 + 2.0j], [-3.5 + 4.0j]], [[0.5 - 1.0j], [2.0 + 0.0j]]],
            dtype=np.complex128,
        )
        complex_bytes = selected_points_bytes("complex128", complex_values)
        complex_ld = q.LatData().load_str(complex_bytes)
        self.assertEqual(complex_ld.dtype, q.DataType.ComplexD)
        self.assertEqual(complex_ld.shape, (2, multiplicity, 1))
        self.assertEqual(
            complex_ld.info(),
            [["idx", 2, []], ["m", multiplicity, []], ["v", 1, []]],
        )
        sp_complex = q.SelectedPoints(q.DataType.ComplexD, psel, multiplicity)
        sp_complex.from_lat_data(complex_ld)
        np.testing.assert_array_equal(
            np.asarray(sp_complex).reshape(2, 2, 1), complex_values
        )

    def test_selected_points_to_bytes_from_bytes_round_trip(self):
        psel = self.psel()
        representative = [
            ("RealD", "float64"),
            ("RealF", "float32"),
            ("ComplexD", "complex128"),
            ("ComplexF", "complex64"),
            ("Long", "int64"),
            ("Int", "int32"),
            ("Char", "int8"),
            ("CoordinateD", "float64"),
            ("Coordinate", "int32"),
            ("ColorMatrix", "complex128"),
        ]
        for name, dtype_name in representative:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                sp = q.SelectedPoints(dtype, psel, 2)
                data = fill_selected_points(sp, dtype_name)
                content = sp.to_bytes()
                sp2 = q.SelectedPoints(dtype, psel, 2)
                sp2.from_bytes(content if q.get_id_node() == 0 else b"")
                if is_complex_dtype(dtype_name) or is_integer_dtype(dtype_name):
                    np.testing.assert_array_equal(np.asarray(sp2), data)
                else:
                    np.testing.assert_allclose(
                        np.asarray(sp2), data, rtol=1e-6, atol=1e-6
                    )

    def test_selected_points_load_bcast_preserves_payload(self):
        # Collective load replaces the payload of a pre-existing SelectedPoints
        # while preserving its PointsSelection/dist type; this is the sparse
        # selected-points path used by multi-rank consumers.
        total_site = get_total_site()
        psel = q.PointsSelection(
            q.Coordinate(list(total_site)),
            [
                [0, 0, 0, 0],
                [1 % total_site[0], 2 % total_site[1], 0, 0],
                [0, 0, 0, (total_site[3] - 1) % total_site[3]],
            ],
        )
        directory, _ = collective_tmp_path("sp-load-shared")
        self.addCleanup(remove_tmp_dir, directory)
        for name, dtype, dtype_name in (
            ("RealD", q.DataType.RealD, "float64"),
            ("ComplexD", q.DataType.ComplexD, "complex128"),
        ):
            for multiplicity in (1, 2):
                with self.subTest(name=name, multiplicity=multiplicity):
                    sp = q.SelectedPoints(dtype, psel, multiplicity)
                    expected = np.asarray(sp).copy()
                    if name == "ComplexD":
                        expected[...] = (
                            np.arange(expected.size, dtype=np.float64).reshape(
                                expected.shape
                            )
                            + 1j
                        )
                    else:
                        expected[...] = np.arange(
                            expected.size, dtype=np.float64
                        ).reshape(expected.shape)
                    np.asarray(sp)[...] = expected
                    path = os.path.join(directory, f"sp-{name}-{multiplicity}.lati")
                    sp.save(path)
                    q.get_comm().Barrier()
                    # Pre-fill the receiver so the collective load must replace
                    # an existing payload instead of initializing empty storage.
                    loaded = q.SelectedPoints(dtype, psel, multiplicity)
                    np.asarray(loaded)[...] = -0.5
                    loaded.load(path)
                    np.testing.assert_allclose(
                        np.asarray(loaded), expected, rtol=1e-12, atol=1e-12
                    )
                    self.assertEqual(
                        loaded.points_dist_type,
                        "g",
                    )
                    self.assertEqual(loaded.psel.xg_arr.shape, psel.xg_arr.shape)

    def test_field_selection_integration(self):
        total_site = get_total_site()
        geo = q.Geometry(q.Coordinate(list(total_site)))
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(fsel)
        self.assertEqual(psel.total_site.to_list(), list(total_site))
        self.assertEqual(psel.n_points, geo.local_volume)
        ld = psel.to_lat_data()
        self.assertEqual(ld.dtype, q.DataType.Int)
        self.assertEqual(ld.info()[0], ["idx", psel.n_points + 1, ["total_site"]])
        psel2 = q.PointsSelection()
        psel2.from_lat_data(ld)
        np.testing.assert_array_equal(
            np.asarray(psel2.xg_arr, dtype=np.int32),
            np.asarray(psel.xg_arr, dtype=np.int32),
        )
        self.assertEqual(psel2.total_site.to_list(), list(total_site))

    def test_contract_field_wrappers_return_base_latdata(self):
        total_site = get_total_site()
        lt = int(total_site[3])
        tslice = 1 % lt
        geo = q.Geometry(q.Coordinate(list(total_site)))
        fsel = q.FieldSelection(geo, 0)
        sprop = q.SelProp(fsel)
        sprop.set_zero()
        # SelProp path of contract_pion_field.
        ld_pion = q.contract_pion_field(sprop, tslice)
        self.assertIs(type(ld_pion), q.LatData)
        self.assertEqual(ld_pion.dtype, q.DataType.ComplexD)
        self.assertTrue(ld_pion.is_complex())
        self.assertEqual(ld_pion.shape, (lt,))
        self.assertEqual(ld_pion.info(), [["tsep", lt, []]])
        np.testing.assert_array_equal(
            ld_pion.to_numpy(), np.zeros((lt,), dtype=np.complex128)
        )
        # Dense Prop path.
        prop = q.Prop(geo)
        prop.set_zero()
        ld_pion_dense = q.contract_pion_field(prop, tslice)
        self.assertIs(type(ld_pion_dense), q.LatData)
        self.assertEqual(ld_pion_dense.dtype, q.DataType.ComplexD)
        self.assertEqual(ld_pion_dense.shape, (lt,))
        self.assertEqual(ld_pion_dense.info(), [["tsep", lt, []]])
        np.testing.assert_array_equal(
            ld_pion_dense.to_numpy(), np.zeros((lt,), dtype=np.complex128)
        )
        # contract_chvp3_field: logical shape (tsep, mu=3), complex128.
        ld_hvp = q.contract_chvp3_field(sprop, sprop, tslice)
        self.assertIs(type(ld_hvp), q.LatData)
        self.assertEqual(ld_hvp.dtype, q.DataType.ComplexD)
        self.assertTrue(ld_hvp.is_complex())
        self.assertEqual(ld_hvp.shape, (lt, 3))
        self.assertEqual(ld_hvp.info(), [["tsep", lt, []], ["mu", 3, []]])
        np.testing.assert_array_equal(
            ld_hvp.to_numpy(), np.zeros((lt, 3), dtype=np.complex128)
        )

### -------------------------------------------------------------------

class TestDataTypeApi(unittest.TestCase):
    """qlat re-exports DataType and ``dtype=`` accepts DataType only."""

    MEMBER_NUMPY = (
        ("RealD", "float64"),
        ("RealF", "float32"),
        ("ComplexD", "complex128"),
        ("ComplexF", "complex64"),
        ("Long", "int64"),
        ("Int", "int32"),
        ("Char", "int8"),
    )

    def test_reexport_constants_and_conversion_helpers(self):
        self.assertIs(q.DataType, qu.DataType)
        self.assertIs(q.c.DataType, q.DataType)
        self.assertIs(q.DEFAULT_DTYPE, q.DataType.ComplexD)
        self.assertEqual(
            q.SUPPORTED_DTYPES,
            tuple(getattr(q.DataType, name) for name, _ in self.MEMBER_NUMPY),
        )
        self.assertEqual(
            tuple(dt.to_str() for dt in q.SUPPORTED_DTYPES),
            tuple(name for name, _ in self.MEMBER_NUMPY),
        )
        for old_name in (
            "Complex128",
            "Float64",
            "Complex64",
            "Float32",
            "Int32",
            "Int64",
        ):
            with self.subTest(old_name=old_name):
                self.assertFalse(hasattr(q.DataType, old_name))
        for name, numpy_name in self.MEMBER_NUMPY:
            dt = getattr(q.DataType, name)
            with self.subTest(name=name):
                self.assertIsInstance(dt, q.DataType)
                self.assertIs(dt, q.DataType.from_str(name))
                self.assertIs(dt, q.DataType.from_numpy(np.dtype(numpy_name)))
                self.assertEqual(dt.to_str(), name)
                self.assertEqual(str(dt), name)
                self.assertEqual(repr(dt), "DataType." + name)
                self.assertEqual(dt.to_numpy(), np.dtype(numpy_name))
        for bad in ("complex128", "Complex128", "f4", "RealD "):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                q.DataType.from_str(bad)

    def test_latdata_dtype_is_datatype_and_to_numpy_stays_numpy(self):
        for dtype in CANONICAL_DTYPES:
            dt = as_datatype(dtype)
            ld = q.LatData(dtype=dt)
            with self.subTest(dtype=dtype_label(dtype)):
                self.assertIs(ld.dtype, dt)
                self.assertIsInstance(ld.to_numpy().dtype, np.dtype)
                self.assertEqual(ld.to_numpy().dtype, dt.to_numpy())
                self.assertIsInstance(np.asarray(ld).dtype, np.dtype)
                self.assertEqual(np.asarray(ld).dtype, dt.to_numpy())
                self.assertIn("DataType." + dt.to_str(), repr(ld))

    def test_dtype_argument_accepts_datatype_only(self):
        bad_values = (
            "complex128",
            "int32",
            "ComplexD",
            "RealD",
            "Int",
            "Long",
            np.dtype("complex128"),
            np.complex128,
            5,
            True,
        )
        for bad in bad_values:
            with self.subTest(bad=bad):
                with self.assertRaises(TypeError):
                    q.LatData(dtype=bad)
                with self.assertRaises(TypeError):
                    q.mk_lat_data([["t", 1]], dtype=bad)
        ld = q.LatData(dtype=q.DataType.Int)
        arr = np.array([1, 2], dtype=np.int32)
        with self.assertRaises(TypeError):
            ld.from_numpy(arr, dtype="int32")
        with self.assertRaises(TypeError):
            ld.from_list([1, 2], dtype="int32")
        with self.assertRaises(TypeError):
            ld.set_dim_sizes([2], dtype="int32")
        with self.assertRaises(TypeError):
            ld.astype("int64")
        with self.assertRaises(TypeError):
            ld.astype(None)
        converted = ld.astype(q.DataType.Long)
        self.assertIs(converted.dtype, q.DataType.Long)
        self.assertIs(ld.dtype, q.DataType.Int)
        self.assertIs(q.LatData(dtype=None).dtype, q.DEFAULT_DTYPE)

    def test_latdata_pickle_uses_member_names_and_rejects_old_canonical_states(self):
        for name, numpy_name in self.MEMBER_NUMPY:
            with self.subTest(dtype=name):
                dt = getattr(q.DataType, name)
                ld = q.mk_lat_data([["t", 2, ["a", "b"]]], dtype=dt)
                ld.from_list([1, 2])
                state = ld.__getstate__()
                self.assertEqual(state[0], "v1")
                self.assertEqual(state[1], name)
                self.assertNotEqual(state[1], numpy_name)
                self.assertEqual(state[2], ld.info())
                self.assertIs(type(state[3]), np.ndarray)
                loaded = pickle.loads(pickle.dumps(ld))
                self.assertIs(type(loaded), q.LatData)
                self.assertIs(loaded.dtype, dt)
                self.assertEqual(loaded.info(), ld.info())
                self.assertEqual(loaded.to_list(), ld.to_list())
        base_state = q.LatData(dtype=q.DataType.ComplexD).__getstate__()
        old_state = (base_state[0], "complex128", base_state[2], base_state[3])
        #
        class _OldCanonicalLatDataState:
            def __reduce__(self):
                return (q.LatData, (), old_state)
        #
        with self.assertRaisesRegex(ValueError, "invalid pickle dtype"):
            pickle.loads(pickle.dumps(_OldCanonicalLatDataState()))
        target = q.LatData(dtype=q.DataType.Int)
        for old_dtype in (
            "complex128",
            "float64",
            "complex64",
            "float32",
            "int64",
            "int32",
        ):
            with self.subTest(old_dtype=old_dtype):
                old_state = (base_state[0], old_dtype, base_state[2], base_state[3])
                before = target.copy()
                with self.assertRaisesRegex(ValueError, "invalid pickle dtype"):
                    target.__setstate__(old_state)
                assert_lat_equal(self, target, before)

### -------------------------------------------------------------------

def _qlat_cython_source_files():
    package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cython_dir = os.path.join(package_root, "qlat")
    paths = []
    for root, dirs, files in os.walk(cython_dir):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for name in sorted(files):
            if name.endswith(QLAT_CYTHON_SUFFIXES):
                paths.append(os.path.join(root, name))
    return sorted(paths)

def _qlat_python_source_files():
    package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    source_dir = os.path.join(package_root, "qlat")
    paths = []
    for root, dirs, files in os.walk(source_dir):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for name in sorted(files):
            if name.endswith(QLAT_PYTHON_SOURCE_SUFFIXES):
                paths.append(os.path.join(root, name))
    return sorted(paths)

class TestDataTypeSourceCleanup(unittest.TestCase):
    """Static guard for the DataType-only qlat Python/Cython callers."""

    def test_no_quoted_latdata_dtype_strings_or_dtype_name_lookups(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        paths = _qlat_python_source_files()
        self.assertIn(os.path.join(package_root, "qlat", "mpi_utils.py"), paths)
        hits = []
        for path in paths:
            rel = os.path.relpath(path, package_root)
            with open(path, encoding="utf-8") as fp:
                for lineno, line in enumerate(fp, 1):
                    for pattern in (
                        QLAT_LATDATA_DTYPE_STRING_RE,
                        QLAT_DTYPE_NAME_ATTR_RE,
                        QLAT_DATATYPE_OLD_MEMBER_RE,
                    ):
                        for match in pattern.finditer(line):
                            hits.append(
                                f"{rel}:{lineno}: {match.group(0)}: {line.strip()}"
                            )
        self.assertEqual(
            hits,
            [],
            "qlat Python/Cython must pass DataType values (not quoted dtype "
            "strings or np.dtype .dtype.name lookups):\n" + "\n".join(hits),
        )

    def test_qlat_internal_dtype_callers_use_datatype(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        checks = (
            ("qlat/mpi_utils.py", r"DataType\.from_numpy\(x\.dtype\)"),
            ("qlat/field_selection.py", r"LatData\(dtype=DataType\.Int\)"),
        )
        for rel, pattern in checks:
            with self.subTest(rel=rel, pattern=pattern):
                path = os.path.join(package_root, rel)
                with open(path, encoding="utf-8") as fp:
                    text = fp.read()
                self.assertRegex(text, pattern)

    def test_no_canonical_numpy_dtype_strings_in_qlat_sources(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        paths = _qlat_python_source_files() + _qlat_cpp_source_files()
        hits = []
        for path in paths:
            rel = os.path.relpath(path, package_root)
            with open(path, encoding="utf-8") as fp:
                for lineno, line in enumerate(fp, 1):
                    for match in QLAT_CANONICAL_DTYPE_STRING_RE.finditer(line):
                        hits.append(f"{rel}:{lineno}: {match.group(0)}: {line.strip()}")
        self.assertEqual(
            hits,
            [],
            "canonical NumPy dtype strings belong to the to_numpy()/from_numpy() "
            "bridge and NumPy-facing fixtures; qlat source uses DataType member "
            "names or DataType.from_numpy/to_numpy:\n" + "\n".join(hits),
        )

def _qlat_utils_include_dir():
    package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    repo_root = os.path.dirname(package_root)
    candidates = (
        os.path.join(repo_root, "qlat-utils", "qlat_utils", "include"),
        os.path.join(os.path.dirname(qu.__file__), "include"),
    )
    for candidate in candidates:
        if os.path.isfile(os.path.join(candidate, "qlat-utils", "data-type.h")):
            return candidate
    raise AssertionError(
        "cannot locate installed qlat-utils headers; checked " + ", ".join(candidates)
    )

class TestCoordinateContainers(unittest.TestCase):
    """Coordinate/CoordinateD are valid Field/SelectedField/SelectedPoints."""

    MEMBER_INFO = (
        ("Coordinate", "int32", "i", 4),
        ("CoordinateD", "float64", "d", 8),
    )

    def test_datatype_metadata_and_type_classes(self):
        from qlat.field import Field, SelectedField, SelectedPoints
        from qlat.field_selection import FieldSelection, PointsSelection
        #
        self.assertIs(q.Field, Field)
        self.assertIs(q.SelectedField, SelectedField)
        self.assertIs(q.SelectedPoints, SelectedPoints)
        self.assertIs(q.FieldSelection, FieldSelection)
        self.assertIs(q.PointsSelection, PointsSelection)
        self.assertEqual(Field.__module__, "qlat.field")
        self.assertEqual(FieldSelection.__module__, "qlat.field_selection")
        for name, numpy_name, fmt, itemsize in self.MEMBER_INFO:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                self.assertEqual(dtype.to_format(), fmt)
                self.assertEqual(dtype.to_itemsize(), itemsize)
                self.assertEqual(dtype.to_shape(), (4,))
                self.assertEqual(dtype.element_shape, (4,))
                self.assertEqual(dtype.byte_size, 4 * itemsize)
                self.assertEqual(np.dtype(dtype.to_numpy()), np.dtype(numpy_name))
                self.assertEqual(dtype.to_str(), name)
                self.assertFalse(dtype.is_complex)
                # Per-element concrete classes are gone; only the generic
                # clean classes remain.
                self.assertFalse(hasattr(q, "Field" + name))
                self.assertFalse(hasattr(q, "SelectedField" + name))
                self.assertFalse(hasattr(q, "SelectedPoints" + name))
                old_selector = "Elem" + "Type" + name
                self.assertFalse(hasattr(q, old_selector))
                self.assertFalse(hasattr(qu, old_selector))

    def test_datatype_only_dtype_forms_and_removed_factory_names(self):
        total_site = get_total_site()
        geo = q.Geometry(q.Coordinate(list(total_site)))
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(fsel)
        dt = q.DataType.RealD
        for f in (
            q.Field(dt, geo, 1),
            q.Field(dtype=dt, geo=geo, multiplicity=1),
        ):
            self.assertIs(type(f), q.Field)
            self.assertIs(f.dtype, dt)
        for sf in (
            q.SelectedField(dt, fsel, 1),
            q.SelectedField(dtype=dt, fsel=fsel, multiplicity=1),
        ):
            self.assertIs(type(sf), q.SelectedField)
            self.assertIs(sf.dtype, dt)
        for sp in (
            q.SelectedPoints(dt, psel, 1),
            q.SelectedPoints(dtype=dt, psel=psel, multiplicity=1),
        ):
            self.assertIs(type(sp), q.SelectedPoints)
            self.assertIs(sp.dtype, dt)
        # The clean constructors accept only DataType values.
        old_prefix = "Elem" + "Type"
        for bad in (
            "RealD",
            "float64",
            np.dtype("float64"),
            np.int32,
            1,
            None,
            old_prefix + "RealD",
        ):
            with self.subTest(dtype_arg=bad):
                with self.assertRaises(TypeError):
                    q.Field(bad, geo, 1)
                with self.assertRaises(TypeError):
                    q.SelectedField(bad, fsel, 1)
                with self.assertRaises(TypeError):
                    q.SelectedPoints(bad, psel, 1)
        old_kw = "c" + "type"
        with self.assertRaises(TypeError):
            q.Field(**{old_kw: dt}, geo=geo, multiplicity=1)
        with self.assertRaises(TypeError):
            q.SelectedField(**{old_kw: dt}, fsel=fsel, multiplicity=1)
        with self.assertRaises(TypeError):
            q.SelectedPoints(**{old_kw: dt}, psel=psel, multiplicity=1)
        # Removed concrete classes stay absent from the modules, top level and
        # the generic class constructors stay DataType-only.
        removed = (
            "FieldColorMatrix",
            "FieldWilsonMatrix",
            "FieldRealD",
            "FieldComplexD",
            "FieldChar",
            "FieldCoordinate",
            "FieldCoordinateD",
            "FieldInt",
            "FieldInt64t",
            "FieldInt32t",
            "FieldInt8t",
            "FieldRealF",
            "FieldComplexF",
            "FieldLong",
            "FieldSpinMatrix",
            "FieldWilsonVector",
            "FieldNonRelWilsonMatrix",
            "FieldIsospinMatrix",
            "SelectedFieldRealD",
            "SelectedFieldComplexD",
            "SelectedFieldChar",
            "SelectedFieldWilsonMatrix",
            "SelectedFieldSpinMatrix",
            "SelectedPointsRealD",
            "SelectedPointsComplexD",
            "SelectedPointsChar",
            "SelectedPointsWilsonMatrix",
            "SelectedPointsCoordinate",
        )
        for name in removed:
            self.assertFalse(hasattr(q, name), name)
        self.assertFalse(hasattr(q, "FieldT"))
        self.assertFalse(hasattr(q, "SelectedFieldT"))
        self.assertFalse(hasattr(q, "SelectedPointsT"))

    def test_coordinate_field_buffers_copy_and_assign(self):
        total_site = get_total_site()
        geo = q.Geometry(q.Coordinate(list(total_site)))
        for name, numpy_name, fmt, itemsize in self.MEMBER_INFO:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                fields = (
                    q.Field(dtype, geo, 2),
                    q.Field(dtype=dtype, geo=geo, multiplicity=2),
                )
                for f in fields:
                    self.assertIs(type(f), q.Field)
                    self.assertIs(f.dtype, dtype)
                    self.assertFalse(hasattr(f, "c" + "type"))
                    arr = np.asarray(f)
                    self.assertEqual(arr.shape, (f.n_sites, 2, 4))
                    self.assertEqual(arr.dtype, np.dtype(numpy_name))
                    mv = memoryview(f)
                    self.assertEqual(mv.format, fmt)
                    self.assertEqual(mv.itemsize, itemsize)
                    self.assertEqual(mv.shape, arr.shape)
                    if name == "Coordinate":
                        vals = np.arange(arr.size, dtype=np.int32).reshape(arr.shape)
                    else:
                        vals = (np.arange(arr.size, dtype=np.float64) + 0.5).reshape(
                            arr.shape
                        )
                    arr[...] = vals
                    np.testing.assert_array_equal(np.asarray(f), vals)
                    f_copy = f.copy()
                    self.assertIsNot(f_copy, f)
                    self.assertFalse(np.shares_memory(np.asarray(f_copy), arr))
                    np.testing.assert_array_equal(np.asarray(f_copy), vals)
                    f_zeros = f.zeros_like()
                    self.assertIsNot(f_zeros, f)
                    self.assertEqual(np.asarray(f_zeros).shape, arr.shape)
                    self.assertTrue(np.all(np.asarray(f_zeros) == 0))
                    self.assertFalse(np.shares_memory(np.asarray(f_zeros), arr))
                    f.set_zero()
                    self.assertTrue(np.all(np.asarray(f) == 0))
        old_kw = "c" + "type"
        with self.assertRaises(TypeError):
            q.Field(**{old_kw: q.DataType.Coordinate}, geo=geo, multiplicity=2)

    def test_coordinate_selected_field_and_points_buffers(self):
        total_site = get_total_site()
        geo = q.Geometry(q.Coordinate(list(total_site)))
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(fsel)
        for name, numpy_name, fmt, itemsize in self.MEMBER_INFO:
            with self.subTest(name=name):
                dtype = getattr(q.DataType, name)
                sf_fields = (
                    q.SelectedField(dtype, fsel, 2),
                    q.SelectedField(dtype=dtype, fsel=fsel, multiplicity=2),
                )
                for sf in sf_fields:
                    self.assertIs(type(sf), q.SelectedField)
                    self.assertIs(sf.dtype, dtype)
                    arr = np.asarray(sf)
                    self.assertEqual(arr.shape, (sf.n_elems, 2, 4))
                    self.assertEqual(arr.dtype, np.dtype(numpy_name))
                    mv = memoryview(sf)
                    self.assertEqual(mv.format, fmt)
                    self.assertEqual(mv.itemsize, itemsize)
                    arr[...] = 1
                    sf_copy = sf.copy()
                    self.assertIsNot(sf_copy, sf)
                    self.assertFalse(np.shares_memory(np.asarray(sf_copy), arr))
                    np.testing.assert_array_equal(np.asarray(sf_copy), arr)
                    sf_zeros = sf.zeros_like()
                    self.assertEqual(np.asarray(sf_zeros).shape, arr.shape)
                    self.assertTrue(np.all(np.asarray(sf_zeros) == 0))
                    sf_assign = q.SelectedField(dtype, fsel, 2)
                    self.assertIsNone(sf_assign.assign(sf))
                    np.testing.assert_array_equal(np.asarray(sf_assign), arr)
                    self.assertEqual(sf_assign.fsel.n_elems, fsel.n_elems)
                    self.assertEqual(sf_assign.geo, sf.geo)
                sp_points = (
                    q.SelectedPoints(dtype, psel, 2),
                    q.SelectedPoints(dtype=dtype, psel=psel, multiplicity=2),
                )
                for sp in sp_points:
                    self.assertIs(type(sp), q.SelectedPoints)
                    self.assertIs(sp.dtype, dtype)
                    arr = np.asarray(sp)
                    self.assertEqual(arr.shape, (sp.n_points, 2, 4))
                    self.assertEqual(arr.dtype, np.dtype(numpy_name))
                    mv = memoryview(sp)
                    self.assertEqual(mv.format, fmt)
                    self.assertEqual(mv.itemsize, itemsize)
                    arr[...] = 2
                    sp_copy = sp.copy()
                    self.assertIsNot(sp_copy, sp)
                    self.assertFalse(np.shares_memory(np.asarray(sp_copy), arr))
                    np.testing.assert_array_equal(np.asarray(sp_copy), arr)
                    sp_zeros = sp.zeros_like()
                    self.assertEqual(np.asarray(sp_zeros).shape, arr.shape)
                    self.assertTrue(np.all(np.asarray(sp_zeros) == 0))
                    sp_assign = q.SelectedPoints(dtype, psel, 2)
                    self.assertIsNone(sp_assign.assign(sp))
                    np.testing.assert_array_equal(np.asarray(sp_assign), arr)
                    self.assertEqual(sp_assign.psel, psel)
                    self.assertEqual(sp_assign.geo, sp.geo)
        old_kw = "c" + "type"
        with self.assertRaises(TypeError):
            q.SelectedField(
                **{old_kw: q.DataType.Coordinate}, fsel=fsel, multiplicity=2
            )
        with self.assertRaises(TypeError):
            q.SelectedPoints(
                **{old_kw: q.DataType.Coordinate}, psel=psel, multiplicity=2
            )

class TestGenericFieldCythonGuards(unittest.TestCase):
    """Static guards for the removed templated Cython/PXD field machinery."""

    def test_no_templated_cython_field_declarations(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cython_dir = os.path.join(package_root, "qlat")
        paths = []
        for root, dirs, files in os.walk(cython_dir):
            dirs[:] = sorted(d for d in dirs if d != "__pycache__")
            for name in sorted(files):
                if name.endswith((".pyx", ".pxd")):
                    paths.append(os.path.join(root, name))
        self.assertTrue(paths)
        for path in paths:
            rel = os.path.relpath(path, package_root)
            with open(path, encoding="utf-8") as fp:
                text = fp.read()
            # Strip Python/Cython comments and string-only doc mentions below by
            # checking the declaration syntax, not arbitrary prose.
            self.assertNotRegex(
                text,
                r"cdef\s+(?:cppclass|cdef\s+class)\s+[A-Za-z_][A-Za-z0-9_]*\s*\[",
                rel,
            )
            self.assertNotRegex(
                text,
                r"\b(?:FieldT|SelectedFieldT|SelectedPointsT)\b",
                rel,
            )
            self.assertNotRegex(
                text,
                r"\b(?:Field|SelectedField|SelectedPoints)\s*\[",
                rel,
            )
            self.assertNotRegex(
                text,
                r"\bCurrentMoments\s*\[",
                rel,
            )
            self.assertNotRegex(
                text,
                r"\b(?:cdef\s+class|class)\s+(?:Field|SelectedField|SelectedPoints)"
                r"(?:ColorMatrix|WilsonMatrix|WilsonVector|SpinMatrix|RealD|ComplexD|"
                r"Int8t|Int32t|Int64t|Int|Char|CoordinateD|Coordinate|Long|RealF|ComplexF)\b",
                rel,
            )

    def test_field_handles_are_generic_non_template_classes(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        everything_pxd = open(
            os.path.join(package_root, "qlat", "everything.pxd"),
            encoding="utf-8",
        ).read()
        for needle in (
            "cdef cppclass Field:",
            "cdef cppclass SelectedField:",
            "cdef cppclass SelectedPoints:",
            "ctypedef DataType FieldElemType",
        ):
            self.assertIn(needle, everything_pxd)
        for needle in (
            "Field[",
            "SelectedField[",
            "SelectedPoints[",
            "CurrentMoments[",
            "FieldT",
            "SelectedFieldT",
            "SelectedPointsT",
        ):
            if needle in ("Field[", "SelectedField[", "SelectedPoints["):
                # std_vector[Field] (and similar container uses) are allowed;
                # only a type application directly naming the generic class is
                # rejected.
                self.assertNotRegex(
                    everything_pxd,
                    rf"\b{re.escape(needle[:-1])}\s*\[",
                    needle,
                )
            else:
                self.assertNotIn(needle, everything_pxd)

class TestDataTypeCppContract(unittest.TestCase):
    """Static contract with qlat-utils' DataType enum and LatDataPayload."""

    def test_enum_names_underlying_and_latdata_payload_types(self):
        include_dir = _qlat_utils_include_dir()
        with open(
            os.path.join(include_dir, "qlat-utils", "data-type.h"),
            encoding="utf-8",
        ) as fp:
            dtype_header = fp.read()
        # The C++ enum is identified by member names and its underlying type;
        # no explicit integer member values are pinned here (wire/format codes
        # are a separate, frozen mapping).
        self.assertRegex(
            dtype_header,
            r"enum class DataType\s*:\s*std::uint32_t\s*\{",
        )
        enum_match = re.search(
            r"enum class DataType\s*:\s*std::uint32_t\s*\{(.*?)\};",
            dtype_header,
            re.DOTALL,
        )
        self.assertIsNotNone(enum_match, "data-type.h must declare DataType")
        enum_body = enum_match.group(1)
        tuple_match = re.search(
            r"#define\s+QLAT_DATA_TYPE_TUPLE\(X,\s*SEP\)(.*?)"
            r"#define\s+QLAT_DATA_TYPE_ENUM_MEMBER",
            dtype_header,
            re.DOTALL,
        )
        self.assertIsNotNone(tuple_match, "canonical DataType macro list missing")
        field_names = re.findall(
            r"\bX\(([A-Za-z_][A-Za-z0-9_]*)\)", tuple_match.group(1)
        )
        self.assertRegex(enum_body, r"^\s*None\s*,")
        self.assertRegex(enum_body, r"QLAT_DATA_TYPE_TUPLE\s*\(")
        self.assertEqual(
            ["None"] + field_names,
            [
                "None",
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
            ],
        )
        self.assertNotIn("qlat::" + "is_same", dtype_header)
        with open(
            os.path.join(include_dir, "qlat-utils", "lat-data.h"),
            encoding="utf-8",
        ) as fp:
            lat_data_header = fp.read()
        with open(
            os.path.join(include_dir, "qlat-utils", "type-traits.h"),
            encoding="utf-8",
        ) as fp:
            type_traits_header = fp.read()
        self.assertRegex(
            lat_data_header,
            r"using LatDataPayload\s*=\s*std::variant<\s*"
            r"LatDataT<ComplexD>,\s*LatDataT<RealD>,\s*LatDataT<ComplexF>,\s*"
            r"LatDataT<RealF>,\s*LatDataT<Long>,\s*LatDataT<Int>,\s*"
            r"LatDataT<Char>>;",
        )
        self.assertIn(
            "template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>",
            lat_data_header,
        )
        self.assertIn("static_assert(IsBasicLatDataType<T>::value,", lat_data_header)
        self.assertNotIn("is_supported_element_by_lat_data", lat_data_header)
        self.assertNotIn("data_type_from_element", lat_data_header)
        self.assertIn("#include <qlat-utils/type-traits.h>", dtype_header)
        self.assertIn("#include <qlat-utils/types.h>", dtype_header)
        self.assertIn("enum class DataType : std::uint32_t;", type_traits_header)
        self.assertIn("#include <cstdint>", type_traits_header)
        self.assertIn(
            "template <typename M>\nstruct IsBasicLatDataType {",
            type_traits_header,
        )
        self.assertIn("static constexpr bool is_complex = false;", type_traits_header)
        self.assertIn(
            "static constexpr DataType dtype = DataType{};", type_traits_header
        )
        self.assertIn(
            "using ElementaryType = typename IsBasicDataType<M>::ElementaryType;",
            type_traits_header,
        )
        self.assertIn(
            'static std::string get_type_name() { return "unknown_type"; }',
            type_traits_header,
        )
        self.assertNotIn("struct IsBasicLatDataType<", type_traits_header)
        self.assertNotIn("struct IsBasicLatDataType {", dtype_header)
        self.assertNotIn("#include <qlat-utils/data-type.h>", type_traits_header)
        self.assertNotIn("#include <qlat-utils/complex.h>", type_traits_header)
        self.assertNotIn("#include <qlat-utils/types.h>", type_traits_header)
        self.assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)
        self.assertIn("#define QLAT_BASIC_LAT_DATA_TYPE(M, NAME)", dtype_header)
        self.assertIn("static constexpr DataType dtype = DataType::NAME;", dtype_header)
        self.assertIn(
            "static std::string get_type_name() { return #NAME; }",
            dtype_header,
        )
        for elem in (
            "ComplexD",
            "RealD",
            "ComplexF",
            "RealF",
            "Long",
            "Int",
            "Char",
        ):
            self.assertIn(
                f"QLAT_BASIC_LAT_DATA_TYPE({elem}, {elem});",
                dtype_header,
            )

class TestCythonLatDataElementTypeCleanup(unittest.TestCase):
    """Static guard for the handle-only qlat Cython boundary."""

    def test_no_latdata_element_type_tokens_in_qlat_cython(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        paths = _qlat_cython_source_files()
        self.assertIn(
            os.path.join(package_root, "qlat", "everything.pxd"),
            paths,
        )
        hits = []
        for path in paths:
            rel = os.path.relpath(path, package_root)
            with open(path, encoding="utf-8") as fp:
                for lineno, line in enumerate(fp, 1):
                    for pattern in (LATDATA_ELEMENT_TYPE_RE, LATDATA_TYPED_HELPER_RE):
                        for match in pattern.finditer(line):
                            hits.append(
                                f"{rel}:{lineno}: {match.group(0)}: {line.strip()}"
                            )
        self.assertEqual(
            hits,
            [],
            "qlat Cython must use only the type-erased LatData handle; found "
            "LatData element types or typed helpers:\n" + "\n".join(hits),
        )

    def test_qlat_cython_declares_handle_wrappers(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = os.path.join(package_root, "qlat", "everything.pxd")
        with open(path, encoding="utf-8") as fp:
            text = fp.read()
        patterns = (
            r"void\s+lat_data_from_points_selection\(LatData&\s+ld,",
            r"void\s+points_selection_from_lat_data\(PointsSelection&\s+psel,\s+const LatData&\s+ld",
            r"void\s+lat_data_from_selected_points\(LatData&\s+ld,\s+const SelectedPoints&\s+sp\)",
            r"void\s+selected_points_from_lat_data\(SelectedPoints&\s+sp,\s+const LatData&\s+ld\)",
            r"void\s+contract_pion\(LatData&\s+ld,\s+const\s+(?:Field|SelectedField)&\s+prop",
            r"void\s+contract_chvp3\(LatData&\s+ld,\s+const\s+SelectedField&\s+prop",
        )
        for pattern in patterns:
            with self.subTest(pattern=pattern):
                self.assertRegex(text, pattern)

def _qlat_cpp_source_files():
    package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    source_dir = os.path.join(package_root, "qlat")
    paths = []
    for root, dirs, files in os.walk(source_dir):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for name in sorted(files):
            if name.endswith(QLAT_CPP_SUFFIXES):
                paths.append(os.path.join(root, name))
    return sorted(paths)

class TestCppLatDataTElementCleanup(unittest.TestCase):
    """Static guard for the qlat C++ LatDataT<Element> boundary."""

    def test_no_removed_latdata_concrete_names_in_qlat_cpp(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        paths = _qlat_cpp_source_files()
        self.assertIn(
            os.path.join(package_root, "qlat", "include", "qlat", "selected-points.h"),
            paths,
        )
        hits = []
        for path in paths:
            rel = os.path.relpath(path, package_root)
            with open(path, encoding="utf-8") as fp:
                for lineno, line in enumerate(fp, 1):
                    for pattern in (LATDATA_REMOVED_CPP_RE, LATDATA_OLD_DATATYPE_RE):
                        for match in pattern.finditer(line):
                            hits.append(
                                f"{rel}:{lineno}: {match.group(0)}: {line.strip()}"
                            )
        self.assertEqual(
            hits,
            [],
            "qlat C++ must use LatDataT<Element> / DataType::ComplexD/...; "
            "found removed LatData names:\n" + "\n".join(hits),
        )

    def test_qlat_cpp_uses_latdata_t_and_element_tags(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        checks = (
            ("include/qlat/selected-points.h", r"LatDataT<Int>"),
            ("include/qlat/contract-pion.h", r"LatDataT<ComplexD>"),
            ("include/qlat/contract-hvp.h", r"LatDataT<ComplexD>"),
            ("include/qlat/contract-field.h", r"LatDataT<ComplexD>"),
            ("include/qlat/hmc-stats.h", r"LatDataT<RealD>"),
            ("lib/selected-points.cpp", r"ld\.as_typed<Int>\(\)"),
            (
                "lib/selected-points.cpp",
                r"dtype_name\(DataType::Int\)",
            ),
        )
        for rel, pattern in checks:
            with self.subTest(rel=rel, pattern=pattern):
                path = os.path.join(package_root, "qlat", rel)
                with open(path, encoding="utf-8") as fp:
                    text = fp.read()
                self.assertRegex(text, pattern)
        for rel in (
            "include/qlat/selected-points.h",
            "lib/selected-points.cpp",
        ):
            path = os.path.join(package_root, "qlat", rel)
            with open(path, encoding="utf-8") as fp:
                self.assertNotIn("latdata::", fp.read())

class TestGlbSumInPlaceCppContract(unittest.TestCase):
    """Static guard for the qlat C++ in-place glb_sum naming contract."""

    def test_in_place_glb_sum_overloads_are_named_in_place(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        mpi_header = os.path.join(package_root, "qlat", "include", "qlat", "mpi.h")
        with open(mpi_header, encoding="utf-8") as fp:
            mpi_text = fp.read()
        self.assertIn("Int glb_sum_in_place(T& xx)", mpi_text)
        self.assertIn("Int glb_sum_in_place(Vector<M> xx)", mpi_text)
        self.assertIn(
            "Int glb_sum(Vector<M> recvbuf, const Vector<M>& sendbuf)", mpi_text
        )
        self.assertIn("M f_glb_sum(const M& xx)", mpi_text)
        self.assertNotRegex(mpi_text, r"\bInt glb_sum\(T&")
        self.assertNotRegex(mpi_text, r"\bInt glb_sum\(Vector<M> xx\)")
        hlbl_header = os.path.join(
            package_root, "qlat", "include", "qlat", "hlbl-contract.h"
        )
        with open(hlbl_header, encoding="utf-8") as fp:
            hlbl_text = fp.read()
        self.assertIn(
            "Int glb_sum_in_place(CurrentMoments<WilsonMatrix>& cm);", hlbl_text
        )
        self.assertNotIn("glb_sum_current_moments", hlbl_text)
        utils_mpi = os.path.join(
            package_root,
            "qlat",
            "include",
            "qlat",
            "vector_utils",
            "utils_mpi.h",
        )
        with open(utils_mpi, encoding="utf-8") as fp:
            utils_mpi_text = fp.read()
        qlat_type_traits = os.path.join(
            package_root, "qlat", "include", "qlat", "type-traits.h"
        )
        with open(qlat_type_traits, encoding="utf-8") as fp:
            qlat_type_traits_text = fp.read()
        self.assertIn("#include <mpi.h>", qlat_type_traits_text)
        self.assertIn("struct IsMpiDataType {", qlat_type_traits_text)
        self.assertIn(
            "static MPI_Datatype get_mpi_datatype() { return MPI_BYTE; }",
            qlat_type_traits_text,
        )
        self.assertNotIn("struct IsMpiDataType {", mpi_text)
        self.assertIn("#include <qlat/type-traits.h>", mpi_text)
        self.assertEqual(mpi_text.count("struct IsMpiDataType<"), 5)
        self.assertNotIn("GetBasicDataType", utils_mpi_text)
        self.assertNotIn("struct IsDataContainerType {", utils_mpi_text)
        self.assertEqual(utils_mpi_text.count("struct IsDataContainerType<"), 9)
        for container in (
            "SelectedFieldT<N>",
            "SelectedFieldG<N>",
            "FieldT<N>",
            "FieldG<N>",
            "FieldM<N, civ>",
            "GaugeFieldT<D>",
            "Propagator4dT<D>",
            "vector<N>",
            "vector_gpu<N>",
        ):
            self.assertIn(f"struct IsDataContainerType<{container}> {{", utils_mpi_text)
        self.assertEqual(
            utils_mpi_text.count(
                "static constexpr bool value = IsBasicDataType<N>::value;"
            ),
            7,
        )
        self.assertEqual(
            utils_mpi_text.count(
                "static constexpr bool value = IsBasicDataType<ColorMatrixT<D>>::value;"
            ),
            1,
        )
        self.assertEqual(
            utils_mpi_text.count(
                "static constexpr bool value = "
                "IsBasicDataType<WilsonMatrixT<D>>::value;"
            ),
            1,
        )
        utils_vector_cs = os.path.join(
            package_root,
            "qlat",
            "include",
            "qlat",
            "vector_utils",
            "utils_vector_cs.h",
        )
        with open(utils_vector_cs, encoding="utf-8") as fp:
            utils_vector_cs_text = fp.read()
        self.assertNotIn("GetBasicDataType", utils_vector_cs_text)
        self.assertEqual(utils_vector_cs_text.count("struct IsDataContainerType<"), 1)
        self.assertIn(
            "struct IsDataContainerType<vector_cs<N>> {", utils_vector_cs_text
        )
        self.assertEqual(
            utils_vector_cs_text.count(
                "static constexpr bool value = IsBasicDataType<N>::value;"
            ),
            1,
        )
        self.assertIn(
            "inline Int glb_sum_in_place(ComplexT<RealDD>& src)", utils_mpi_text
        )
        self.assertNotRegex(utils_mpi_text, r"\bInt glb_sum\(ComplexT<RealDD>& src\)")
        for path in _qlat_cpp_source_files():
            with open(path, encoding="utf-8") as fp:
                self.assertNotIn("GetBasicDataType", fp.read(), path)

class TestFieldSelectedGuardContract(unittest.TestCase):
    """Static guards for the Field/Selected guards and Geometry basic type."""

    def setUp(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        core_path = os.path.join(package_root, "qlat", "include", "qlat", "core.h")
        with open(core_path, encoding="utf-8") as fp:
            self.core_text = fp.read()

    def test_geometry_is_basic_data_type_without_direct_value_type(self):
        geometry_registration = (
            "template <>\n"
            "struct IsBasicDataType<Geometry> {\n"
            "  static constexpr bool value = true;\n"
            "  static constexpr bool is_complex = false;\n"
            "  using ElementaryType = Char;\n"
            '  static const std::string get_type_name() { return "Geometry"; }\n'
            "};\n"
        )
        self.assertEqual(self.core_text.count(geometry_registration), 1)
        self.assertNotIn("struct IsDataValueType<Geometry>", self.core_text)
        geometry_pos = self.core_text.index("struct API Geometry {")
        registration_pos = self.core_text.index(
            "template <>\nstruct IsBasicDataType<Geometry> {"
        )
        field_pos = self.core_text.index(
            "template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>\n"
            "struct API FieldT {"
        )
        self.assertLess(geometry_pos, registration_pos)
        self.assertLess(registration_pos, field_pos)

    def test_field_and_selected_class_head_guards(self):
        self.assertIn(
            "template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>\n"
            "struct API FieldT {",
            self.core_text,
        )
        self.assertIn(
            "template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>\n"
            "struct API SelectedFieldT {",
            self.core_text,
        )
        self.assertIn(
            "template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>\n"
            "struct API SelectedPointsT;",
            self.core_text,
        )
        self.assertIn(
            "template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)>\n"
            "struct API SelectedPointsT {",
            self.core_text,
        )
        self.assertEqual(
            self.core_text.count("QLAT_ENABLE_IF(IsBasicFieldType<M>::value)"), 3
        )
        self.assertEqual(
            self.core_text.count("QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B"),
            15,
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
