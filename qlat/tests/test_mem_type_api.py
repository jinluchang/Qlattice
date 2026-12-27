"""Memory-type API contract for field/selection handles (task-9).\n
Covers the user-facing ``set_mem_type(str)``/``get_mem_type()``/``view_count``
API and the C++ memory-type boundary as seen from Python:\n
* accepted names/spellings and validation errors on the five memory-owning
  handle kinds, plus API presence on every public ``Field``/``Selected*`` class
  and absence on host-only/plan/metadata classes (``LatData`` is always Cpu);
* ``view_count`` (read-only property) backed by the C++ ``Memory`` slot pin;
* active host-view guards (tagged ``BufferError``) and same-type no-op;
* Python buffer views auto-converting ``Acc``/``Comm``/``CommAcc`` -> ``Cpu``,
  dual ``Both`` syncing around the view, and ``Cpu`` staying as-is;
* the selection-metadata ``Both`` exception (``PointsSelection.xgs`` /
  ``FieldSelection``'s four containers);
* the pure-Python Cpu boundary: a pure-Python operation converts only the
  objects whose host memory it actually reads/writes;
* static guards for the Cython/PXD/C++ forwarding.\n
The suite must not assume the current default memory type: every test that
cares sets the type explicitly.
"""

import gc
import os
import unittest

import numpy as np

import qlat as q

from .helpers import begin_mpi_once, get_total_site

### -------------------------------------------------------------------

def setUpModule():
    begin_mpi_once()

### -------------------------------------------------------------------

# (spelling, canonical lowercase get_mem_type name).  ``set_mem_type`` accepts
# the C++ MemType names and their lowercase show() spellings, case-insensitively
# and ignoring underscores.
SPELLINGS = (
    ("Cpu", "cpu"),
    ("cpu", "cpu"),
    ("CPU", "cpu"),
    ("Acc", "acc"),
    ("acc", "acc"),
    ("ACC", "acc"),
    ("Both", "both"),
    ("both", "both"),
    ("Comm", "comm"),
    ("comm", "comm"),
    ("CommAcc", "comm_acc"),
    ("comm_acc", "comm_acc"),
    ("commacc", "comm_acc"),
    ("cOmM_aCc", "comm_acc"),
)

CANONICAL_NAMES = ("cpu", "acc", "both", "comm", "comm_acc")

# Types that have no host pointer on CUDA/HIP and are therefore auto-converted
# by a Python buffer view (Both dual storage keeps both sides instead).
DEVICE_ONLY_NAMES = ("acc", "comm", "comm_acc")

# Public memory-owning classes (all inherit the API from the Cython cores).
MEMORY_OWNING_CLASSES = (
    q.Field,
    q.GaugeField,
    q.GaugeTransform,
    q.GaugeMomentum,
    q.CommMarks,
    q.Prop,
    q.SpinProp,
    q.FermionField4d,
    q.SelectedField,
    q.SelProp,
    q.SelectedPoints,
    q.PselProp,
    q.PointsSelection,
    q.FieldSelection,
)

# Classes that must NOT expose the memory-type API.
NON_MEMORY_OWNING_OBJECTS = (
    q.LatData,
    q.Geometry,
    q.CommPlan,
    q.ColorMatrix,
    q.WilsonMatrix,
)

### -------------------------------------------------------------------

class TestMemTypeApi(unittest.TestCase):
    """Runtime memory-type API contract of the five handle kinds."""

    def setUp(self):
        self.geo = q.Geometry(q.Coordinate(list(get_total_site())))
        self.total_site = self.geo.total_site

    ### helpers ---

    def _all_objects(self):
        geo = self.geo
        psel = q.PointsSelection(geo)
        fsel = q.FieldSelection(geo, 0)
        return [
            ("Field", q.Field(q.DataType.RealD, geo, 2)),
            ("SelectedField", q.SelectedField(q.DataType.RealD, fsel, 2)),
            ("SelectedPoints", q.SelectedPoints(q.DataType.RealD, psel, 2)),
            ("PointsSelection", psel),
            ("FieldSelection", fsel),
        ]

    def _payload_objects(self):
        geo = self.geo
        fsel = q.FieldSelection(geo, 0)
        psel = q.PointsSelection(geo)
        return [
            ("Field", q.Field(q.DataType.RealD, geo, 2)),
            ("SelectedField", q.SelectedField(q.DataType.RealD, fsel, 2)),
            ("SelectedPoints", q.SelectedPoints(q.DataType.RealD, psel, 2)),
        ]

    def _selection_objects(self):
        geo = self.geo
        return [
            ("PointsSelection", q.PointsSelection(geo)),
            ("FieldSelection", q.FieldSelection(geo, 0)),
        ]

    def _copy_array(self, obj):
        view = np.asarray(obj)
        arr = np.array(view, copy=True)
        del view
        gc.collect()
        self.assertEqual(obj.view_count, 0)
        return arr

    ### API surface ---

    def test_api_on_memory_owning_classes(self):
        for cls in MEMORY_OWNING_CLASSES:
            with self.subTest(cls=cls.__name__):
                self.assertTrue(callable(getattr(cls, "set_mem_type", None)))
                self.assertTrue(callable(getattr(cls, "get_mem_type", None)))

    def test_api_absent_on_non_memory_owning_classes(self):
        from qlat.field_utils_core import CommPlanCore
        #
        for cls in NON_MEMORY_OWNING_OBJECTS:
            with self.subTest(cls=cls.__name__):
                self.assertFalse(hasattr(cls, "set_mem_type"))
                self.assertFalse(hasattr(cls, "get_mem_type"))
        self.assertFalse(hasattr(CommPlanCore, "set_mem_type"))
        self.assertFalse(hasattr(CommPlanCore, "get_mem_type"))
        # LatData stays host-only but keeps its own view counter.
        self.assertTrue(hasattr(q.LatData, "view_count"))

    def test_invalid_mem_type_arguments(self):
        for name, obj in self._all_objects():
            with self.subTest(kind=name):
                obj.set_mem_type("cpu")
                for bad in (None, 5, b"cpu", ["cpu"], 1.5, True):
                    with self.assertRaises(TypeError) as cm:
                        obj.set_mem_type(bad)
                    self.assertIn("mem_type must be a str", str(cm.exception))
                    self.assertEqual(obj.get_mem_type(), "cpu")
                for bad in (
                    "",
                    "gpu",
                    "uvm",
                    "Uvm",
                    "cpu ",
                    "cpu-acc",
                    "cpuacc",
                    "0",
                    "both2",
                ):
                    with self.assertRaises(ValueError) as cm:
                        obj.set_mem_type(bad)
                    self.assertIn("invalid mem_type", str(cm.exception))
                    self.assertEqual(obj.get_mem_type(), "cpu")

    ### spellings / data preservation ---

    def test_payload_spellings_and_data_preserved(self):
        for name, obj in self._payload_objects():
            with self.subTest(kind=name):
                arr = np.asarray(obj)
                vals = (np.arange(arr.size, dtype=np.float64) + 0.25).reshape(arr.shape)
                arr[...] = vals
                del arr
                gc.collect()
                self.assertEqual(obj.view_count, 0)
                for spelling, canon in SPELLINGS:
                    self.assertIsNone(obj.set_mem_type(spelling))
                    self.assertEqual(obj.get_mem_type(), canon)
                    self.assertEqual(obj.view_count, 0)
                    got = np.asarray(obj)
                    np.testing.assert_array_equal(got, vals)
                    del got
                    gc.collect()
                    # A device-only type is converted to Cpu by the buffer
                    # view; Both/Cpu keep their label.
                    if canon in DEVICE_ONLY_NAMES:
                        self.assertEqual(obj.get_mem_type(), "cpu")
                    else:
                        self.assertEqual(obj.get_mem_type(), canon)
                    self.assertEqual(obj.view_count, 0)
                self.assertIsNone(obj.set_mem_type("cpu"))
                self.assertEqual(obj.get_mem_type(), "cpu")

    def test_selection_metadata_spellings_and_data_preserved(self):
        for name, obj in self._selection_objects():
            with self.subTest(kind=name):
                snapshot = self._copy_array(obj)
                for spelling, canon in SPELLINGS:
                    self.assertIsNone(obj.set_mem_type(spelling))
                    self.assertEqual(obj.get_mem_type(), canon)
                    self.assertEqual(obj.view_count, 0)
                    got = np.asarray(obj)
                    np.testing.assert_array_equal(got, snapshot)
                    del got
                    gc.collect()
                    if canon in DEVICE_ONLY_NAMES:
                        self.assertEqual(obj.get_mem_type(), "cpu")
                    else:
                        self.assertEqual(obj.get_mem_type(), canon)
                    self.assertEqual(obj.view_count, 0)
                self.assertIsNone(obj.set_mem_type("cpu"))
                self.assertEqual(obj.get_mem_type(), "cpu")

    ### view_count ---

    def test_view_count_sequence_and_readonly_property(self):
        for name, obj in self._all_objects():
            with self.subTest(kind=name):
                obj.set_mem_type("cpu")
                self.assertEqual(obj.view_count, 0)
                self.assertIsInstance(obj.view_count, int)
                with self.assertRaises(AttributeError):
                    obj.view_count = 3
                v1 = memoryview(obj)
                self.assertEqual(obj.view_count, 1)
                v2 = memoryview(obj)
                self.assertEqual(obj.view_count, 2)
                del v1
                gc.collect()
                self.assertEqual(obj.view_count, 1)
                del v2
                gc.collect()
                self.assertEqual(obj.view_count, 0)

    ### active view guards ---

    def test_active_view_guard_and_same_type_noop(self):
        for name, obj in self._all_objects():
            with self.subTest(kind=name):
                obj.set_mem_type("cpu")
                self.assertEqual(obj.get_mem_type(), "cpu")
                v = memoryview(obj)
                try:
                    self.assertEqual(obj.view_count, 1)
                    with self.assertRaises(BufferError) as cm:
                        obj.set_mem_type("acc")
                    self.assertIn("host view", str(cm.exception))
                    # A refused change leaves the type untouched.
                    self.assertEqual(obj.get_mem_type(), "cpu")
                    self.assertEqual(obj.view_count, 1)
                    # Same-type requests are no-ops even while viewed.
                    self.assertIsNone(obj.set_mem_type("cpu"))
                    self.assertIsNone(obj.set_mem_type("Cpu"))
                    self.assertEqual(obj.get_mem_type(), "cpu")
                    self.assertEqual(obj.view_count, 1)
                finally:
                    del v
                    gc.collect()
                self.assertEqual(obj.view_count, 0)
                self.assertIsNone(obj.set_mem_type("acc"))
                self.assertEqual(obj.get_mem_type(), "acc")
                obj.set_mem_type("cpu")

    ### buffer auto-conversion ---

    def test_payload_buffer_auto_conversion(self):
        for name, obj in self._payload_objects():
            with self.subTest(kind=name):
                for canon in DEVICE_ONLY_NAMES:
                    obj.set_mem_type(canon)
                    self.assertEqual(obj.get_mem_type(), canon)
                    arr = np.asarray(obj)
                    self.assertEqual(obj.get_mem_type(), "cpu")
                    self.assertEqual(obj.view_count, 1)
                    del arr
                    gc.collect()
                    self.assertEqual(obj.view_count, 0)
                    self.assertEqual(obj.get_mem_type(), "cpu")
                for canon in ("both", "cpu"):
                    obj.set_mem_type(canon)
                    arr = np.asarray(obj)
                    self.assertEqual(obj.get_mem_type(), canon)
                    self.assertEqual(obj.view_count, 1)
                    del arr
                    gc.collect()
                    self.assertEqual(obj.view_count, 0)
                    self.assertEqual(obj.get_mem_type(), canon)

    def test_selection_buffer_auto_conversion_and_both_exception(self):
        for name, obj in self._selection_objects():
            with self.subTest(kind=name):
                for canon in DEVICE_ONLY_NAMES:
                    obj.set_mem_type(canon)
                    self.assertEqual(obj.get_mem_type(), canon)
                    arr = np.asarray(obj)
                    self.assertEqual(obj.get_mem_type(), "cpu")
                    self.assertEqual(obj.view_count, 1)
                    del arr
                    gc.collect()
                    self.assertEqual(obj.view_count, 0)
                # Selection metadata keeps the dual Both label and is synced
                # around the host view instead of being converted to Cpu.
                obj.set_mem_type("both")
                self.assertEqual(obj.get_mem_type(), "both")
                arr = np.asarray(obj)
                self.assertEqual(obj.get_mem_type(), "both")
                self.assertEqual(obj.view_count, 1)
                with self.assertRaises(BufferError) as cm:
                    obj.set_mem_type("cpu")
                self.assertIn("host view", str(cm.exception))
                self.assertEqual(obj.get_mem_type(), "both")
                self.assertIsNone(obj.set_mem_type("both"))
                self.assertIsNone(obj.set_mem_type("Both"))
                self.assertEqual(obj.get_mem_type(), "both")
                del arr
                gc.collect()
                self.assertEqual(obj.view_count, 0)
                self.assertEqual(obj.get_mem_type(), "both")
                self.assertIsNone(obj.set_mem_type("cpu"))
                self.assertEqual(obj.get_mem_type(), "cpu")

    ### shared C++ slots ---

    def test_shared_selection_slots_pin_all_wrappers(self):
        geo = self.geo
        # PointsSelection.xgs is shared between a PointsSelection and the
        # SelectedPoints wrappers that reference it.
        psel = q.PointsSelection(geo)
        sp = q.SelectedPoints(q.DataType.RealD, psel, 2)
        self.assertEqual(psel.view_count, 0)
        self.assertEqual(sp.view_count, 0)
        arr = np.asarray(sp.psel)
        try:
            self.assertEqual(psel.view_count, 1)
            self.assertEqual(sp.psel.view_count, 1)
            # The payload slot of SelectedPoints is a different slot.
            self.assertEqual(sp.view_count, 0)
            with self.assertRaises(BufferError):
                psel.set_mem_type("acc")
            with self.assertRaises(BufferError):
                sp.psel.set_mem_type("acc")
            # Same type as the shared slot is still a no-op while viewed.
            self.assertIsNone(sp.psel.set_mem_type(psel.get_mem_type()))
        finally:
            del arr
            gc.collect()
        self.assertEqual(psel.view_count, 0)
        self.assertIsNone(psel.set_mem_type("acc"))
        self.assertEqual(psel.get_mem_type(), "acc")
        self.assertEqual(sp.psel.get_mem_type(), "acc")
        # FieldSelection's four containers are shared through
        # SelectedField.fsel.
        fsel = q.FieldSelection(geo, 0)
        sf = q.SelectedField(q.DataType.RealD, fsel, 2)
        self.assertEqual(sf.view_count, 0)
        arr = np.asarray(sf.fsel)
        try:
            self.assertEqual(fsel.view_count, 1)
            self.assertEqual(sf.fsel.view_count, 1)
            self.assertEqual(sf.view_count, 0)
            with self.assertRaises(BufferError):
                fsel.set_mem_type("acc")
            with self.assertRaises(BufferError):
                sf.fsel.set_mem_type("acc")
        finally:
            del arr
            gc.collect()
        self.assertEqual(fsel.view_count, 0)
        self.assertIsNone(sf.fsel.set_mem_type("acc"))
        self.assertEqual(fsel.get_mem_type(), "acc")
        self.assertEqual(sf.fsel.get_mem_type(), "acc")
        fsel.set_mem_type("cpu")

    ### pure-Python Cpu boundary ---

    def test_pure_python_operation_converts_only_needed_object(self):
        geo = self.geo
        f = q.Field(q.DataType.RealD, geo, 2)
        g = q.Field(q.DataType.RealD, geo, 2)
        f.set_mem_type("acc")
        g.set_mem_type("acc")
        self.assertEqual(f.get_mem_type(), "acc")
        self.assertEqual(g.get_mem_type(), "acc")
        # Indexing goes through np.asarray(self): f's host memory is needed,
        # g is merely held by the test and keeps its type.
        val = f[0]
        del val
        gc.collect()
        self.assertEqual(f.get_mem_type(), "cpu")
        self.assertEqual(f.view_count, 0)
        self.assertEqual(g.get_mem_type(), "acc")
        # qnorm() reads the field through np.asarray(self).
        f.set_mem_type("acc")
        self.assertEqual(f.get_mem_type(), "acc")
        qn = f.qnorm()
        self.assertGreaterEqual(float(qn), 0.0)
        self.assertEqual(f.get_mem_type(), "cpu")
        self.assertEqual(f.view_count, 0)
        self.assertEqual(g.get_mem_type(), "acc")
        # PointsSelection metadata is converted only when its host memory is
        # read (``points``/``xg_arr`` go through np.asarray(self)).
        psel = q.PointsSelection(geo)
        psel2 = q.PointsSelection(geo)
        psel.set_mem_type("acc")
        psel2.set_mem_type("acc")
        pts = psel.points
        self.assertEqual(psel.get_mem_type(), "cpu")
        self.assertEqual(psel.view_count, 1)
        self.assertEqual(psel2.get_mem_type(), "acc")
        del pts
        gc.collect()
        self.assertEqual(psel.view_count, 0)
        self.assertEqual(psel2.get_mem_type(), "acc")
        # FieldSelection metadata is converted only when the buffer is read.
        fsel = q.FieldSelection(geo, 0)
        fsel2 = q.FieldSelection(geo, 0)
        fsel.set_mem_type("acc")
        fsel2.set_mem_type("acc")
        arr = np.asarray(fsel)
        self.assertEqual(fsel.get_mem_type(), "cpu")
        self.assertEqual(fsel2.get_mem_type(), "acc")
        del arr
        gc.collect()
        self.assertEqual(fsel.view_count, 0)

    def test_objects_passed_to_python_api_keep_their_type(self):
        geo = self.geo
        psel = q.PointsSelection(geo)
        psel.set_mem_type("acc")
        # Constructing a new selection reads psel in C++ (read-only input): it
        # must not convert the caller's object.
        fsel = q.FieldSelection(psel)
        self.assertEqual(psel.get_mem_type(), "acc")
        self.assertIn(fsel.get_mem_type(), ("cpu", "both"))
        sp = q.SelectedPoints(q.DataType.RealD, psel, 2)
        self.assertEqual(psel.get_mem_type(), "acc")
        self.assertEqual(sp.psel.get_mem_type(), "acc")
        self.assertEqual(sp.view_count, 0)
        sf = q.SelectedField(q.DataType.RealD, q.FieldSelection(geo, 0), 2)
        self.assertIn(sf.get_mem_type(), CANONICAL_NAMES)
        self.assertEqual(sf.view_count, 0)

    ### viewed replacement guards ---

    def test_shared_viewed_selection_metadata_replacement_succeeds(self):
        geo = self.geo
        # A live host view on selection metadata pins the slot's view_count,
        # but the selection object and its sharing wrappers/propagators hold
        # several slot references.  Replacing a destination handle that shares
        # the slot drops only one reference and must not raise: the last
        # reference to a viewed slot is what must be rejected.
        psel = q.PointsSelection(geo)
        expected = np.array(psel.xg_arr, copy=True)
        arr = psel.xg_arr
        try:
            self.assertEqual(psel.view_count, 1)
            self.assertEqual(arr.shape, (psel.n_points, 4))
            self.assertTrue(np.array_equal(arr, expected))
            # PselProp(psel) shares psel's selection twice (constructor plus
            # the Cython selection share); neither share may raise while the
            # psel view is live.
            sp_prop = q.PselProp(psel)
            self.assertEqual(psel.view_count, 1)
            self.assertEqual(sp_prop.psel.view_count, 1)
            self.assertEqual(sp_prop.view_count, 0)
            self.assertTrue(np.array_equal(arr, expected))
            # Replacing the sharing destination selection while both the
            # source psel view and the SelectedPoints.psel wrapper view stay
            # live keeps both views valid and raises nothing.
            other_psel = q.PointsSelection(geo)
            sp_prop._share_psel_core(other_psel)
            self.assertEqual(psel.view_count, 1)
            self.assertEqual(sp_prop.psel.view_count, 0)
            self.assertTrue(np.array_equal(arr, expected))
            wrapper = sp_prop.psel
            arr2 = np.asarray(wrapper)
            try:
                self.assertEqual(wrapper.view_count, 1)
                self.assertEqual(sp_prop.psel.view_count, 1)
                sp_prop._share_psel_core(psel)
                self.assertEqual(psel.view_count, 1)
                self.assertEqual(wrapper.view_count, 1)
                self.assertEqual(sp_prop.psel.view_count, 1)
                self.assertTrue(np.array_equal(arr, expected))
                self.assertTrue(np.array_equal(np.array(arr2, copy=True), expected))
            finally:
                del arr2
                del wrapper
                gc.collect()
        finally:
            del arr
            gc.collect()
        self.assertEqual(psel.view_count, 0)
        self.assertEqual(sp_prop.psel.view_count, 0)
        # FieldSelection metadata is shared the same way through
        # SelectedField.fsel.
        fsel = q.FieldSelection(geo, 0)
        farr = np.asarray(fsel)
        fsel_expected = np.array(farr, copy=True)
        try:
            self.assertEqual(fsel.view_count, 1)
            sf = q.SelectedField(q.DataType.RealD, fsel, 2)
            self.assertEqual(fsel.view_count, 1)
            self.assertEqual(sf.fsel.view_count, 1)
            self.assertEqual(sf.view_count, 0)
            other_fsel = q.FieldSelection(geo, 0)
            sf._share_fsel_core(other_fsel)
            self.assertEqual(fsel.view_count, 1)
            self.assertEqual(sf.fsel.view_count, 0)
            self.assertTrue(np.array_equal(farr, fsel_expected))
        finally:
            del farr
            gc.collect()
        self.assertEqual(fsel.view_count, 0)
        # Viewing the sharing SelectedField.fsel wrapper while replacing the
        # destination selection also only drops a shared reference.
        fsel2 = q.FieldSelection(geo, 0)
        sf2 = q.SelectedField(q.DataType.RealD, fsel2, 2)
        other_fsel2 = q.FieldSelection(geo, 0)
        farr2 = np.asarray(sf2.fsel)
        try:
            self.assertEqual(fsel2.view_count, 1)
            self.assertEqual(sf2.fsel.view_count, 1)
            sf2._share_fsel_core(other_fsel2)
            self.assertEqual(fsel2.view_count, 1)
            self.assertEqual(sf2.fsel.view_count, 0)
            self.assertEqual(sf2.view_count, 0)
        finally:
            del farr2
            gc.collect()
        self.assertEqual(fsel2.view_count, 0)

    def test_unique_viewed_selection_payload_replacement_raises(self):
        geo = self.geo
        # A payload slot owned solely by this handle (no sharing wrapper) is
        # still protected: replacing it while its view is live raises a
        # catchable BufferError, not an abort.  Unique last-reference release
        # through the C++ handle preflight is covered by
        # test_viewed_field_handle_move_raises_catchable.
        sp = q.SelectedPoints(q.DataType.RealD, q.PointsSelection(geo), 2)
        other_psel = q.PointsSelection(geo)
        arr = np.asarray(sp)
        try:
            self.assertEqual(sp.view_count, 1)
            with self.assertRaises(BufferError) as cm:
                sp._share_psel_core(other_psel)
            self.assertIn("view", str(cm.exception))
            self.assertEqual(sp.view_count, 1)
        finally:
            del arr
            gc.collect()
        self.assertEqual(sp.view_count, 0)
        sp._share_psel_core(other_psel)
        self.assertEqual(sp.view_count, 0)

    def test_viewed_field_handle_move_raises_catchable(self):
        from qlat.field_utils_core import fft_core
        #
        geo = self.geo
        # fft_core adopts its freshly computed outputs with field_handle_take,
        # i.e. Field (handle) move assignment.  A pinned host view on the
        # destination handle must raise a catchable BufferError instead of
        # aborting in the destination release path.
        src = q.Field(q.DataType.ComplexD, geo, 1)
        out = q.Field(q.DataType.ComplexD, geo, 1)
        arr = np.asarray(out)
        try:
            self.assertEqual(out.view_count, 1)
            with self.assertRaises(BufferError) as cm:
                fft_core([src], [out], [0, 1, 2, 3], [1, 1, 1, 1])
            self.assertIn("host view", str(cm.exception))
            self.assertEqual(out.view_count, 1)
        finally:
            del arr
            gc.collect()
        self.assertEqual(out.view_count, 0)
        # The same handle adoption succeeds once the view is released.
        fft_core([src], [out], [0, 1, 2, 3], [1, 1, 1, 1])
        self.assertEqual(out.view_count, 0)
        self.assertEqual(out.dtype, q.DataType.ComplexD)

### -------------------------------------------------------------------

class TestMemTypeStaticGuards(unittest.TestCase):
    """Static guards for the Cython/PXD and C++ forwarding of the API."""

    @classmethod
    def setUpClass(cls):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cls.root = os.path.join(package_root, "qlat")

    def _read(self, rel):
        with open(os.path.join(self.root, rel), "r", encoding="utf-8") as f:
            return f.read()

    def test_pxd_and_pyx_forward_view_count_to_cpp(self):
        for rel in (
            "field_core.pxd",
            "field_selection_core.pxd",
            "field_utils_core.pxd",
        ):
            with self.subTest(pxd=rel):
                text = self._read(rel)
                self.assertNotRegex(text, r"cdef\s+readonly\s+int\s+view_count")
        for rel in ("field_core.pyx", "field_selection_core.pyx"):
            with self.subTest(pyx=rel):
                text = self._read(rel)
                self.assertNotIn("self.view_count", text)
                self.assertIn("self.xx.get_view_count()", text)
                self.assertIn("@property\n    def view_count(self):", text)
                self.assertIn("def set_mem_type(self, object mem_type):", text)
                self.assertIn("def get_mem_type(self):", text)
                self.assertIn("parse_mem_type_name", text)
                self.assertIn("mem_type_to_name", text)
        # Each of the five buffer exporters pins the C++ view and syncs Both.
        field_pyx = self._read("field_core.pyx")
        sel_pyx = self._read("field_selection_core.pyx")
        self.assertEqual(field_pyx.count("def __getbuffer__("), 3)
        self.assertEqual(sel_pyx.count("def __getbuffer__("), 2)
        for text in (field_pyx, sel_pyx):
            self.assertEqual(
                text.count("self.xx.acquire_view()"), text.count("def __getbuffer__(")
            )
            self.assertEqual(
                text.count("self.xx.release_view()"),
                # one in release_buffer + one error path per buffer exporter
                2 * text.count("def __getbuffer__("),
            )
            self.assertIn("self.xx.sync_to_cpu()", text)
            self.assertIn("self.xx.sync_to_acc()", text)
            self.assertIn(
                "if mt == MemType.Acc or mt == MemType.Comm or mt == MemType.CommAcc:",
                text,
            )
            self.assertNotIn("p_acc", text)

    def test_cpp_forwarding_and_selection_metadata(self):
        core_h = self._read("include/qlat/core.h")
        core_cpp = self._read("lib/core.cpp")
        handle_cpp = self._read("lib/field-handle.cpp")
        for needle in (
            "inline MemType selection_metadata_mem_type()",
            "is_both_dual_mem_type(MemType::Both) ? MemType::Both : MemType::Cpu",
            "Long get_view_count() const;",
            "void acquire_view() const;",
            "void release_view() const;",
            "void assert_no_host_views(const char* operation) const;",
            "void sync_to_cpu() const;",
            "void sync_to_acc() const;",
        ):
            with self.subTest(needle=needle):
                self.assertIn(needle, core_h)
        for member in ("Field", "SelectedField", "SelectedPoints"):
            with self.subTest(handle=member):
                self.assertIn(f"void {member}::acquire_view() const", handle_cpp)
                self.assertIn(f"void {member}::release_view() const", handle_cpp)
                self.assertIn(f"Long {member}::get_view_count() const", handle_cpp)
                self.assertIn(f"void {member}::sync_to_cpu() const", handle_cpp)
                self.assertIn(f"void {member}::sync_to_acc() const", handle_cpp)
        # Selection metadata initializers choose the metadata type before
        # allocating/copying the containers.
        for init_name in (
            "PointsSelection::init()",
            "PointsSelection::init(const Coordinate& total_site_, const Long n_points_,",
            "FieldSelection::init()",
        ):
            with self.subTest(init=init_name):
                pos = core_cpp.index(init_name)
                window = core_cpp[pos : pos + 900]
                self.assertIn("selection_metadata_mem_type()", window)
        fsel_pos = core_cpp.index("void FieldSelection::init()")
        fsel_window = core_cpp[fsel_pos : fsel_pos + 700]
        for member in ("f_rank", "f_local_idx", "ranks", "indices"):
            self.assertIn(f"{member}.set_mem_type(metadata_mem_type)", fsel_window)

    def test_gauge_field_data_size_uses_fieldt_overload(self):
        # A derived field argument (GaugeField derives from
        # FieldM<ColorMatrix, 4> -> FieldT<ColorMatrix>) would otherwise pick
        # the generic exact-match get_data_size(const M&) in qlat-utils, which
        # calls get_data_const(x) and host-touches the payload (asserting on an
        # Acc payload under cudasupport). Pin the explicit FieldT overload
        # selection in load_configuration.
        setup_h = self._read("include/qlat/qlat-setup.h")
        needle = "get_data_size(static_cast<const FieldT<ColorMatrix>&>(gf))"
        self.assertEqual(setup_h.count(needle), 2)
        self.assertNotRegex(setup_h, r"get_data_size\(\s*gf\s*\)")

if __name__ == "__main__":
    unittest.main()
