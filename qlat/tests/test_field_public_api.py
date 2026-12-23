"""Non-I/O public API tests for Field/SelectedField/SelectedPoints and
PointsSelection/FieldSelection.\n
Skipped only while the new clean public modules are not yet installed during
the migration; final integration must run these unskipped.
"""

import gc
import inspect
import unittest

import numpy as np

import qlat as q

def public_api_available():
    try:
        from qlat.field import Field, SelectedField, SelectedPoints
        from qlat.field_selection import FieldSelection, PointsSelection
    except Exception:
        return False
    return (
        hasattr(Field, "save")
        and "skip_if_exists" in inspect.signature(Field.save).parameters
        and hasattr(SelectedField, "fsel")
        and hasattr(SelectedPoints, "psel")
        and hasattr(PointsSelection, "n_points")
        and hasattr(FieldSelection, "n_elems")
        and hasattr(FieldSelection, "size")
        and hasattr(PointsSelection, "to_bytes")
    )

class FieldPublicApiTest(unittest.TestCase):
    def setUp(self):
        if not public_api_available():
            self.skipTest("clean public field/selection modules not integrated yet")
        if not q.is_initialized():
            q.begin_with_mpi([[1, 1, 1, 1]])
        from qlat.field import Field, SelectedField, SelectedPoints
        from qlat.field_selection import (
            FieldSelection,
            PointsSelection,
            get_psel_single,
            is_matching_fsel,
        )
        #
        self.Field = Field
        self.SelectedField = SelectedField
        self.SelectedPoints = SelectedPoints
        self.FieldSelection = FieldSelection
        self.PointsSelection = PointsSelection
        self.is_matching_fsel = is_matching_fsel
        self.get_psel_single = get_psel_single
        self.geo = q.Geometry(q.Coordinate([4, 4, 4, 4]))
        self.total_site = self.geo.total_site
        self.points = [[0, 0, 0, 0], [1, 0, 1, 1], [1, 1, 2, 0]]

    def test_selection_public_api(self):
        PointsSelection = self.PointsSelection
        FieldSelection = self.FieldSelection
        geo = self.geo
        psel = PointsSelection(self.total_site, self.points)
        self.assertEqual(psel.n_points, 3)
        self.assertEqual(psel.total_site, self.total_site)
        self.assertEqual(psel.points_dist_type, "g")
        self.assertEqual(psel.xg_arr.shape, (3, 4))
        self.assertEqual(psel.xg_arr.tolist(), self.points)
        self.assertEqual(psel.coordinate_from_idx(1).to_list(), [1, 0, 1, 1])
        psel_copy = psel.copy()
        self.assertEqual(psel_copy, psel)
        self.assertIsNot(psel_copy, psel)
        psel_copy[0, 0] = 2
        self.assertEqual(psel.xg_arr[0, 0], 0)
        self.assertEqual(psel_copy.xg_arr[0, 0], 2)
        psel_geo = PointsSelection(geo)
        self.assertEqual(psel_geo.points_dist_type, "f")
        self.assertEqual(psel_geo.n_points, int(geo.local_volume))
        psel_single = self.get_psel_single(self.total_site, q.Coordinate([1, 1, 1, 1]))
        self.assertEqual(psel_single.xg_arr.tolist(), [[1, 1, 1, 1]])
        fsel = FieldSelection(psel)
        self.assertEqual(fsel.n_elems, 3)
        self.assertEqual(fsel.total_site, self.total_site)
        self.assertEqual(fsel.geo.total_site, self.total_site)
        self.assertEqual(
            sorted(fsel.coordinate_from_idx(i).to_list() for i in range(3)),
            sorted(self.points),
        )
        self.assertGreaterEqual(fsel.idx_from_coordinate(q.Coordinate([1, 0, 1, 1])), 0)
        self.assertEqual(fsel.idx_from_coordinate(q.Coordinate([3, 3, 3, 3])), -1)
        self.assertTrue(self.is_matching_fsel(fsel, fsel.copy()))
        self.assertTrue(self.is_matching_fsel(fsel, FieldSelection(psel)))
        self.assertFalse(self.is_matching_fsel(fsel, FieldSelection(geo, 0)))
        fsel_full = FieldSelection(geo, 0)
        self.assertEqual(fsel_full.n_elems, int(geo.local_volume))
        self.assertEqual(FieldSelection(geo, -1).n_elems, 0)
        self.assertEqual(fsel_full.to_psel().n_points, int(geo.local_volume))
        fsel2 = FieldSelection(psel)
        fsel2.intersect_with(fsel)
        self.assertTrue(self.is_matching_fsel(fsel2, fsel))
        self.assertTrue(fsel.is_containing(psel))
        self.assertTrue(fsel.is_containing_fsel(fsel.copy()))
        self.assertEqual(fsel.intersect(fsel.copy()).n_elems, 3)

    def test_selected_field_public_api(self):
        SelectedField = self.SelectedField
        Field = self.Field
        FieldSelection = self.FieldSelection
        PointsSelection = self.PointsSelection
        geo = self.geo
        total_site = self.total_site
        psel = PointsSelection(total_site, self.points)
        fsel = FieldSelection(psel)
        expected = (
            np.arange(len(self.points) * 2, dtype=np.float64).reshape(
                len(self.points), 2
            )
            + 1.0
        )
        sf = SelectedField(q.DataType.RealD, fsel, 2)
        self.assertIs(sf.dtype, q.DataType.RealD)
        self.assertEqual(sf.geo.total_site, total_site)
        self.assertEqual(sf.total_site, total_site)
        self.assertEqual(sf.multiplicity, 2)
        self.assertEqual(sf.n_elems, 3)
        self.assertEqual(sf.n_sites, 3)
        self.assertEqual(sf.sizeof_m, 8)
        self.assertTrue(self.is_matching_fsel(sf.fsel, fsel))
        arr = np.asarray(sf)
        arr[...] = expected
        del arr
        gc.collect()
        self.assertTrue(np.array_equal(np.asarray(sf), expected))
        sf_copy = sf.copy()
        self.assertIs(type(sf_copy), SelectedField)
        self.assertTrue(np.array_equal(np.asarray(sf_copy), expected))
        arr = np.asarray(sf)
        arr[...] = expected * 2
        del arr
        gc.collect()
        self.assertTrue(np.array_equal(np.asarray(sf_copy), expected))
        self.assertTrue(np.array_equal(np.asarray(sf), expected * 2))
        self.assertEqual(sf.view_count, 0)
        self.assertIsNot(sf.__copy__(), sf)
        zl = sf.zeros_like()
        self.assertIs(type(zl), SelectedField)
        self.assertEqual(zl.multiplicity, 2)
        self.assertTrue(self.is_matching_fsel(zl.fsel, fsel))
        self.assertTrue(np.all(np.asarray(zl) == 0))
        reint = sf.reinterpret(q.DataType.ComplexD)
        self.assertIs(type(reint), SelectedField)
        self.assertIs(reint.dtype, q.DataType.ComplexD)
        self.assertEqual(reint.multiplicity, 1)
        self.assertTrue(self.is_matching_fsel(reint.fsel, fsel))
        self.assertEqual(np.asarray(reint).tobytes(), np.asarray(sf).tobytes())
        cd = sf.astype(q.DataType.ComplexD)
        self.assertIs(type(cd), SelectedField)
        self.assertIs(cd.dtype, q.DataType.ComplexD)
        self.assertEqual(cd.multiplicity, 2)
        self.assertTrue(self.is_matching_fsel(cd.fsel, fsel))
        self.assertTrue(np.all(np.asarray(cd).imag == 0))
        self.assertTrue(np.array_equal(np.asarray(cd).real, np.asarray(sf)))
        sq = sf.sqrt()
        self.assertIs(type(sq), SelectedField)
        self.assertIs(sq.dtype, q.DataType.RealD)
        self.assertTrue(self.is_matching_fsel(sq.fsel, fsel))
        self.assertTrue(np.array_equal(np.asarray(sq), np.sqrt(np.asarray(sf))))
        sf.set_zero()
        self.assertTrue(np.all(np.asarray(sf) == 0))
        # Cross-family assign preserves selection and geometry.
        plain = Field(q.DataType.RealD, geo, 2)
        plain_arr = (
            np.arange(int(geo.local_volume) * 2, dtype=np.float64).reshape(
                int(geo.local_volume), 2
            )
            + 1.0
        )
        arr = np.asarray(plain)
        arr[...] = plain_arr
        del arr
        gc.collect()
        self.assertIsNone(sf.assign(plain))
        for i, local_idx in enumerate(fsel.indices):
            local_idx = int(local_idx)
            self.assertTrue(np.array_equal(np.asarray(sf)[i], plain_arr[local_idx]))
        self.assertTrue(self.is_matching_fsel(sf.fsel, fsel))
        plain_dst = Field(q.DataType.RealD, geo, 2)
        arr = np.asarray(plain_dst)
        arr[...] = 0
        del arr
        gc.collect()
        self.assertIsNone(plain_dst.assign(sf))
        for i, local_idx in enumerate(fsel.indices):
            local_idx = int(local_idx)
            self.assertTrue(
                np.array_equal(np.asarray(plain_dst)[local_idx], plain_arr[local_idx])
            )
        # Uninitialized construction with selection; assign adopts.
        sf_u = SelectedField(q.DataType.RealD, fsel, 0)
        self.assertFalse(sf_u._is_initialized())
        self.assertTrue(self.is_matching_fsel(sf_u.fsel, fsel))
        filled = SelectedField(q.DataType.RealD, fsel, 2)
        arr = np.asarray(filled)
        arr[...] = expected
        del arr
        gc.collect()
        self.assertIsNone(sf_u.assign(filled))
        self.assertTrue(sf_u._is_initialized())
        self.assertEqual(sf_u.multiplicity, 2)
        self.assertTrue(np.array_equal(np.asarray(sf_u), expected))
        self.assertTrue(self.is_matching_fsel(sf_u.fsel, fsel))
        # Active view: in-place data writes are allowed and update the view.
        sf_viewed = SelectedField(q.DataType.RealD, fsel, 2)
        filled2 = SelectedField(q.DataType.RealD, fsel, 2)
        arr = np.asarray(filled2)
        arr[...] = expected
        del arr
        gc.collect()
        arr_view = np.asarray(sf_viewed)
        arr_view[...] = 0
        self.assertIsNone(sf_viewed.assign(filled2))
        self.assertTrue(np.array_equal(arr_view, expected))
        del arr_view
        gc.collect()
        with self.assertRaises(TypeError):
            SelectedField(q.DataType.RealD, "bad", 2)

    def test_selected_points_public_api(self):
        SelectedPoints = self.SelectedPoints
        PointsSelection = self.PointsSelection
        psel = PointsSelection(self.total_site, self.points)
        sp = SelectedPoints(q.DataType.RealD, psel, 2)
        self.assertIs(sp.dtype, q.DataType.RealD)
        self.assertEqual(sp.geo.total_site, self.total_site)
        self.assertEqual(sp.multiplicity, 2)
        self.assertEqual(sp.n_points, 3)
        self.assertEqual(sp.n_sites, 3)
        self.assertEqual(sp.psel, psel)
        self.assertEqual(sp.points_dist_type, "g")
        sp_arr = np.arange(6, dtype=np.float64).reshape(3, 2) + 1.0
        arr = np.asarray(sp)
        arr[...] = sp_arr
        del arr
        gc.collect()
        self.assertTrue(np.array_equal(np.asarray(sp), sp_arr))
        sp_copy = sp.copy()
        self.assertIs(type(sp_copy), SelectedPoints)
        self.assertTrue(np.array_equal(np.asarray(sp_copy), sp_arr))
        arr = np.asarray(sp)
        arr[...] = sp_arr * 3
        del arr
        gc.collect()
        self.assertTrue(np.array_equal(np.asarray(sp_copy), sp_arr))
        sp_zl = sp.zeros_like()
        self.assertEqual(sp_zl.n_points, 3)
        self.assertEqual(sp_zl.psel, psel)
        self.assertTrue(np.all(np.asarray(sp_zl) == 0))
        sp_reint = sp.reinterpret(q.DataType.ComplexD)
        self.assertIs(sp_reint.dtype, q.DataType.ComplexD)
        self.assertEqual(sp_reint.multiplicity, 1)
        self.assertEqual(sp_reint.psel, psel)
        sp_cd = sp.astype(q.DataType.ComplexD)
        self.assertIs(sp_cd.dtype, q.DataType.ComplexD)
        self.assertTrue(np.all(np.asarray(sp_cd).imag == 0))
        self.assertTrue(np.array_equal(np.asarray(sp_cd).real, np.asarray(sp)))
        sp_sq = sp.sqrt()
        self.assertIs(sp_sq.dtype, q.DataType.RealD)
        self.assertTrue(np.array_equal(np.asarray(sp_sq), np.sqrt(np.asarray(sp))))
        other = SelectedPoints(q.DataType.RealD, psel, 2)
        arr = np.asarray(other)
        arr[...] = sp_arr
        del arr
        gc.collect()
        sp.set_zero()
        self.assertIsNone(sp.assign(other))
        self.assertTrue(np.array_equal(np.asarray(sp), sp_arr))
        sp.set_zero()
        self.assertTrue(np.all(np.asarray(sp) == 0))
        sp_u = SelectedPoints(q.DataType.RealD, psel, 0)
        self.assertFalse(sp_u._is_initialized())
        self.assertEqual(sp_u.psel, psel)
        self.assertIsNone(sp_u.assign(other))
        self.assertTrue(np.array_equal(np.asarray(sp_u), sp_arr))
        self.assertEqual(sp_u.psel, psel)
        self.assertEqual(SelectedPoints(q.DataType.RealD, None, 0).psel.n_points, 0)

    def test_all_15_dtypes_construct(self):
        geo = self.geo
        fsel = self.FieldSelection(self.PointsSelection(self.total_site, self.points))
        all_names = [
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
            "Int",
            "Char",
            "Coordinate",
            "CoordinateD",
        ]
        for name in all_names:
            with self.subTest(dtype=name):
                dt = getattr(q.DataType, name)
                f = self.Field(dt, geo, 1)
                self.assertIs(f.dtype, dt)
                s = self.SelectedField(dt, fsel, 1)
                self.assertIs(s.dtype, dt)
                p = self.SelectedPoints(dt, fsel.to_psel(), 1)
                self.assertIs(p.dtype, dt)
                self.assertGreater(np.asarray(s).size, 0)
                self.assertGreater(np.asarray(p).size, 0)

if __name__ == "__main__":
    unittest.main()
