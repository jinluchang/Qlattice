"""
Tests of :mod:`qlat_utils.coordinate`: ``Coordinate``, ``CoordinateD`` and the
free integer-coordinate helpers.\n
``Coordinate`` is a fixed-length 4-component integer vector (its length is the
spacetime dimension, always 4, and it does not depend on the lattice size) and
``CoordinateD`` is its floating-point counterpart.  Both are sequences with a
NumPy buffer, so ``np.asarray`` and ``len`` are part of the public contract and
are pinned here.\n
The comparison against :mod:`qlat_ref` lives in the ``TestCoordinateParity``
class and is skipped when the test-only ``qlat_ref`` dependency is absent.
"""

import copy
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import (
    _NO_REF_REASON,
    DEBUG_ASSERTS,
    HAS_REF,
    TOTAL_SITE,
    QlatUtilsTestCase,
)

if HAS_REF:
    import qlat_ref as qr

Coordinate = qu.Coordinate
CoordinateD = qu.CoordinateD

### -------------------------------------------------------------------

class TestCoordinateConstruction(QlatUtilsTestCase):
    """How a ``Coordinate`` is built, copied and converted."""

    def test_default_is_the_origin(self):
        x = Coordinate()
        self.assertEqual(x.to_list(), [0, 0, 0, 0])
        self.assertEqual(
            x.to_tuple(),
            (
                0,
                0,
                0,
                0,
            ),
        )
        self.assertEqual(len(x), 4)

    def test_construction_from_list(self):
        x = Coordinate([1, 2, 3, 4])
        self.assertEqual(x.to_list(), [1, 2, 3, 4])
        self.assertEqual(x[0], 1)
        self.assertEqual(x[-1], 4)

    def test_construction_from_tuple(self):
        self.assertEqual(Coordinate((1, 2, 3, 4)).to_list(), [1, 2, 3, 4])

    def test_construction_from_numpy(self):
        x = Coordinate(np.array([1, 2, 3, 4]))
        self.assertEqual(x.to_list(), [1, 2, 3, 4])

    def test_construction_from_another_coordinate_copies_the_value(self):
        x = Coordinate([1, 2, 3, 4])
        y = Coordinate(x)
        self.assertEqual(x, y)
        y[0] = 9
        self.assertEqual(x[0], 1, "the copy must not alias the original")

    def test_wrong_number_of_components_is_rejected(self):
        # The length check in Coordinate.__init__ (coordinate.pyx:61 for list /
        # tuple input, see also :58/:113-114 for ndarray and from_list) is a
        # bare assert, so the rejection exists only without -O.  The test never
        # skips: under -O it pins the actual unvalidated behaviour so that a
        # future explicit-validation fix is caught here.
        if DEBUG_ASSERTS:
            for bad in ([1, 2, 3], [1, 2, 3, 4, 5], [1], []):
                with self.subTest(length=len(bad)):
                    with self.assertRaises(AssertionError):
                        Coordinate(bad)
        else:
            # -O: assert len(x) == 4 is compiled out.  Short inputs still hit
            # the IndexError from x[0]..x[3]; a long input is silently
            # truncated to its first four components.
            for bad in ([1, 2, 3], [1], []):
                with self.subTest(length=len(bad)):
                    with self.assertRaises(IndexError):
                        Coordinate(bad)
            self.assertEqual(
                Coordinate([1, 2, 3, 4, 5]).to_list(),
                [1, 2, 3, 4],
                "coordinate.pyx:61 is a bare assert stripped by python -O",
            )

    def test_from_list_modifies_in_place(self):
        x = Coordinate()
        returned = x.from_list([5, 6, 7, 8])
        self.assertIsNone(returned, "from_list mutates and returns None")
        self.assertEqual(x.to_list(), [5, 6, 7, 8])

    def test_iteration_yields_the_components(self):
        x = Coordinate([3, 1, 4, 1])
        self.assertEqual(list(x), [3, 1, 4, 1])

    def test_to_numpy_is_int32(self):
        x = Coordinate([1, 2, 3, 4])
        arr = x.to_numpy()
        self.assertEqual(arr.dtype, np.int32)
        self.assertEqual(arr.shape, (4,))
        np.testing.assert_array_equal(arr, [1, 2, 3, 4])

    def test_asarray_copies_through_the_sequence_protocol(self):
        # Coordinate has no __getbuffer__, so np.asarray consumes it as a sized
        # sequence: the result is an int64 copy, not a view of the int32 data.
        # Callers who want the native dtype/buffer use ``to_numpy()``.
        x = Coordinate([1, 2, 3, 4])
        arr = np.asarray(x)
        self.assertEqual(arr.shape, (4,))
        np.testing.assert_array_equal(arr, [1, 2, 3, 4])
        self.assertTrue(arr.flags.owndata, "np.asarray(Coordinate) is a copy")
        arr[0] = 42
        self.assertEqual(x[0], 1, "mutating the copy must not touch the coordinate")

    def test_copy_is_independent(self):
        x = Coordinate([1, 2, 3, 4])
        y = x.copy()
        self.assertEqual(x, y)
        y[0] = 7
        self.assertEqual(x[0], 1)

    def test_copy_and_deepcopy_support(self):
        x = Coordinate([1, 2, 3, 4])
        self.assertEqual(copy.copy(x), x)
        self.assertEqual(copy.deepcopy(x), x)
        y = copy.deepcopy(x)
        y[1] = 8
        self.assertEqual(x[1], 2)

    def test_in_place_matmul_assigns_the_value(self):
        x = Coordinate()
        x @= Coordinate([4, 3, 2, 1])
        self.assertEqual(x.to_list(), [4, 3, 2, 1])

    def test_pickle_round_trip(self):
        import pickle
        #
        x = Coordinate([2, 7, 1, 8])
        y = pickle.loads(pickle.dumps(x))
        self.assertEqual(x, y)
        self.assertEqual(hash(x), hash(y))

### -------------------------------------------------------------------

class TestCoordinateArithmetic(QlatUtilsTestCase):
    """The arithmetic operators, including their type restrictions."""

    def test_addition_is_componentwise(self):
        self.assertEqual(
            (Coordinate([1, 2, 3, 4]) + Coordinate([10, 20, 30, 40])).to_list(),
            [11, 22, 33, 44],
        )

    def test_subtraction_is_componentwise(self):
        self.assertEqual(
            (Coordinate([10, 20, 30, 40]) - Coordinate([1, 2, 3, 4])).to_list(),
            [9, 18, 27, 36],
        )

    def test_scalar_multiplication_by_int_on_either_side(self):
        x = Coordinate([1, 2, 3, 4])
        self.assertEqual((2 * x).to_list(), [2, 4, 6, 8])
        self.assertEqual((x * 2).to_list(), [2, 4, 6, 8])
        self.assertEqual((x * 0).to_list(), [0, 0, 0, 0])

    def test_coordinate_times_coordinate_is_componentwise(self):
        self.assertEqual(
            (Coordinate([2, 3, 4, 5]) * Coordinate([5, 4, 3, 2])).to_list(),
            [10, 12, 12, 10],
        )

    def test_scalar_multiplication_rejects_float(self):
        # Coordinate is an integer type: a float factor would silently truncate,
        # so the operator refuses it rather than rounding.
        with self.assertRaises(Exception):
            Coordinate([1, 2, 3, 4]) * 2.0

    def test_addition_rejects_a_plain_int(self):
        with self.assertRaises(TypeError):
            Coordinate([1, 2, 3, 4]) + 1

    def test_modulo_is_componentwise_and_non_negative(self):
        size = Coordinate([2, 3, 4, 5])
        for raw in ([5, 6, 7, 8], [-1, -1, -1, -1], [-5, 5, -5, 5], [0, 0, 0, 0]):
            got = (Coordinate(raw) % size).to_list()
            with self.subTest(raw=raw, got=got):
                for dim in range(4):
                    self.assertGreaterEqual(got[dim], 0)
                    self.assertLess(got[dim], size[dim])
                    self.assertEqual(got[dim], raw[dim] % size[dim])

    def test_floor_division_is_componentwise(self):
        self.assertEqual(
            (Coordinate([5, 6, 7, 8]) // Coordinate([2, 2, 2, 2])).to_list(),
            [2, 3, 3, 4],
        )

    def test_negation_and_unary_plus(self):
        x = Coordinate([1, -2, 3, -4])
        self.assertEqual((-x).to_list(), [-1, 2, -3, 4])
        self.assertEqual((-(-x)).to_list(), [1, -2, 3, -4])
        self.assertEqual((+x).to_list(), [1, -2, 3, -4])

    def test_negation_leaves_the_original_alone(self):
        x = Coordinate([1, 2, 3, 4])
        _ = -x
        self.assertEqual(x.to_list(), [1, 2, 3, 4])

    def test_operators_return_new_objects(self):
        x = Coordinate([1, 2, 3, 4])
        y = x + Coordinate()
        self.assertIsNot(x, y)
        self.assertEqual(x.to_list(), [1, 2, 3, 4])

### -------------------------------------------------------------------

class TestCoordinateEqualityAndHash(QlatUtilsTestCase):
    """Value equality, hashing and the always-truthy convention."""

    def test_equality_is_by_value(self):
        self.assertEqual(Coordinate([1, 2, 3, 4]), Coordinate([1, 2, 3, 4]))
        self.assertNotEqual(Coordinate([1, 2, 3, 4]), Coordinate([1, 2, 3, 5]))

    def test_equality_with_a_non_coordinate_is_false(self):
        # Not an error: a Coordinate simply never equals another type, which is
        # what makes `in` on a mixed list and `assertNotEqual` behave sanely.
        self.assertNotEqual(Coordinate([1, 2, 3, 4]), [1, 2, 3, 4])
        self.assertNotEqual(Coordinate([0, 0, 0, 0]), None)

    def test_hash_is_consistent_with_equality(self):
        x = Coordinate([1, 2, 3, 4])
        y = Coordinate([1, 2, 3, 4])
        self.assertEqual(hash(x), hash(y))
        self.assertEqual({x, y}, {x}, "equal coordinates must collapse in a set")

    def test_coordinate_is_usable_as_a_dict_key(self):
        d = {Coordinate([1, 2, 3, 4]): "a"}
        self.assertEqual(d[Coordinate([1, 2, 3, 4])], "a")

    def test_the_origin_is_truthy(self):
        # qlat documents this explicitly: `if c:` must not mean "non-zero
        # coordinate", because the origin is a perfectly valid coordinate.
        self.assertTrue(Coordinate())
        self.assertTrue(Coordinate([0, 0, 0, 0]))
        self.assertTrue(Coordinate([1, 2, 3, 4]))

### -------------------------------------------------------------------

class TestCoordinateGeometry(QlatUtilsTestCase):
    """``sqr``, ``r_sqr``, ``volume``, ``spatial_volume`` and the index maps."""

    def test_sqr_is_the_4d_square(self):
        # sqr sums all four components; r_sqr sums the three spatial ones.
        x = Coordinate([1, 2, 3, 4])
        self.assertEqual(x.sqr(), 1 + 4 + 9 + 16)
        self.assertEqual(x.r_sqr(), 1 + 4 + 9)

    def test_sqr_and_r_sqr_for_the_origin_and_negatives(self):
        self.assertEqual(Coordinate().sqr(), 0)
        self.assertEqual(Coordinate().r_sqr(), 0)
        self.assertEqual(Coordinate([-2, 0, 0, 0]).r_sqr(), 4)
        self.assertEqual(Coordinate([-2, 0, 0, 0]).sqr(), 4)
        # The temporal component is excluded from r_sqr only.
        self.assertEqual(Coordinate([0, 0, 0, 5]).r_sqr(), 0)
        self.assertEqual(Coordinate([0, 0, 0, 5]).sqr(), 25)

    def test_volume_is_the_4d_product(self):
        self.assertEqual(Coordinate([2, 3, 4, 5]).volume(), 2 * 3 * 4 * 5)
        self.assertEqual(Coordinate([1, 1, 1, 1]).volume(), 1)

    def test_spatial_volume_is_the_3d_product(self):
        self.assertEqual(Coordinate([2, 3, 4, 5]).spatial_volume(), 2 * 3 * 4)

    def test_volume_of_the_test_lattice(self):
        self.assertEqual(Coordinate(TOTAL_SITE).volume(), 16)
        self.assertEqual(Coordinate(TOTAL_SITE).spatial_volume(), 8)

    def test_to_index_and_from_index_round_trip(self):
        size = Coordinate(TOTAL_SITE)
        seen = set()
        for index in range(size.volume()):
            x = Coordinate()
            returned = x.from_index(index, size)
            self.assertIsNone(returned, "from_index mutates and returns None")
            self.assertEqual(x.to_index(size), index)
            seen.add(x.to_tuple())
        self.assertEqual(len(seen), size.volume(), "the index map must be a bijection")

    def test_from_index_maps_row_major(self):
        size = Coordinate([2, 2, 2, 2])
        x = Coordinate()
        x.from_index(7, size)
        # The slowest index is component 0, so 7 == (1, 1, 1, 0).
        self.assertEqual(x.to_list(), [1, 1, 1, 0])
        self.assertEqual(Coordinate([1, 1, 1, 0]).to_index(size), 7)

### -------------------------------------------------------------------

class TestCoordinateFreeFunctions(QlatUtilsTestCase):
    """The module-level coordinate helpers."""

    def test_coordinate_from_index_and_back(self):
        size = Coordinate(TOTAL_SITE)
        for index in [0, 1, 7, 15]:
            x = qu.coordinate_from_index(index, size)
            self.assertEqual(qu.index_from_coordinate(x, size), index)

    def test_mod_coordinate_is_non_negative(self):
        size = Coordinate([2, 2, 2, 2])
        for raw in ([-1, -2, 3, 4], [-1, -1, -1, -1], [0, 0, 0, 0], [5, 6, 7, 8]):
            got = qu.mod_coordinate(Coordinate(raw), size).to_list()
            with self.subTest(raw=raw):
                for dim in range(4):
                    self.assertGreaterEqual(got[dim], 0)
                    self.assertLess(got[dim], 2)
                    self.assertEqual(got[dim], raw[dim] % 2)

    def test_smod_coordinate_is_centered(self):
        # -size/2 <= x < size/2
        size = Coordinate([4, 4, 4, 4])
        for raw in ([-1, -2, 3, 4], [5, 6, 7, 8]):
            got = qu.smod_coordinate(Coordinate(raw), size).to_list()
            with self.subTest(raw=raw):
                for dim in range(4):
                    self.assertGreaterEqual(got[dim], -2)
                    self.assertLess(got[dim], 2)

    def test_smod_sym_coordinate_maps_half_to_zero(self):
        # smod_sym uses -size/2 < x < size/2 and maps exactly +size/2 to 0.
        size = Coordinate([4, 4, 4, 4])
        self.assertEqual(
            qu.smod_sym_coordinate(Coordinate([2, 2, 2, 2]), size).to_list(),
            [0, 0, 0, 0],
        )
        self.assertEqual(
            qu.smod_sym_coordinate(Coordinate([-2, -2, -2, -2]), size).to_list(),
            [0, 0, 0, 0],
        )

    def test_middle_mod_coordinate_is_between_the_inputs(self):
        # middle_mod returns the representative of the shorter arc between x and
        # y, so it must lie in the interval spanned by mod(x) and mod(y).
        size = Coordinate([8, 4, 4, 4])
        got = qu.middle_mod_coordinate(
            Coordinate([0, 0, 0, 0]), Coordinate([5, 1, 1, 1]), size
        )
        self.assertEqual(got.to_list(), [7, 0, 0, 0])

    def test_mod_coordinate_d_floors_towards_zero_for_positives(self):
        size = CoordinateD([2.0, 2.0, 2.0, 2.0])
        got = qu.mod_coordinate_d(CoordinateD([-1.5, -2.0, 3.1, 4.0]), size)
        self.assert_close_arrays(got.to_list(), [0.5, 0.0, 1.1, 0.0])

    def test_smod_coordinate_d_is_centered(self):
        size = CoordinateD([2.0, 2.0, 2.0, 2.0])
        got = qu.smod_coordinate_d(CoordinateD([-1.5, -2.0, 3.1, 4.0]), size)
        self.assert_close_arrays(got.to_list(), [0.5, 0.0, -0.9, 0.0])

### -------------------------------------------------------------------

class TestCoordinateD(QlatUtilsTestCase):
    """The floating-point coordinate type."""

    def test_default_is_the_origin(self):
        self.assertEqual(CoordinateD().to_list(), [0.0, 0.0, 0.0, 0.0])

    def test_construction_and_conversion(self):
        x = CoordinateD([1.5, 2, 3, 4])
        self.assertEqual(x.to_list(), [1.5, 2.0, 3.0, 4.0])
        self.assertEqual(
            x.to_tuple(),
            (
                1.5,
                2.0,
                3.0,
                4.0,
            ),
        )
        self.assertEqual(len(x), 4)

    def test_construction_from_an_integer_coordinate(self):
        x = CoordinateD(Coordinate([1, 2, 3, 4]))
        self.assertEqual(x.to_list(), [1.0, 2.0, 3.0, 4.0])

    def test_to_numpy_is_float64(self):
        arr = CoordinateD([1.5, 2, 3, 4]).to_numpy()
        self.assertEqual(arr.dtype, np.float64)
        np.testing.assert_array_equal(arr, [1.5, 2.0, 3.0, 4.0])

    def test_numpy_buffer_protocol(self):
        x = CoordinateD([1.5, 2.0, 3.0, 4.0])
        arr = np.asarray(x)
        np.testing.assert_array_equal(arr, [1.5, 2.0, 3.0, 4.0])
        self.assertTrue(arr.flags.owndata, "np.asarray(CoordinateD) is a copy")
        arr[0] = 9.0
        self.assertEqual(x[0], 1.5)

    def test_arithmetic(self):
        a = CoordinateD([1.0, 2.0, 3.0, 4.0])
        b = CoordinateD([0.5, 0.5, 0.5, 0.5])
        self.assertEqual((a + b).to_list(), [1.5, 2.5, 3.5, 4.5])
        self.assertEqual((a - b).to_list(), [0.5, 1.5, 2.5, 3.5])
        self.assertEqual((a * 2).to_list(), [2.0, 4.0, 6.0, 8.0])
        self.assertEqual((2 * a).to_list(), [2.0, 4.0, 6.0, 8.0])
        self.assertEqual((-a).to_list(), [-1.0, -2.0, -3.0, -4.0])

    def test_coordinatewise_multiplication_and_division(self):
        a = CoordinateD([1.0, 2.0, 3.0, 4.0])
        b = CoordinateD([2.0, 2.0, 2.0, 2.0])
        self.assertEqual((a * b).to_list(), [2.0, 4.0, 6.0, 8.0])
        self.assertEqual((a / b).to_list(), [0.5, 1.0, 1.5, 2.0])

    def test_sqr_is_the_dot_product(self):
        x = CoordinateD([1.5, 2.0, 3.0, 4.0])
        self.assert_close_arrays(x.sqr(), 1.5**2 + 2.0**2 + 3.0**2 + 4.0**2)

    def test_equality_and_hash(self):
        a = CoordinateD([1.5, 2.0, 3.0, 4.0])
        b = CoordinateD([1.5, 2.0, 3.0, 4.0])
        self.assertEqual(a, b)
        self.assertEqual(hash(a), hash(b))
        self.assertNotEqual(a, CoordinateD([1.5, 2.0, 3.0, 4.5]))

    def test_the_origin_is_truthy(self):
        self.assertTrue(CoordinateD())
        self.assertTrue(CoordinateD([0.0, 0.0, 0.0, 0.0]))

    def test_copy_and_pickle(self):
        import pickle
        #
        x = CoordinateD([1.5, 2.5, 3.5, 4.5])
        self.assertEqual(x.copy(), x)
        self.assertEqual(copy.deepcopy(x), x)
        self.assertEqual(pickle.loads(pickle.dumps(x)), x)

    def test_setitem_and_getitem(self):
        x = CoordinateD()
        x[0] = 2.5
        x[-1] = 9.0
        self.assertEqual(x.to_list(), [2.5, 0.0, 0.0, 9.0])

### -------------------------------------------------------------------

@unittest.skipUnless(HAS_REF, _NO_REF_REASON)
class TestCoordinateParity(QlatUtilsTestCase):
    """``Coordinate``/``CoordinateD`` against the pure-NumPy ``qlat_ref``."""

    def test_integer_coordinate_values_match(self):
        for raw in ([0, 0, 0, 0], [1, 2, 3, 4], [-1, -2, -3, -4], [7, 0, -7, 3]):
            with self.subTest(raw=raw):
                ours = Coordinate(raw)
                theirs = qr.Coordinate(raw)
                self.assertEqual(ours.to_list(), theirs.to_list())
                self.assertEqual(len(ours), len(theirs))
                np.testing.assert_array_equal(np.asarray(ours), np.asarray(theirs))

    def test_integer_coordinate_arithmetic_matches(self):
        a = [3, 1, 4, 1]
        b = [2, 7, 1, 8]
        self.assertEqual(
            (Coordinate(a) + Coordinate(b)).to_list(),
            (qr.Coordinate(a) + qr.Coordinate(b)).to_list(),
        )
        self.assertEqual(
            (Coordinate(a) - Coordinate(b)).to_list(),
            (qr.Coordinate(a) - qr.Coordinate(b)).to_list(),
        )
        self.assertEqual(
            (Coordinate(a) * 3).to_list(),
            (qr.Coordinate(a) * 3).to_list(),
        )
        self.assertEqual(
            (-Coordinate(a)).to_list(),
            (-qr.Coordinate(a)).to_list(),
        )

    def test_integer_coordinate_geometry_matches(self):
        x = Coordinate([2, 3, 5, 7])
        y = qr.Coordinate([2, 3, 5, 7])
        self.assertEqual(x.sqr(), y.sqr())
        self.assertEqual(x.r_sqr(), y.r_sqr())
        self.assertEqual(x.volume(), y.volume())
        self.assertEqual(x.spatial_volume(), y.spatial_volume())

    def test_index_maps_match(self):
        size = Coordinate(TOTAL_SITE)
        size_ref = qr.Coordinate(TOTAL_SITE)
        for index in range(size.volume()):
            with self.subTest(index=index):
                # qlat_ref returns a Coordinate that compares by value; qlat_utils
                # returns one too, so compare the component lists (qlat_ref's
                # ArrayBridge __eq__ is array-valued, hence not a plain bool).
                self.assertEqual(
                    qu.coordinate_from_index(index, size).to_list(),
                    qr.rng.coordinate_from_index(index, size_ref),
                )
                x = qu.coordinate_from_index(index, size)
                self.assertEqual(
                    qu.index_from_coordinate(x, size),
                    qr.rng.index_from_coordinate(x, size_ref),
                )

    def test_float_coordinate_matches(self):
        # qlat_ref has no CoordinateD type, so the floating-point type is only
        # checked for self-consistency (see TestCoordinateD); there is no
        # reference counterpart to compare against.
        raw = [1.5, -2.25, 3.0, 4.75]
        ours = CoordinateD(raw)
        self.assert_close_arrays(ours.to_list(), raw)
        self.assert_close_arrays(ours.sqr(), sum(component**2 for component in raw))

    def test_hash_agrees_for_equal_values(self):
        # Both packages hash the four components; equality must survive as a
        # dict key in either one.
        self.assertEqual(
            hash(Coordinate([1, 2, 3, 4])),
            hash(qr.Coordinate([1, 2, 3, 4])),
        )

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
