"""Focused validation of the erased Field FFT and split/merge APIs.\n
These tests exercise the public Python surface after the Field-erased FFT
implementation and SelectedShuffle full-field path landed:\n
- FFT sign, axes (full/spatial/custom), normalization and mode 0/1;
- RealD/RealF expansion to ComplexD/ComplexF with preserved multiplicity;
- AdjointColorMatrix/F real expansion to ComplexD/ComplexF with multiplicity
  multiplied by the 64 real matrix entries;
- the six complex composite families in double and float precision;
- mixed-multiplicity batches and validation/error taxonomy;
- Field-based split/merge over the full Field dtype matrix, including float
  composites and coordinate fields, overwrite semantics and errors.\n
They are rank-aware (all comparisons go through a global gather) and run
without skips.  The separate pure-Python reference parity suite covers the
existing CGFHMC integration; the C++ contract and MPI example cover the erased
C++ signatures and the SelectedShuffle full-field plan directly.
"""

import gc
import unittest

import numpy as np

import qlat as q

from .helpers import begin_mpi_once, get_geometry

DOUBLE_EPS = 1e-10
FLOAT_EPS = 5e-4
ADJOINT_REAL_COMPONENTS = 64

COMPLEX_COMPOSITES = (
    "ColorMatrix",
    "WilsonMatrix",
    "NonRelWilsonMatrix",
    "IsospinMatrix",
    "SpinMatrix",
    "WilsonVector",
)

FIELD_DTYPES = (
    "ComplexD",
    "ComplexF",
    "RealD",
    "RealF",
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
    "Long",
    "Int",
    "Char",
    "Coordinate",
    "CoordinateD",
)

UNSUPPORTED_FFT_DTYPES = (
    "Long",
    "Int",
    "Char",
    "Coordinate",
    "CoordinateD",
)

def setUpModule():
    begin_mpi_once()

class FftTestBase(unittest.TestCase):
    def setUp(self):
        begin_mpi_once()
        self.geo, _ = get_geometry()
        self.total_site = tuple(int(x) for x in self.geo.total_site.to_list())
        self.local_volume = int(self.geo.local_volume)

    def other_geometry(self):
        """Return a valid geometry with a different total_site extent."""
        total_site = list(self.total_site)
        total_site[0] = total_site[0] * 2
        return q.Geometry(q.Coordinate(total_site))

    def gather_components(self, field, mult, dtype=np.complex128):
        raw = np.asarray(field, dtype=dtype).reshape(self.local_volume, mult)
        out = np.zeros((mult,) + self.total_site, dtype=dtype)
        for local_index in range(self.local_volume):
            xg = self.geo.coordinate_g_from_l(
                self.geo.coordinate_from_index(local_index)
            )
            coord = tuple(int(x) for x in xg.to_list())
            out[(slice(None),) + coord] = raw[local_index, :]
        return q.glb_sum(out)

    def gather_adjoint_components(self, field, n_components):
        raw = np.asarray(field, dtype=np.float64).reshape(
            self.local_volume, n_components
        )
        out = np.zeros((n_components,) + self.total_site, dtype=np.float64)
        for local_index in range(self.local_volume):
            xg = self.geo.coordinate_g_from_l(
                self.geo.coordinate_from_index(local_index)
            )
            coord = tuple(int(x) for x in xg.to_list())
            out[(slice(None),) + coord] = raw[local_index, :]
        return q.glb_sum(out)

    def ref_fft(self, arr, dirs, forwards, normalizing):
        out = np.asarray(arr, dtype=np.complex128).copy()
        for direction, is_forward in zip(dirs, forwards):
            axis = direction + 1
            if is_forward:
                out = np.fft.fft(out, axis=axis)
            else:
                out = np.fft.ifft(out, axis=axis) * self.total_site[direction]
        if normalizing and dirs:
            scale = 1.0
            for direction in dirs:
                scale *= self.total_site[direction]
            out = out / np.sqrt(scale)
        return out

    def max_difference(self, got, ref):
        self.assertEqual(got.shape, ref.shape)
        return float(np.max(np.abs(got - ref)))

    def make_field(self, dtype, mult, seed):
        field = q.Field(dtype, self.geo, mult)
        field.set_rand(q.RngState(seed))
        return field

    def fill_raw(self, field):
        arr = np.asarray(field)
        vals = np.arange(arr.size, dtype=np.float64).reshape(arr.shape) % 97
        if arr.dtype.kind == "c":
            arr[...] = vals + 1j * ((vals * 7 + 3) % 89)
        elif arr.dtype.kind == "f":
            arr[...] = vals
        else:
            arr[...] = vals.astype(arr.dtype)

    def zero_field(self, dtype, mult=1):
        field = q.Field(dtype, self.geo, mult)
        np.asarray(field)[...] = 0
        return field

    def assert_fft_matches(self, field, dirs, forwards, normalizing, eps):
        mult = field.multiplicity
        input_dtype = field.dtype
        is_real = input_dtype in (q.DataType.RealD, q.DataType.RealF)
        base_np = np.complex128
        arr = self.gather_components(field, mult, base_np)
        before = np.asarray(field).copy()
        fft = q.FastFourierTransform(
            list(zip(dirs, forwards)), is_normalizing=normalizing
        )
        out = fft * field
        self.assertTrue(
            np.array_equal(np.asarray(field), before), "FFT must not mutate input"
        )
        expected_dtype = (
            q.DataType.ComplexD
            if input_dtype in (q.DataType.ComplexD, q.DataType.RealD)
            else q.DataType.ComplexF
        )
        self.assertEqual(out.dtype, expected_dtype)
        self.assertEqual(out.multiplicity, mult)
        self.assertEqual(out.geo, self.geo)
        if is_real:
            self.assertIn(out.dtype, (q.DataType.ComplexD, q.DataType.ComplexF))
        got = self.gather_components(out, mult, base_np)
        ref = self.ref_fft(arr, dirs, forwards, normalizing)
        self.assertLessEqual(
            self.max_difference(got, ref),
            eps,
            f"dtype={input_dtype} mult={mult} dirs={dirs} "
            f"forwards={forwards} normalizing={normalizing}",
        )
        return out

class TestFftConvention(FftTestBase):
    def axis_cases(self):
        return [
            ([0, 1, 2, 3], [True, True, True, True]),
            ([0, 1, 2, 3], [False, False, False, False]),
            ([0, 1, 2], [True, True, True]),
            ([0, 1, 2], [False, False, False]),
            ([0, 2], [True, False]),
            ([3, 0], [False, True]),
            ([1], [True]),
            ([2, 2], [True, False]),
            ([], []),
        ]

    def test_complex_sign_axes_and_normalization(self):
        for dtype, eps in (
            (q.DataType.ComplexD, DOUBLE_EPS),
            (q.DataType.ComplexF, FLOAT_EPS),
        ):
            for mult in (1, 2):
                field = self.make_field(dtype, mult, f"fft-conv-{dtype}-{mult}")
                for dirs, forwards in self.axis_cases():
                    for normalizing in (False, True):
                        with self.subTest(
                            dtype=dtype,
                            mult=mult,
                            dirs=dirs,
                            forwards=forwards,
                            normalizing=normalizing,
                        ):
                            self.assert_fft_matches(
                                field, dirs, forwards, normalizing, eps
                            )

    def test_mode_fft_zero_and_one(self):
        for dtype, eps in (
            (q.DataType.ComplexD, 1e-14),
            (q.DataType.ComplexF, 1e-12),
        ):
            field = self.make_field(dtype, 2, f"fft-mode-{dtype}")
            out0 = q.mk_fft(True, is_normalizing=True, mode_fft=0) * field
            out1 = q.mk_fft(True, is_normalizing=True, mode_fft=1) * field
            self.assertLessEqual(q.qnorm(out1[:] - out0[:]), eps)

    def test_real_expansion_preserves_multiplicity(self):
        for dtype, expected, eps in (
            (q.DataType.RealD, q.DataType.ComplexD, DOUBLE_EPS),
            (q.DataType.RealF, q.DataType.ComplexF, FLOAT_EPS),
        ):
            for mult in (1, 2, 3):
                with self.subTest(dtype=dtype, mult=mult):
                    field = self.make_field(dtype, mult, f"fft-real-{dtype}-{mult}")
                    out = self.assert_fft_matches(
                        field,
                        [0, 1, 2, 3],
                        [True, True, True, True],
                        True,
                        eps,
                    )
                    self.assertEqual(out.dtype, expected)
                    self.assertEqual(out.multiplicity, mult)
                    # A normalized forward/backward pair restores the real
                    # input as a ComplexD/ComplexF field with zero imaginary part.
                    back = (
                        q.FastFourierTransform(
                            [(d, False) for d in (0, 1, 2, 3)],
                            is_normalizing=True,
                        )
                        * out
                    )
                    self.assertEqual(back.dtype, expected)
                    self.assertEqual(back.multiplicity, mult)
                    got = self.gather_components(back, mult, np.complex128)
                    orig = self.gather_components(field, mult, np.complex128)
                    self.assertLessEqual(self.max_difference(got.real, orig.real), eps)
                    self.assertLessEqual(float(np.max(np.abs(got.imag))), eps)

    def test_adjoint_real_expansion(self):
        for name, expected_dtype, eps in (
            ("AdjointColorMatrix", q.DataType.ComplexD, DOUBLE_EPS),
            ("AdjointColorMatrixF", q.DataType.ComplexF, FLOAT_EPS),
        ):
            dtype = getattr(q.DataType, name)
            for mult in (1, 2):
                with self.subTest(dtype=name, mult=mult):
                    field = q.Field(dtype, self.geo, mult)
                    raw = np.asarray(field)
                    vals = np.arange(raw.size, dtype=np.float64).reshape(raw.shape)
                    raw[...] = (vals % 97).astype(raw.dtype)
                    # Drop the host view before the FFT compute may convert
                    # the field storage in place to Acc (CUDA/HIP builds).
                    del raw
                    before = np.asarray(field).copy()
                    n_components = mult * ADJOINT_REAL_COMPONENTS
                    input_real = self.gather_adjoint_components(field, n_components)
                    # Empty-dir transform is the real expansion itself:
                    # zero imaginary parts in the C-order (mult, 8, 8) flatten.
                    expanded = q.FastFourierTransform([]) * field
                    self.assertEqual(expanded.dtype, expected_dtype)
                    self.assertEqual(expanded.multiplicity, n_components)
                    self.assertEqual(expanded.geo, self.geo)
                    expanded_arr = self.gather_components(
                        expanded, n_components, np.complex128
                    )
                    self.assertLessEqual(float(np.max(np.abs(expanded_arr.imag))), eps)
                    self.assertLessEqual(
                        self.max_difference(expanded_arr.real, input_real), eps
                    )
                    # Componentwise FFT of every real matrix entry.
                    out = q.mk_fft(True, is_normalizing=True) * field
                    self.assertEqual(out.dtype, expected_dtype)
                    self.assertEqual(out.multiplicity, n_components)
                    self.assertEqual(out.geo, self.geo)
                    self.assertTrue(
                        np.array_equal(np.asarray(field), before),
                        "Adjoint FFT must not mutate input",
                    )
                    got = self.gather_components(out, n_components, np.complex128)
                    ref = self.ref_fft(input_real, [0, 1, 2, 3], [True] * 4, True)
                    self.assertLessEqual(self.max_difference(got, ref), eps)
                    back = (
                        q.FastFourierTransform(
                            [(d, False) for d in (0, 1, 2, 3)],
                            is_normalizing=True,
                        )
                        * out
                    )
                    self.assertEqual(back.dtype, expected_dtype)
                    self.assertEqual(back.multiplicity, n_components)
                    back_arr = self.gather_components(back, n_components, np.complex128)
                    self.assertLessEqual(float(np.max(np.abs(back_arr.imag))), eps)
                    self.assertLessEqual(
                        self.max_difference(back_arr.real, input_real), eps
                    )
        # Adjoint batches may mix multiplicities, but not dtypes (existing
        # Python same-dtype rule).
        fa = q.Field(q.DataType.AdjointColorMatrix, self.geo, 1)
        fb = q.Field(q.DataType.AdjointColorMatrix, self.geo, 2)
        np.asarray(fa)[...] = 0
        np.asarray(fb)[...] = 0
        outs = q.mk_fft(True, is_normalizing=True) * [fa, fb]
        self.assertEqual([o.dtype for o in outs], [q.DataType.ComplexD] * 2)
        self.assertEqual(
            [o.multiplicity for o in outs],
            [ADJOINT_REAL_COMPONENTS, 2 * ADJOINT_REAL_COMPONENTS],
        )
        complex_field = self.zero_field(q.DataType.ComplexD)
        with self.assertRaises(TypeError):
            q.mk_fft(True) * [fa, complex_field]

    def test_complex_composites_preserve_dtype_and_multiplicity(self):
        for base_name, base_dtype, eps in (
            ("D", q.DataType.ComplexD, DOUBLE_EPS),
            ("F", q.DataType.ComplexF, FLOAT_EPS),
        ):
            for name in COMPLEX_COMPOSITES:
                composite_name = name if base_name == "D" else name + "F"
                dtype = getattr(q.DataType, composite_name)
                for mult in (1, 2) if name in ("ColorMatrix", "WilsonMatrix") else (1,):
                    with self.subTest(dtype=composite_name, mult=mult):
                        probe = q.Field(dtype, self.geo, 1)
                        base_probe = probe.reinterpret(base_dtype)
                        n_components = int(base_probe.multiplicity)
                        base = q.Field(base_dtype, self.geo, n_components * mult)
                        base.set_rand(
                            q.RngState(f"fft-composite-{composite_name}-{mult}")
                        )
                        field = base.reinterpret(dtype)
                        before = np.asarray(base).copy()
                        out = q.mk_fft(True, is_normalizing=True) * field
                        self.assertTrue(np.array_equal(np.asarray(base), before))
                        self.assertEqual(out.dtype, dtype)
                        self.assertEqual(out.multiplicity, mult)
                        self.assertEqual(out.geo, self.geo)
                        out_base = out.reinterpret(base_dtype)
                        got = self.gather_components(
                            out_base, n_components * mult, np.complex128
                        )
                        arr = self.gather_components(
                            base, n_components * mult, np.complex128
                        )
                        ref = self.ref_fft(arr, [0, 1, 2, 3], [True] * 4, True)
                        self.assertLessEqual(self.max_difference(got, ref), eps)

    def test_mixed_multiplicity_batch(self):
        field0 = self.make_field(q.DataType.ComplexD, 1, "fft-batch-0")
        field3 = self.make_field(q.DataType.ComplexD, 3, "fft-batch-3")
        arr0 = self.gather_components(field0, 1)
        arr3 = self.gather_components(field3, 3)
        outs = q.mk_fft(True, is_normalizing=True) * [field0, field3]
        self.assertIsInstance(outs, list)
        self.assertEqual(len(outs), 2)
        self.assertEqual(outs[0].multiplicity, 1)
        self.assertEqual(outs[1].multiplicity, 3)
        ref0 = self.ref_fft(arr0, [0, 1, 2, 3], [True] * 4, True)
        ref3 = self.ref_fft(arr3, [0, 1, 2, 3], [True] * 4, True)
        self.assertLessEqual(
            self.max_difference(self.gather_components(outs[0], 1), ref0),
            DOUBLE_EPS,
        )
        self.assertLessEqual(
            self.max_difference(self.gather_components(outs[1], 3), ref3),
            DOUBLE_EPS,
        )

    def test_list_and_empty_dir_conventions(self):
        field = self.make_field(q.DataType.ComplexD, 2, "fft-list")
        before = np.asarray(field).copy()
        outs = q.mk_fft(True, is_normalizing=True) * [field, field]
        self.assertIsInstance(outs, list)
        self.assertEqual(len(outs), 2)
        self.assertTrue(np.array_equal(np.asarray(field), before))
        self.assertEqual(q.mk_fft(True) * [], [])
        copied = q.FastFourierTransform([]) * field
        self.assertTrue(np.array_equal(np.asarray(copied), before))

    def test_wrapper_shallow_handles_and_outputs(self):
        """Cython FFT wrapper keeps input handles untouched and output
        wrappers independent across same-dtype and dtype-changing results."""
        cases = (
            ("ComplexD", q.DataType.ComplexD, [0, 1, 2, 3], True),
            ("ComplexD-empty", q.DataType.ComplexD, [], False),
            ("RealD", q.DataType.RealD, [0, 1, 2], True),
            ("RealD-empty", q.DataType.RealD, [], False),
            ("Adjoint", q.DataType.AdjointColorMatrix, [0, 1, 2, 3], True),
            ("Adjoint-empty", q.DataType.AdjointColorMatrix, [], False),
        )
        for label, dtype, dirs, normalizing in cases:
            with self.subTest(case=label):
                field = q.Field(dtype, self.geo, 2)
                self.fill_raw(field)
                before = np.asarray(field).copy()
                dtype_before = field.dtype
                mult_before = field.multiplicity
                geo_before = field.geo
                fft = q.FastFourierTransform(
                    [(d, True) for d in dirs], is_normalizing=normalizing
                )
                out = fft * field
                self.assertIsInstance(out, q.Field)
                self.assertIsNot(out, field)
                self.assertEqual(field.dtype, dtype_before)
                self.assertEqual(field.multiplicity, mult_before)
                self.assertEqual(field.geo, geo_before)
                self.assertTrue(
                    np.array_equal(np.asarray(field), before),
                    "FFT wrapper must not mutate input field",
                )
                out_arr = np.asarray(out).copy()
                del out
                self.assertTrue(
                    np.array_equal(np.asarray(field), before),
                    "dropping result must not affect input field",
                )
                out2 = fft * field
                self.assertTrue(np.array_equal(np.asarray(out2), out_arr))
                self.assertTrue(np.array_equal(np.asarray(field), before))
                if out2.dtype == field.dtype:
                    np.asarray(out2)[...] += 1
                    self.assertTrue(
                        np.array_equal(np.asarray(field), before),
                        "mutating result must not affect input field",
                    )

    def test_acc_output_followup_and_explicit_host_write(self):
        """FFT outputs are Acc on CUDA/HIP builds and stay usable for following
        compute/split/merge without a stale host side, and an explicit host
        write through a numpy view is seen by a following FFT."""
        fft = q.FastFourierTransform(
            [(0, True), (1, True), (2, True), (3, True)],
            is_normalizing=True,
        )
        field = self.make_field(q.DataType.ComplexD, 4, "both-host-sync")
        # A C++ compute write on the Acc result must not be overwritten by a
        # stale host side when a following FFT consumes it.
        out = fft * field
        out *= 0.0
        res = fft * out
        self.assertEqual(float(np.max(np.abs(np.asarray(res)))), 0.0)
        # split/merge consume the same fresh Acc side.
        out = fft * field
        out *= 0.0
        parts = [q.Field(q.DataType.ComplexD, self.geo, 1) for _ in range(2)]
        q.split_fields(parts, out)
        for part in parts:
            self.assertEqual(float(np.max(np.abs(np.asarray(part)))), 0.0)
        merged = q.Field(q.DataType.ComplexD, self.geo, 4)
        q.merge_fields(merged, parts)
        self.assertEqual(float(np.max(np.abs(np.asarray(merged)))), 0.0)
        # Explicit host write through the numpy buffer then FFT.  Reading the
        # buffer auto-converts the Acc output to Cpu; release the view before
        # the FFT may convert the Cpu storage back to Acc.
        out = fft * field
        host = np.asarray(out)
        host[...] = (
            np.arange(host.size, dtype=np.float64).reshape(host.shape) % 13
        ) + 0.5j
        host_copy = host.copy()
        del host
        gc.collect()
        self.assertEqual(out.view_count, 0)
        res = fft * out
        ref_in = q.Field(q.DataType.ComplexD, self.geo, 4)
        np.asarray(ref_in)[...] = host_copy
        ref_res = fft * ref_in
        self.assertLessEqual(
            float(np.max(np.abs(np.asarray(res) - np.asarray(ref_res)))),
            DOUBLE_EPS,
        )

class TestFftErrors(FftTestBase):
    def test_unsupported_field_types_raise_value_error(self):
        for name in UNSUPPORTED_FFT_DTYPES:
            dtype = getattr(q.DataType, name, None)
            self.assertIsNotNone(dtype, f"missing DataType.{name}")
            with self.subTest(dtype=name):
                field = self.zero_field(dtype)
                with self.assertRaises(ValueError):
                    q.mk_fft(True) * field

    def test_mixed_dtype_batch_raises_type_error(self):
        field_d = self.zero_field(q.DataType.ComplexD)
        field_f = self.zero_field(q.DataType.ComplexF)
        with self.assertRaises(TypeError):
            q.mk_fft(True) * [field_d, field_f]

    def test_mixed_geometry_batch_raises_value_error(self):
        geo2 = self.other_geometry()
        field0 = self.zero_field(q.DataType.ComplexD)
        field1 = q.Field(q.DataType.ComplexD, geo2, 1)
        np.asarray(field1)[...] = 0
        with self.assertRaises(ValueError):
            q.mk_fft(True) * [field0, field1]

    def test_uninitialized_and_non_field_inputs(self):
        with self.assertRaises(ValueError):
            q.mk_fft(True) * q.Field(q.DataType.ComplexD)
        with self.assertRaises(TypeError):
            q.mk_fft(True) * 3
        with self.assertRaises(TypeError):
            q.mk_fft(True) * [self.zero_field(q.DataType.ComplexD), 3]

class TestSplitMerge(FftTestBase):
    def test_split_merge_roundtrip_all_field_dtypes(self):
        for name in FIELD_DTYPES:
            dtype = getattr(q.DataType, name, None)
            self.assertIsNotNone(dtype, f"missing DataType.{name}")
            with self.subTest(dtype=name):
                field = q.Field(dtype, self.geo, 4)
                self.fill_raw(field)
                before = np.asarray(field).copy()
                parts = [q.Field(dtype, self.geo, 7) for _ in range(2)]
                q.split_fields(parts, field)
                self.assertEqual(len(parts), 2)
                for part in parts:
                    self.assertEqual(part.dtype, dtype)
                    self.assertEqual(part.multiplicity, 2)
                    self.assertEqual(part.geo, self.geo)
                self.assertTrue(np.array_equal(np.asarray(field), before))
                merged = q.Field(dtype, self.geo, 9)
                self.fill_raw(merged)
                q.merge_fields(merged, parts)
                self.assertEqual(merged.dtype, dtype)
                self.assertEqual(merged.multiplicity, 4)
                self.assertEqual(merged.geo, self.geo)
                self.assertTrue(np.array_equal(np.asarray(merged), before))

    def test_split_component_mapping_and_prepopulated_outputs(self):
        field = q.Field(q.DataType.ComplexD, self.geo, 4)
        field.set_rand(q.RngState("split-map"))
        raw = np.asarray(field).copy()
        parts = [q.Field(q.DataType.ComplexD, self.geo, 1) for _ in range(2)]
        q.split_fields(parts, field)
        self.assertTrue(np.array_equal(np.asarray(parts[0]), raw[:, 0:2]))
        self.assertTrue(np.array_equal(np.asarray(parts[1]), raw[:, 2:4]))
        # Outputs are independent of the input and of each other.
        parts[0][:] = 0
        self.assertTrue(np.array_equal(np.asarray(field), raw))
        # Pre-populated outputs with other geometry/multiplicity are replaced.
        geo2 = self.other_geometry()
        prepop = [
            q.Field(q.DataType.ComplexD, self.geo, 7),
            q.Field(q.DataType.ComplexD, geo2, 5),
        ]
        q.split_fields(prepop, field)
        for part in prepop:
            self.assertEqual(part.geo, self.geo)
            self.assertEqual(part.multiplicity, 2)

    def test_merge_fields_overwrite_and_mismatch(self):
        field = self.make_field(q.DataType.ComplexD, 4, "merge-overwrite")
        parts = [q.Field(q.DataType.ComplexD, self.geo, 1) for _ in range(2)]
        q.split_fields(parts, field)
        for geo2 in (self.geo, self.other_geometry()):
            out = q.Field(q.DataType.ComplexD, geo2, 99)
            out.set_rand(q.RngState("merge-out"))
            q.merge_fields(out, parts)
            self.assertEqual(out.geo, self.geo)
            self.assertEqual(out.multiplicity, 4)
            self.assertTrue(np.array_equal(np.asarray(out), np.asarray(field)))

    def test_merge_fields_ms_and_mk_merged(self):
        field0 = q.Field(q.DataType.ComplexD, self.geo, 2)
        field0.set_rand(q.RngState("ms-0"))
        field1 = q.Field(q.DataType.ComplexD, self.geo, 1)
        field1.set_rand(q.RngState("ms-1"))
        a = np.asarray(field0).copy()
        b = np.asarray(field1).copy()
        expected = np.stack([a[:, 1], b[:, 0], a[:, 0], b[:, 0]], axis=1)
        fms = [(field0, 1), (field1, 0), (field0, 0), (field1, 0)]
        out = q.Field(q.DataType.ComplexD, self.geo, 9)
        out.set_rand(q.RngState("ms-out"))
        q.merge_fields_ms(out, fms)
        self.assertEqual(out.multiplicity, 4)
        self.assertTrue(np.array_equal(np.asarray(out), expected))
        self.assertTrue(np.array_equal(np.asarray(field0), a))
        self.assertTrue(np.array_equal(np.asarray(field1), b))
        constructed = q.mk_merged_fields_ms(fms)
        self.assertEqual(constructed.dtype, q.DataType.ComplexD)
        self.assertEqual(constructed.geo, self.geo)
        self.assertEqual(constructed.multiplicity, 4)
        self.assertTrue(np.array_equal(np.asarray(constructed), expected))

    def test_split_merge_error_taxonomy(self):
        field = self.make_field(q.DataType.ComplexD, 4, "sm-err")
        field3 = self.make_field(q.DataType.ComplexD, 3, "sm-err-3")
        field2c = self.make_field(q.DataType.ComplexF, 4, "sm-err-f")
        geo2 = self.other_geometry()
        field_geo2 = q.Field(q.DataType.ComplexD, geo2, 4)
        field_geo2.set_rand(q.RngState("sm-err-g2"))
        uninitialized = q.Field(q.DataType.ComplexD)
        cases_type_error = [
            ("split bad item", lambda: q.split_fields([1], field)),
            (
                "split dtype mismatch",
                lambda: q.split_fields([field2c], field),
            ),
            ("merge bad item", lambda: q.merge_fields(field, [1])),
            (
                "merge dtype mismatch",
                lambda: q.merge_fields(field, [field2c]),
            ),
            (
                "merge_ms bad pair",
                lambda: q.merge_fields_ms(field, [(field, 0), 3]),
            ),
            ("mk_merged bad pair", lambda: q.mk_merged_fields_ms([(field, 0), 3])),
        ]
        for label, fn in cases_type_error:
            with self.subTest(label=label), self.assertRaises(TypeError):
                fn()
        cases_value_error = [
            ("split empty list", lambda: q.split_fields([], field)),
            (
                "split non-divisible",
                lambda: q.split_fields(
                    [q.Field(q.DataType.ComplexD, self.geo, 1) for _ in range(2)],
                    field3,
                ),
            ),
            (
                "split uninitialized",
                lambda: q.split_fields(
                    [q.Field(q.DataType.ComplexD, self.geo, 1)], uninitialized
                ),
            ),
            ("merge empty list", lambda: q.merge_fields(field, [])),
            (
                "merge geometry mismatch",
                lambda: q.merge_fields(
                    q.Field(q.DataType.ComplexD, self.geo, 8),
                    [field_geo2, field],
                ),
            ),
            (
                "merge multiplicity mismatch",
                lambda: q.merge_fields(
                    q.Field(q.DataType.ComplexD, self.geo, 8), [field, field3]
                ),
            ),
            (
                "merge uninitialized input",
                lambda: q.merge_fields(
                    q.Field(q.DataType.ComplexD, self.geo, 8),
                    [field, uninitialized],
                ),
            ),
            (
                "merge_ms empty list",
                lambda: q.merge_fields_ms(field, []),
            ),
            (
                "merge_ms index out of range",
                lambda: q.merge_fields_ms(
                    field, [(q.Field(q.DataType.ComplexD, self.geo, 2), 2)]
                ),
            ),
            (
                "merge_ms negative index",
                lambda: q.merge_fields_ms(
                    field, [(q.Field(q.DataType.ComplexD, self.geo, 2), -1)]
                ),
            ),
            (
                "merge_ms geometry mismatch",
                lambda: q.merge_fields_ms(field, [(field, 0), (field_geo2, 0)]),
            ),
            (
                "merge_ms bad pair type",
                lambda: q.merge_fields_ms(field, [("not-a-field", 0)]),
            ),
            ("mk_merged empty list", lambda: q.mk_merged_fields_ms([])),
        ]
        for label, fn in cases_value_error:
            expected = TypeError if label == "merge_ms bad pair type" else ValueError
            with self.subTest(label=label), self.assertRaises(expected):
                fn()

if __name__ == "__main__":
    unittest.main()
