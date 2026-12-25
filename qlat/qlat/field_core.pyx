# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_core``
==========================\n
Private Cython leaf for the clean lattice-field core handle.  The public
pure-Python ``qlat.field.Field`` class subclasses ``FieldCore``; no public
classes or public field modules are imported here.
"""

from cpython.buffer cimport Py_buffer
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        ColorMatrix,
        ComplexD,
        Coordinate as CppCoordinate,
        DataView,
        MemType,
        ccpy_d,
        matrix_trace,
        pycc_d,
        )
from qlat_utils.coordinate cimport Coordinate as CoordinatePy
from qlat_utils.lat_data cimport LatData as LatDataPy
from qlat_utils.rng_state cimport RngState as RngStatePy
from qlat_utils.string_utils cimport as_bytes_std
from qlat_utils.types cimport (
        DataType,
        Buffer,
        data_type_from_enum,
        data_type_to_enum,
        mem_type_to_name,
        parse_mem_type_name,
        )
from .field_selection_core cimport (
        FieldSelectionCore,
        PointsSelectionCore,
        read_points_dist_type,
        share_field_selection,
        share_points_selection,
        show as show_points_dist_type,
        )
from .fields_io_core cimport (
        ShuffledFieldsReaderCore,
        ShuffledFieldsWriterCore,
        )
from .geometry cimport CppGeometry, Geometry as GeometryPy

cdef std_vector[ComplexD] _complex_vec_from_py(object arr) except *:
    cdef std_vector[ComplexD] vec = std_vector[ComplexD]()
    cdef Py_ssize_t i
    if arr is None:
        return vec
    for i in range(len(arr)):
        vec.push_back(ccpy_d(complex(arr[i])))
    return vec

cdef FieldPrecision _precision_arg(object precision) except *:
    cdef std_string p
    if precision is None:
        p = b"native"
    elif isinstance(precision, str):
        p = precision.encode()
    else:
        raise TypeError(
            f"field I/O: precision must be None, 'double' or 'float', got "
            f"{type(precision).__name__}"
        )
    return field_precision_from_string(p)

cdef FieldEndian _endian_arg(object endian) except *:
    cdef std_string e
    if not isinstance(endian, str):
        raise TypeError(
            f"field I/O: endian must be a str, got {type(endian).__name__}"
        )
    e = endian.encode()
    return field_endian_from_string(e)

cdef CppCoordinate _new_size_node_arg(object new_size_node) except *:
    cdef CoordinatePy value
    if new_size_node is None:
        return CppCoordinate()
    if not isinstance(new_size_node, CoordinatePy):
        raise TypeError(
            "field I/O: new_size_node must be a Coordinate or None, got "
            f"{type(new_size_node).__name__}"
        )
    value = <CoordinatePy>new_size_node
    return value.xx

cdef class FieldCore:
    """C++-backed handle core for a plain lattice field.\n
    ``__cinit__`` accepts (and ignores) public constructor arguments so that
    pure-Python subclasses can run their own ``__init__``; storage is
    initialized only by the explicit ``_init_from_geo`` primitive.
    """

    def __cinit__(self, *args, **kwargs):
        pass

    def set_mem_type(self, object mem_type):
        """Set the storage memory type; returns None.\n
        Accepts the C++ ``MemType`` names (``Cpu``/``Acc``/``Uvm``/``Both``/
        ``Comm``/``CommAcc``) and their lowercase names, case-insensitively.
        Changing the type while a host view is active raises ``BufferError``.
        """
        cdef MemType mt = parse_mem_type_name(mem_type)
        self.xx.set_mem_type(mt)
        return None

    def get_mem_type(self):
        """Return the current storage memory type as a lowercase name."""
        return mem_type_to_name(self.xx.get_mem_type())

    def _set_cpu_core(self):
        """Internal host-boundary helper: switch the storage to Cpu."""
        self.xx.set_mem_type(MemType.Cpu)
        return None

    @property
    def view_count(self):
        """Number of live host views pinned on the shared C++ memory slot."""
        return int(self.xx.get_view_count())

    def _init_from_geo(self, object dtype, object geo=None, int multiplicity=0):
        """Initialize or resize this field from a DataType and optional Geometry."""
        cdef CppDataType elem_type
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldCore: cannot re-initialize while a buffer view is active"
            )
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"FieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("FieldCore: multiplicity must be non-negative")
        elem_type = data_type_to_enum(<DataType>dtype)
        if not is_valid_field_elem_type(elem_type):
            raise ValueError(f"FieldCore: invalid field DataType {dtype!r}")
        if geo is None:
            self.xx = Field(elem_type)
        else:
            if not isinstance(geo, GeometryPy):
                raise TypeError(
                    "FieldCore: geo must be a Geometry or None, got "
                    f"{type(geo).__name__}"
                )
            self.xx = Field((<GeometryPy>geo).xx, multiplicity, elem_type)

    def _get_dtype(self):
        return data_type_from_enum(self.xx.elem_type)

    def _data_sig_view_dtype_core(self):
        return data_type_from_enum(
            field_data_sig_view_dtype(self.xx.elem_type)
        )

    def _is_initialized(self):
        return True if self.xx.is_initialized() else False

    def _get_multiplicity(self):
        return int(self.xx.get_multiplicity())

    def _get_n_sites(self):
        return int(self.xx.get_n_sites())

    def _get_sizeof_m(self):
        return int(self.xx.get_sizeof_m())

    def _get_geo(self):
        cdef GeometryPy geo = GeometryPy()
        geo.xx = self.xx.get_geo()
        return geo

    def _adopt_core(self, FieldCore other):
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldCore: cannot adopt a handle while a buffer view is active"
            )
        self.xx = other.xx

    def _copy_core(self):
        cdef FieldCore out = FieldCore()
        out.xx = field_copy(self.xx)
        return out

    def _gt_apply_field_core(self, object gt):
        cdef FieldCore out = FieldCore()
        cdef FieldCore gt_c
        if not isinstance(gt, FieldCore):
            raise TypeError("GaugeTransform action: expected GaugeTransform")
        gt_c = <FieldCore>gt
        out._init_from_geo(
            self._get_dtype(), self._get_geo(), self._get_multiplicity()
        )
        if self._get_dtype() is DataType.WilsonMatrix:
            prop_apply_gauge_transformation(out.xx, self.xx, gt_c.xx)
        elif self._get_dtype() is DataType.WilsonVector:
            ff_apply_gauge_transformation(out.xx, self.xx, gt_c.xx)
        else:
            gf_apply_gauge_transformation(out.xx, self.xx, gt_c.xx, False)
        return out

    def _zeros_like_core(self):
        cdef FieldCore out = FieldCore()
        out.xx = field_zeros_like(self.xx)
        return out

    def _reinterpret_core(self, object dtype):
        cdef FieldCore out = FieldCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"FieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_reinterpret(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _astype_core(self, object dtype):
        cdef FieldCore out = FieldCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"FieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_astype(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _sqrt_core(self):
        cdef FieldCore out = FieldCore()
        out.xx = field_sqrt(self.xx)
        return out

    def _assign_core(self, object src):
        if isinstance(src, FieldCore):
            field_assign(self.xx, (<FieldCore>src).xx)
        elif isinstance(src, SelectedFieldCore):
            field_assign(self.xx, (<SelectedFieldCore>src).xx)
        elif isinstance(src, SelectedPointsCore):
            field_assign(self.xx, (<SelectedPointsCore>src).xx)
        else:
            raise TypeError(
                "FieldCore: assign source must be a field, got "
                f"{type(src).__name__}"
            )

    def _set_zero_core(self):
        set_zero(self.xx)

    def _save_gauge_field_core(self, object path):
        cdef bytes path_b = str(path).encode()
        return int(save_gauge_field(self.xx, path_b))

    def _load_gauge_field_core(self, object path):
        cdef bytes path_b = str(path).encode()
        return int(load_gauge_field(self.xx, path_b))

    def _save_gauge_transform_cps_core(self, object path):
        cdef bytes path_b = str(path).encode()
        return int(save_gauge_transform_cps(self.xx, path_b))

    def _load_gauge_transform_cps_core(self, object path):
        cdef bytes path_b = str(path).encode()
        return int(load_gauge_transform_cps(self.xx, path_b))

    def _set_g_rand_core(self, object rng, object sigma=0.5, object n_step=1):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                f"FieldCore: rng must be an RngState, got {type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        set_g_rand_color_matrix_field(
            self.xx, rng_c.xx, <RealD>float(sigma), <Int>int(n_step)
        )

    def _unitarize_core(self):
        unitarize(self.xx)

    def _su_projection_core(self, object tolerance=1.0e-8):
        gf_su_projection(self.xx, <RealD>float(tolerance))

    def _avg_plaq_core(self):
        return float(gf_avg_plaq(self.xx))

    def _avg_link_trace_core(self):
        return float(gf_avg_link_trace(self.xx))

    def _twist_boundary_at_boundary_core(self, object lmom=-0.5, object mu=3):
        twist_boundary_at_boundary(
            self.xx, <RealD>float(lmom), <Int>int(mu)
        )

    def _gt_compose_core(self, object other):
        cdef FieldCore other_c
        cdef FieldCore out = FieldCore()
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected a Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        out._init_from_geo(
            DataType.ColorMatrix, self._get_geo(), self._get_multiplicity()
        )
        gt_apply_gauge_transformation(out.xx, other_c.xx, self.xx)
        return out

    def _gf_apply_core(self, object other, bint is_dagger=False):
        cdef FieldCore other_c
        cdef FieldCore out = FieldCore()
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected a Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        out._init_from_geo(
            DataType.ColorMatrix, other_c._get_geo(),
            other_c._get_multiplicity()
        )
        gf_apply_gauge_transformation(
            out.xx, other_c.xx, self.xx, is_dagger
        )
        return out

    def _gt_invert_core(self):
        cdef FieldCore out = FieldCore()
        out._init_from_geo(
            DataType.ColorMatrix, self._get_geo(), self._get_multiplicity()
        )
        gt_invert(out.xx, self.xx)
        return out

    def _set_double_from_complex_core(self, object other):
        cdef FieldCore other_c
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        set_double_from_complex(self.xx, other_c.xx)

    def _set_complex_from_double_core(self, object other):
        cdef FieldCore other_c
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        set_complex_from_double(self.xx, other_c.xx)

    def _set_abs_from_complex_core(self, object other):
        cdef FieldCore other_c
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        set_abs_from_complex(self.xx, other_c.xx)

    def _set_ratio_double_core(self, object sf1, object sf2):
        cdef FieldCore sf1_c
        cdef FieldCore sf2_c
        if not isinstance(sf1, FieldCore) or not isinstance(sf2, FieldCore):
            raise TypeError("FieldCore: expected Field arguments")
        sf1_c = <FieldCore>sf1
        sf2_c = <FieldCore>sf2
        set_ratio_double(self.xx, sf1_c.xx, sf2_c.xx)

    def _assign_less_than_core(self, object field, object sf2):
        cdef FieldCore field_c
        cdef FieldCore sf2_c
        if not isinstance(field, FieldCore) or not isinstance(sf2, FieldCore):
            raise TypeError("FieldCore: expected Field arguments")
        field_c = <FieldCore>field
        sf2_c = <FieldCore>sf2
        less_than_double(field_c.xx, sf2_c.xx, self.xx)

    def _invert_double_core(self):
        invert_double(self.xx)

    def _multiply_double_core(self, object factor):
        cdef FieldCore factor_c
        if not isinstance(factor, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(factor).__name__}"
            )
        factor_c = <FieldCore>factor
        multiply_double(self.xx, factor_c.xx)

    def _avg_spatial_plaq_core(self):
        return float(gf_avg_spatial_plaq(self.xx))

    def _plaq_field_core(self):
        cdef FieldCore out = FieldCore()
        out._init_from_geo(DataType.RealD, None, 0)
        gf_plaq_field(out.xx, self.xx)
        return out

    def _make_tr_less_anti_herm_matrix_core(self):
        make_tr_less_anti_herm_matrix(self.xx)

    def _avg_wilson_loop_normalized_tr_core(self, int l, int t):
        cdef ColorMatrix tr = gf_avg_wilson_loop(self.xx, l, t)
        return float(pycc_d(matrix_trace(tr)).real / 3.0)

    def _gf_reduce_half_core(self):
        cdef FieldCore out = FieldCore()
        out._init_from_geo(DataType.ColorMatrix, None, 0)
        gf_reduce_half(out.xx, self.xx)
        return out

    def _gf_wilson_line_no_comm_core(
            self, int m, object gf_ext, object path, object path_n=None):
        cdef FieldCore gf_c
        cdef std_vector[Int] path_v = std_vector[Int]()
        cdef std_vector[Int] path_n_v = std_vector[Int]()
        cdef Py_ssize_t i
        if not isinstance(gf_ext, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field gf_ext, got {type(gf_ext).__name__}"
            )
        gf_c = <FieldCore>gf_ext
        for i in range(len(path)):
            path_v.push_back(int(path[i]))
        if path_n is None:
            gf_wilson_line_no_comm(self.xx, m, gf_c.xx, path_v)
        else:
            for i in range(len(path_n)):
                path_n_v.push_back(int(path_n[i]))
            gf_wilson_line_no_comm(
                self.xx, m, gf_c.xx, path_v, path_n_v
            )

    def _invert_dwf_qed_core(
            self, object gf1, double mass, double m5, int ls,
            object t_wick_phase_factor_arr=None, bint is_dagger=False,
            double stop_rsd=1e-8, long max_num_iter=50000):
        cdef FieldCore out = FieldCore()
        cdef FieldCore gf_c
        cdef std_vector[ComplexD] vec = _complex_vec_from_py(
            t_wick_phase_factor_arr
        )
        if not isinstance(gf1, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field gf1, got {type(gf1).__name__}"
            )
        gf_c = <FieldCore>gf1
        out._init_from_geo(DataType.ComplexD, None, 0)
        invert_dwf_qed(
            out.xx, self.xx, gf_c.xx, mass, m5, ls, vec, is_dagger,
            stop_rsd, max_num_iter
        )
        return out

    def _cg_with_m_dwf_qed_core(
            self, object gf1, double mass, double m5, int ls,
            object t_wick_phase_factor_arr=None, bint is_dagger=False,
            double stop_rsd=1e-8, long max_num_iter=50000):
        cdef FieldCore out = FieldCore()
        cdef FieldCore gf_c
        cdef std_vector[ComplexD] vec = _complex_vec_from_py(
            t_wick_phase_factor_arr
        )
        if not isinstance(gf1, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field gf1, got {type(gf1).__name__}"
            )
        gf_c = <FieldCore>gf1
        out._init_from_geo(DataType.ComplexD, None, 0)
        cg_with_m_dwf_qed(
            out.xx, self.xx, gf_c.xx, mass, m5, ls, vec, is_dagger,
            stop_rsd, max_num_iter
        )
        return out

    def _multiply_m_dwf_qed_core(
            self, object gf1, double mass, double m5, int ls,
            object t_wick_phase_factor_arr=None, bint is_dagger=False):
        cdef FieldCore out = FieldCore()
        cdef FieldCore gf_c
        cdef std_vector[ComplexD] vec = _complex_vec_from_py(
            t_wick_phase_factor_arr
        )
        if not isinstance(gf1, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field gf1, got {type(gf1).__name__}"
            )
        gf_c = <FieldCore>gf1
        out._init_from_geo(DataType.ComplexD, None, 0)
        multiply_m_dwf_qed(
            out.xx, self.xx, gf_c.xx, mass, m5, ls, vec, is_dagger
        )
        return out

    def _set_unit_core(self, object coef):
        set_unit(self.xx, ccpy_d(complex(coef)))

    def _crc32_core(self):
        return int(field_crc32(self.xx))

    def _iadd_core(self, object other):
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        py_field_iadd(self.xx, (<FieldCore>other).xx)

    def _isub_core(self, object other):
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        py_field_isub(self.xx, (<FieldCore>other).xx)

    def _imul_double_core(self, double factor):
        py_field_imul_double(self.xx, factor)

    def _imul_complex_core(self, object factor):
        py_field_imul_complex(self.xx, ccpy_d(complex(factor)))

    def _imul_real_field_core(self, object other):
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        py_field_imul_real_field(self.xx, (<FieldCore>other).xx)

    def _imul_complex_field_core(self, object other):
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        py_field_imul_complex_field(self.xx, (<FieldCore>other).xx)

    def _acc_selected_field_core(self, object other):
        cdef SelectedFieldCore other_c
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                f"FieldCore: expected SelectedField, got {type(other).__name__}"
            )
        other_c = <SelectedFieldCore>other
        if not other_c.xx.get_fsel().f_rank.initialized:
            raise ValueError("FieldCore: selected field selection is not initialized")
        acc_field(self.xx, other_c.xx, other_c.xx.get_fsel())

    def _acc_selected_points_core(self, object other):
        cdef SelectedPointsCore other_c
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                f"FieldCore: expected SelectedPoints, got {type(other).__name__}"
            )
        cdef PointsSelectionCore psel_c
        cdef GeometryPy geo
        other_c = <SelectedPointsCore>other
        psel_c = other_c._get_psel_core()
        if not psel_c.xx.initialized:
            raise ValueError("FieldCore: selected points selection is not initialized")
        if self.xx.is_initialized():
            geo = self._get_geo()
        else:
            geo = GeometryPy(psel_c._get_total_site())
        acc_field(self.xx, other_c.xx, geo.xx, psel_c.xx)

    def _set_rand_core(self, object rng, double upper=1.0, double lower=0.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                f"FieldCore: rng must be an RngState, got {type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        set_u_rand(self.xx, rng_c.xx, lower, upper)

    def _set_rand_g_core(self, object rng, double center=0.0, double sigma=1.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                f"FieldCore: rng must be an RngState, got {type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        set_g_rand(self.xx, rng_c.xx, center, sigma)

    def _qnorm_field_core(self):
        cdef GeometryPy geo = self._get_geo()
        cdef FieldCore out = FieldCore()
        out._init_from_geo(DataType.RealD, geo, 1)
        qnorm_field(out.xx, self.xx)
        return out

    def _glb_sum_core(self, object psel, object kind="sum", int t_dir=3):
        cdef PointsSelectionCore psel_c
        cdef SelectedPointsCore out = SelectedPointsCore()
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "FieldCore: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        psel_c = <PointsSelectionCore>psel
        out._init_from_psel(self._get_dtype(), psel_c, self._get_multiplicity())
        if kind == "sum":
            field_glb_sum(out.xx, self.xx)
        elif kind == "sum_tslice":
            field_glb_sum_tslice(out.xx, self.xx, t_dir)
        elif kind == "max":
            field_glb_max(out.xx, self.xx)
        elif kind == "min":
            field_glb_min(out.xx, self.xx)
        else:
            raise ValueError(f"FieldCore: unknown glb kind {kind!r}")
        # The C++ kernels reset the SelectedPoints selection; keep the
        # caller's selection attached to the returned result.
        out._share_psel_core(psel_c)
        return out

    def _shift_core(self, object shift=None, bint is_reflect=False):
        cdef CoordinatePy shift_c
        cdef GeometryPy geo = self._get_geo()
        cdef FieldCore out = FieldCore()
        if shift is None:
            if not is_reflect:
                return self._copy_core()
            shift_c = CoordinatePy()
        elif isinstance(shift, CoordinatePy):
            shift_c = <CoordinatePy>shift
        else:
            raise TypeError(
                f"FieldCore: shift must be a Coordinate or None, got "
                f"{type(shift).__name__}"
            )
        out._init_from_geo(self._get_dtype(), geo, self._get_multiplicity())
        field_shift(out.xx, self.xx, shift_c.xx)
        if is_reflect:
            reflect_field(out.xx)
        return out

    def _swap_core(self, object other):
        cdef FieldCore other_c
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        qswap(self.xx, other_c.xx)

    def _swap_cast_core(self, object other):
        cdef FieldCore other_c
        if not isinstance(other, FieldCore):
            raise TypeError(
                f"FieldCore: expected Field, got {type(other).__name__}"
            )
        other_c = <FieldCore>other
        if other_c._get_dtype() is not DataType.Char:
            raise ValueError("FieldCore._swap_cast_core requires a Char Field")
        qswap_cast(self.xx, other_c.xx)

    def _swap_sp_cast_core(self, object sp, object geo=None):
        cdef SelectedPointsCore sp_c
        cdef CppGeometry geo_new
        cdef GeometryPy out = GeometryPy()
        if not isinstance(sp, SelectedPointsCore):
            raise TypeError(
                "FieldCore: expected SelectedPoints, got "
                f"{type(sp).__name__}"
            )
        sp_c = <SelectedPointsCore>sp
        if sp_c._get_dtype() is not DataType.Char:
            raise ValueError(
                "FieldCore._swap_sp_cast_core requires a Char SelectedPoints"
            )
        if geo is None:
            geo_new = qswap_cast(self.xx, sp_c.xx)
        else:
            if not isinstance(geo, GeometryPy):
                raise TypeError(
                    "FieldCore: geo must be a Geometry or None, got "
                    f"{type(geo).__name__}"
                )
            geo_new = qswap_cast(self.xx, sp_c.xx, (<GeometryPy>geo).xx)
        out.xx = geo_new
        return out

    def _refresh_expanded_core(self):
        refresh_expanded(self.xx)

    def _refresh_expanded_1_core(self):
        refresh_expanded_1(self.xx)

    def _set_field_selected_core(self, object sp, object psel, object m=None):
        cdef SelectedPointsCore sp_c
        cdef PointsSelectionCore psel_c
        if not isinstance(sp, SelectedPointsCore):
            raise TypeError(
                "FieldCore: expected SelectedPoints, got "
                f"{type(sp).__name__}"
            )
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "FieldCore: expected PointsSelection, got "
                f"{type(psel).__name__}"
            )
        sp_c = <SelectedPointsCore>sp
        psel_c = <PointsSelectionCore>psel
        if m is None:
            set_field_selected(self.xx, sp_c.xx, self.xx.get_geo(), psel_c.xx)
        else:
            set_field_selected(
                self.xx, sp_c.xx, self.xx.get_geo(), psel_c.xx,
                self.xx.get_multiplicity(), <Int>int(m)
            )

    def _save_local_core(
            self, object path, object precision, object endian,
            object new_size_node=None):
        cdef bytes path_b = str(path).encode()
        cdef FieldPrecision prec = _precision_arg(precision)
        cdef FieldEndian end = _endian_arg(endian)
        cdef CppCoordinate nsn = _new_size_node_arg(new_size_node)
        cdef Long ret = field_save(self.xx, path_b, prec, end, nsn)
        return int(ret)

    def _load_local_core(
            self, object path, object precision, object endian,
            object new_size_node=None):
        cdef bytes path_b = str(path).encode()
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef CppCoordinate nsn
        cdef Long ret
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldCore: cannot replace payload while a buffer view is active"
            )
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        nsn = _new_size_node_arg(new_size_node)
        ret = field_load(self.xx, path_b, prec, end, nsn)
        return int(ret)

    def _save_archive_core(self, object writer, object field_name,
                           object precision, object endian,
                           bint skip_if_exists=False):
        cdef ShuffledFieldsWriterCore writer_c
        cdef bytes fn_b
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef Long ret
        if not isinstance(writer, ShuffledFieldsWriterCore):
            raise TypeError(
                "FieldCore: writer must be a ShuffledFieldsWriter, got "
                f"{type(writer).__name__}"
            )
        writer_c = <ShuffledFieldsWriterCore>writer
        fn_b = str(field_name).encode()
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        ret = field_save(
            self.xx, writer_c.xx, fn_b, prec, end, <bool>skip_if_exists
        )
        return int(ret)

    def _load_archive_core(self, object reader, object field_name,
                           object precision, object endian):
        cdef ShuffledFieldsReaderCore reader_c
        cdef bytes fn_b
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef Long ret
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldCore: cannot replace payload while a buffer view is active"
            )
        if not isinstance(reader, ShuffledFieldsReaderCore):
            raise TypeError(
                "FieldCore: reader must be a ShuffledFieldsReader, got "
                f"{type(reader).__name__}"
            )
        reader_c = <ShuffledFieldsReaderCore>reader
        fn_b = str(field_name).encode()
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        ret = field_load(self.xx, reader_c.xx, fn_b, prec, end)
        return int(ret)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef DataView view
        cdef Int ndim
        cdef Buffer buf
        cdef MemType mt = self.xx.get_mem_type()
        # A Python buffer is a host view: device-only types are moved to Cpu
        # first (the same policy as the C++ host boundary). Both keeps its
        # dual storage and is synced around the view; Uvm/Cpu stay as-is.
        if mt == MemType.Acc or mt == MemType.Comm or mt == MemType.CommAcc:
            self.xx.set_mem_type(MemType.Cpu)
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_cpu()
        view = self.xx.view()
        ndim = view.shape.size()
        buf = Buffer(self, ndim)
        buf.set_data_view(view)
        self.xx.acquire_view()
        try:
            buf.set_buffer(buffer, flags)
        except:
            self.xx.release_view()
            raise

    def release_buffer(self, Buffer buf):
        self.xx.release_view()
        # Publish the host side only when the last host view is closed, so
        # nested/interleaved views never sync stale device data over host edits.
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_acc()

cdef class SelectedFieldCore:
    """C++-backed handle core for a selected field."""

    def __cinit__(self, *args, **kwargs):
        pass

    def set_mem_type(self, object mem_type):
        """Set the storage memory type; returns None.\n
        Accepts the C++ ``MemType`` names (``Cpu``/``Acc``/``Uvm``/``Both``/
        ``Comm``/``CommAcc``) and their lowercase names, case-insensitively.
        Changing the type while a host view is active raises ``BufferError``.
        """
        cdef MemType mt = parse_mem_type_name(mem_type)
        self.xx.set_mem_type(mt)
        return None

    def get_mem_type(self):
        """Return the current storage memory type as a lowercase name."""
        return mem_type_to_name(self.xx.get_mem_type())

    def _set_cpu_core(self):
        """Internal host-boundary helper: switch the storage to Cpu."""
        self.xx.set_mem_type(MemType.Cpu)
        return None

    @property
    def view_count(self):
        """Number of live host views pinned on the shared C++ memory slot."""
        return int(self.xx.get_view_count())

    def _init_from_fsel(self, object dtype, object fsel=None, int multiplicity=0):
        cdef CppDataType elem_type
        cdef FieldSelectionCore fsel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedFieldCore: cannot re-initialize while a view is active"
            )
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedFieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedFieldCore: multiplicity must be non-negative")
        elem_type = data_type_to_enum(<DataType>dtype)
        if not is_valid_field_elem_type(elem_type):
            raise ValueError(f"SelectedFieldCore: invalid field DataType {dtype!r}")
        if fsel is None:
            self.xx = SelectedField(elem_type)
            return
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                "SelectedFieldCore: fsel must be a FieldSelection or None, got "
                f"{type(fsel).__name__}"
            )
        fsel_c = <FieldSelectionCore>fsel
        if multiplicity > 0:
            self.xx = SelectedField(fsel_c.xx, multiplicity, elem_type)
        else:
            self.xx = SelectedField(elem_type)
        share_selected_field_selection(self.xx, fsel_c.xx)

    def _get_dtype(self):
        return data_type_from_enum(self.xx.elem_type)

    def _data_sig_view_dtype_core(self):
        return data_type_from_enum(
            field_data_sig_view_dtype(self.xx.elem_type)
        )

    def _is_initialized(self):
        return True if self.xx.is_initialized() else False

    def _get_multiplicity(self):
        return int(self.xx.get_multiplicity())

    def _get_n_elems(self):
        return int(self.xx.get_n_elems())

    def _get_n_sites(self):
        return int(self.xx.get_n_sites())

    def _get_sizeof_m(self):
        return int(self.xx.get_sizeof_m())

    def _get_geo(self):
        cdef GeometryPy geo = GeometryPy()
        geo.xx = self.xx.get_geo()
        return geo

    def _get_fsel_core(self):
        cdef FieldSelectionCore out = FieldSelectionCore()
        if self.xx.get_fsel().f_rank.initialized:
            share_field_selection(out.xx, self.xx.get_fsel())
        return out

    def _share_fsel_core(self, object fsel):
        cdef FieldSelectionCore fsel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedFieldCore: cannot replace selection while a buffer "
                "view is active"
            )
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                "SelectedFieldCore: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        fsel_c = <FieldSelectionCore>fsel
        share_selected_field_selection(self.xx, fsel_c.xx)

    def _set_rand_core(self, object rng, double upper=1.0, double lower=0.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                "SelectedFieldCore: rng must be an RngState, got "
                f"{type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        set_u_rand(self.xx, self.xx.get_fsel(), rng_c.xx, lower, upper)

    def _set_rand_g_core(self, object rng, double center=0.0, double sigma=1.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                "SelectedFieldCore: rng must be an RngState, got "
                f"{type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        set_g_rand(self.xx, self.xx.get_fsel(), rng_c.xx, center, sigma)

    def _qnorm_field_core(self):
        cdef FieldSelectionCore fsel_c = self._get_fsel_core()
        cdef SelectedFieldCore out = SelectedFieldCore()
        out._init_from_fsel(DataType.RealD, fsel_c, 1)
        qnorm_field(out.xx, self.xx)
        return out

    def _glb_sum_tslice_core(self, object psel, int t_dir=3):
        cdef PointsSelectionCore psel_c
        cdef SelectedPointsCore out = SelectedPointsCore()
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "SelectedFieldCore: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        psel_c = <PointsSelectionCore>psel
        out._init_from_psel(self._get_dtype(), psel_c, self._get_multiplicity())
        field_glb_sum_tslice(
            out.xx, self.xx, self.xx.get_fsel(), t_dir
        )
        out._share_psel_core(psel_c)
        return out

    def _iadd_core(self, object other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                "SelectedFieldCore: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        py_sfield_iadd(self.xx, (<SelectedFieldCore>other).xx)

    def _isub_core(self, object other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                "SelectedFieldCore: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        py_sfield_isub(self.xx, (<SelectedFieldCore>other).xx)

    def _imul_double_core(self, double factor):
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        py_sfield_imul_double(self.xx, factor)

    def _crc32_core(self):
        return int(field_crc32(self.xx))

    def _adopt_core(self, object other):
        cdef SelectedFieldCore other_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedFieldCore: cannot adopt a handle while a view is active"
            )
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                f"SelectedFieldCore: other must be a SelectedField, got "
                f"{type(other).__name__}"
            )
        other_c = <SelectedFieldCore>other
        self.xx = other_c.xx

    def _copy_core(self):
        cdef SelectedFieldCore out = SelectedFieldCore()
        out.xx = selected_field_copy(self.xx)
        return out

    def _gt_apply_sfield_core(self, object gt):
        cdef FieldSelectionCore fsel_c = self._get_fsel_core()
        cdef FieldCore gt_c
        cdef SelectedFieldCore out = SelectedFieldCore()
        if not isinstance(gt, FieldCore):
            raise TypeError("GaugeTransform action: expected GaugeTransform")
        gt_c = <FieldCore>gt
        out._init_from_fsel(
            DataType.WilsonMatrix, fsel_c, self._get_multiplicity()
        )
        prop_apply_gauge_transformation(
            out.xx, self.xx, gt_c.xx, fsel_c.xx
        )
        out._share_fsel_core(fsel_c)
        return out

    def _zeros_like_core(self):
        cdef SelectedFieldCore out = SelectedFieldCore()
        out.xx = selected_field_zeros_like(self.xx)
        return out

    def _reinterpret_core(self, object dtype):
        cdef SelectedFieldCore out = SelectedFieldCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedFieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_reinterpret(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _astype_core(self, object dtype):
        cdef SelectedFieldCore out = SelectedFieldCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedFieldCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_astype(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _sqrt_core(self):
        cdef SelectedFieldCore out = SelectedFieldCore()
        out.xx = field_sqrt(self.xx)
        return out

    def _assign_core(self, object src):
        if isinstance(src, FieldCore):
            field_assign(self.xx, (<FieldCore>src).xx)
        elif isinstance(src, SelectedFieldCore):
            field_assign(self.xx, (<SelectedFieldCore>src).xx)
        elif isinstance(src, SelectedPointsCore):
            field_assign(self.xx, (<SelectedPointsCore>src).xx)
        else:
            raise TypeError(
                "SelectedFieldCore: assign source must be a field, got "
                f"{type(src).__name__}"
            )

    def _set_zero_core(self):
        set_zero(self.xx)

    def _save_local_core(
            self, object path, object precision, object endian,
            object new_size_node=None):
        cdef bytes path_b = str(path).encode()
        cdef FieldPrecision prec = _precision_arg(precision)
        cdef FieldEndian end = _endian_arg(endian)
        cdef CppCoordinate nsn = _new_size_node_arg(new_size_node)
        cdef Long ret = field_save(self.xx, path_b, prec, end, nsn)
        return int(ret)

    def _load_local_core(
            self, object path, object precision, object endian,
            object new_size_node=None):
        cdef bytes path_b = str(path).encode()
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef CppCoordinate nsn
        cdef Long ret
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedFieldCore: cannot replace payload while a buffer view "
                "is active"
            )
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        nsn = _new_size_node_arg(new_size_node)
        ret = field_load(self.xx, path_b, prec, end, nsn)
        return int(ret)

    def _save_archive_core(self, object writer, object field_name,
                           object precision, object endian,
                           bint skip_if_exists=False):
        cdef ShuffledFieldsWriterCore writer_c
        cdef bytes fn_b
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef Long ret
        if not isinstance(writer, ShuffledFieldsWriterCore):
            raise TypeError(
                "SelectedFieldCore: writer must be a ShuffledFieldsWriter, got "
                f"{type(writer).__name__}"
            )
        writer_c = <ShuffledFieldsWriterCore>writer
        fn_b = str(field_name).encode()
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        ret = field_save(
            self.xx, writer_c.xx, fn_b, prec, end, <bool>skip_if_exists
        )
        return int(ret)

    def _load_archive_core(self, object reader, object field_name,
                           object precision, object endian):
        cdef ShuffledFieldsReaderCore reader_c
        cdef bytes fn_b
        cdef FieldPrecision prec
        cdef FieldEndian end
        cdef Long ret
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedFieldCore: cannot replace payload while a buffer view "
                "is active"
            )
        if not isinstance(reader, ShuffledFieldsReaderCore):
            raise TypeError(
                "SelectedFieldCore: reader must be a ShuffledFieldsReader, got "
                f"{type(reader).__name__}"
            )
        reader_c = <ShuffledFieldsReaderCore>reader
        fn_b = str(field_name).encode()
        prec = _precision_arg(precision)
        end = _endian_arg(endian)
        ret = field_load(self.xx, reader_c.xx, fn_b, prec, end)
        return int(ret)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef DataView view
        cdef Int ndim
        cdef Buffer buf
        cdef MemType mt = self.xx.get_mem_type()
        if mt == MemType.Acc or mt == MemType.Comm or mt == MemType.CommAcc:
            self.xx.set_mem_type(MemType.Cpu)
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_cpu()
        view = self.xx.view()
        ndim = view.shape.size()
        buf = Buffer(self, ndim)
        buf.set_data_view(view)
        self.xx.acquire_view()
        try:
            buf.set_buffer(buffer, flags)
        except:
            self.xx.release_view()
            raise

    def release_buffer(self, Buffer buf):
        self.xx.release_view()
        # Publish the host side only when the last host view is closed, so
        # nested/interleaved views never sync stale device data over host edits.
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_acc()

    def _shift_core(self, object shift=None, bint is_reflect=False):
        cdef CoordinatePy shift_c
        cdef SelectedFieldCore out = SelectedFieldCore()
        cdef FieldSelectionCore fsel_out = FieldSelectionCore()
        if shift is None:
            if not is_reflect:
                return self._copy_core()
            shift_c = CoordinatePy()
        elif isinstance(shift, CoordinatePy):
            shift_c = <CoordinatePy>shift
        else:
            raise TypeError(
                "SelectedFieldCore: shift must be a Coordinate or None, got "
                f"{type(shift).__name__}"
            )
        if not self.xx.get_fsel().f_rank.initialized:
            raise ValueError("SelectedFieldCore: field selection is not initialized")
        out._init_from_fsel(self._get_dtype(), None, 0)
        field_shift(
            out.xx, fsel_out.xx, self.xx, self.xx.get_fsel(),
            shift_c.xx, is_reflect
        )
        share_selected_field_selection(out.xx, fsel_out.xx)
        return out

    def _swap_core(self, object other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                "SelectedFieldCore: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        qswap(self.xx, (<SelectedFieldCore>other).xx)

    def _swap_cast_core(self, object other):
        if not isinstance(other, SelectedFieldCore):
            raise TypeError(
                "SelectedFieldCore: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        if (<SelectedFieldCore>other)._get_dtype() is not DataType.Char:
            raise ValueError(
                "SelectedFieldCore._swap_cast_core requires a Char SelectedField"
            )
        qswap_cast(self.xx, (<SelectedFieldCore>other).xx)

    def _swap_sp_cast_core(self, object sp, object geo=None):
        cdef SelectedPointsCore sp_c
        cdef CppGeometry geo_new
        cdef GeometryPy out = GeometryPy()
        if not isinstance(sp, SelectedPointsCore):
            raise TypeError(
                "SelectedFieldCore: expected SelectedPoints, got "
                f"{type(sp).__name__}"
            )
        sp_c = <SelectedPointsCore>sp
        if sp_c._get_dtype() is not DataType.Char:
            raise ValueError(
                "SelectedFieldCore._swap_sp_cast_core requires a Char SelectedPoints"
            )
        if geo is None:
            geo_new = qswap_cast(self.xx, sp_c.xx)
        else:
            if not isinstance(geo, GeometryPy):
                raise TypeError(
                    "SelectedFieldCore: geo must be a Geometry or None, got "
                    f"{type(geo).__name__}"
                )
            geo_new = qswap_cast(self.xx, sp_c.xx, (<GeometryPy>geo).xx)
        out.xx = geo_new
        return out

cdef class SelectedPointsCore:
    """C++-backed handle core for selected points."""

    def __cinit__(self, *args, **kwargs):
        pass

    def set_mem_type(self, object mem_type):
        """Set the storage memory type; returns None.\n
        Accepts the C++ ``MemType`` names (``Cpu``/``Acc``/``Uvm``/``Both``/
        ``Comm``/``CommAcc``) and their lowercase names, case-insensitively.
        Changing the type while a host view is active raises ``BufferError``.
        """
        cdef MemType mt = parse_mem_type_name(mem_type)
        self.xx.set_mem_type(mt)
        return None

    def get_mem_type(self):
        """Return the current storage memory type as a lowercase name."""
        return mem_type_to_name(self.xx.get_mem_type())

    def _set_cpu_core(self):
        """Internal host-boundary helper: switch the storage to Cpu."""
        self.xx.set_mem_type(MemType.Cpu)
        return None

    @property
    def view_count(self):
        """Number of live host views pinned on the shared C++ memory slot."""
        return int(self.xx.get_view_count())

    def _init_from_psel(self, object dtype, object psel=None, int multiplicity=0):
        cdef CppDataType elem_type
        cdef PointsSelectionCore psel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot re-initialize while a view is active"
            )
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedPointsCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedPointsCore: multiplicity must be non-negative")
        elem_type = data_type_to_enum(<DataType>dtype)
        if not is_valid_field_elem_type(elem_type):
            raise ValueError(f"SelectedPointsCore: invalid field DataType {dtype!r}")
        if psel is None:
            self.xx = SelectedPoints(elem_type)
            return
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "SelectedPointsCore: psel must be a PointsSelection or None, got "
                f"{type(psel).__name__}"
            )
        psel_c = <PointsSelectionCore>psel
        if multiplicity > 0:
            self.xx = SelectedPoints(psel_c.xx, multiplicity, elem_type)
        else:
            self.xx = SelectedPoints(elem_type)
        share_selected_points_selection(self.xx, psel_c.xx)

    def _get_dtype(self):
        return data_type_from_enum(self.xx.elem_type)

    def _data_sig_view_dtype_core(self):
        return data_type_from_enum(
            field_data_sig_view_dtype(self.xx.elem_type)
        )

    def _is_initialized(self):
        return True if self.xx.is_initialized() else False

    def _get_multiplicity(self):
        return int(self.xx.get_multiplicity())

    def _get_n_points(self):
        return int(self.xx.get_n_points())

    def _get_n_sites(self):
        return int(self.xx.get_n_sites())

    def _get_sizeof_m(self):
        return int(self.xx.get_sizeof_m())

    def _get_geo(self):
        cdef GeometryPy geo = GeometryPy()
        geo.xx = self.xx.get_geo()
        return geo

    def _get_psel_core(self):
        cdef PointsSelectionCore out = PointsSelectionCore()
        if self.xx.get_psel().initialized:
            share_points_selection(out.xx, self.xx.get_psel())
        return out

    def _share_psel_core(self, object psel):
        cdef PointsSelectionCore psel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot replace selection while a buffer "
                "view is active"
            )
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "SelectedPointsCore: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        psel_c = <PointsSelectionCore>psel
        share_selected_points_selection(self.xx, psel_c.xx)

    def _get_points_dist_type(self):
        return show_points_dist_type(self.xx.get_points_dist_type()).decode()

    def _set_points_dist_type(self, object value):
        cdef bytes value_b = str(value).encode()
        self.xx.set_points_dist_type(read_points_dist_type(value_b))

    def _adopt_core(self, object other):
        cdef SelectedPointsCore other_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot adopt a handle while a view is active"
            )
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                f"SelectedPointsCore: other must be a SelectedPoints, got "
                f"{type(other).__name__}"
            )
        other_c = <SelectedPointsCore>other
        self.xx = other_c.xx

    def _copy_core(self):
        cdef SelectedPointsCore out = SelectedPointsCore()
        out.xx = selected_points_copy(self.xx)
        return out

    def _gt_apply_spoints_core(self, object gt):
        cdef PointsSelectionCore psel_c = self._get_psel_core()
        cdef FieldCore gt_c
        cdef SelectedPointsCore out = SelectedPointsCore()
        if not isinstance(gt, FieldCore):
            raise TypeError("GaugeTransform action: expected GaugeTransform")
        gt_c = <FieldCore>gt
        out._init_from_psel(
            DataType.WilsonMatrix, psel_c, self._get_multiplicity()
        )
        prop_apply_gauge_transformation(
            out.xx, self.xx, gt_c.xx, psel_c.xx
        )
        out._share_psel_core(psel_c)
        return out

    def _set_rand_core(self, object rng, double upper=1.0, double lower=0.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                "SelectedPointsCore: rng must be an RngState, got "
                f"{type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        if not self.xx.get_psel().initialized:
            raise ValueError("SelectedPointsCore: points selection is not initialized")
        set_u_rand(self.xx, self.xx.get_psel(), rng_c.xx, lower, upper)

    def _set_rand_g_core(self, object rng, double center=0.0, double sigma=1.0):
        cdef RngStatePy rng_c
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                "SelectedPointsCore: rng must be an RngState, got "
                f"{type(rng).__name__}"
            )
        rng_c = <RngStatePy>rng
        if not self.xx.get_psel().initialized:
            raise ValueError("SelectedPointsCore: points selection is not initialized")
        set_g_rand(self.xx, self.xx.get_psel(), rng_c.xx, center, sigma)

    def _qnorm_field_core(self):
        cdef PointsSelectionCore psel_c = self._get_psel_core()
        cdef SelectedPointsCore out = SelectedPointsCore()
        out._init_from_psel(DataType.RealD, psel_c, 1)
        qnorm_field(out.xx, self.xx)
        return out

    def _set_from_field_core(self, object field, object psel, object m=None):
        cdef FieldCore field_c
        cdef PointsSelectionCore psel_c
        if not isinstance(field, FieldCore):
            raise TypeError(
                "SelectedPointsCore: expected Field, got "
                f"{type(field).__name__}"
            )
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "SelectedPointsCore: expected PointsSelection, got "
                f"{type(psel).__name__}"
            )
        field_c = <FieldCore>field
        psel_c = <PointsSelectionCore>psel
        if m is None:
            set_selected_points(self.xx, field_c.xx, psel_c.xx)
        else:
            set_selected_points(
                self.xx, field_c.xx, psel_c.xx, <Int>int(m)
            )

    def _iadd_core(self, object other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                "SelectedPointsCore: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        spoints_iadd_direct(self.xx, (<SelectedPointsCore>other).xx)

    def _isub_core(self, object other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                "SelectedPointsCore: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        spoints_isub_direct(self.xx, (<SelectedPointsCore>other).xx)

    def _imul_double_core(self, double factor):
        spoints_imul_direct(self.xx, factor)

    def _imul_complex_core(self, object factor):
        spoints_imul_direct(self.xx, ccpy_d(complex(factor)))

    def _crc32_core(self):
        return int(field_crc32(self.xx))

    def _zeros_like_core(self):
        cdef SelectedPointsCore out = SelectedPointsCore()
        out.xx = selected_points_zeros_like(self.xx)
        return out

    def _reinterpret_core(self, object dtype):
        cdef SelectedPointsCore out = SelectedPointsCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedPointsCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_reinterpret(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _astype_core(self, object dtype):
        cdef SelectedPointsCore out = SelectedPointsCore()
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedPointsCore: dtype must be a DataType, got {type(dtype).__name__}"
            )
        out.xx = field_astype(self.xx, data_type_to_enum(<DataType>dtype))
        return out

    def _sqrt_core(self):
        cdef SelectedPointsCore out = SelectedPointsCore()
        out.xx = field_sqrt(self.xx)
        return out

    def _assign_core(self, object src):
        if isinstance(src, FieldCore):
            field_assign(self.xx, (<FieldCore>src).xx)
        elif isinstance(src, SelectedFieldCore):
            field_assign(self.xx, (<SelectedFieldCore>src).xx)
        elif isinstance(src, SelectedPointsCore):
            field_assign(self.xx, (<SelectedPointsCore>src).xx)
        else:
            raise TypeError(
                "SelectedPointsCore: assign source must be a field, got "
                f"{type(src).__name__}"
            )

    def _set_zero_core(self):
        set_zero(self.xx)

    def _save_core(self, object path, bint is_sync_node=True):
        cdef bytes path_b = str(path).encode()
        save_selected_points(self.xx, path_b, <bool>is_sync_node)

    def _load_core(self, object path, bint is_sync_node=True):
        cdef bytes path_b = str(path).encode()
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot replace payload while a buffer view "
                "is active"
            )
        load_selected_points(self.xx, path_b, <bool>is_sync_node)

    def _to_bytes_core(self, bint is_sync_node=True):
        cdef std_string ret = save_selected_points_str(
            self.xx, <bool>is_sync_node
        )
        return as_bytes_std(ret)

    def _from_bytes_core(self, object content, bint is_sync_node=True):
        cdef std_string content_s
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot replace payload while a buffer view "
                "is active"
            )
        content_s = <bytes>content
        load_selected_points_str(self.xx, content_s, <bool>is_sync_node)

    def _to_lat_data_core(self, object ld):
        cdef LatDataPy ld_c
        if not isinstance(ld, LatDataPy):
            raise TypeError(
                f"SelectedPointsCore: ld must be a LatData, got {type(ld).__name__}"
            )
        ld_c = <LatDataPy>ld
        lat_data_from_selected_points(ld_c.xx, self.xx)

    def _from_lat_data_core(self, object ld):
        cdef LatDataPy ld_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "SelectedPointsCore: cannot replace payload while a buffer view "
                "is active"
            )
        if not isinstance(ld, LatDataPy):
            raise TypeError(
                f"SelectedPointsCore: ld must be a LatData, got {type(ld).__name__}"
            )
        ld_c = <LatDataPy>ld
        selected_points_from_lat_data(self.xx, ld_c.xx)

    def __getbuffer__(self, Py_buffer *buffer, int flags):
        cdef DataView view
        cdef Int ndim
        cdef Buffer buf
        cdef MemType mt = self.xx.get_mem_type()
        if mt == MemType.Acc or mt == MemType.Comm or mt == MemType.CommAcc:
            self.xx.set_mem_type(MemType.Cpu)
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_cpu()
        view = self.xx.view()
        ndim = view.shape.size()
        buf = Buffer(self, ndim)
        buf.set_data_view(view)
        self.xx.acquire_view()
        try:
            buf.set_buffer(buffer, flags)
        except:
            self.xx.release_view()
            raise

    def release_buffer(self, Buffer buf):
        self.xx.release_view()
        # Publish the host side only when the last host view is closed, so
        # nested/interleaved views never sync stale device data over host edits.
        if self.xx.get_mem_type() == MemType.Both and self.xx.get_view_count() == 0:
            self.xx.sync_to_acc()

    def _swap_core(self, object other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                "SelectedPointsCore: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        qswap(self.xx, (<SelectedPointsCore>other).xx)

    def _swap_cast_core(self, object other):
        if not isinstance(other, SelectedPointsCore):
            raise TypeError(
                "SelectedPointsCore: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        if (<SelectedPointsCore>other)._get_dtype() is not DataType.Char:
            raise ValueError(
                "SelectedPointsCore._swap_cast_core requires a Char SelectedPoints"
            )
        qswap_cast(self.xx, (<SelectedPointsCore>other).xx)
