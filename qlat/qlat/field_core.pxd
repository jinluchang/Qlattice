from libc.stddef cimport size_t
from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        ColorMatrix,
        Coordinate,
        ComplexD,
        crc32_t,
        DataType as CppDataType,
        DataView,
        Int,
        LatData as CppLatData,
        Long,
        MemType,
        RealD,
        RngState,
        qlat_latdata_handler,
        )
from qlat_utils.types cimport (
        Buffer,
        DataType,
        mem_type_to_name,
        parse_mem_type_name,
        )

from .geometry cimport CppGeometry, Geometry as GeometryPy
from .fields_io_core cimport (
        ShuffledFieldsReader,
        ShuffledFieldsReaderCore,
        ShuffledFieldsWriter,
        ShuffledFieldsWriterCore,
        )
from .field_selection_core cimport (
        FieldSelection,
        FieldSelectionCore,
        PointsDistType,
        PointsSelection,
        PointsSelectionCore,
        read_points_dist_type,
        share_field_selection,
        share_points_selection,
        show as show_points_dist_type,
        )

cdef extern from "qlat/core.h" namespace "qlat":
    ctypedef CppDataType FieldElemType
    cdef cppclass Field:
        Field()
        Field(const FieldElemType) except +qlat_latdata_handler
        Field(const CppGeometry& geo, const Int multiplicity,
              const FieldElemType) except +qlat_latdata_handler
        FieldElemType elem_type
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Long get_n_sites() except +qlat_latdata_handler
        size_t get_sizeof_m() except +qlat_latdata_handler
        Coordinate get_total_site() except +qlat_latdata_handler
        CppGeometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler

    cdef cppclass SelectedField:
        FieldElemType elem_type
        SelectedField()
        SelectedField(const FieldElemType) except +qlat_latdata_handler
        SelectedField(const FieldSelection& fsel, const Int multiplicity,
                      const FieldElemType) except +qlat_latdata_handler
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Long get_n_elems() except +qlat_latdata_handler
        Long get_n_sites() except +qlat_latdata_handler
        size_t get_sizeof_m() except +qlat_latdata_handler
        Coordinate get_total_site() except +qlat_latdata_handler
        CppGeometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        FieldSelection& get_fsel() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler

    cdef cppclass SelectedPoints:
        FieldElemType elem_type
        SelectedPoints()
        SelectedPoints(const FieldElemType) except +qlat_latdata_handler
        SelectedPoints(const PointsSelection& psel, const Int multiplicity,
                       const FieldElemType) except +qlat_latdata_handler
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Long get_n_points() except +qlat_latdata_handler
        Long get_n_sites() except +qlat_latdata_handler
        size_t get_sizeof_m() except +qlat_latdata_handler
        Coordinate get_total_site() except +qlat_latdata_handler
        CppGeometry get_geo() except +qlat_latdata_handler
        PointsDistType get_points_dist_type() except +qlat_latdata_handler
        void set_points_dist_type(
                const PointsDistType points_dist_type) except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        PointsSelection& get_psel() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler

    void share_selected_field_selection(SelectedField& sf,
                                        const FieldSelection& fsel) except +qlat_latdata_handler
    void clear_selected_field_selection(SelectedField& sf) except +qlat_latdata_handler
    void share_selected_points_selection(SelectedPoints& sp,
                                         const PointsSelection& psel) except +qlat_latdata_handler
    void clear_selected_points_selection(SelectedPoints& sp) except +qlat_latdata_handler

cdef extern from "qlat/field-meta.h" namespace "qlat":
    bool is_valid_field_elem_type(const CppDataType elem_type) noexcept
    CppDataType field_data_sig_view_dtype(
            const CppDataType elem_type) except +qlat_latdata_handler

cdef extern from "qlat/field-ops.h" namespace "qlat":
    Field field_copy(const Field& src) except +qlat_latdata_handler
    Field field_zeros_like(const Field& src) except +qlat_latdata_handler
    Field field_reinterpret(const Field& src, const CppDataType dtype) except +qlat_latdata_handler
    Field field_astype(const Field& src, const CppDataType dtype) except +qlat_latdata_handler
    Field field_sqrt(const Field& src) except +qlat_latdata_handler
    void field_assign(Field& dst, const Field& src) except +qlat_latdata_handler
    void set_zero(Field& f) except +qlat_latdata_handler

    SelectedField selected_field_copy(const SelectedField& src) except +qlat_latdata_handler
    SelectedPoints selected_points_copy(const SelectedPoints& src) except +qlat_latdata_handler
    SelectedField selected_field_zeros_like(const SelectedField& src) except +qlat_latdata_handler
    SelectedPoints selected_points_zeros_like(const SelectedPoints& src) except +qlat_latdata_handler
    SelectedField field_reinterpret(const SelectedField& src,
                                    const CppDataType dtype) except +qlat_latdata_handler
    SelectedPoints field_reinterpret(const SelectedPoints& src,
                                     const CppDataType dtype) except +qlat_latdata_handler
    SelectedField field_astype(const SelectedField& src,
                               const CppDataType dtype) except +qlat_latdata_handler
    SelectedPoints field_astype(const SelectedPoints& src,
                                const CppDataType dtype) except +qlat_latdata_handler
    SelectedField field_sqrt(const SelectedField& src) except +qlat_latdata_handler
    SelectedPoints field_sqrt(const SelectedPoints& src) except +qlat_latdata_handler
    void field_assign(Field& dst, const SelectedField& src) except +qlat_latdata_handler
    void field_assign(Field& dst, const SelectedPoints& src) except +qlat_latdata_handler
    void ff_apply_gauge_transformation(
            Field& ff, const Field& ff0,
            const Field& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(
            Field& prop, const Field& prop0,
            const Field& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(
            SelectedField& prop, const SelectedField& prop0,
            const Field& gt,
            const FieldSelection& fsel) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(
            SelectedPoints& prop, const SelectedPoints& prop0,
            const Field& gt,
            const PointsSelection& psel) except +qlat_latdata_handler
    void field_assign(SelectedField& dst, const Field& src) except +qlat_latdata_handler
    void field_assign(SelectedField& dst, const SelectedField& src) except +qlat_latdata_handler
    void field_assign(SelectedField& dst, const SelectedPoints& src) except +qlat_latdata_handler
    void field_assign(SelectedPoints& dst, const Field& src) except +qlat_latdata_handler
    void field_assign(SelectedPoints& dst, const SelectedField& src) except +qlat_latdata_handler
    void field_assign(SelectedPoints& dst, const SelectedPoints& src) except +qlat_latdata_handler
    void set_zero(SelectedField& sf) except +qlat_latdata_handler
    void set_zero(SelectedPoints& sp) except +qlat_latdata_handler

cdef extern from "qlat/field-format.h" namespace "qlat":
    cdef enum class FieldEndian:
        Auto
        Native
        Little
        Big

    cdef enum class FieldPrecision:
        Native
        Double
        Float

    FieldEndian field_endian_from_string(
            const std_string& endian) except +qlat_latdata_handler
    FieldPrecision field_precision_from_string(
            const std_string& precision) except +qlat_latdata_handler

cdef extern from "qlat/field-io-ops.h" namespace "qlat":
    crc32_t field_crc32(
            const Field& f) except +qlat_latdata_handler
    crc32_t field_crc32(
            const SelectedField& sf) except +qlat_latdata_handler
    crc32_t field_crc32(
            const SelectedPoints& sp) except +qlat_latdata_handler
    Long field_save(const Field& f, const std_string& path,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const Coordinate& new_size_node) except +qlat_latdata_handler
    Long field_load(Field& f, const std_string& path,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const Coordinate& new_size_node) except +qlat_latdata_handler
    Long field_save(const SelectedField& sf, const std_string& path,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const Coordinate& new_size_node) except +qlat_latdata_handler
    Long field_load(SelectedField& sf, const std_string& path,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const Coordinate& new_size_node) except +qlat_latdata_handler
    Long field_save(const Field& f, ShuffledFieldsWriter& sfw,
                    const std_string& field_name,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const bool skip_if_exists) except +qlat_latdata_handler
    Long field_load(Field& f, ShuffledFieldsReader& sfr,
                    const std_string& field_name,
                    const FieldPrecision precision,
                    const FieldEndian endian) except +qlat_latdata_handler
    Long field_save(const SelectedField& sf, ShuffledFieldsWriter& sfw,
                    const std_string& field_name,
                    const FieldPrecision precision,
                    const FieldEndian endian,
                    const bool skip_if_exists) except +qlat_latdata_handler
    Long field_load(SelectedField& sf, ShuffledFieldsReader& sfr,
                    const std_string& field_name,
                    const FieldPrecision precision,
                    const FieldEndian endian) except +qlat_latdata_handler
    void save_selected_points(const SelectedPoints& sp, const std_string& fn,
                              const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points(SelectedPoints& sp, const std_string& fn,
                              const bool is_sync_node) except +qlat_latdata_handler
    std_string save_selected_points_str(
            const SelectedPoints& sp,
            const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points_str(
            SelectedPoints& sp, std_string& content,
            const bool is_sync_node) except +qlat_latdata_handler
    void lat_data_from_selected_points(
            CppLatData& ld, const SelectedPoints& sp) except +qlat_latdata_handler
    void selected_points_from_lat_data(
            SelectedPoints& sp, const CppLatData& ld) except +qlat_latdata_handler

cdef extern from "qlat/field-ops.h" namespace "qlat":
    void refresh_expanded(
            Field& f) except +qlat_latdata_handler
    void refresh_expanded_1(
            Field& f) except +qlat_latdata_handler
    void qswap(Field& x, Field& y) except +qlat_latdata_handler
    void qswap(SelectedField& x, SelectedField& y) except +qlat_latdata_handler
    void qswap(SelectedPoints& x, SelectedPoints& y) except +qlat_latdata_handler
    void qswap_cast(Field& f1, Field& f2) except +qlat_latdata_handler
    void qswap_cast(SelectedField& f1,
                    SelectedField& f2) except +qlat_latdata_handler
    void qswap_cast(SelectedPoints& f1,
                    SelectedPoints& f2) except +qlat_latdata_handler
    CppGeometry qswap_cast(Field& f1,
                           SelectedPoints& f2) except +qlat_latdata_handler
    CppGeometry qswap_cast(
            Field& f1, SelectedPoints& f2,
            const CppGeometry& geo2) except +qlat_latdata_handler
    CppGeometry qswap_cast(
            SelectedField& f1,
            SelectedPoints& f2) except +qlat_latdata_handler
    CppGeometry qswap_cast(
            SelectedField& f1, SelectedPoints& f2,
            const CppGeometry& geo2) except +qlat_latdata_handler
    void field_shift(
            SelectedField& sf, FieldSelection& fsel,
            const SelectedField& sf0, const FieldSelection& fsel0,
            const Coordinate& shift,
            const bool is_reflect) except +qlat_latdata_handler

cdef extern from "qlat/qcd.h" namespace "qlat":
    Long save_gauge_field(const Field& gf,
                          const std_string& path) except +qlat_latdata_handler
    Long load_gauge_field(Field& gf,
                          const std_string& path) except +qlat_latdata_handler
    Long save_gauge_transform_cps(
            const Field& gt,
            const std_string& path) except +qlat_latdata_handler
    Long load_gauge_transform_cps(
            Field& gt,
            const std_string& path) except +qlat_latdata_handler

cdef extern from "qlat/field-ops.h" namespace "qlat":
    void unitarize(Field& gf) except +qlat_latdata_handler
    void gf_su_projection(Field& gf,
                          const RealD tolerance) except +qlat_latdata_handler
    RealD gf_avg_plaq(const Field& gf) except +qlat_latdata_handler
    RealD gf_avg_link_trace(const Field& gf) except +qlat_latdata_handler
    void twist_boundary_at_boundary(Field& gf, const RealD lmom,
                                    const Int mu) except +qlat_latdata_handler
    void set_g_rand_color_matrix_field(
            Field& fc, const RngState& rs, const RealD sigma,
            const Int n_step) except +qlat_latdata_handler
    void gt_apply_gauge_transformation(
            Field& gt, const Field& gt0,
            const Field& gt1) except +qlat_latdata_handler
    void gf_apply_gauge_transformation(
            Field& gf, const Field& gf0, const Field& gt,
            const bool is_dagger) except +qlat_latdata_handler
    void gt_invert(Field& gt,
                   const Field& gt0) except +qlat_latdata_handler
    void set_double_from_complex(
            Field& sf, const Field& cf) except +qlat_latdata_handler
    void set_complex_from_double(
            Field& cf, const Field& sf) except +qlat_latdata_handler
    void set_abs_from_complex(
            Field& sf, const Field& cf) except +qlat_latdata_handler
    void set_ratio_double(
            Field& sf, const Field& sf1,
            const Field& sf2) except +qlat_latdata_handler
    void less_than_double(
            Field& sf1, const Field& sf2,
            const Field& mask) except +qlat_latdata_handler
    void invert_double(Field& sf) except +qlat_latdata_handler
    void multiply_double(
            Field& sf, const Field& factor) except +qlat_latdata_handler
    RealD gf_avg_spatial_plaq(const Field& gf) except +qlat_latdata_handler
    void gf_plaq_field(
            Field& f_plaq, const Field& gf) except +qlat_latdata_handler
    void make_tr_less_anti_herm_matrix(
            Field& fc) except +qlat_latdata_handler
    ColorMatrix gf_avg_wilson_loop(
            const Field& gf, const Int l,
            const Int t) except +qlat_latdata_handler
    void gf_reduce_half(
            Field& hgf, const Field& gf) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(
            Field& wlf, const Int m, const Field& gf_ext,
            const std_vector[Int]& path) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(
            Field& wlf, const Int m, const Field& gf_ext,
            const std_vector[Int]& path,
            const std_vector[Int]& path_n) except +qlat_latdata_handler
    Long invert_dwf_qed(
            Field& f_out, const Field& f_in, const Field& gf1,
            const RealD mass, const RealD m5, const Int ls,
            const std_vector[ComplexD]& t_wick_phase_factor_vec,
            const bool is_dagger, const RealD stop_rsd,
            const Long max_num_iter) except +qlat_latdata_handler
    Long cg_with_m_dwf_qed(
            Field& f_out, const Field& f_in, const Field& gf1,
            const RealD mass, const RealD m5, const Int ls,
            const std_vector[ComplexD]& t_wick_phase_factor_vec,
            const bool is_dagger, const RealD stop_rsd,
            const Long max_num_iter) except +qlat_latdata_handler
    void multiply_m_dwf_qed(
            Field& f_out, const Field& f_in, const Field& gf1,
            const RealD mass, const RealD m5, const Int ls,
            const std_vector[ComplexD]& t_wick_phase_factor_vec,
            const bool is_dagger) except +qlat_latdata_handler
    void set_unit(Field& f, const ComplexD& coef) except +qlat_latdata_handler
    void set_u_rand(Field& f, const RngState& rs, const RealD lower,
                    const RealD upper) except +qlat_latdata_handler
    void set_g_rand(Field& f, const RngState& rs, const RealD center,
                    const RealD sigma) except +qlat_latdata_handler
    void qnorm_field(Field& f, const Field& f1) except +qlat_latdata_handler
    void field_glb_sum(SelectedPoints& sp,
                       const Field& f) except +qlat_latdata_handler
    void field_glb_sum_tslice(
            SelectedPoints& sp, const Field& f,
            const Int t_dir) except +qlat_latdata_handler
    void field_glb_max(SelectedPoints& sp,
                       const Field& f) except +qlat_latdata_handler
    void field_glb_min(SelectedPoints& sp,
                       const Field& f) except +qlat_latdata_handler
    void field_shift(Field& f, const Field& f1,
                     const Coordinate& shift) except +qlat_latdata_handler
    void reflect_field(Field& f) except +qlat_latdata_handler
    void set_selected_points(
            SelectedPoints& sp, const Field& f,
            const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points(
            SelectedPoints& sp, const Field& f,
            const PointsSelection& psel,
            const Int m) except +qlat_latdata_handler
    void set_field_selected(
            Field& f, const SelectedPoints& sp,
            const CppGeometry& geo,
            const PointsSelection& psel) except +qlat_latdata_handler
    void set_field_selected(
            Field& f, const SelectedPoints& sp,
            const CppGeometry& geo, const PointsSelection& psel,
            const Int multiplicity,
            const Int m) except +qlat_latdata_handler
    void acc_field(
            Field& f, const SelectedField& sf,
            const FieldSelection& fsel) except +qlat_latdata_handler
    void acc_field(
            Field& f, const SelectedPoints& sp,
            const CppGeometry& geo,
            const PointsSelection& psel) except +qlat_latdata_handler
    void set_u_rand(
            SelectedPoints& sp, const PointsSelection& psel,
            const RngState& rs, const RealD lower,
            const RealD upper) except +qlat_latdata_handler
    void set_g_rand(
            SelectedPoints& sp, const PointsSelection& psel,
            const RngState& rs, const RealD center,
            const RealD sigma) except +qlat_latdata_handler
    void qnorm_field(
            SelectedPoints& sp,
            const SelectedPoints& sp1) except +qlat_latdata_handler
    void set_u_rand(
            SelectedField& sf, const FieldSelection& fsel,
            const RngState& rs, const RealD lower,
            const RealD upper) except +qlat_latdata_handler
    void set_g_rand(
            SelectedField& sf, const FieldSelection& fsel,
            const RngState& rs, const RealD center,
            const RealD sigma) except +qlat_latdata_handler
    void qnorm_field(
            SelectedField& sf,
            const SelectedField& sf1) except +qlat_latdata_handler
    void field_glb_sum_tslice(
            SelectedPoints& sp, const SelectedField& sf,
            const FieldSelection& fsel,
            const Int t_dir) except +qlat_latdata_handler
    void py_field_iadd(Field& f0,
                       const Field& f1) except +qlat_latdata_handler
    void py_field_isub(Field& f0,
                       const Field& f1) except +qlat_latdata_handler
    void py_field_imul_double(
            Field& f, const RealD factor) except +qlat_latdata_handler
    void py_field_imul_complex(
            Field& f, const ComplexD& factor) except +qlat_latdata_handler
    void py_field_imul_real_field(
            Field& f, const Field& f1) except +qlat_latdata_handler
    void py_field_imul_complex_field(
            Field& f, const Field& f1) except +qlat_latdata_handler
    void py_sfield_iadd(
            SelectedField& f0,
            const SelectedField& f1) except +qlat_latdata_handler
    void py_sfield_isub(
            SelectedField& f0,
            const SelectedField& f1) except +qlat_latdata_handler
    void py_sfield_imul_double(
            SelectedField& f, const RealD factor) except +qlat_latdata_handler
    void spoints_iadd_direct(
            SelectedPoints& x,
            const SelectedPoints& y) except +qlat_latdata_handler
    void spoints_isub_direct(
            SelectedPoints& x,
            const SelectedPoints& y) except +qlat_latdata_handler
    void spoints_imul_direct(
            SelectedPoints& x, const RealD factor) except +qlat_latdata_handler
    void spoints_imul_direct(
            SelectedPoints& x,
            const ComplexD& factor) except +qlat_latdata_handler

cdef class FieldCore:
    cdef Field xx


cdef class SelectedFieldCore:
    cdef SelectedField xx


cdef class SelectedPointsCore:
    cdef SelectedPoints xx
