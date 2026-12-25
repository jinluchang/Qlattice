# all cpp level import

from qlat_utils.everything cimport *
from .geometry_ops cimport Geometry, GeometryNode

cdef extern from "qlat/mpi.h" namespace "qlat":

    Long& mpi_level_count() except +qlat_latdata_handler
    Int begin(const Int id_node, const Coordinate& size_node, const Int color) except +qlat_latdata_handler
    Int end(const bool is_preserving_cache) except +qlat_latdata_handler
    const Coordinate& get_size_node() except +qlat_latdata_handler
    const Coordinate& get_coor_node() except +qlat_latdata_handler
    Int bcast(Long& x, const Int root) except +qlat_latdata_handler
    Int bcast(RealD& x, const Int root) except +qlat_latdata_handler
    Int bcast(RealF& x, const Int root) except +qlat_latdata_handler
    Int bcast(ComplexD& x, const Int root) except +qlat_latdata_handler
    Int bcast(ComplexF& x, const Int root) except +qlat_latdata_handler
    Int bcast(std_string& recv, const Int root) except +qlat_latdata_handler
    Int bcast(Coordinate& x, const Int root) except +qlat_latdata_handler
    Int bcast_any(Long& x, const bool b) except +qlat_latdata_handler
    Int bcast_any(RealD& x, const bool b) except +qlat_latdata_handler
    Int bcast_any(RealF& x, const bool b) except +qlat_latdata_handler
    Int bcast_any(ComplexD& x, const bool b) except +qlat_latdata_handler
    Int bcast_any(ComplexF& x, const bool b) except +qlat_latdata_handler
    Long f_bcast_any(const Long& x, const bool b) except +qlat_latdata_handler
    RealD f_bcast_any(const RealD& x, const bool b) except +qlat_latdata_handler
    RealF f_bcast_any(const RealF& x, const bool b) except +qlat_latdata_handler
    ComplexD f_bcast_any(const ComplexD& x, const bool b) except +qlat_latdata_handler
    ComplexF f_bcast_any(const ComplexF& x, const bool b) except +qlat_latdata_handler
    std_vector[Int]& get_id_node_list_for_shuffle() except +qlat_latdata_handler
    std_vector[Int]& get_id_node_in_shuffle_list() except +qlat_latdata_handler
    Int glb_sum_in_place(Long& x) except +qlat_latdata_handler
    Int glb_sum_in_place(RealD& x) except +qlat_latdata_handler
    Int glb_sum_in_place(RealF& x) except +qlat_latdata_handler
    Int glb_sum_in_place(ComplexD& x) except +qlat_latdata_handler
    Int glb_sum_in_place(ComplexF& x) except +qlat_latdata_handler
    bool glb_all(const bool b) except +qlat_latdata_handler
    bool glb_any(const bool b) except +qlat_latdata_handler
    Long f_glb_sum(const Long& ld) except +qlat_latdata_handler
    RealD f_glb_sum(const RealD& ld) except +qlat_latdata_handler
    RealF f_glb_sum(const RealF& ld) except +qlat_latdata_handler
    ComplexD f_glb_sum(const ComplexD& ld) except +qlat_latdata_handler
    ComplexF f_glb_sum(const ComplexF& ld) except +qlat_latdata_handler

cdef extern from "qlat/geometry.h" namespace "qlat":

    bool operator==(const Geometry& geo1, const Geometry& geo2) except +qlat_latdata_handler
    bool operator!=(const Geometry& geo1, const Geometry& geo2) except +qlat_latdata_handler
    std_string show(const Geometry& geo) except +qlat_latdata_handler
    Geometry geo_resize(const Geometry& geo, Int thick) except +qlat_latdata_handler
    Geometry geo_resize(const Geometry& geo, const Coordinate& expansion_left, const Coordinate& expansion_right) except +qlat_latdata_handler
    Geometry geo_eo(const Geometry& geo, Int eo) except +qlat_latdata_handler

cdef extern from "qlat/utils-io.h" namespace "qlat":

    void release_lock() except +qlat_latdata_handler
    bool obtain_lock(const std_string& path) except +qlat_latdata_handler
    void qquit(const std_string& msg) except +qlat_latdata_handler
    void check_time_limit(const RealD budget) except +qlat_latdata_handler
    void check_stop(const std_string& fn) except +qlat_latdata_handler

cdef extern from "qlat/core.h" namespace "qlat":

    const GeometryNode& get_geometry_node()
    cdef cppclass PointsDistType:
        pass
    std_string show(const PointsDistType points_dist_type) except +qlat_latdata_handler
    PointsDistType read_points_dist_type(const std_string& points_dist_type_str) except +qlat_latdata_handler
    cdef cppclass PointsSelection:
        bool initialized
        PointsDistType points_dist_type
        Coordinate total_site
        PointsSelection()
        PointsSelection(const Coordinate& total_site, const Long n_points) except +qlat_latdata_handler
        PointsSelection(const Coordinate& total_site, const Long n_points, const PointsDistType points_dist_type) except +qlat_latdata_handler
        void init()
        void init(const Coordinate& total_site, const Long n_points) except +qlat_latdata_handler
        void init(const Coordinate& total_site, const Long n_points, const PointsDistType points_dist_type) except +qlat_latdata_handler
        Long size()
        Coordinate* data()
        Coordinate& operator[](Long i) except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler
    bool operator==(const PointsSelection& psel1, const PointsSelection& psel2) except +qlat_latdata_handler
    bool operator!=(const PointsSelection& psel1, const PointsSelection& psel2) except +qlat_latdata_handler
    void qswap(PointsSelection& x, PointsSelection& y) except +qlat_latdata_handler
    Int bcast(PointsSelection& psel, const Int root) except +qlat_latdata_handler
    cdef cppclass FieldSelection:
        Long n_elems
        vector[Int64t] ranks
        vector[Long] indices
        FieldSelection()
        void init()
        Geometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler
    void set_psel_from_fsel(PointsSelection& psel, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_fsel_from_psel(FieldSelection& fsel, const PointsSelection& psel, const Geometry& geo, const Long rank_psel) except +qlat_latdata_handler
    Geometry make_geo_from_psel(const PointsSelection& psel) except +qlat_latdata_handler
    void share_points_selection(PointsSelection& dst, const PointsSelection& src) except +qlat_latdata_handler
    void share_field_selection(FieldSelection& dst, const FieldSelection& src) except +qlat_latdata_handler

cdef extern from "qlat/field-expand.h" namespace "qlat":

    cdef cppclass CommPlan:
        CommPlan()

cdef extern from "qlat/field-io.h" namespace "qlat":

    bool is_field(const std_string& path) except +qlat_latdata_handler
    bool is_d_field(const std_string& path) except +qlat_latdata_handler
    bool dist_repartition(const Coordinate& new_size_node, const std_string& path, const std_string& new_path) except +qlat_latdata_handler

cdef extern from "qlat/selected-field-io.h" namespace "qlat":

    Long write_field_selection(const FieldSelection& fsel, const std_string& path) except +qlat_latdata_handler
    Long read_field_selection(FieldSelection& fsel, const std_string& path) except +qlat_latdata_handler
    #
    void update_field_selection(FieldSelection& fsel) except +qlat_latdata_handler
    #
    PointsSelection psel_from_fsel(const FieldSelection& fsel) except +qlat_latdata_handler
    PointsSelection psel_from_fsel_local(const FieldSelection& fsel) except +qlat_latdata_handler
    bool is_matching_fsel(const FieldSelection& fsel1, const FieldSelection& fsel2) except +qlat_latdata_handler
    bool is_containing(const FieldSelection& fsel, const FieldSelection& fsel_small) except +qlat_latdata_handler
    bool is_containing(const FieldSelection& fsel, const PointsSelection& psel_small) except +qlat_latdata_handler
    bool is_containing(const PointsSelection& psel, const FieldSelection& fsel_small) except +qlat_latdata_handler
    bool is_containing(const PointsSelection& psel, const PointsSelection& psel_small) except +qlat_latdata_handler
    void intersect_with(FieldSelection& fsel, const FieldSelection& fsel1) except +qlat_latdata_handler
    PointsSelection intersect(const FieldSelection& fsel, const PointsSelection& psel) except +qlat_latdata_handler

cdef extern from "qlat/selected-shuffle.h" namespace "qlat":

    cdef cppclass SelectedShufflePlan:
        PointsDistType points_dist_type_send
        PointsDistType points_dist_type_recv
        Coordinate total_site
        vector[Coordinate] size_node_send
        vector[Coordinate] coor_node_send
        vector[Coordinate] size_node_recv
        vector[Coordinate] coor_node_recv
        Long num_selected_points_send
        Long num_selected_points_recv
        vector[Long] n_points_selected_points_send
        vector[Long] n_points_selected_points_recv
        Long total_count_send
        Long total_count_recv
        Long total_count_local
        vector[Long] sendcounts
        vector[Long] recvcounts
        vector[Long] sdispls
        vector[Long] rdispls
        void init() except +qlat_latdata_handler
    #
    void set_selected_shuffle_plan_l_from_g(SelectedShufflePlan& ssp, const PointsSelection& psel, const Int root) except +qlat_latdata_handler
    void set_selected_shuffle_plan_l_from_g(SelectedShufflePlan& ssp, const std_vector[PointsSelection]& psel_vec, const std_vector[Int]& root_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_g_from_l(SelectedShufflePlan& ssp, const PointsSelection& psel, const Int root, const Geometry& geo) except +qlat_latdata_handler
    void set_selected_shuffle_plan_g_from_l(SelectedShufflePlan& ssp, const std_vector[PointsSelection]& psel_vec, const std_vector[Int]& root_vec, const std_vector[Geometry]& geo_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_r_from_l(SelectedShufflePlan& ssp, const PointsSelection& psel, const Geometry& geo, const RngState& rs) except +qlat_latdata_handler
    void set_selected_shuffle_plan_r_from_l(SelectedShufflePlan& ssp, const std_vector[PointsSelection]& psel_vec, const std_vector[Geometry]& geo_vec, const RngState& rs) except +qlat_latdata_handler
    void set_selected_shuffle_plan_dist_r_from_l(SelectedShufflePlan& ssp, const PointsSelection& psel, const Geometry& geo, const RngState& rs, const std_vector[Int]& id_node_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_t_slice_from_l(SelectedShufflePlan& ssp, const std_vector[PointsSelection]& psel_vec, const std_vector[Geometry]& geo_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_dist_t_slice_from_l(SelectedShufflePlan& ssp, const PointsSelection& psel, const Geometry& geo, const Int num_field) except +qlat_latdata_handler
    #
    #
    void shuffle_points_selection(PointsSelection& psel, const PointsSelection& psel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(PointsSelection& psel, const PointsSelection& psel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection(std_vector[PointsSelection]& psel_vec, const std_vector[PointsSelection]& psel0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(std_vector[PointsSelection]& psel_vec, const std_vector[PointsSelection]& psel0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    #
    #
    void shuffle_field_selection(PointsSelection& psel, const FieldSelection& fsel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points(SelectedPoints& sp, const SelectedPoints& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back(SelectedPoints& sp, const SelectedPoints& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_vec(std_vector[SelectedPoints]& sp_vec, const std_vector[SelectedPoints]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_vec(std_vector[SelectedPoints]& sp_vec, const std_vector[SelectedPoints]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_field(SelectedPoints& sp, const SelectedField& sf, const SelectedShufflePlan& ssp) except +qlat_latdata_handler

cdef extern from "qlat/selected-points.h" namespace "qlat":

    PointsSelection mk_tslice_points_selection(const Coordinate& total_site, const Int t_dir) except +qlat_latdata_handler
    PointsSelection mk_random_points_selection(const Coordinate& total_site, const Long num, const RngState& rs) except +qlat_latdata_handler
    void set_psel_full(PointsSelection& psel, const Geometry& geo) except +qlat_latdata_handler
    void lat_data_from_points_selection(LatData& ld, const PointsSelection& psel) except +qlat_latdata_handler
    void points_selection_from_lat_data(PointsSelection& psel, const LatData& ld) except +qlat_latdata_handler
    void points_selection_from_lat_data(PointsSelection& psel, const LatData& ld, const PointsDistType points_dist_type) except +qlat_latdata_handler
    void save_points_selection(const PointsSelection& psel, const std_string& path) except +qlat_latdata_handler
    void save_points_selection_info(const PointsSelection& psel, const std_string& path) except +qlat_latdata_handler
    PointsSelection load_points_selection(const std_string& path) except +qlat_latdata_handler
    PointsSelection load_points_selection_info(const std_string& path) except +qlat_latdata_handler
    #

cdef extern from "qlat/selected-field-io.h" namespace "qlat":

    #
    bool is_selected_field(const std_string& path) except +qlat_latdata_handler

cdef extern from "qlat/gauge-action.h" namespace "qlat":

    cdef cppclass GaugeAction:
        bool initialized
        RealD beta
        RealD c1
        void init() except +qlat_latdata_handler
        GaugeAction() except +qlat_latdata_handler

cdef extern from "qlat/hmc.h" namespace "qlat":

    bool metropolis_accept(RealD& accept_prob, const RealD delta_h, const int traj, const RngState& rs_) except +qlat_latdata_handler

cdef extern from "qlat/field-io-ops.h" namespace "qlat":

    void lat_data_from_selected_points(LatData& ld, const SelectedPoints& sp) except +qlat_latdata_handler
    void selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld) except +qlat_latdata_handler

cdef extern from "qlat/field-archive.h" namespace "qlat":

    cdef cppclass ShuffledBitSet:
        FieldSelection fsel
        std_vector[FieldSelection] fsels
        ShuffledBitSet()
    ShuffledBitSet mk_shuffled_bitset(const FieldSelection& fsel, const Coordinate& new_size_node) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const Coordinate& total_site, const PointsSelection& xgs, const Coordinate& new_size_node) except +qlat_latdata_handler
    cdef cppclass ShuffledFieldsWriter:
        std_string path
        Coordinate new_size_node
        ShuffledFieldsWriter()
        void init() except +qlat_latdata_handler
        void init(const std_string& path_, const Coordinate& new_size_node_, const bool is_append) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
    cdef cppclass ShuffledFieldsReader:
        std_string path
        Coordinate new_size_node
        ShuffledFieldsReader()
        void init() except +qlat_latdata_handler
        void init(const std_string& path_, const Coordinate& new_size_node_) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
    Long flush(ShuffledFieldsWriter& sfw) except +qlat_latdata_handler
    void read_through_sync_node(ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    bool does_file_exist_sync_node(const ShuffledFieldsReader& sfr, const std_string& fn) except +qlat_latdata_handler
    bool does_file_exist_sync_node(const ShuffledFieldsWriter& sfw, const std_string& fn) except +qlat_latdata_handler
    bool is_sparse_field_sync_node(const ShuffledFieldsReader& sfr, const std_string& fn) except +qlat_latdata_handler
    std_vector[std_string] list_fields(const ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    std_vector[std_string] list_fields(const ShuffledFieldsWriter& sfw) except +qlat_latdata_handler
    Int truncate_fields_sync_node(const std_string& path, const std_vector[std_string]& fns_keep, const Coordinate& new_size_node) except +qlat_latdata_handler
    std_vector[std_string] properly_truncate_fields_sync_node(const std_string& path, const bool is_check_all, const bool is_only_check, const Coordinate& new_size_node) except +qlat_latdata_handler
    bool has_duplicates(const ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    void fields_build_index(const ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    void fields_build_index(const std_string& path) except +qlat_latdata_handler
    #
    std_vector[std_string] show_all_shuffled_fields_writer() except +qlat_latdata_handler

cdef extern from "qlat/compressed-eigen-io.h" namespace "qlat":

    bool check_compressed_eigen_vectors(const std_string& path) except +qlat_latdata_handler
    bool eigen_system_repartition(const Coordinate& new_size_node, const std_string& path, const std_string& new_path) except +qlat_latdata_handler

cdef extern from "qlat/muon-line.h" namespace "qlat":

    bool has_cuba() except +qlat_latdata_handler
    #
    void test_integrationMultidimensional() except +qlat_latdata_handler
    #
    void clear_muon_line_interpolations() except +qlat_latdata_handler
    Long get_number_of_muon_line_interpolations() except +qlat_latdata_handler
    #
    cdef cppclass IntegrationEps:
        RealD epsabs
        RealD epsrel
        Long mineval
        Long maxeval
        IntegrationEps()
    # epsabs = 1e-8
    # epsrel = 1e-3
    # mineval = 1024 * 1024
    # maxeval = 1024 * 1024 * 1024
    # dims = [ 6, 6, 6, 6, 6, ] ~ [ 16, 16, 16, 16, 16, ]
    bool compute_save_muonline_interpolation_cc(
            const std_string& path,
            const std_vector[Int]& dims,
            const IntegrationEps& eps) except +qlat_latdata_handler
    std_vector[RealD] muon_line_sym_py(
            const CoordinateD& x,
            const CoordinateD& y,
            const IntegrationEps& eps) except +qlat_latdata_handler
    #
    bool load_multiple_muonline_interpolations(const std_string& path, std_vector[Long] idx_list) except +qlat_latdata_handler
    #
    std_vector[std_vector[RealD]] get_muon_line_m_extra_weights_default() except +qlat_latdata_handler
    std_vector[std_vector[RealD]]& get_muon_line_m_extra_weights() except +qlat_latdata_handler
    void set_muon_line_m_extra_weights(const std_vector[std_vector[RealD]]& weight) except +qlat_latdata_handler
    #
    std_vector[RealD] get_muon_line_m_py(
            const CoordinateD& x, const CoordinateD& y,
            const CoordinateD& z,
            const Int idx,
            const IntegrationEps& eps) except +qlat_latdata_handler
    std_vector[RealD] get_muon_line_m_extra_py(const CoordinateD& x,
            const CoordinateD& y,
            const CoordinateD& z,
            const Int tag) except +qlat_latdata_handler
    std_vector[RealD] get_muon_line_m_extra_lat_py(
            const Coordinate& x, const Coordinate& y, const Coordinate& z,
            const Coordinate& total_site, const RealD a, const Int tag) except +qlat_latdata_handler

cdef extern from "qlat/hlbl-contract.h" namespace "qlat":

    cdef cppclass SlTable:
        Int s_limit
        Int l_limit
        std_vector[ComplexD] table
        void init() except +qlat_latdata_handler
        void init(const Int s, const Int l) except +qlat_latdata_handler
        void init(const Coordinate& total_site) except +qlat_latdata_handler
    cdef cppclass CurrentMomentsWilsonMatrix:
        void init() except +qlat_latdata_handler
        void init(const Int lsize) except +qlat_latdata_handler
    #
    #
    #
    #
    #
    Int glb_sum_in_place(CurrentMomentsWilsonMatrix& cm) except +qlat_latdata_handler
    #
    std_vector[std_string] contract_four_pair_labels(const std_vector[std_string]& tags) except +qlat_latdata_handler
    #
    #
    std_vector[std_string] contract_two_plus_two_pair_labels() except +qlat_latdata_handler
    #
    #

cdef extern from "qlat/flowed-hmc.h" namespace "qlat":

    cdef cppclass FlowStepInfo:
        Int mask
        Int mu
        RealD epsilon
        Int flow_size
        FlowStepInfo()
        FlowStepInfo(const Int mask_, const Int mu_, const RealD epsilon_,
                const Int flow_size_) except +qlat_latdata_handler
    cdef cppclass FlowInfo:
        std_vector[FlowStepInfo] v
        FlowInfo()
        FlowInfo(const FlowInfo&) except +qlat_latdata_handler
    std_string show(const FlowInfo& fi) except +qlat_latdata_handler
    FlowInfo mk_flow_info_step(const RngState& rs, const RealD epsilon) except +qlat_latdata_handler
    FlowInfo mk_flow_info_step(const RngState& rs, const RealD epsilon,
            const RealD epsilon2) except +qlat_latdata_handler

cdef extern from "qlat/scalar-action.h" namespace "qlat":

    cdef cppclass ScalarAction:
        bool initialized
        RealD m_sq
        RealD lmbd
        RealD alpha
        ScalarAction() except +qlat_latdata_handler
        ScalarAction(const RealD m_sq_, const RealD lmbd_,
                const RealD alpha_) except +qlat_latdata_handler

cdef extern from "qlat/qm-action.h" namespace "qlat":

    cdef cppclass QMAction:
        bool initialized
        RealD alpha
        RealD beta
        RealD FV_offset
        RealD TV_offset
        RealD center_bar
        RealD V_FV_min
        RealD barrier_strength
        RealD L
        RealD M
        RealD epsilon
        Long t_FV_out
        Long t_FV_mid
        RealD dt
        bool measure_offset_L
        bool measure_offset_M
        QMAction() except +qlat_latdata_handler
        QMAction(const RealD alpha_, const RealD beta_,
                const RealD V_FV_min_, const RealD FV_offset_,
                const RealD TV_offset_, const RealD barrier_strength_,
                const RealD L_, const RealD M_, const RealD epsilon_,
                const Long t_FV_out_, const Long t_FV_mid_, const RealD dt_,
                const bool measure_offset_L_,
                const bool measure_offset_M_) except +qlat_latdata_handler
        RealD V(const Vector[RealD]& x, const Long t) except +qlat_latdata_handler
        RealD dV(const Vector[RealD]& x, const Long t, const int idx) except +qlat_latdata_handler

cdef extern from "qlat/fermion-action.h" namespace "qlat":

    cdef cppclass FermionAction:
        bool initialized
        RealD mass
        Int ls
        RealD m5
        RealD mobius_scale
        bool is_multiplying_dminus
        bool is_using_zmobius
        Int cg_diagonal_mee
        std_vector[ComplexD] bs
        std_vector[ComplexD] cs
        FermionAction() except +qlat_latdata_handler
        FermionAction(const RealD mass_, const Int ls_, const RealD m5_,
                const RealD mobius_scale_,
                const bool is_multiplying_dminus_,
                const bool is_using_zmobius_) except +qlat_latdata_handler

cdef extern from "qlat/dslash.h" namespace "qlat":

    cdef cppclass InverterDomainWall:
        InverterDomainWall() except +qlat_latdata_handler
        void setup() except +qlat_latdata_handler
        RealD& stop_rsd() except +qlat_latdata_handler
        Long& max_num_iter() except +qlat_latdata_handler
        Long& max_mixed_precision_cycle() except +qlat_latdata_handler

cdef extern from "qlat/hmc-stats.h" namespace "qlat":

    void save_gm_force_magnitudes_list(const std_string& fn) except +qlat_latdata_handler

cdef extern from "qlat/vector_utils/utils_read_txt.h" namespace "qlat":

    void corr_dat_create(const std_string& filename, const std_string& key_T,
            const std_string& dimN, const std_string& info) except +qlat_latdata_handler
    void corr_dat_info(const std_string& filename,
            const std_string& info) except +qlat_latdata_handler

cdef extern from "qlat/core.h" namespace "qlat":

    ctypedef DataType FieldElemType
    cdef cppclass Field:
        Field()
        Field(const FieldElemType) except +qlat_latdata_handler
        Field(const Geometry& geo, const Int multiplicity,
              const FieldElemType) except +qlat_latdata_handler
        FieldElemType elem_type
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Geometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler
    cdef cppclass SelectedField:
        SelectedField()
        SelectedField(const FieldElemType) except +qlat_latdata_handler
        SelectedField(const FieldSelection& fsel, const Int multiplicity,
                      const FieldElemType) except +qlat_latdata_handler
        FieldElemType elem_type
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Long get_n_elems() except +qlat_latdata_handler
        Geometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        FieldSelection& get_fsel() except +qlat_latdata_handler
        const FieldSelection& get_fsel() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler
    cdef cppclass SelectedPoints:
        SelectedPoints()
        SelectedPoints(const FieldElemType) except +qlat_latdata_handler
        SelectedPoints(const PointsSelection& psel, const Int multiplicity,
                       const FieldElemType) except +qlat_latdata_handler
        SelectedPoints(const Long n_points, const Int multiplicity,
                       const PointsDistType points_dist_type,
                       const FieldElemType) except +qlat_latdata_handler
        FieldElemType elem_type
        bool is_initialized() except +qlat_latdata_handler
        Int get_multiplicity() except +qlat_latdata_handler
        Long get_n_points() except +qlat_latdata_handler
        PointsDistType get_points_dist_type() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        PointsSelection& get_psel() except +qlat_latdata_handler
        const PointsSelection& get_psel() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler
    void share_selected_field_selection(SelectedField& sf, const FieldSelection& fsel) except +qlat_latdata_handler
    void clear_selected_field_selection(SelectedField& sf) except +qlat_latdata_handler
    void share_selected_points_selection(SelectedPoints& sp, const PointsSelection& psel) except +qlat_latdata_handler
    void clear_selected_points_selection(SelectedPoints& sp) except +qlat_latdata_handler


cdef extern from "qlat/field-ops.h" namespace "qlat":

    Geometry qswap_cast(Field& f1, SelectedPoints& f2) except +qlat_latdata_handler
    Geometry qswap_cast(Field& f1, SelectedPoints& f2, const Geometry& geo2) except +qlat_latdata_handler
    Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2) except +qlat_latdata_handler
    Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2, const Geometry& geo2) except +qlat_latdata_handler
    void qswap_cast(PointsSelection& f1, SelectedPoints& f2, Coordinate& total_site2) except +qlat_latdata_handler
    void contract_pion(LatData& ld, const Field& prop, Int tslice_src) except +qlat_latdata_handler
    void contract_pion(LatData& ld, const SelectedField& prop, Int tslice_src, const FieldSelection& fsel) except +qlat_latdata_handler
    void contract_chvp3(LatData& ld, const SelectedField& prop1, const SelectedField& prop2, Int tslice_src, const FieldSelection& fsel) except +qlat_latdata_handler
    void qswap(Field& x, Field& y) except +qlat_latdata_handler
    void qswap(SelectedField& x, SelectedField& y) except +qlat_latdata_handler
    void qswap(SelectedPoints& x, SelectedPoints& y) except +qlat_latdata_handler
    std_vector[RealD] py_get_omega_fermion_action_re(const FermionAction& fa) except +qlat_latdata_handler
    std_vector[RealD] py_get_omega_fermion_action_im(const FermionAction& fa) except +qlat_latdata_handler
    void py_set_stop_rsd_inverter_domain_wall(InverterDomainWall& inv, const RealD stop_rsd) except +qlat_latdata_handler
    void py_set_max_num_iter_inverter_domain_wall(InverterDomainWall& inv, const Long max_num_iter) except +qlat_latdata_handler
    void py_set_max_mixed_precision_cycle_inverter_domain_wall(InverterDomainWall& inv, const Long max_mixed_precision_cycle) except +qlat_latdata_handler
    void invert_prop_dw(Field& sol, const Field& src, const InverterDomainWall& inv) except +qlat_latdata_handler
    void py_set_rand_u1_src_psel(Field& prop, Field& fu1, const PointsSelection& psel, const Geometry& geo, const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_psel(SelectedPoints& sp_prop, const Field& prop, const Field& fu1, const PointsSelection& psel) except +qlat_latdata_handler
    void py_set_rand_u1_src_fsel(Field& prop, Field& fu1, const FieldSelection& fsel, const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_fsel(SelectedField& sf_prop, const Field& prop, const Field& fu1, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_ff_vec_from_prop_vec(std_vector[Field]& ff_vec, const Field& prop) except +qlat_latdata_handler
    void set_prop_from_ff_vec_vec(Field& prop, const std_vector[Field]& ff_vec) except +qlat_latdata_handler

cdef extern from "qlat/hmc.h" namespace "qlat":

    void set_rand_gauge_momentum(Field& gm, const RealD sigma, const RngState& rs) except +qlat_latdata_handler
    void set_rand_gauge_momentum(Field& gm, const Field& mf, const RngState& rs) except +qlat_latdata_handler
    RealD gm_hamilton_node(const Field& gm) except +qlat_latdata_handler
    RealD gm_hamilton_node(const Field& gm, const Field& mf) except +qlat_latdata_handler
    RealD gf_hamilton_node(const Field& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void gf_evolve(Field& gf, const Field& gm, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve(Field& gf, const Field& gm, const Field& mf, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(Field& gf, const Field& gm_dual, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(Field& gf, const Field& gm_dual, const Field& mf_dual, const RealD step_size) except +qlat_latdata_handler
    void field_color_matrix_exp(Field& fc, const Field& fc1, const ComplexD coef) except +qlat_latdata_handler
    void field_color_matrix_mul(Field& fc, const Field& fc1, const Field& fc2) except +qlat_latdata_handler
    void set_gm_force(Field& gm_force, const Field& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void set_gm_force_dual(Field& gm_force_dual, const Field& gf, const Field& gm_force) except +qlat_latdata_handler
    void gm_apply_gauge_transformation(Field& gm, const Field& gm0, const Field& gt, const bool is_dagger) except +qlat_latdata_handler
    RealD project_gauge_transform(Field& gm, Field& gm_dual, const Field& mf, const Field& mf_dual) except +qlat_latdata_handler
    void set_gauge_transform_momentum(Field& gm, Field& gm_dual, const Field& gtm) except +qlat_latdata_handler
    void dot_gauge_momentum(Field& f, const Field& gm1, const Field& gm2) except +qlat_latdata_handler
    void set_anti_hermitian_matrix_from_basis(Field& fc, const Field& basis) except +qlat_latdata_handler
    void set_basis_from_anti_hermitian_matrix(Field& basis, const Field& fc) except +qlat_latdata_handler

cdef extern from "qlat/flowed-hmc.h" namespace "qlat":

    void gf_flow(Field& gf, const Field& gf0, const FlowInfo& fi) except +qlat_latdata_handler
    void gf_flow_inv(Field& gf, const Field& gf1, const FlowInfo& fi) except +qlat_latdata_handler
    RealD gf_hamilton_flowed_node(const Field& gf0, const GaugeAction& ga, const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed(Field& gm_force, const Field& gf0, const GaugeAction& ga, const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed_no_det(Field& gm_force, const Field& gm_force_pre, const Field& gf0, const FlowInfo& fi) except +qlat_latdata_handler

cdef extern from "qlat/hmc-stats.h" namespace "qlat":

    std_vector[RealD] get_gm_force_magnitudes(const Field& gm_force, const Int n_elems) except +qlat_latdata_handler
    void display_gm_force_magnitudes(const Field& gm_force, const Int n_elems) except +qlat_latdata_handler
    void display_gauge_field_info_table_with_wilson_flow(const std_string& fn_gf_info, const std_string& fn_wilson_flow_energy, const Field& gf, const RealD flow_time, const Int flow_steps, const Int steps, const RealD c1) except +qlat_latdata_handler

cdef extern from "qlat/qcd-prop.h" namespace "qlat":

    void set_point_src(Field& prop, const Geometry& geo_input, const Coordinate& xg, const ComplexD& value) except +qlat_latdata_handler
    void set_wall_src(Field& prop, const Geometry& geo_input, const Int tslice, const CoordinateD& lmom) except +qlat_latdata_handler
    void set_rand_vol_u1(Field& fu1, const Geometry& geo_input, const Int multiplicity, const RngState& rs) except +qlat_latdata_handler
    void set_rand_vol_u1_src(Field& prop, const Field& fu1) except +qlat_latdata_handler
    void free_invert(Field& p_sol, const Field& p_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_invert(Field& sp_sol, const Field& sp_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_mom_invert(Field& p_sol, const Field& p_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_mom_invert(Field& sp_sol, const Field& sp_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void invert_qed(Field& sp_sol, const Field& sp_src, const Field& gf1, const RealD mass, const RealD m5, const Int ls, const vector[ComplexD]& t_wick_phase_factor_vec, const bool is_dagger, const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(Field& prop_msc, const Field& prop_wm) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedField& prop_msc, const SelectedField& prop_wm) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedPoints& prop_msc, const SelectedPoints& prop_wm) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(Field& prop_wm, const Field& prop_msc) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedField& prop_wm, const SelectedField& prop_msc) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedPoints& prop_wm, const SelectedPoints& prop_msc) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedPoints& ps_prop, const PointsSelection& psel, const Int tslice_flip_tpbc, const Int t_size) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedField& s_prop, const FieldSelection& fsel, const Int tslice_flip_tpbc) except +qlat_latdata_handler
    void free_scalar_mom_invert(Field& f, const RealD mass, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_scalar_deriv_mom(Field& f, const vector[Int]& deriv_order, const CoordinateD& momtwist, const bool is_even_deriv_central) except +qlat_latdata_handler

cdef extern from "qlat/dslash.h" namespace "qlat":

    void setup_inverter(InverterDomainWall& inv, const Field& gf, const FermionAction& fa) except +qlat_latdata_handler

cdef extern from "qlat/hlbl-contract.h" namespace "qlat":

    std_vector[SlTable] contract_four_pair_no_glb_sum(const ComplexD& coef, const PointsSelection& psel, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy, const Geometry& geo, const Long idx_xg_x, const Long idx_xg_y, const SelectedPoints& smf_d, const SelectedPoints& sc_xy, const SelectedPoints& sc_yx, const CurrentMomentsWilsonMatrix& cm_xy, const CurrentMomentsWilsonMatrix& cm_yx, const Int inv_type, const std_vector[std_string]& tags, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    std_vector[SlTable] contract_two_plus_two_pair_no_glb_sum(Long& n_points_selected, Long& n_points_computed, const ComplexD& coef, const Geometry& geo, const PointsSelection& psel, const SelectedPoints& psel_prob, const PointsSelection& psel_lps, const SelectedPoints& psel_lps_prob, const Long idx_xg_x, const SelectedPoints& lps_hvp_x, const SelectedPoints& edl_list_c, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    void set_current_moments_from_current(CurrentMomentsWilsonMatrix& cm, const SelectedPoints& current, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy, const Geometry& geo) except +qlat_latdata_handler
    void set_local_current_from_props(SelectedPoints& scf, const SelectedPoints& sprop1, const SelectedPoints& sprop2, const PointsSelection& psel_d, const Geometry& geo) except +qlat_latdata_handler
    void set_m_z_field_tag(SelectedPoints& smf_d, const PointsSelection& psel_d, const Geometry& geo, const Coordinate& xg_x, const Coordinate& xg_y, const RealD a, const Int tag) except +qlat_latdata_handler
    RealD set_psel_d_prob_xy(SelectedPoints& psel_d_prob_xy, const PointsSelection& psel, SelectedPoints& psel_prob, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob, const Long idx_xg_x, const Long idx_xg_y) except +qlat_latdata_handler
