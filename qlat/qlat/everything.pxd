# all cpp level import

from qlat_utils.everything cimport *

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

    cdef cppclass GeometryNode:
        bool initialized
        Int num_node
        Int id_node
        Coordinate size_node
        Coordinate coor_node
        GeometryNode()
        void init()
        void init(const Int id_node, const Coordinate& size_node) except +qlat_latdata_handler
        void init(const Coordinate& coor_node, const Coordinate& size_node) except +qlat_latdata_handler
    cdef cppclass Geometry:
        bool initialized
        GeometryNode geon
        Int eo
        Coordinate node_site
        Coordinate expansion_left
        Coordinate expansion_right
        Coordinate node_site_expanded
        bool is_only_local
        Geometry()
        void init()
        void init(const Coordinate& total_site) except +qlat_latdata_handler
        void init(const Coordinate& coor_node, const Coordinate& size_node, const Coordinate& node_site) except +qlat_latdata_handler
        void init(const Int& id_node, const Coordinate& size_node, const Coordinate& node_site) except +qlat_latdata_handler
        void reset_node_site_expanded() except +qlat_latdata_handler
        Coordinate total_site()
        Coordinate local_site()
        Long local_volume() except +qlat_latdata_handler
        Long local_volume_expanded() except +qlat_latdata_handler
        Long total_volume() except +qlat_latdata_handler
        Long spatial_volume() except +qlat_latdata_handler
        bool is_local(const Coordinate& x)
        Coordinate coordinate_g_from_l(const Coordinate& xl)
        Coordinate coordinate_l_from_g(const Coordinate& xg)
        Long index_from_coordinate(const Coordinate& xl)
        Coordinate coordinate_from_index(const Long index)
        Long index_from_g_coordinate(const Coordinate& xg)
        Coordinate g_coordinate_from_index(const Long index)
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

cdef extern from "qlat/fields-io.h" namespace "qlat":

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
    void share_selected_field_selection(SelectedField& sf, const FieldSelection& fsel) except +qlat_latdata_handler
    void clear_selected_field_selection(SelectedField& sf) except +qlat_latdata_handler
    void share_selected_points_selection(SelectedPoints& sp, const PointsSelection& psel) except +qlat_latdata_handler
    void clear_selected_points_selection(SelectedPoints& sp) except +qlat_latdata_handler

cdef extern from "qlat/field-any.h" namespace "qlat":

    std_vector[RealD] py_get_omega_fermion_action_re(const FermionAction& fa) except +qlat_latdata_handler
    std_vector[RealD] py_get_omega_fermion_action_im(const FermionAction& fa) except +qlat_latdata_handler
    void py_set_stop_rsd_inverter_domain_wall(InverterDomainWall& inv, const RealD stop_rsd) except +qlat_latdata_handler
    void py_set_max_num_iter_inverter_domain_wall(InverterDomainWall& inv, const Long max_num_iter) except +qlat_latdata_handler
    void py_set_max_mixed_precision_cycle_inverter_domain_wall(InverterDomainWall& inv, const Long max_mixed_precision_cycle) except +qlat_latdata_handler

cdef extern from "qlat/field-any.h" namespace "qlat":

    void set_field_m(Field& f, const Field& f1, const Int m, const Int m1, const Int sizeof_m) except +qlat_latdata_handler
    void assign_field(Field& f, const Field& f1) except +qlat_latdata_handler
    void set_xg_field(Field& f, const Geometry& geo) except +qlat_latdata_handler
    void set_sqrt_field(Field& f, const Field& f1) except +qlat_latdata_handler
    CommPlan py_make_comm_plan(const Field& marks) except +qlat_latdata_handler
    void mk_field_selection(Field& f_rank, const Geometry& geo, const Int64t val) except +qlat_latdata_handler
    void mk_field_selection(Field& f_rank, const Coordinate& total_site, const Long n_per_tslice, const RngState& rs) except +qlat_latdata_handler
    void add_field_selection(Field& f_rank, const PointsSelection& psel, const Long rank_psel) except +qlat_latdata_handler
    void add_field_selection(Field& f_rank, const FieldSelection& fsel) except +qlat_latdata_handler
    void shuffle_selected_points_char(SelectedPoints& spc, const SelectedPoints& spc0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_char(SelectedPoints& spc, const SelectedPoints& spc0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void set_sqrt_field(SelectedPoints& sp, const SelectedPoints& sp1) except +qlat_latdata_handler
    void set_sqrt_field(SelectedField& f, const SelectedField& f1) except +qlat_latdata_handler
    void set_wall_src(Field& prop, const Geometry& geo_input, const Int tslice, const CoordinateD& lmom) except +qlat_latdata_handler
    void set_point_src(Field& prop, const Geometry& geo_input, const Coordinate& xg, const ComplexD& value) except +qlat_latdata_handler
    void set_rand_vol_u1(Field& fu1, const Geometry& geo_input, const Int multiplicity, const RngState& rs) except +qlat_latdata_handler
    void set_rand_vol_u1_src(Field& prop, const Field& fu1) except +qlat_latdata_handler
    void free_invert(Field& p_sol, const Field& p_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_mom_invert(Field& p_sol, const Field& p_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(Field& prop_wm, const Field& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(Field& prop_msc, const Field& prop_wm) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedField& prop_wm, const SelectedField& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedField& prop_msc, const SelectedField& prop_wm) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedPoints& prop_wm, const SelectedPoints& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedPoints& prop_msc, const SelectedPoints& prop_wm) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedPoints& ps_prop, const PointsSelection& psel, const Int tslice_flip_tpbc, const Int t_size) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedField& s_prop, const FieldSelection& fsel, const Int tslice_flip_tpbc) except +qlat_latdata_handler
    void py_set_rand_u1_src_psel(Field& prop, Field& fu1, const PointsSelection& psel, const Geometry& geo, const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_psel(SelectedPoints& sp_prop, const Field& prop, const Field& fu1, const PointsSelection& psel) except +qlat_latdata_handler
    void py_set_rand_u1_src_fsel(Field& prop, Field& fu1, const FieldSelection& fsel, const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_fsel(SelectedField& sf_prop, const Field& prop, const Field& fu1, const FieldSelection& fsel) except +qlat_latdata_handler
    void gf_ape_smear(Field& gf, const Field& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_su_projection(Field& gf, const RealD tolerance) except +qlat_latdata_handler
    void gf_ape_smear_no_proj_rescaling(Field& gf, const Field& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_ape_smear_no_proj(Field& gf, const Field& gf0, const RealD alpha, const Long num_step, const RealD& accumulated_alpha) except +qlat_latdata_handler
    void gf_ape_smear_spatial(Field& gf, const Field& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_hyp_smear(Field& gf, const Field& gf0, const RealD alpha1, const RealD alpha2, const RealD alpha3, const Long num_step) except +qlat_latdata_handler
    void prop_smear(Field& prop, const Field& gf, const RealD coef, const Int num_step, const CoordinateD& mom, const bool smear_in_time_dir) except +qlat_latdata_handler
    void gf_reduce_half(Field& hgf, const Field& gf) except +qlat_latdata_handler
    void prop_smear_qlat_convention(Field& prop, const Field& gf, const RealD coef, const Int num_step, const CoordinateD& mom, const bool smear_in_time_dir, const Int mode) except +qlat_latdata_handler
    RealD gf_avg_plaq(const Field& gf) except +qlat_latdata_handler
    RealD gf_avg_spatial_plaq(const Field& gf) except +qlat_latdata_handler
    RealD gf_avg_link_trace(const Field& gf) except +qlat_latdata_handler
    void gf_plaq_field(Field& f_plaq, const Field& gf) except +qlat_latdata_handler
    RealD gf_local_avg_plaq(const Field& gf, const Coordinate& block_site) except +qlat_latdata_handler
    void unitarize(Field& gf) except +qlat_latdata_handler
    void make_tr_less_anti_herm_matrix(Field& fc) except +qlat_latdata_handler
    Long save_gauge_transform_cps(const Field& gt, const std_string& path) except +qlat_latdata_handler
    Long load_gauge_transform_cps(Field& gt, const std_string& path) except +qlat_latdata_handler
    void twist_boundary_at_boundary(Field& gf, const RealD lmom, const Int mu) except +qlat_latdata_handler
    void py_twist_boundary_at_boundary(Field& gf, const RealD lmom, const Int mu) except +qlat_latdata_handler
    void set_left_expanded_gauge_field(Field& gf1, const Field& gf) except +qlat_latdata_handler
    ColorMatrix gf_avg_wilson_loop(const Field& gf, const Int l, const Int t) except +qlat_latdata_handler
    void set_g_rand_color_matrix_field(Field& fc, const RngState& rs, const RealD sigma, const Int n_step) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(Field& wilson_line_field, const Int wilson_line_field_m, const Field& gf_ext, const std_vector[Int]& path) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(Field& wilson_line_field, const Int wilson_line_field_m, const Field& gf_ext, const std_vector[Int]& path, const std_vector[Int]& path_n) except +qlat_latdata_handler
    void gt_apply_gauge_transformation(Field& gt0, const Field& gt1) except +qlat_latdata_handler
    void gt_apply_gauge_transformation(Field& gt, const Field& gt0, const Field& gt1) except +qlat_latdata_handler
    void gf_apply_gauge_transformation(Field& gf, const Field& gf0, const Field& gt, const bool is_dagger) except +qlat_latdata_handler
    void gt_invert(Field& gt, const Field& gt0) except +qlat_latdata_handler
    void ff_apply_gauge_transformation(Field& ff, const Field& ff0, const Field& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(Field& prop, const Field& prop0, const Field& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(SelectedField& prop, const SelectedField& prop0, const Field& gt, const FieldSelection& fsel) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(SelectedPoints& prop, const SelectedPoints& prop0, const Field& gt, const PointsSelection& psel) except +qlat_latdata_handler
    void set_rand_gauge_momentum(Field& gm, const RealD sigma, const RngState& rs) except +qlat_latdata_handler
    void set_rand_gauge_momentum(Field& gm, const Field& mf, const RngState& rs) except +qlat_latdata_handler
    RealD gm_hamilton_node(const Field& gm) except +qlat_latdata_handler
    RealD gm_hamilton_node(const Field& gm, const Field& mf) except +qlat_latdata_handler
    RealD gf_hamilton_node(const Field& gf, const GaugeAction& ga) except +qlat_latdata_handler
    RealD gf_hamilton(const Field& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void gf_evolve(Field& gf, const Field& gm, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(Field& gf, const Field& gm_dual, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve(Field& gf, const Field& gm, const Field& mf, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(Field& gf, const Field& gm_dual, const Field& mf_dual, const RealD step_size) except +qlat_latdata_handler
    void field_color_matrix_exp(Field& fc, const Field& fc1, const ComplexD coef) except +qlat_latdata_handler
    void field_color_matrix_mul(Field& fc, const Field& fc1, const Field& fc2) except +qlat_latdata_handler
    void set_gm_force(Field& gm_force, const Field& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void gm_apply_gauge_transformation(Field& gm, const Field& gm0, const Field& gt, const bool is_dagger) except +qlat_latdata_handler
    void set_gm_force_dual(Field& gm_force_dual, const Field& gf, const Field& gm_force) except +qlat_latdata_handler
    RealD project_gauge_transform(Field& gm, Field& gm_dual, const Field& mf, const Field& mf_dual) except +qlat_latdata_handler
    void set_gauge_transform_momentum(Field& gm, Field& gm_dual, const Field& gtm) except +qlat_latdata_handler
    void dot_gauge_momentum(Field& f, const Field& gm1, const Field& gm2) except +qlat_latdata_handler
    void set_anti_hermitian_matrix_from_basis(Field& fc, const Field& basis) except +qlat_latdata_handler
    void set_basis_from_anti_hermitian_matrix(Field& basis, const Field& fc) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const Field& f_rank, const Coordinate& new_size_node) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const Field& f_rank, const PointsSelection& xgs, const Coordinate& new_size_node) except +qlat_latdata_handler
    void set_wilson_flow_z(Field& z, const Field& gf, const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step_euler(Field& gf, const Field& gf0, const RealD epsilon, const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step(Field& gf, const Field& gf0, const RealD epsilon, const RealD c1) except +qlat_latdata_handler
    void gf_energy_density_dir_field(Field& fd, const Field& gf) except +qlat_latdata_handler
    void gf_energy_density_field(Field& fd, const Field& gf) except +qlat_latdata_handler
    RealD gf_energy_density(const Field& gf) except +qlat_latdata_handler
    void set_plaq_flow_z(Field& z, const Field& gf, const Field& plaq_factor) except +qlat_latdata_handler
    void gf_stout_smear(Field& gf, const Field& gf0, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_block(Field& gf, const Field& gf0, const Coordinate& block_site, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_local(Field& gf, const Field& gf0, const Coordinate& block_site, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void set_local_tree_gauge_f_dir(Field& f_dir, const Geometry& geo, const Coordinate& block_site, const bool is_uniform, const RngState& rs) except +qlat_latdata_handler
    void gt_local_tree_gauge(Field& gt_inv, const Field& gf, const Field& f_dir, const Int num_step) except +qlat_latdata_handler
    RealD topology_charge_5(const Field& gf) except +qlat_latdata_handler
    void clf_plaq_action_density_field(Field& topf, const Field& gf) except +qlat_latdata_handler
    void clf_spatial_plaq_action_density_field(Field& topf, const Field& gf) except +qlat_latdata_handler
    void clf_topology_field(Field& topf, const Field& gf) except +qlat_latdata_handler
    void clf_topology_field_5(Field& topf, const Field& gf) except +qlat_latdata_handler
    void clf_topology_field_5_terms(Field& topf, const Field& gf) except +qlat_latdata_handler
    void set_m_z_field_tag(SelectedPoints& smf_d, const PointsSelection& psel_d, const Geometry& geo, const Coordinate& xg_x, const Coordinate& xg_y, const RealD a, const Int tag) except +qlat_latdata_handler
    void set_local_current_from_props(SelectedPoints& scf, const SelectedPoints& sprop1, const SelectedPoints& sprop2, const PointsSelection& psel_d, const Geometry& geo) except +qlat_latdata_handler
    RealD set_psel_d_prob_xy(SelectedPoints& psel_d_prob_xy, const PointsSelection& psel, SelectedPoints& psel_prob, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob, const Long idx_xg_x, const Long idx_xg_y) except +qlat_latdata_handler
    void set_current_moments_from_current(CurrentMomentsWilsonMatrix& cm, const SelectedPoints& current, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy, const Geometry& geo) except +qlat_latdata_handler
    std_vector[SlTable] contract_four_pair_no_glb_sum(const ComplexD& coef, const PointsSelection& psel, const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy, const Geometry& geo, const Long idx_xg_x, const Long idx_xg_y, const SelectedPoints& smf_d, const SelectedPoints& sc_xy, const SelectedPoints& sc_yx, const CurrentMomentsWilsonMatrix& cm_xy, const CurrentMomentsWilsonMatrix& cm_yx, const Int inv_type, const std_vector[std_string]& tags, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    std_vector[SlTable] contract_two_plus_two_pair_no_glb_sum(Long& n_points_selected, Long& n_points_computed, const ComplexD& coef, const Geometry& geo, const PointsSelection& psel, const SelectedPoints& psel_prob, const PointsSelection& psel_lps, const SelectedPoints& psel_lps_prob, const Long idx_xg_x, const SelectedPoints& lps_hvp_x, const SelectedPoints& edl_list_c, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    void free_invert(Field& sp_sol, const Field& sp_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_mom_invert(Field& sp_sol, const Field& sp_src, const RealD mass, const RealD m5, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_scalar_mom_invert(Field& f, const RealD mass, const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_scalar_deriv_mom(Field& f, const vector[Int]& deriv_order, const CoordinateD& momtwist, const bool is_even_deriv_central) except +qlat_latdata_handler
    void invert_qed(Field& sp_sol, const Field& sp_src, const Field& gf1, const RealD mass, const RealD m5, const Int ls, const vector[ComplexD]& t_wick_phase_factor_vec, const bool is_dagger, const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    Long invert_dwf_qed(Field& f_out4d, const Field& f_in4d, const Field& gf1, const RealD mass, const RealD m5, const Int ls, const vector[ComplexD]& t_wick_phase_factor_vec, const bool is_dagger, const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    Long cg_with_m_dwf_qed(Field& f_out5d, const Field& f_in5d, const Field& gf1, const RealD mass, const RealD m5, const Int ls, const vector[ComplexD]& t_wick_phase_factor_vec, const bool is_dagger, const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    void multiply_m_dwf_qed(Field& f_out, const Field& f_in, const Field& gf1, const RealD mass, const RealD m5, const Int ls, const vector[ComplexD]& t_wick_phase_factor_vec, const bool is_dagger) except +qlat_latdata_handler
    void gf_flow(Field& gf, const Field& gf0, const FlowInfo& fi) except +qlat_latdata_handler
    void gf_flow_inv(Field& gf, const Field& gf1, const FlowInfo& fi) except +qlat_latdata_handler
    RealD gf_hamilton_flowed_node(const Field& gf0, const GaugeAction& ga, const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed(Field& gm_force, const Field& gf0, const GaugeAction& ga, const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed_no_det(Field& gm_force, const Field& gm_force_pre, const Field& gf0, const FlowInfo& fi) except +qlat_latdata_handler
    void setup_inverter(InverterDomainWall& inv, const Field& gf, const FermionAction& fa) except +qlat_latdata_handler
    void display_gm_force_magnitudes(const Field& gm_force, const Int n_elems) except +qlat_latdata_handler
    std_vector[RealD] get_gm_force_magnitudes(const Field& gm_force, const Int n_elems) except +qlat_latdata_handler
    void display_gauge_field_info_table_with_wilson_flow(const std_string& fn_gf_info, const std_string& fn_wilson_flow_energy, const Field& gf, const RealD flow_time, const Int flow_steps, const Int steps, const RealD c1) except +qlat_latdata_handler
    void contract_pion(LatData& ld, const Field& prop, const Int tslice_src) except +qlat_latdata_handler
    void contract_pion(LatData& ld, const SelectedField& prop, const Int tslice_src, const FieldSelection& fsel) except +qlat_latdata_handler
    void contract_chvp3(LatData& ld, const SelectedField& prop1, const SelectedField& prop2, const Int tslice_src, const FieldSelection& fsel) except +qlat_latdata_handler
    void py_contract_chvp_16(Field& chvp, const Field& prop1, const Field& prop2) except +qlat_latdata_handler
    RealD py_diff_gauge(Field& g0, Field& g1) except +qlat_latdata_handler
    void py_diff_prop(Field& p0, Field& p1) except +qlat_latdata_handler
    void py_load_gwu_link(const char* filename, Field& gf, const bool read) except +qlat_latdata_handler
    void py_save_gwu_prop(const char* filename, Field& prop) except +qlat_latdata_handler
    void py_load_gwu_prop(const char* filename, Field& prop) except +qlat_latdata_handler
    void py_save_gwu_noiP(const char* filename, Field& prop) except +qlat_latdata_handler
    void py_load_gwu_noiP(const char* filename, Field& prop) except +qlat_latdata_handler
    void py_load_qlat_link(const std_string& filename, Field& gf) except +qlat_latdata_handler
    void py_save_qlat_link(const std_string& filename, Field& gf) except +qlat_latdata_handler
    void py_random_point_src(Field& prop, const Int seed) except +qlat_latdata_handler
    void py_make_point_prop(Field& prop, const Coordinate& sp) except +qlat_latdata_handler
    void py_make_volume_src(Field& src, const Int seed, const Int mix_color, const Int mix_spin, const Int tini) except +qlat_latdata_handler
    void py_local_sequential_source(Field& res, Field& src, const vector[Int]& tseq, const Int gammai) except +qlat_latdata_handler
    void py_meson_corrE(Field& p1, Field& p2, const Int ga, const Int gb, const std_string& filename, const Coordinate& mom, const Int invmode, const Int tini, const std_string& info, const Int shift_end) except +qlat_latdata_handler
    void py_prop4d_conj(Field& prop, const Int rotate) except +qlat_latdata_handler
    void py_prop4d_src_gamma(Field& src, const Int g0, const Int Conj) except +qlat_latdata_handler
    void py_prop4d_sink_gamma(Field& src, const Int g0, const Int Conj) except +qlat_latdata_handler
    void py_set_marks_field_all(Field& marks, const Geometry& geo, const Int multiplicity, const std_string& tag) except +qlat_latdata_handler
    Int bcast(SelectedPoints& sp, const Int root) except +qlat_latdata_handler
    void set_zero(Field& x) except +qlat_latdata_handler
    void set_unit(Field& f, const ComplexD& coef) except +qlat_latdata_handler
    void qswap(Field& x, Field& y) except +qlat_latdata_handler
    void set_zero(SelectedField& x) except +qlat_latdata_handler
    void qswap(SelectedField& x, SelectedField& y) except +qlat_latdata_handler
    void set_zero(SelectedPoints& x) except +qlat_latdata_handler
    void qswap(SelectedPoints& x, SelectedPoints& y) except +qlat_latdata_handler
    RealD qnorm(const Field& f) except +qlat_latdata_handler
    void qnorm_field(Field& f, const Field& f1) except +qlat_latdata_handler
    void set_u_rand(Field& sp, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand(Field& sp, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void field_shift(Field& f, const Field& f1, const Coordinate& shift) except +qlat_latdata_handler
    void reflect_field(Field& f) except +qlat_latdata_handler
    void refresh_expanded(Field& f, const CommPlan& plan) except +qlat_latdata_handler
    void refresh_expanded_1(Field& f) except +qlat_latdata_handler
    void py_refresh_expanded_field(Field& f) except +qlat_latdata_handler
    crc32_t field_crc32(const Field& f) except +qlat_latdata_handler
    Long write_field(const Field& f, const std_string& path, const Coordinate& new_size_node) except +qlat_latdata_handler
    Long read_field(Field& f, const std_string& path, const Coordinate& new_size_node) except +qlat_latdata_handler
    void shuffle_selected_points(SelectedPoints& sp, const SelectedPoints& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back(SelectedPoints& sp, const SelectedPoints& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_field(SelectedPoints& sp, const SelectedField& sf, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    RealD qnorm(const SelectedPoints& sp) except +qlat_latdata_handler
    void qnorm_field(SelectedPoints& sp, const SelectedPoints& sp1) except +qlat_latdata_handler
    void set_u_rand(SelectedPoints& sp, const PointsSelection& psel, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand(SelectedPoints& sp, const PointsSelection& psel, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void lat_data_from_selected_points(LatData& ld, const SelectedPoints& sp) except +qlat_latdata_handler
    void selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld) except +qlat_latdata_handler
    void save_selected_points(const SelectedPoints& sp, QFile& qfile, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points(SelectedPoints& sp, QFile& qfile, const bool is_sync_node) except +qlat_latdata_handler
    void save_selected_points(const SelectedPoints& sp, const std_string& fn, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points(SelectedPoints& sp, const std_string& fn, const bool is_sync_node) except +qlat_latdata_handler
    std_string save_selected_points_str(const SelectedPoints& sp, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points_str(SelectedPoints& sp, std_string& content, const bool is_sync_node) except +qlat_latdata_handler
    void field_glb_sum(SelectedPoints& sp, const Field& f) except +qlat_latdata_handler
    void field_glb_sum_tslice(SelectedPoints& sp, const Field& f, const Int t_dir) except +qlat_latdata_handler
    void field_glb_max(SelectedPoints& sp, const Field& f) except +qlat_latdata_handler
    void field_glb_min(SelectedPoints& sp, const Field& f) except +qlat_latdata_handler
    void acc_field(Field& f, const SelectedPoints& sp, const Geometry& geo, const PointsSelection& psel) except +qlat_latdata_handler
    void field_glb_sum_tslice(SelectedPoints& sp, const SelectedField& sf, const FieldSelection& fsel, const Int t_dir) except +qlat_latdata_handler
    void acc_field(Field& f, const SelectedField& sf, const FieldSelection& fsel) except +qlat_latdata_handler
    RealD qnorm(const SelectedField& sf) except +qlat_latdata_handler
    void qnorm_field(SelectedField& f, const SelectedField& f1) except +qlat_latdata_handler
    void set_u_rand(SelectedField& sp, const FieldSelection& fsel, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand(SelectedField& sp, const FieldSelection& fsel, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void set_selected_field(SelectedField& sf, const Field& f, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_selected_field(SelectedField& sf, const SelectedField& sf0, const FieldSelection& fsel, const FieldSelection& fsel0) except +qlat_latdata_handler
    void set_selected_field(SelectedField& sf, const SelectedPoints& sp, const FieldSelection& fsel, const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points(SelectedPoints& sp, const Field& f, const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points(SelectedPoints& sp, const SelectedField& sf, const PointsSelection& psel, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_selected_points(SelectedPoints& sp, const SelectedPoints& sp0, const PointsSelection& psel, const PointsSelection& psel0) except +qlat_latdata_handler
    void set_field_selected(Field& f, const SelectedField& sf, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_field_selected(Field& f, const SelectedPoints& sp, const Geometry& geo, const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points(SelectedPoints& sp, const Field& f, const PointsSelection& psel, const Int m) except +qlat_latdata_handler
    void set_field_selected(Field& f, const SelectedPoints& sp, const Geometry& geo, const PointsSelection& psel, const Int multiplicity, const Int m) except +qlat_latdata_handler
    Long write_selected_field(const SelectedField& sf, const std_string& path, const FieldSelection& fsel) except +qlat_latdata_handler
    Long read_selected_field(SelectedField& sf, const std_string& path, const FieldSelection& fsel) except +qlat_latdata_handler
    void field_shift(SelectedField& sf, FieldSelection& fsel, const SelectedField& sf0, const FieldSelection& fsel0, const Coordinate& shift, const bool is_reflect) except +qlat_latdata_handler
    Long write(ShuffledFieldsWriter& sfw, const std_string& fn, const Field& field) except +qlat_latdata_handler
    Long write(ShuffledFieldsWriter& sfw, const std_string& fn, const ShuffledBitSet& sbs, const SelectedField& sf) except +qlat_latdata_handler
    Long read(ShuffledFieldsReader& sfr, const std_string& fn, Field& field) except +qlat_latdata_handler
    Long read(ShuffledFieldsReader& sfr, const std_string& fn, SelectedField& sf, FieldSelection& fsel) except +qlat_latdata_handler
    Long read(ShuffledFieldsReader& sfr, const std_string& fn, const ShuffledBitSet& sbs, SelectedField& sf) except +qlat_latdata_handler
    void set_complex_from_double(Field& cf, const Field& sf) except +qlat_latdata_handler
    void set_double_from_complex(Field& sf, const Field& cf) except +qlat_latdata_handler
    void set_abs_from_complex(Field& sf, const Field& cf) except +qlat_latdata_handler
    void set_ratio_double(Field& sf, const Field& sf1, const Field& sf2) except +qlat_latdata_handler
    void less_than_double(Field& sf1, const Field& sf2, const Field& mask) except +qlat_latdata_handler
    void invert_double(Field& sf) except +qlat_latdata_handler
    void multiply_double(Field& sf, const Field& factor) except +qlat_latdata_handler
    void py_field_iadd(Field& f0, const Field& f1) except +qlat_latdata_handler
    void py_field_isub(Field& f0, const Field& f1) except +qlat_latdata_handler
    void py_field_imul_double(Field& f, const RealD factor) except +qlat_latdata_handler
    void py_field_imul_complex(Field& f, const ComplexD& factor) except +qlat_latdata_handler
    void py_field_imul_real_field(Field& f, const Field& f1) except +qlat_latdata_handler
    void py_field_imul_complex_field(Field& f, const Field& f1) except +qlat_latdata_handler
    void py_sfield_isub(SelectedField& f0, const SelectedField& f1) except +qlat_latdata_handler
    void py_sfield_iadd(SelectedField& f0, const SelectedField& f1) except +qlat_latdata_handler
    void py_sfield_imul_double(SelectedField& f, const RealD factor) except +qlat_latdata_handler
    void py_set_phase_field(Field& f, const CoordinateD& lmom) except +qlat_latdata_handler
    Long field_n_sites(const Field& f) except +qlat_latdata_handler
    PointsDistType spoints_points_dist_type(const SelectedPoints& sp) except +qlat_latdata_handler
    void spoints_set_points_dist_type(SelectedPoints& sp, const PointsDistType points_dist_type) except +qlat_latdata_handler
    void field_to_from_endianness(Field& f, const bool is_big) except +qlat_latdata_handler
    void sfield_to_from_endianness(SelectedField& sf, const bool is_big) except +qlat_latdata_handler
    void spoints_iadd_direct(SelectedPoints& x, const SelectedPoints& y) except +qlat_latdata_handler
    void spoints_isub_direct(SelectedPoints& x, const SelectedPoints& y) except +qlat_latdata_handler
    void spoints_imul_direct(SelectedPoints& x, const RealD factor) except +qlat_latdata_handler
    void spoints_imul_direct(SelectedPoints& x, const ComplexD& factor) except +qlat_latdata_handler
    void shuffle_selected_points_vec(std_vector[SelectedPoints]& sp_vec, const std_vector[SelectedPoints]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_vec(std_vector[SelectedPoints]& sp_vec, const std_vector[SelectedPoints]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_field_vec(std_vector[Field]& fs, const Field& f, const Coordinate& new_size_node) except +qlat_latdata_handler
    void shuffle_field_back_vec(Field& f, const std_vector[Field]& fs, const Coordinate& new_size_node) except +qlat_latdata_handler
    void split_fields_vec(std_vector[Field]& vec, const Field& f) except +qlat_latdata_handler
    void merge_fields_vec(Field& f, const std_vector[Field]& vec) except +qlat_latdata_handler
    void merge_fields_ms_vec(Field& f, const std_vector[Field]& vec, const std_vector[Int]& m_vec) except +qlat_latdata_handler
    void py_fft_complex_fields_vec(std_vector[Field]& vec, const std_vector[int]& fft_dirs, const std_vector[int]& fft_is_forwards, const Int mode_fft) except +qlat_latdata_handler
    void convert_field_float_from_double(Field& ff, const Field& f) except +qlat_latdata_handler
    void convert_field_float_from_double(SelectedField& ff, const SelectedField& f) except +qlat_latdata_handler
    void convert_field_double_from_float(Field& ff, const Field& f) except +qlat_latdata_handler
    void convert_field_double_from_float(SelectedField& ff, const SelectedField& f) except +qlat_latdata_handler
    void qswap_cast(Field& f1, Field& f2) except +qlat_latdata_handler
    void qswap_cast(SelectedField& f1, SelectedField& f2) except +qlat_latdata_handler
    void qswap_cast(SelectedPoints& f1, SelectedPoints& f2) except +qlat_latdata_handler
    Geometry qswap_cast(Field& f1, SelectedPoints& f2) except +qlat_latdata_handler
    Geometry qswap_cast(Field& f1, SelectedPoints& f2, const Geometry& geo2) except +qlat_latdata_handler
    Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2) except +qlat_latdata_handler
    Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2, const Geometry& geo2) except +qlat_latdata_handler
    void qswap_cast(PointsSelection& f1, SelectedPoints& f2, Coordinate& total_site2) except +qlat_latdata_handler
    void set_ff_vec_from_prop_vec(std_vector[Field]& ff_vec, const Field& prop) except +qlat_latdata_handler
    void set_prop_from_ff_vec_vec(Field& prop, const std_vector[Field]& ff_vec) except +qlat_latdata_handler
    void prop_spatial_smear_no_comm_vec(std_vector[Field]& ff_vec, const Field& gf, const RealD coef, const Long step, const CoordinateD& mom) except +qlat_latdata_handler
    Long save_gauge_field(const Field& gf, const std_string& path) except +qlat_latdata_handler
    Long load_gauge_field(Field& gf, const std_string& path) except +qlat_latdata_handler
    void invert_prop_dw(Field& sol, const Field& src, const InverterDomainWall& inv) except +qlat_latdata_handler
    Int fsel_f_rank_multiplicity(const FieldSelection& fsel) except +qlat_latdata_handler
    Long fsel_f_local_idx_get_elem(const FieldSelection& fsel, const Coordinate& xl) except +qlat_latdata_handler
    void mk_field_selection(FieldSelection& fsel, const Geometry& geo, const Int64t val) except +qlat_latdata_handler
    void mk_field_selection(FieldSelection& fsel, const Coordinate& total_site, const Long n_per_tslice, const RngState& rs) except +qlat_latdata_handler
    void add_field_selection(FieldSelection& fsel, const PointsSelection& psel, const Long rank_psel) except +qlat_latdata_handler
    void add_field_selection(FieldSelection& fsel, const FieldSelection& fsel1) except +qlat_latdata_handler
    RealD scalar_action_action_node(ScalarAction& a, const Field& f) except +qlat_latdata_handler
    RealD scalar_action_hmc_m_hamilton_node(ScalarAction& a, const Field& sm_complex, const Field& masses) except +qlat_latdata_handler
    void scalar_action_hmc_set_force(ScalarAction& a, Field& sm_force, const Field& sf) except +qlat_latdata_handler
    void scalar_action_hmc_field_evolve(ScalarAction& a, Field& sf_complex, const Field& sm_complex, const Field& masses, const RealD step_size) except +qlat_latdata_handler
    RealD scalar_action_sum_sq(ScalarAction& a, const Field& f) except +qlat_latdata_handler
    void scalar_action_axial_current_node(ScalarAction& a, Field& axial_current, const Field& sf) except +qlat_latdata_handler
    void scalar_action_hmc_set_rand_momentum(ScalarAction& a, Field& sm_complex, const Field& masses, const RngState& rs) except +qlat_latdata_handler
    void scalar_action_hmc_predict_field(ScalarAction& a, Field& field_ft, const Field& momentum_ft, const Field& masses, const RealD vev_sigma) except +qlat_latdata_handler
    void scalar_action_get_polar_field(ScalarAction& a, Field& polar_fields, const Field& sf) except +qlat_latdata_handler
    void scalar_action_hmc_estimate_mass(ScalarAction& a, Field& masses, const Field& field_ft, const Field& force_ft, const RealD phi0) except +qlat_latdata_handler
    void scalar_action_to_mass_factor(ScalarAction& a, Field& sin_domega) except +qlat_latdata_handler
    RealD qm_action_action_node(QMAction& a, Field& f) except +qlat_latdata_handler
    RealD qm_action_hmc_m_hamilton_node(QMAction& a, const Field& mf) except +qlat_latdata_handler
    RealD qm_action_sum_sq(QMAction& a, const Field& f) except +qlat_latdata_handler
    void qm_action_hmc_set_force(QMAction& a, Field& force, Field& f) except +qlat_latdata_handler
    void qm_action_hmc_field_evolve(QMAction& a, Field& f, const Field& mf, const RealD step_size) except +qlat_latdata_handler
    void qm_action_hmc_set_rand_momentum(QMAction& a, Field& mf, const RngState& rs) except +qlat_latdata_handler

    void fsel_mk_field_selection(FieldSelection& fsel, const Geometry& geo, const Int64t val) except +qlat_latdata_handler
    void fsel_mk_field_selection_rand(FieldSelection& fsel, const Coordinate& total_site, const Long n_per_tslice, const RngState& rs) except +qlat_latdata_handler
    void fsel_add_field_selection_psel(FieldSelection& fsel, const PointsSelection& psel, const Long rank_psel) except +qlat_latdata_handler
    void fsel_add_field_selection_fsel(FieldSelection& fsel, const FieldSelection& fsel0) except +qlat_latdata_handler
