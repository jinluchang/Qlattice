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
    bool operator==(const PointsSelection& psel1, const PointsSelection& psel2) except +qlat_latdata_handler
    bool operator!=(const PointsSelection& psel1, const PointsSelection& psel2) except +qlat_latdata_handler
    void qswap(PointsSelection& x, PointsSelection& y) except +qlat_latdata_handler
    cdef cppclass SelectedPoints[T]:
        bool initialized;
        PointsDistType points_dist_type
        Int multiplicity
        Long n_points
        vector[T] points
        SelectedPoints()
        void init()
        void init(const Long n_points, const Int multiplicity, const PointsDistType points_dist_type) except +qlat_latdata_handler
        void init(const PointsSelection& psel, const Int multiplicity) except +qlat_latdata_handler
    Int bcast(PointsSelection& psel, const Int root) except +qlat_latdata_handler
    Int bcast[T](SelectedPoints[T]& sp, const Int root) except +qlat_latdata_handler
    cdef cppclass Field[T]:
        Int multiplicity
        vector[T] field
        Field()
        void init()
        void init(const Geometry& geo) except +qlat_latdata_handler
        void init(const Geometry& geo, Int multiplicity) except +qlat_latdata_handler
        void init(const Field[T]& field) except +qlat_latdata_handler
        Geometry get_geo() except +qlat_latdata_handler
        T& get_elem(const Coordinate& x) except +qlat_latdata_handler
        T& get_elem(const Coordinate& x, const Int m) except +qlat_latdata_handler
        T& get_elem(const Long index) except +qlat_latdata_handler
        T& get_elem(const Long index, const Int m) except +qlat_latdata_handler
        Vector[T] get_elems(const Coordinate& x) except +qlat_latdata_handler
        Vector[T] get_elems(const Long index) except +qlat_latdata_handler
    cdef cppclass GaugeField(Field[ColorMatrix]):
        pass
    cdef cppclass GaugeMomentum(Field[ColorMatrix]):
        pass
    cdef cppclass GaugeTransform(Field[ColorMatrix]):
        pass
    cdef cppclass Prop(Field[WilsonMatrix]):
        pass
    cdef cppclass FermionField4d(Field[WilsonVector]):
        pass
    cdef cppclass FieldRank(Field[Int64t]):
        pass
    cdef cppclass FieldIndex(Field[Long]):
        pass
    cdef cppclass FieldSelection:
        Long n_elems
        FieldRank f_rank
        FieldIndex f_local_idx
        vector[Int64t] ranks
        vector[Long] indices
        FieldSelection()
        void init()
        Geometry get_geo() except +qlat_latdata_handler
    void set_psel_from_fsel(PointsSelection& psel, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_fsel_from_psel(FieldSelection& fsel, const PointsSelection& psel, const Geometry& geo, const Long rank_psel) except +qlat_latdata_handler
    Geometry make_geo_from_psel(const PointsSelection& psel) except +qlat_latdata_handler
    cdef cppclass SelectedField[T]:
        Long n_elems;
        Int multiplicity
        vector[T] field
        SelectedField()
        void init()
        void init(const Geometry& geo, const Long n_elems, const Int multiplicity) except +qlat_latdata_handler
        void init(const FieldSelection& fsel, const Int multiplicity) except +qlat_latdata_handler
        Geometry get_geo() except +qlat_latdata_handler
    Vector[T] get_data[T](const Field[T]& x) except +qlat_latdata_handler
    void set_zero[T](Field[T]& x) except +qlat_latdata_handler
    void set_unit[T](Field[T]& f, const ComplexD& coef) except +qlat_latdata_handler
    void qswap[T](Field[T]& x, Field[T]& y) except +qlat_latdata_handler
    Vector[T] get_data[T](const SelectedField[T]& x) except +qlat_latdata_handler
    void set_zero[T](SelectedField[T]& x) except +qlat_latdata_handler
    void qswap[T](SelectedField[T]& x, SelectedField[T]& y) except +qlat_latdata_handler
    Vector[T] get_data[T](const SelectedPoints[T]& x) except +qlat_latdata_handler
    void set_zero[T](SelectedPoints[T]& x) except +qlat_latdata_handler
    void qswap[T](SelectedPoints[T]& x, SelectedPoints[T]& y) except +qlat_latdata_handler
    void qswap_cast[M](PointsSelection& f1, SelectedPoints[M]& f2, Coordinate& total_site2) except +qlat_latdata_handler
    void qswap_cast[M,N](Field[M]& f1, Field[N]& f2) except +qlat_latdata_handler
    void qswap_cast[M,N](SelectedField[M]& f1, SelectedField[N]& f2) except +qlat_latdata_handler
    Geometry qswap_cast[M,N](Field[M]& f1, SelectedPoints[N]& f2) except +qlat_latdata_handler
    Geometry qswap_cast[M,N](Field[M]& f1, SelectedPoints[N]& f2, const Geometry& geo2) except +qlat_latdata_handler
    Geometry qswap_cast[M,N](SelectedField[M]& f1, SelectedPoints[N]& f2) except +qlat_latdata_handler
    Geometry qswap_cast[M,N](SelectedField[M]& f1, SelectedPoints[N]& f2, const Geometry& geo2) except +qlat_latdata_handler
    void qswap_cast[M,N](SelectedPoints[M]& f1, SelectedPoints[N]& f2) except +qlat_latdata_handler
    cdef cppclass SelProp(SelectedField[WilsonMatrix]):
        pass
    cdef cppclass PselProp(SelectedPoints[WilsonMatrix]):
        pass
    void set_field_m(Field[Char]& f, const Field[Char]& f1, const Int m, const Int m1, const Int sizeof_m) except +qlat_latdata_handler

cdef extern from "qlat/field.h" namespace "qlat":

    RealD qnorm[M](const Field[M]& f) except +qlat_latdata_handler
    void qnorm_field[M](Field[RealD]& f, const Field[M]& f1) except +qlat_latdata_handler
    void set_u_rand[M](Field[M]& sp, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand[M](Field[M]& sp, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void set_xg_field(Field[Int]& f, const Geometry& geo) except +qlat_latdata_handler
    void field_shift[M](Field[M]& f, const Field[M]& f1, const Coordinate& shift) except +qlat_latdata_handler
    void reflect_field[M](Field[M]& f) except +qlat_latdata_handler
    void set_sqrt_field(Field[RealD]& f, const Field[RealD]& f1) except +qlat_latdata_handler

cdef extern from "qlat/field-expand.h" namespace "qlat":

    cdef cppclass CommPlan:
        CommPlan()
    void refresh_expanded[M](Field[M]& f, const CommPlan& plan) except +qlat_latdata_handler
    void refresh_expanded_1[M](Field[M]& f) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/field-expand.h>
    template <typename M>
    inline void py_refresh_expanded_field(qlat::Field<M>& f)
    { qlat::refresh_expanded(f); }
    inline qlat::CommPlan py_make_comm_plan(const qlat::Field<int8_t>& marks)
    { return qlat::make_comm_plan(*(const qlat::CommMarks*)&marks); }
    """
    void py_refresh_expanded_field[M](Field[M]& f) except +qlat_latdata_handler
    CommPlan py_make_comm_plan(const Field[Int8t]& marks) except +qlat_latdata_handler

cdef extern from "qlat/field-io.h" namespace "qlat":

    bool is_field(const std_string& path) except +qlat_latdata_handler
    bool is_d_field(const std_string& path) except +qlat_latdata_handler
    bool dist_repartition(const Coordinate& new_size_node, const std_string& path, const std_string& new_path) except +qlat_latdata_handler
    crc32_t field_crc32[M](const Field[M]& f) except +qlat_latdata_handler
    Long write_field[M](const Field[M]& f, const std_string& path, const Coordinate& new_size_node) except +qlat_latdata_handler
    Long read_field[M](Field[M]& f, const std_string& path, const Coordinate& new_size_node) except +qlat_latdata_handler
    void convert_field_float_from_double[M, N](Field[N]& ff, const Field[M]& f) except +qlat_latdata_handler
    void convert_field_double_from_float[M, N](Field[N]& ff, const Field[M]& f) except +qlat_latdata_handler

cdef extern from "qlat/selected-field-io.h" namespace "qlat":

    Long write_field_selection(const FieldSelection& fsel, const std_string& path) except +qlat_latdata_handler
    Long read_field_selection(FieldSelection& fsel, const std_string& path) except +qlat_latdata_handler
    #
    void mk_field_selection(FieldRank& f_rank, const Geometry& geo, const Int64t val) except +qlat_latdata_handler
    void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site, const Long n_per_tslice, const RngState& rs) except +qlat_latdata_handler
    void add_field_selection(FieldRank& f_rank, const PointsSelection& psel, const Long rank_psel) except +qlat_latdata_handler
    void add_field_selection(FieldRank& f_rank, const FieldSelection& fsel) except +qlat_latdata_handler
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
        SelectedPoints[Long] shuffle_idx_points_send
        SelectedPoints[Long] shuffle_idx_points_recv
        SelectedPoints[Long] shuffle_idx_points_local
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
    void shuffle_selected_points_char(SelectedPoints[Char]& spc, const SelectedPoints[Char]& spc0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_char(SelectedPoints[Char]& spc, const SelectedPoints[Char]& spc0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_char(std_vector[SelectedPoints[Char]]& spc_vec, const std_vector[SelectedPoints[Char]]& spc0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_char(std_vector[SelectedPoints[Char]]& spc_vec, const std_vector[SelectedPoints[Char]]& spc0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    #
    void shuffle_points_selection(PointsSelection& psel, const PointsSelection& psel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(PointsSelection& psel, const PointsSelection& psel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection(std_vector[PointsSelection]& psel_vec, const std_vector[PointsSelection]& psel0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(std_vector[PointsSelection]& psel_vec, const std_vector[PointsSelection]& psel0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    #
    void shuffle_selected_points[M](SelectedPoints[M]& sp, const SelectedPoints[M]& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back[M](SelectedPoints[M]& sp, const SelectedPoints[M]& sp0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points[M](std_vector[SelectedPoints[M]]& sp_vec, const std_vector[SelectedPoints[M]]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back[M](std_vector[SelectedPoints[M]]& sp_vec, const std_vector[SelectedPoints[M]]& sp0_vec, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    #
    void shuffle_field_selection(PointsSelection& psel, const FieldSelection& fsel0, const SelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_field[M](SelectedPoints[M]& sp, const SelectedField[M]& sf, const SelectedShufflePlan& ssp) except +qlat_latdata_handler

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
    RealD qnorm[M](const SelectedPoints[M]& sp) except +qlat_latdata_handler
    void qnorm_field[M](SelectedPoints[RealD]& sp, const SelectedPoints[M]& sp1) except +qlat_latdata_handler
    void set_u_rand[M](SelectedPoints[M]& sp, const PointsSelection& psel, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand[M](SelectedPoints[M]& sp, const PointsSelection& psel, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void lat_data_from_selected_points[M](LatData& ld, const SelectedPoints[M]& sp) except +qlat_latdata_handler
    void selected_points_from_lat_data[M](SelectedPoints[M]& sp, const LatData& ld) except +qlat_latdata_handler
    void save_selected_points[M](const SelectedPoints[M]& sp, QFile& qfile, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points[M](SelectedPoints[M]& sp, QFile& qfile, const bool is_sync_node) except +qlat_latdata_handler
    void save_selected_points[M](const SelectedPoints[M]& sp, const std_string& fn, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points[M](SelectedPoints[M]& sp, const std_string& fn, const bool is_sync_node) except +qlat_latdata_handler
    std_string save_selected_points_str[M](const SelectedPoints[M]& sp, const bool is_sync_node) except +qlat_latdata_handler
    void load_selected_points_str[M](SelectedPoints[M]& sp, std_string& content, const bool is_sync_node) except +qlat_latdata_handler
    void field_glb_sum[M](SelectedPoints[M]& sp, const Field[M]& f) except +qlat_latdata_handler
    void field_glb_sum_tslice[M](SelectedPoints[M]& sp, const Field[M]& f, const Int t_dir) except +qlat_latdata_handler
    void field_glb_max[M](SelectedPoints[M]& sp, const Field[M]& f) except +qlat_latdata_handler
    void field_glb_min[M](SelectedPoints[M]& sp, const Field[M]& f) except +qlat_latdata_handler
    void set_sqrt_field(SelectedPoints[RealD]& sp, const SelectedPoints[RealD]& sp1) except +qlat_latdata_handler
    void acc_field[M](Field[M]& f, const SelectedPoints[M]& sp,
            const Geometry& geo, const PointsSelection& psel) except +qlat_latdata_handler

cdef extern from "qlat/selected-field.h" namespace "qlat":

    void field_glb_sum_tslice[M](SelectedPoints[M]& sp, const SelectedField[M]& sf, const FieldSelection& fsel, const Int t_dir) except +qlat_latdata_handler
    void acc_field[M](Field[M]& f, const SelectedField[M]& sf,
            const FieldSelection& fsel) except +qlat_latdata_handler

cdef extern from "qlat/selected-field-io.h" namespace "qlat":

    RealD qnorm[M](const SelectedField[M]& sf) except +qlat_latdata_handler
    void qnorm_field[M](SelectedField[RealD]& f, const SelectedField[M]& f1) except +qlat_latdata_handler
    void convert_field_float_from_double[M, N](SelectedField[N]& ff, const SelectedField[M]& f) except +qlat_latdata_handler
    void convert_field_double_from_float[M, N](SelectedField[N]& ff, const SelectedField[M]& f) except +qlat_latdata_handler
    void set_u_rand[M](SelectedField[M]& sp, const FieldSelection& fsel, const RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    void set_g_rand[M](SelectedField[M]& sp, const FieldSelection& fsel, const RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void set_selected_field[t](SelectedField[t]& sf, const Field[t]& f,
                               const FieldSelection& fsel) except +qlat_latdata_handler
    void set_selected_field[t](SelectedField[t]& sf, const SelectedField[t] sf0,
                               const FieldSelection& fsel, const FieldSelection& fsel0) except +qlat_latdata_handler
    void set_selected_field[t](SelectedField[t]& sf, const SelectedPoints[t] sp,
                               const FieldSelection& fsel, const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points[t](SelectedPoints[t]& sp, const Field[t] f,
                                const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points[t](SelectedPoints[t]& sp, const SelectedField[t] sf,
                                const PointsSelection& psel, const FieldSelection& fsel) except +qlat_latdata_handler
    void set_selected_points[t](SelectedPoints[t]& sp, const SelectedPoints[t] sp0,
                                const PointsSelection& psel, const PointsSelection& psel0) except +qlat_latdata_handler
    void set_field_selected[t](Field[t]& f, const SelectedField[t]& sf,
                               const FieldSelection& fsel) except +qlat_latdata_handler
    void set_field_selected[t](Field[t]& f, const SelectedPoints[t]& sp,
                               const Geometry& geo, const PointsSelection& psel) except +qlat_latdata_handler
    void set_selected_points[t](SelectedPoints[t]& sp, const Field[t] f,
                                const PointsSelection& psel, const Int m) except +qlat_latdata_handler
    void set_field_selected[t](Field[t]& f, const SelectedPoints[t]& sp,
                               const Geometry& geo, const PointsSelection& psel,
                               const Int multiplicity, const Int m) except +qlat_latdata_handler
    void set_sqrt_field(SelectedField[RealD]& f, const SelectedField[RealD]& f1) except +qlat_latdata_handler
    #
    bool is_selected_field(const std_string& path) except +qlat_latdata_handler
    Long write_selected_field[M](const SelectedField[M]& sf, const std_string& path, const FieldSelection& fsel) except +qlat_latdata_handler
    Long read_selected_field[M](SelectedField[M]& sf, const std_string& path, const FieldSelection& fsel) except +qlat_latdata_handler

cdef extern from "qlat/field-shuffle.h" namespace "qlat":

    void field_shift[M](SelectedField[M]& sf, FieldSelection& fsel,
            const SelectedField[M]& sf0, const FieldSelection& fsel0,
            const Coordinate& shift, const bool is_reflect) except +qlat_latdata_handler
    void shuffle_field[M](std_vector[Field[M]]& fs, const Field[M]& f, const Coordinate& new_size_node) except +qlat_latdata_handler
    void shuffle_field_back[M](Field[M]& f, const std_vector[Field[M]]& fs, const Coordinate& new_size_node) except +qlat_latdata_handler

cdef extern from "qlat/gauge-action.h" namespace "qlat":

    cdef cppclass GaugeAction:
        bool initialized
        RealD beta
        RealD c1
        void init() except +qlat_latdata_handler
        GaugeAction() except +qlat_latdata_handler

cdef extern from "qlat/qcd-prop.h" namespace "qlat":

    void set_ff_vec_from_prop(std_vector[FermionField4d]& ff_vec, const Prop& prop) except +qlat_latdata_handler
    void set_prop_from_ff_vec(Prop& prop, const std_vector[FermionField4d]& ff_vec) except +qlat_latdata_handler
    void set_wall_src(Prop& prop, const Geometry& geo_input, const Int tslice, const CoordinateD& lmom) except +qlat_latdata_handler
    void set_point_src(Prop& prop, const Geometry& geo_input, const Coordinate& xg, const ComplexD& value) except +qlat_latdata_handler
    void set_rand_vol_u1(Field[ComplexD]& fu1, const Geometry& geo_input, const Int multiplicity, const RngState& rs) except +qlat_latdata_handler
    void set_rand_vol_u1_src(Prop& prop, const Field[ComplexD]& fu1) except +qlat_latdata_handler
    void free_invert(
        Prop& p_sol, const Prop& p_src,
        const RealD mass, const RealD m5,
        const CoordinateD& momtwist) except +qlat_latdata_handler
    void free_mom_invert(
        Prop& p_sol, const Prop& p_src,
        const RealD mass, const RealD m5,
        const CoordinateD& momtwist) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(Prop& prop_wm,
            const Prop& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(Prop& prop_msc,
            const Prop& prop_wm) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedField[WilsonMatrix]& prop_wm,
            const SelectedField[WilsonMatrix]& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedField[WilsonMatrix]& prop_msc,
            const SelectedField[WilsonMatrix]& prop_wm) except +qlat_latdata_handler
    void convert_wm_from_mspincolor(SelectedPoints[WilsonMatrix]& prop_wm,
            const SelectedPoints[WilsonMatrix]& prop_msc) except +qlat_latdata_handler
    void convert_mspincolor_from_wm(SelectedPoints[WilsonMatrix]& prop_msc,
            const SelectedPoints[WilsonMatrix]& prop_wm) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedPoints[WilsonMatrix]& ps_prop,
            const PointsSelection& psel, const Int tslice_flip_tpbc,
            const Int t_size) except +qlat_latdata_handler
    void flip_tpbc_with_tslice(SelectedField[WilsonMatrix]& s_prop,
            const FieldSelection& fsel, const Int tslice_flip_tpbc) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/qcd-prop.h>
    inline void py_set_rand_u1_src_psel(qlat::Propagator4d& prop,
        qlat::Field<qlat::ComplexD>& fu1, const qlat::PointsSelection& psel,
        const qlat::Geometry& geo, const qlat::RngState& rs)
    {
      prop.init();
      fu1.init();
      qlat::set_rand_u1_src_psel(prop,
          *(qlat::FieldM<qlat::ComplexD, 1>*)&fu1, psel, geo, rs);
    }
    inline void py_set_rand_u1_sol_psel(
        qlat::SelectedPoints<qlat::WilsonMatrix>& sp_prop,
        const qlat::Propagator4d& prop, const qlat::Field<qlat::ComplexD>& fu1,
        const qlat::PointsSelection& psel)
    {
      qlat::set_rand_u1_sol_psel(sp_prop, prop,
          *(const qlat::FieldM<qlat::ComplexD, 1>*)&fu1, psel);
    }
    inline void py_set_rand_u1_src_fsel(qlat::Propagator4d& prop,
        qlat::Field<qlat::ComplexD>& fu1, const qlat::FieldSelection& fsel,
        const qlat::RngState& rs)
    {
      prop.init();
      fu1.init();
      qlat::set_rand_u1_src_fsel(prop,
          *(qlat::FieldM<qlat::ComplexD, 1>*)&fu1, fsel, rs);
    }
    inline void py_set_rand_u1_sol_fsel(
        qlat::SelectedField<qlat::WilsonMatrix>& sf_prop,
        const qlat::Propagator4d& prop, const qlat::Field<qlat::ComplexD>& fu1,
        const qlat::FieldSelection& fsel)
    {
      qlat::set_rand_u1_sol_fsel(sf_prop, prop,
          *(const qlat::FieldM<qlat::ComplexD, 1>*)&fu1, fsel);
    }
    """
    void py_set_rand_u1_src_psel(Prop& prop, Field[ComplexD]& fu1,
            const PointsSelection& psel, const Geometry& geo,
            const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_psel(PselProp& sp_prop, const Prop& prop,
            const Field[ComplexD]& fu1, const PointsSelection& psel) except +qlat_latdata_handler
    void py_set_rand_u1_src_fsel(Prop& prop, Field[ComplexD]& fu1,
            const FieldSelection& fsel, const RngState& rs) except +qlat_latdata_handler
    void py_set_rand_u1_sol_fsel(SelProp& sf_prop, const Prop& prop,
            const Field[ComplexD]& fu1, const FieldSelection& fsel) except +qlat_latdata_handler

cdef extern from "qlat/qcd-smear.h" namespace "qlat":

    void gf_ape_smear(GaugeField& gf, const GaugeField& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_su_projection(GaugeField& gf, const RealD tolerance) except +qlat_latdata_handler
    void gf_ape_smear_no_proj_rescaling(GaugeField& gf, const GaugeField& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_ape_smear_no_proj(GaugeField& gf, const GaugeField& gf0, const RealD alpha, const Long num_step, const RealD& accumulated_alpha) except +qlat_latdata_handler
    void gf_ape_smear_spatial(GaugeField& gf, const GaugeField& gf0, const RealD alpha, const Long num_step) except +qlat_latdata_handler
    void gf_hyp_smear(GaugeField& gf, const GaugeField& gf0, const RealD alpha1, const RealD alpha2, const RealD alpha3, const Long num_step) except +qlat_latdata_handler
    void prop_smear(Prop& prop, const GaugeField& gf, const RealD coef, const Int num_step, const CoordinateD& mom, const bool smear_in_time_dir) except +qlat_latdata_handler
    void prop_spatial_smear_no_comm(std_vector[FermionField4d]& ff_vec, const GaugeField& gf, const RealD coef, const Long step, const CoordinateD& mom) except +qlat_latdata_handler
    void gf_reduce_half(GaugeField& hgf, const GaugeField& gf) except +qlat_latdata_handler
    void prop_smear_qlat_convention(Prop& prop, const GaugeField& gf, const RealD coef, const Int num_step, const CoordinateD& mom, const bool smear_in_time_dir, const Int mode) except +qlat_latdata_handler

cdef extern from "qlat/qcd.h" namespace "qlat":

    RealD gf_avg_plaq(const GaugeField& gf) except +qlat_latdata_handler
    RealD gf_avg_spatial_plaq(const GaugeField& gf) except +qlat_latdata_handler
    RealD gf_avg_link_trace(const GaugeField& gf) except +qlat_latdata_handler
    void gf_plaq_field(Field[RealD]& f_plaq, const GaugeField& gf) except +qlat_latdata_handler
    RealD gf_local_avg_plaq(const GaugeField& gf, const Coordinate& block_site) except +qlat_latdata_handler
    void unitarize(Field[ColorMatrix]& gf) except +qlat_latdata_handler
    void make_tr_less_anti_herm_matrix(Field[ColorMatrix]& fc) except +qlat_latdata_handler
    Long save_gauge_field "qlat::save_gauge_field<qlat::RealD>"(
            const GaugeField& gf, const std_string& path) except +qlat_latdata_handler
    Long load_gauge_field "qlat::load_gauge_field<qlat::RealD>"(
            GaugeField& gf, const std_string& path) except +qlat_latdata_handler
    Long save_gauge_transform_cps(const GaugeTransform& gt,
            const std_string& path) except +qlat_latdata_handler
    Long load_gauge_transform_cps(GaugeTransform& gt,
            const std_string& path) except +qlat_latdata_handler
    void twist_boundary_at_boundary(GaugeField& gf, const RealD lmom,
            const Int mu) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/qcd.h>
    inline void py_twist_boundary_at_boundary(qlat::GaugeField& gf,
        const double lmom, const qlat::Int mu)
    { qlat::twist_boundary_at_boundary(gf, lmom, mu); }
    """
    void py_twist_boundary_at_boundary(GaugeField& gf, const RealD lmom,
            const Int mu) except +qlat_latdata_handler

cdef extern from "qlat/qcd-utils.h" namespace "qlat":

    void set_left_expanded_gauge_field(GaugeField& gf1, const GaugeField& gf) except +qlat_latdata_handler
    ColorMatrix gf_avg_wilson_loop(const GaugeField& gf, const Int l, const Int t) except +qlat_latdata_handler
    void set_g_rand_color_matrix_field(Field[ColorMatrix]& fc, const RngState& rs, const RealD sigma, const Int n_step) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(Field[ColorMatrix]& wilson_line_field,
            const Int wilson_line_field_m, const GaugeField& gf_ext,
            const std_vector[Int]& path) except +qlat_latdata_handler
    void gf_wilson_line_no_comm(Field[ColorMatrix]& wilson_line_field,
            const Int wilson_line_field_m, const GaugeField& gf_ext,
            const std_vector[Int]& path,
            const std_vector[Int]& path_n) except +qlat_latdata_handler

cdef extern from "qlat/qcd-gauge-transformation.h" namespace "qlat":

    void gt_apply_gauge_transformation(GaugeTransform& gt0, const GaugeTransform& gt1) except +qlat_latdata_handler
    void gt_apply_gauge_transformation(GaugeTransform& gt, const GaugeTransform& gt0, const GaugeTransform& gt1) except +qlat_latdata_handler
    void gf_apply_gauge_transformation(GaugeField& gf, const GaugeField& gf0, const GaugeTransform& gt, const bool is_dagger) except +qlat_latdata_handler
    void gt_invert(GaugeTransform& gt, const GaugeTransform& gt0) except +qlat_latdata_handler
    void ff_apply_gauge_transformation(FermionField4d& ff, const FermionField4d& ff0, const GaugeTransform& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(Prop& prop, const Prop& prop0, const GaugeTransform& gt) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(SelectedField[WilsonMatrix]& prop, const SelectedField[WilsonMatrix]& prop0, const GaugeTransform& gt, const FieldSelection& fsel) except +qlat_latdata_handler
    void prop_apply_gauge_transformation(SelectedPoints[WilsonMatrix]& prop, const SelectedPoints[WilsonMatrix]& prop0, const GaugeTransform& gt, const PointsSelection& psel) except +qlat_latdata_handler

cdef extern from "qlat/hmc.h" namespace "qlat":

    bool metropolis_accept(RealD& accept_prob, const RealD delta_h, const int traj, const RngState& rs_) except +qlat_latdata_handler
    void set_rand_gauge_momentum(GaugeMomentum& gm, const RealD sigma, const RngState& rs) except +qlat_latdata_handler
    void set_rand_gauge_momentum(GaugeMomentum& gm, const Field[RealD]& mf, const RngState& rs) except +qlat_latdata_handler
    RealD gm_hamilton_node(const GaugeMomentum& gm) except +qlat_latdata_handler
    RealD gm_hamilton_node(const GaugeMomentum& gm, const Field[RealD]& mf) except +qlat_latdata_handler
    RealD gf_hamilton_node(const GaugeField& gf, const GaugeAction& ga) except +qlat_latdata_handler
    RealD gf_hamilton(const GaugeField& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void gf_evolve(GaugeField& gf, const GaugeMomentum& gm, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(GaugeField& gf, const GaugeMomentum& gm_dual, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve(GaugeField& gf, const GaugeMomentum& gm, const Field[RealD]& mf, const RealD step_size) except +qlat_latdata_handler
    void gf_evolve_dual(GaugeField& gf, const GaugeMomentum& gm_dual, const Field[RealD]& mf_dual, const RealD step_size) except +qlat_latdata_handler
    void field_color_matrix_exp(Field[ColorMatrix]& fc, const Field[ColorMatrix]& fc1, const ComplexD coef) except +qlat_latdata_handler
    void field_color_matrix_mul(Field[ColorMatrix]& fc, const Field[ColorMatrix]& fc1, const Field[ColorMatrix]& fc2) except +qlat_latdata_handler
    void set_gm_force(GaugeMomentum& gm_force, const GaugeField& gf, const GaugeAction& ga) except +qlat_latdata_handler
    void gm_apply_gauge_transformation(GaugeMomentum& gm, const GaugeMomentum& gm0, const GaugeTransform& gt, const bool is_dagger) except +qlat_latdata_handler
    void set_gm_force_dual(GaugeMomentum& gm_force_dual, const GaugeField& gf, const GaugeMomentum& gm_force) except +qlat_latdata_handler
    RealD project_gauge_transform(GaugeMomentum& gm, GaugeMomentum& gm_dual, const Field[RealD]& mf, const Field[RealD]& mf_dual) except +qlat_latdata_handler
    void set_gauge_transform_momentum(GaugeMomentum& gm, GaugeMomentum& gm_dual, const Field[ColorMatrix]& gtm) except +qlat_latdata_handler
    void dot_gauge_momentum(Field[RealD]& f, const GaugeMomentum& gm1, const GaugeMomentum& gm2) except +qlat_latdata_handler
    void set_anti_hermitian_matrix_from_basis(Field[ColorMatrix]& fc, const Field[RealD]& basis) except +qlat_latdata_handler
    void set_basis_from_anti_hermitian_matrix(Field[RealD]& basis, const Field[ColorMatrix]& fc) except +qlat_latdata_handler

cdef extern from "qlat/fields-io.h" namespace "qlat":

    cdef cppclass ShuffledBitSet:
        FieldSelection fsel
        std_vector[FieldSelection] fsels
        ShuffledBitSet()
    ShuffledBitSet mk_shuffled_bitset(const FieldRank& f_rank, const Coordinate& new_size_node) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const FieldSelection& fsel, const Coordinate& new_size_node) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const Coordinate& total_site, const PointsSelection& xgs, const Coordinate& new_size_node) except +qlat_latdata_handler
    ShuffledBitSet mk_shuffled_bitset(const FieldRank& f_rank, const PointsSelection& xgs, const Coordinate& new_size_node) except +qlat_latdata_handler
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
    Long write[M](ShuffledFieldsWriter& sfw, const std_string& fn, const Field[M]& field) except +qlat_latdata_handler
    Long write[M](ShuffledFieldsWriter& sfw, const std_string& fn, const ShuffledBitSet& sbs, const SelectedField[M]& sf) except +qlat_latdata_handler
    Long read[M](ShuffledFieldsReader& sfr, const std_string& fn, Field[M]& field) except +qlat_latdata_handler
    Long read[M](ShuffledFieldsReader& sfr, const std_string& fn, SelectedField[M]& sf, FieldSelection& fsel) except +qlat_latdata_handler
    Long read[M](ShuffledFieldsReader& sfr, const std_string& fn, const ShuffledBitSet& sbs, SelectedField[M]& sf) except +qlat_latdata_handler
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

cdef extern from "qlat/wilson-flow.h" namespace "qlat":

    void set_wilson_flow_z(GaugeMomentum& z, const GaugeField& gf, const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step_euler(GaugeField& gf, const GaugeField& gf0, const RealD epsilon, const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step(GaugeField& gf, const GaugeField& gf0, const RealD epsilon, const RealD c1) except +qlat_latdata_handler
    void gf_energy_density_dir_field(Field[RealD]& fd, const GaugeField& gf) except +qlat_latdata_handler
    void gf_energy_density_field(Field[RealD]& fd, const GaugeField& gf) except +qlat_latdata_handler
    RealD gf_energy_density(const GaugeField& gf) except +qlat_latdata_handler
    void set_plaq_flow_z(GaugeMomentum& z, const GaugeField& gf, const Field[RealD]& plaq_factor) except +qlat_latdata_handler
    void gf_stout_smear(GaugeField& gf, const GaugeField& gf0, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_block(GaugeField& gf, const GaugeField& gf0, const Coordinate& block_site, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_local(GaugeField& gf, const GaugeField& gf0, const Coordinate& block_site, const RealD step_size, const Long num_step) except +qlat_latdata_handler
    void set_local_tree_gauge_f_dir(Field[Int]& f_dir, const Geometry& geo, const Coordinate& block_site, const bool is_uniform, const RngState& rs) except +qlat_latdata_handler
    void gt_local_tree_gauge(GaugeTransform& gt_inv, const GaugeField& gf, const Field[Int]& f_dir, const Int num_step) except +qlat_latdata_handler

cdef extern from "qlat/qcd-topology.h" namespace "qlat":

    RealD topology_charge_5(const GaugeField& gf) except +qlat_latdata_handler
    void clf_plaq_action_density_field(Field[RealD]& topf, const GaugeField& gf) except +qlat_latdata_handler
    void clf_spatial_plaq_action_density_field(Field[RealD]& topf, const GaugeField& gf) except +qlat_latdata_handler
    void clf_topology_field(Field[RealD]& topf, const GaugeField& gf) except +qlat_latdata_handler
    void clf_topology_field_5(Field[RealD]& topf, const GaugeField& gf) except +qlat_latdata_handler
    void clf_topology_field_5_terms(Field[RealD]& topf, const GaugeField& gf) except +qlat_latdata_handler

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
    cdef cppclass CurrentMoments[T]:
        void init() except +qlat_latdata_handler
        void init(const Int lsize) except +qlat_latdata_handler
    #
    void set_m_z_field_tag(SelectedPoints[RealD]& smf_d, const PointsSelection& psel_d, const Geometry& geo, const Coordinate& xg_x, const Coordinate& xg_y, const RealD a, const Int tag) except +qlat_latdata_handler
    #
    void set_local_current_from_props(SelectedPoints[WilsonMatrix]& scf, const SelectedPoints[WilsonMatrix]& sprop1, const SelectedPoints[WilsonMatrix]& sprop2, const PointsSelection& psel_d, const Geometry& geo) except +qlat_latdata_handler
    #
    RealD set_psel_d_prob_xy(SelectedPoints[RealD]& psel_d_prob_xy, const PointsSelection& psel, SelectedPoints[RealD]& psel_prob, const PointsSelection& psel_d, const SelectedPoints[RealD]& psel_d_prob, const Long idx_xg_x, const Long idx_xg_y) except +qlat_latdata_handler
    #
    void set_current_moments_from_current(CurrentMoments[WilsonMatrix]& cm, const SelectedPoints[WilsonMatrix]& current, const PointsSelection& psel_d, const SelectedPoints[RealD]& psel_d_prob_xy, const Geometry& geo) except +qlat_latdata_handler
    #
    Int glb_sum_in_place(CurrentMoments[WilsonMatrix]& cm) except +qlat_latdata_handler
    #
    std_vector[std_string] contract_four_pair_labels(const std_vector[std_string]& tags) except +qlat_latdata_handler
    #
    std_vector[SlTable] contract_four_pair_no_glb_sum(const ComplexD& coef, const PointsSelection& psel, const PointsSelection& psel_d, const SelectedPoints[RealD]& psel_d_prob_xy, const Geometry& geo, const Long idx_xg_x, const Long idx_xg_y, const SelectedPoints[RealD]& smf_d, const SelectedPoints[WilsonMatrix]& sc_xy, const SelectedPoints[WilsonMatrix]& sc_yx, const CurrentMoments[WilsonMatrix]& cm_xy, const CurrentMoments[WilsonMatrix]& cm_yx, const Int inv_type, const std_vector[std_string]& tags, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    #
    std_vector[std_string] contract_two_plus_two_pair_labels() except +qlat_latdata_handler
    #
    std_vector[SlTable] contract_two_plus_two_pair_no_glb_sum(Long& n_points_selected, Long& n_points_computed, const ComplexD& coef, const Geometry& geo, const PointsSelection& psel, const SelectedPoints[RealD]& psel_prob, const PointsSelection& psel_lps, const SelectedPoints[RealD]& psel_lps_prob, const Long idx_xg_x, const SelectedPoints[ComplexD]& lps_hvp_x, const SelectedPoints[ComplexD]& edl_list_c, const Long r_sq_limit, const RealD muon_mass, const RealD z_v) except +qlat_latdata_handler
    #

cdef extern from "qlat/qed.h" namespace "qlat":

    cdef cppclass SpinProp(Field[SpinMatrix]):
        pass
    #
    void free_invert(
        SpinProp& sp_sol, const SpinProp& sp_src,
        const RealD mass, const RealD m5,
        const CoordinateD& momtwist) except +qlat_latdata_handler
    #
    void free_mom_invert(
        SpinProp& sp_sol, const SpinProp& sp_src,
        const RealD mass, const RealD m5,
        const CoordinateD& momtwist) except +qlat_latdata_handler
    #
    void free_scalar_mom_invert(
        Field[ComplexD]& f, const RealD mass,
        const CoordinateD& momtwist) except +qlat_latdata_handler
    #
    void free_scalar_deriv_mom(
        Field[ComplexD]& f,
        const vector[Int]& deriv_order,
        const CoordinateD& momtwist,
        const bool is_even_deriv_central) except +qlat_latdata_handler
    #
    void invert_qed(
        SpinProp& sp_sol, const SpinProp& sp_src, const Field[ComplexD]& gf1,
        const RealD mass, const RealD m5, const Int ls,
        const vector[ComplexD]& t_wick_phase_factor_vec,
        const bool is_dagger,
        const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    #
    Long invert_dwf_qed(
        Field[ComplexD]& f_out4d, const Field[ComplexD]& f_in4d,
        const Field[ComplexD]& gf1, const RealD mass,
        const RealD m5, const Int ls,
        const vector[ComplexD]& t_wick_phase_factor_vec,
        const bool is_dagger,
        const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    #
    Long cg_with_m_dwf_qed(
        Field[ComplexD]& f_out5d, const Field[ComplexD]& f_in5d,
        const Field[ComplexD]& gf1, const RealD mass,
        const RealD m5, const Int ls,
        const vector[ComplexD]& t_wick_phase_factor_vec,
        const bool is_dagger,
        const RealD stop_rsd, const Long max_num_iter) except +qlat_latdata_handler
    #
    void multiply_m_dwf_qed(
        Field[ComplexD]& f_out, const Field[ComplexD]& f_in,
        const Field[ComplexD]& gf1,
        const RealD mass, const RealD m5, const Int ls,
        const vector[ComplexD]& t_wick_phase_factor_vec,
        const bool is_dagger) except +qlat_latdata_handler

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
    void gf_flow(GaugeField& gf, const GaugeField& gf0, const FlowInfo& fi) except +qlat_latdata_handler
    void gf_flow_inv(GaugeField& gf, const GaugeField& gf1, const FlowInfo& fi) except +qlat_latdata_handler
    RealD gf_hamilton_flowed_node(const GaugeField& gf0, const GaugeAction& ga,
            const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed(GaugeMomentum& gm_force, const GaugeField& gf0,
            const GaugeAction& ga, const FlowInfo& fi) except +qlat_latdata_handler
    void set_gm_force_flowed_no_det(GaugeMomentum& gm_force,
            const GaugeMomentum& gm_force_pre, const GaugeField& gf0,
            const FlowInfo& fi) except +qlat_latdata_handler

cdef extern from "qlat/scalar-action.h" namespace "qlat":

    cdef cppclass ScalarAction:
        bool initialized
        RealD m_sq
        RealD lmbd
        RealD alpha
        ScalarAction() except +qlat_latdata_handler
        ScalarAction(const RealD m_sq_, const RealD lmbd_,
                const RealD alpha_) except +qlat_latdata_handler
        RealD action_node(const Field[RealD]& sf) except +qlat_latdata_handler
        RealD hmc_m_hamilton_node(const Field[ComplexD]& sm_complex,
                const Field[RealD]& masses) except +qlat_latdata_handler
        void hmc_set_force(Field[RealD]& sm_force,
                const Field[RealD]& sf) except +qlat_latdata_handler
        void hmc_field_evolve(Field[ComplexD]& sf_complex,
                const Field[ComplexD]& sm_complex,
                const Field[RealD]& masses, const RealD step_size) except +qlat_latdata_handler
        RealD sum_sq(const Field[RealD]& f) except +qlat_latdata_handler
        void axial_current_node(Field[RealD]& axial_current,
                const Field[RealD]& sf) except +qlat_latdata_handler
        void hmc_set_rand_momentum(Field[ComplexD]& sm_complex,
                const Field[RealD]& masses, const RngState& rs) except +qlat_latdata_handler
        void hmc_predict_field(Field[ComplexD]& field_ft,
                const Field[ComplexD]& momentum_ft,
                const Field[RealD]& masses, const RealD vev_sigma) except +qlat_latdata_handler
        void get_polar_field(Field[RealD]& polar_fields,
                const Field[RealD]& sf) except +qlat_latdata_handler
        void hmc_estimate_mass(Field[RealD]& masses,
                const Field[ComplexD]& field_ft,
                const Field[ComplexD]& force_ft, const RealD phi0) except +qlat_latdata_handler
        void to_mass_factor(Field[RealD]& sin_domega) except +qlat_latdata_handler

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
        RealD action_node(Field[RealD]& f) except +qlat_latdata_handler
        RealD hmc_m_hamilton_node(const Field[RealD]& mf) except +qlat_latdata_handler
        RealD sum_sq(const Field[RealD]& f) except +qlat_latdata_handler
        void hmc_set_force(Field[RealD]& force, Field[RealD]& f) except +qlat_latdata_handler
        void hmc_field_evolve(Field[RealD]& f, const Field[RealD]& mf,
                const RealD step_size) except +qlat_latdata_handler
        void hmc_set_rand_momentum(Field[RealD]& mf,
                const RngState& rs) except +qlat_latdata_handler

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

cdef extern from *:
    """
    #include <qlat/fermion-action.h>
    inline std::vector<double> py_get_omega_fermion_action_re(
        const qlat::FermionAction& fa)
    {
      std::vector<double> re(fa.bs.size());
      for (std::size_t i = 0; i < re.size(); ++i) {
        re[i] = (1.0 / (fa.bs[i] + fa.cs[i])).real();
      }
      return re;
    }
    inline std::vector<double> py_get_omega_fermion_action_im(
        const qlat::FermionAction& fa)
    {
      std::vector<double> im(fa.bs.size());
      for (std::size_t i = 0; i < im.size(); ++i) {
        im[i] = (1.0 / (fa.bs[i] + fa.cs[i])).imag();
      }
      return im;
    }
    """
    std_vector[RealD] py_get_omega_fermion_action_re(
            const FermionAction& fa) except +qlat_latdata_handler
    std_vector[RealD] py_get_omega_fermion_action_im(
            const FermionAction& fa) except +qlat_latdata_handler

cdef extern from "qlat/dslash.h" namespace "qlat":

    cdef cppclass InverterDomainWall:
        InverterDomainWall() except +qlat_latdata_handler
        void setup() except +qlat_latdata_handler
        void setup(const GaugeField& gf_, const FermionAction& fa_) except +qlat_latdata_handler
        RealD& stop_rsd() except +qlat_latdata_handler
        Long& max_num_iter() except +qlat_latdata_handler
        Long& max_mixed_precision_cycle() except +qlat_latdata_handler
    void setup_inverter(InverterDomainWall& inv, const GaugeField& gf,
            const FermionAction& fa) except +qlat_latdata_handler
    void invert_prop_dw "qlat::invert<qlat::InverterDomainWall, qlat::RealD>"(
            Prop& sol, const Prop& src,
            const InverterDomainWall& inv) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/dslash.h>
    inline void py_set_stop_rsd_inverter_domain_wall(
        qlat::InverterDomainWall& inv, const qlat::RealD stop_rsd)
    { inv.stop_rsd() = stop_rsd; }
    inline void py_set_max_num_iter_inverter_domain_wall(
        qlat::InverterDomainWall& inv, const qlat::Long max_num_iter)
    { inv.max_num_iter() = max_num_iter; }
    inline void py_set_max_mixed_precision_cycle_inverter_domain_wall(
        qlat::InverterDomainWall& inv,
        const qlat::Long max_mixed_precision_cycle)
    { inv.max_mixed_precision_cycle() = max_mixed_precision_cycle; }
    """
    void py_set_stop_rsd_inverter_domain_wall(InverterDomainWall& inv,
            const RealD stop_rsd) except +qlat_latdata_handler
    void py_set_max_num_iter_inverter_domain_wall(InverterDomainWall& inv,
            const Long max_num_iter) except +qlat_latdata_handler
    void py_set_max_mixed_precision_cycle_inverter_domain_wall(
            InverterDomainWall& inv,
            const Long max_mixed_precision_cycle) except +qlat_latdata_handler

cdef extern from "qlat/hmc-stats.h" namespace "qlat":

    void display_gm_force_magnitudes(const GaugeMomentum& gm_force,
            const Int n_elems) except +qlat_latdata_handler
    std_vector[RealD] get_gm_force_magnitudes(const GaugeMomentum& gm_force,
            const Int n_elems) except +qlat_latdata_handler
    void save_gm_force_magnitudes_list(const std_string& fn) except +qlat_latdata_handler
    void display_gauge_field_info_table_with_wilson_flow(
            const std_string& fn_gf_info,
            const std_string& fn_wilson_flow_energy,
            const GaugeField& gf, const RealD flow_time,
            const Int flow_steps, const Int steps, const RealD c1) except +qlat_latdata_handler

cdef extern from "qlat/contract-pion.h" namespace "qlat":

    void contract_pion(LatData& ld, const Prop& prop, const Int tslice_src) except +qlat_latdata_handler
    void contract_pion(LatData& ld, const SelProp& prop, const Int tslice_src,
            const FieldSelection& fsel) except +qlat_latdata_handler

cdef extern from "qlat/contract-hvp.h" namespace "qlat":

    void contract_chvp3(LatData& ld, const SelProp& prop1, const SelProp& prop2,
            const Int tslice_src, const FieldSelection& fsel) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/contract-field.h>
    inline void py_contract_chvp_16(qlat::Field<qlat::ComplexD>& chvp,
        const qlat::Prop& prop1, const qlat::Prop& prop2)
    {
      qlat::contract_chvp_16(*(qlat::FieldM<qlat::ComplexD, 16>*)&chvp,
          prop1, prop2);
    }
    """
    void py_contract_chvp_16(Field[ComplexD]& chvp, const Prop& prop1,
            const Prop& prop2) except +qlat_latdata_handler

cdef extern from "qlat/field-double.h" namespace "qlat":

    void set_complex_from_double[M](Field[M]& cf,
            const Field[RealD]& sf) except +qlat_latdata_handler
    void set_double_from_complex[M](Field[M]& sf,
            const Field[ComplexD]& cf) except +qlat_latdata_handler
    void set_abs_from_complex[M](Field[M]& sf,
            const Field[ComplexD]& cf) except +qlat_latdata_handler
    void set_ratio_double[M](Field[M]& sf, const Field[RealD]& sf1,
            const Field[RealD]& sf2) except +qlat_latdata_handler
    void less_than_double[M](Field[M]& sf1, const Field[RealD]& sf2,
            const Field[RealD]& mask) except +qlat_latdata_handler
    void invert_double[M](Field[M]& sf) except +qlat_latdata_handler
    void multiply_double[M](Field[M]& sf, const Field[RealD]& factor) except +qlat_latdata_handler

cdef extern from "qlat-utils/qendian.h" namespace "qlat":

    void to_from_big_endian[M](Vector[M] v, const bool is_par) except +qlat_latdata_handler
    void to_from_little_endian[M](Vector[M] v, const bool is_par) except +qlat_latdata_handler

cdef extern from "qlat-utils/handle.h" namespace "qlat":

    cdef cppclass ConstHandle[T]:
        ConstHandle()
        ConstHandle(const T& obj)
        void init()
        void init(const T& obj)
        const T& val() except +qlat_latdata_handler

cdef extern from "qlat/field.h" namespace "qlat":

    void split_fields[M](std_vector[HandleGeneric[Field[M]]]& vec,
            const Field[M]& f) except +qlat_latdata_handler
    void merge_fields[M](Field[M]& f,
            const std_vector[ConstHandleGeneric[Field[M]]]& vec) except +qlat_latdata_handler
    void merge_fields_ms[M](Field[M]& f,
            const std_vector[ConstHandleGeneric[Field[M]]]& vec,
            const std_vector[Int]& m_vec) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/vector_utils/utils_check_fun.h>
    #include <qlat/vector_utils/utils_construction.h>
    #include <qlat/vector_utils/utils_read_txt.h>
    #include <qlat/vector_utils/utils_io_vec.h>
    inline double py_diff_gauge(qlat::GaugeField& g0, qlat::GaugeField& g1)
    { return qlat::diff_gauge(g0, g1); }
    inline void py_diff_prop(qlat::Propagator4d& p0, qlat::Propagator4d& p1)
    { qlat::diff_prop(p0, p1); }
    inline void py_load_gwu_link(const char* filename, qlat::GaugeField& gf,
        const bool read)
    { qlat::load_gwu_link(filename, gf, read); }
    inline void py_save_gwu_prop(const char* filename, qlat::Propagator4d& prop)
    { qlat::save_gwu_prop(filename, prop); }
    inline void py_load_gwu_prop(const char* filename, qlat::Propagator4d& prop)
    { qlat::load_gwu_prop(filename, prop); }
    inline void py_save_gwu_noiP(const char* filename, qlat::Propagator4d& prop)
    { qlat::save_gwu_noiP(filename, prop); }
    inline void py_load_gwu_noiP(const char* filename, qlat::Propagator4d& prop)
    { qlat::load_gwu_noiP(filename, prop); }
    inline void py_load_qlat_link(const std::string& filename,
        qlat::GaugeField& gf)
    { qlat::load_qlat_link(filename, gf); }
    inline void py_save_qlat_link(const std::string& filename,
        qlat::GaugeField& gf)
    { qlat::save_qlat_link(filename, gf); }
    inline void py_random_point_src(qlat::Propagator4d& prop,
        const qlat::Int seed)
    { qlat::random_point_src(prop, seed); }
    inline void py_make_point_prop(qlat::Propagator4d& prop,
        const qlat::Coordinate& sp)
    { qlat::make_point_prop(prop, sp); }
    inline void py_make_volume_src(qlat::Propagator4d& src,
        const qlat::Int seed, const qlat::Int mix_color,
        const qlat::Int mix_spin, const qlat::Int tini)
    { qlat::make_volume_src(src, seed, mix_color, mix_spin, tini); }
    inline void py_local_sequential_source(qlat::Propagator4d& res,
        qlat::Propagator4d& src, const qlat::vector<qlat::Int>& tseq,
        const qlat::Int gammai)
    { qlat::local_sequential_source(res, src, tseq, gammai); }
    inline void py_meson_corrE(qlat::Propagator4d& p1, qlat::Propagator4d& p2,
        const qlat::Int ga, const qlat::Int gb, const std::string& filename,
        const qlat::Coordinate& mom, const qlat::Int invmode,
        const qlat::Int tini, const std::string& info,
        const qlat::Int shift_end)
    {
      qlat::meson_corrE(p1, p2, ga, gb, filename, mom, invmode, tini, info,
          shift_end);
    }
    inline void py_prop4d_conj(qlat::Propagator4d& prop,
        const qlat::Int rotate)
    { qlat::prop4d_conj(prop, rotate); }
    inline void py_prop4d_src_gamma(qlat::Propagator4d& src,
        const qlat::Int g0, const qlat::Int Conj)
    {
      qlat::ga_matrices_cps ga_cps;
      std::vector<qlat::ga_M> gL;
      gL.resize(16);
      {
        qlat::Int o = 0;
        for (qlat::Int i = 0; i < 6; i++) { gL[o] = ga_cps.ga[0][i]; o += 1; }
        for (qlat::Int i = 2; i < 6; i++) { gL[o] = ga_cps.ga[1][i]; o += 1; }
        for (qlat::Int i = 3; i < 6; i++) { gL[o] = ga_cps.ga[2][i]; o += 1; }
        for (qlat::Int i = 4; i < 6; i++) { gL[o] = ga_cps.ga[3][i]; o += 1; }
        for (qlat::Int i = 5; i < 6; i++) { gL[o] = ga_cps.ga[4][i]; o += 1; }
      }
      qlat::prop4d_src_gamma(src, gL[g0], Conj);
    }
    inline void py_prop4d_sink_gamma(qlat::Propagator4d& src,
        const qlat::Int g0, const qlat::Int Conj)
    {
      qlat::ga_matrices_cps ga_cps;
      std::vector<qlat::ga_M> gL;
      gL.resize(16);
      {
        qlat::Int o = 0;
        for (qlat::Int i = 0; i < 6; i++) { gL[o] = ga_cps.ga[0][i]; o += 1; }
        for (qlat::Int i = 2; i < 6; i++) { gL[o] = ga_cps.ga[1][i]; o += 1; }
        for (qlat::Int i = 3; i < 6; i++) { gL[o] = ga_cps.ga[2][i]; o += 1; }
        for (qlat::Int i = 4; i < 6; i++) { gL[o] = ga_cps.ga[3][i]; o += 1; }
        for (qlat::Int i = 5; i < 6; i++) { gL[o] = ga_cps.ga[4][i]; o += 1; }
      }
      qlat::prop4d_sink_gamma(src, gL[g0], Conj);
    }
    inline void py_set_marks_field_all(qlat::Field<int8_t>& marks,
        const qlat::Geometry& geo, const qlat::Int multiplicity,
        const std::string& tag)
    { qlat::set_marks_field_all(*(qlat::CommMarks*)&marks, geo, multiplicity,
        tag); }
    """
    RealD py_diff_gauge(GaugeField& g0, GaugeField& g1) except +qlat_latdata_handler
    void py_diff_prop(Prop& p0, Prop& p1) except +qlat_latdata_handler
    void py_load_gwu_link(const char* filename, GaugeField& gf,
            const bool read) except +qlat_latdata_handler
    void py_save_gwu_prop(const char* filename, Prop& prop) except +qlat_latdata_handler
    void py_load_gwu_prop(const char* filename, Prop& prop) except +qlat_latdata_handler
    void py_save_gwu_noiP(const char* filename, Prop& prop) except +qlat_latdata_handler
    void py_load_gwu_noiP(const char* filename, Prop& prop) except +qlat_latdata_handler
    void py_load_qlat_link(const std_string& filename, GaugeField& gf) except +qlat_latdata_handler
    void py_save_qlat_link(const std_string& filename, GaugeField& gf) except +qlat_latdata_handler
    void py_random_point_src(Prop& prop, const Int seed) except +qlat_latdata_handler
    void py_make_point_prop(Prop& prop, const Coordinate& sp) except +qlat_latdata_handler
    void py_make_volume_src(Prop& src, const Int seed, const Int mix_color,
            const Int mix_spin, const Int tini) except +qlat_latdata_handler
    void py_local_sequential_source(Prop& res, Prop& src,
            const vector[Int]& tseq, const Int gammai) except +qlat_latdata_handler
    void py_meson_corrE(Prop& p1, Prop& p2, const Int ga, const Int gb,
            const std_string& filename, const Coordinate& mom,
            const Int invmode, const Int tini, const std_string& info,
            const Int shift_end) except +qlat_latdata_handler
    void py_prop4d_conj(Prop& prop, const Int rotate) except +qlat_latdata_handler
    void py_prop4d_src_gamma(Prop& src, const Int g0,
            const Int Conj) except +qlat_latdata_handler
    void py_prop4d_sink_gamma(Prop& src, const Int g0,
            const Int Conj) except +qlat_latdata_handler
    void py_set_marks_field_all(Field[Int8t]& marks, const Geometry& geo,
            const Int multiplicity, const std_string& tag) except +qlat_latdata_handler

cdef extern from "qlat/vector_utils/utils_read_txt.h" namespace "qlat":

    void corr_dat_create(const std_string& filename, const std_string& key_T,
            const std_string& dimN, const std_string& info) except +qlat_latdata_handler
    void corr_dat_info(const std_string& filename,
            const std_string& info) except +qlat_latdata_handler

cdef extern from *:
    """
    #include <qlat/field-fft.h>
    template <typename M>
    inline void py_fft_complex_fields(
        std::vector<qlat::HandleGeneric<qlat::Field<M>>>& vec,
        const std::vector<int>& fft_dirs,
        const std::vector<int>& fft_is_forwards, const qlat::Int mode_fft)
    {
      std::vector<bool> forwards(fft_is_forwards.size());
      for (std::size_t i = 0; i < fft_is_forwards.size(); ++i) {
        forwards[i] = (fft_is_forwards[i] != 0);
      }
      qlat::fft_complex_fields(vec, fft_dirs, forwards, mode_fft);
    }
    template <typename M>
    inline void py_field_iadd(qlat::Field<M>& f0, const qlat::Field<M>& f1)
    { f0 += f1; }
    template <typename M>
    inline void py_field_isub(qlat::Field<M>& f0, const qlat::Field<M>& f1)
    { f0 -= f1; }
    template <typename M>
    inline void py_field_imul_double(qlat::Field<M>& f, const qlat::RealD factor)
    { f *= factor; }
    template <typename M>
    inline void py_field_imul_complex(qlat::Field<M>& f, const qlat::ComplexD& factor)
    { f *= factor; }
    template <typename M>
    inline void py_field_imul_real_field(qlat::Field<M>& f, const qlat::Field<qlat::RealD>& f1)
    { f *= f1; }
    template <typename M>
    inline void py_field_imul_complex_field(qlat::Field<M>& f, const qlat::Field<qlat::ComplexD>& f1)
    { f *= f1; }
    template <typename M>
    inline void py_sfield_isub(qlat::SelectedField<M>& f0, const qlat::SelectedField<M>& f1)
    { f0 -= f1; }
    template <typename M>
    inline void py_sfield_iadd(qlat::SelectedField<M>& f0, const qlat::SelectedField<M>& f1)
    { f0 += f1; }
    template <typename M>
    inline void py_sfield_imul_double(qlat::SelectedField<M>& f, const qlat::RealD factor)
    { f *= factor; }
    template <typename M>
    inline void py_set_phase_field(qlat::Field<M>& f, const qlat::CoordinateD& lmom)
    { qlat::set_phase_field(*(qlat::FieldM<M, 1>*)&f, lmom); }
    """
    void py_field_iadd[M](Field[M]& f0, const Field[M]& f1) except +qlat_latdata_handler
    void py_field_isub[M](Field[M]& f0, const Field[M]& f1) except +qlat_latdata_handler
    void py_field_imul_double[M](Field[M]& f, const RealD factor) except +qlat_latdata_handler
    void py_field_imul_complex[M](Field[M]& f, const ComplexD& factor) except +qlat_latdata_handler
    void py_field_imul_real_field[M](Field[M]& f, const Field[RealD]& f1) except +qlat_latdata_handler
    void py_field_imul_complex_field[M](Field[M]& f, const Field[ComplexD]& f1) except +qlat_latdata_handler
    void py_sfield_isub[M](SelectedField[M]& f0, const SelectedField[M]& f1) except +qlat_latdata_handler
    void py_sfield_iadd[M](SelectedField[M]& f0, const SelectedField[M]& f1) except +qlat_latdata_handler
    void py_sfield_imul_double[M](SelectedField[M]& f,
            const RealD factor) except +qlat_latdata_handler
    void py_set_phase_field[M](Field[M]& f, const CoordinateD& lmom) except +qlat_latdata_handler
    void py_fft_complex_fields[M](std_vector[HandleGeneric[Field[M]]]& vec,
            std_vector[int]& fft_dirs,
            std_vector[int]& fft_is_forwards,
            const Int mode_fft) except +qlat_latdata_handler
