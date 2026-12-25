from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        Coordinate,
        DataType as CppDataType,
        DataView,
        Int,
        LatData as CppLatData,
        Long,
        MemType,
        RngState,
        qlat_latdata_handler,
        )
from qlat_utils.types cimport (
        Buffer,
        DataType,
        mem_type_to_name,
        parse_mem_type_name,
        )
from qlat_utils.coordinate cimport Coordinate as CoordinatePy
from qlat_utils.rng_state cimport RngState as RngStatePy
from qlat_utils.lat_data cimport LatData as LatDataPy

from .geometry cimport CppGeometry, Geometry as GeometryPy


cdef extern from "qlat/core.h" namespace "qlat":
    cdef cppclass PointsDistType:
        pass

    std_string show(const PointsDistType points_dist_type) except +qlat_latdata_handler
    PointsDistType read_points_dist_type(
            const std_string& points_dist_type_str
            ) except +qlat_latdata_handler

    cdef cppclass PointsSelection:
        bool initialized
        PointsDistType points_dist_type
        Coordinate total_site
        PointsSelection()
        void init()
        void init(const Coordinate& total_site, const Long n_points,
                  const PointsDistType points_dist_type) except +qlat_latdata_handler
        Long size() except +qlat_latdata_handler
        Coordinate& operator[](Long i) except +qlat_latdata_handler
        void resize(const Long size) except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler

    void qswap(PointsSelection& f1, PointsSelection& f2) except +qlat_latdata_handler
    bool operator==(const PointsSelection& f1,
                    const PointsSelection& f2) except +qlat_latdata_handler
    bool operator!=(const PointsSelection& f1,
                    const PointsSelection& f2) except +qlat_latdata_handler
    Int bcast(PointsSelection& psel, const Int root) except +qlat_latdata_handler

    cdef cppclass FieldRank:
        bool initialized

    cdef cppclass FieldSelection:
        FieldRank f_rank
        Long n_elems
        std_vector[Long] indices
        FieldSelection()
        void init()
        CppGeometry get_geo() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        void set_mem_type(const MemType mem_type) except +qlat_latdata_handler
        MemType get_mem_type() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void sync_to_cpu() except +qlat_latdata_handler
        void sync_to_acc() except +qlat_latdata_handler

    void set_psel_from_fsel(PointsSelection& psel,
                            const FieldSelection& fsel) except +qlat_latdata_handler
    void set_fsel_from_psel(FieldSelection& fsel,
                            const PointsSelection& psel,
                            const CppGeometry& geo,
                            const Long rank_psel) except +qlat_latdata_handler
    CppGeometry make_geo_from_psel(const PointsSelection& psel) except +qlat_latdata_handler
    void share_points_selection(PointsSelection& dst,
                                const PointsSelection& src) except +qlat_latdata_handler
    void share_field_selection(FieldSelection& dst,
                               const FieldSelection& src) except +qlat_latdata_handler

cdef extern from "qlat/selected-points.h" namespace "qlat":
    void set_psel_full(PointsSelection& psel,
                       const CppGeometry& geo) except +qlat_latdata_handler
    PointsSelection mk_tslice_points_selection(
            const Coordinate& total_site,
            const Int t_dir) except +qlat_latdata_handler
    PointsSelection mk_random_points_selection(
            const Coordinate& total_site,
            const Long num,
            const RngState& rs) except +qlat_latdata_handler
    void mk_field_selection(
            FieldRank& f_rank, const Coordinate& total_site,
            const Long n_per_tslice,
            const RngState& rs) except +qlat_latdata_handler
    void lat_data_from_points_selection(CppLatData& ld,
                                        const PointsSelection& psel) except +qlat_latdata_handler
    void points_selection_from_lat_data(PointsSelection& psel,
                                        const CppLatData& ld) except +qlat_latdata_handler
    void save_points_selection(const PointsSelection& psel,
                               const std_string& path) except +qlat_latdata_handler
    void save_points_selection_info(const PointsSelection& psel,
                                    const std_string& path) except +qlat_latdata_handler
    PointsSelection load_points_selection(
            const std_string& path) except +qlat_latdata_handler
    PointsSelection load_points_selection_info(
            const std_string& path) except +qlat_latdata_handler

cdef extern from "qlat/selected-field.h" namespace "qlat":
    Long write_field_selection(const FieldSelection& fsel,
                               const std_string& path) except +qlat_latdata_handler
    Long read_field_selection(FieldSelection& fsel,
                              const std_string& path) except +qlat_latdata_handler
    void update_field_selection(FieldSelection& fsel) except +qlat_latdata_handler
    PointsSelection psel_from_fsel(const FieldSelection& fsel) except +qlat_latdata_handler
    PointsSelection psel_from_fsel_local(
            const FieldSelection& fsel) except +qlat_latdata_handler
    bool is_matching_fsel(const FieldSelection& fsel1,
                          const FieldSelection& fsel2) except +qlat_latdata_handler
    bool is_containing(const FieldSelection& fsel,
                       const FieldSelection& fsel_small) except +qlat_latdata_handler
    bool is_containing(const FieldSelection& fsel,
                       const PointsSelection& psel_small) except +qlat_latdata_handler
    bool is_containing(const PointsSelection& psel,
                       const FieldSelection& fsel_small) except +qlat_latdata_handler
    bool is_containing(const PointsSelection& psel,
                       const PointsSelection& psel_small) except +qlat_latdata_handler
    void intersect_with(FieldSelection& fsel,
                        const FieldSelection& fsel1) except +qlat_latdata_handler
    PointsSelection intersect(const FieldSelection& fsel,
                              const PointsSelection& psel) except +qlat_latdata_handler


cdef class PointsSelectionCore:
    cdef PointsSelection xx


cdef class FieldSelectionCore:
    cdef FieldSelection xx
