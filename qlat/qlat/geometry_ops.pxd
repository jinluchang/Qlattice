from qlat_utils.everything cimport *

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

cdef extern from "qlat/core.h" namespace "qlat":

    const GeometryNode& get_geometry_node()
