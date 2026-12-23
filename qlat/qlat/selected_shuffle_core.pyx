# cython: binding=True, embedsignature=True

"""
Private Cython leaf implementing ``SelectedShufflePlan`` for the clean
selection/field core handles.
"""

from libcpp.vector cimport vector as std_vector
from qlat_utils.all cimport *
from qlat_utils import DataType as DataTypePy
from qlat_utils.everything cimport (
        Coordinate as CppCoord,
        DataType as CppDataType,
        Int as CppInt,
        Long as CppLong,
        RngState as CppRngState,
        dtype_from_name as cpp_dtype_from_name,
        qlat_latdata_handler,
        )
from qlat_utils.string_utils cimport as_bytes
from . cimport everything as cc
from .geometry cimport CppGeometry, Geometry as GeometryPy
from .field_selection_core cimport (
        FieldSelection as CppFS,
        PointsDistType as CppPDT,
        PointsSelection as CppPS,
        qswap as qswap_psel,
        show as show_points_dist_type,
        )
from .field_core cimport (
        Field as CppField,
        SelectedField as CppSF,
        SelectedPoints as CppSP,
        qswap as qswap_field,
        )
from .field_selection_core cimport PointsSelectionCore, FieldSelectionCore
from .field_core cimport FieldCore, SelectedFieldCore, SelectedPointsCore

cdef extern from "qlat/selected-shuffle.h" namespace "qlat":
    cdef cppclass CppSelectedShufflePlan "qlat::SelectedShufflePlan":
        CppPDT points_dist_type_send
        CppPDT points_dist_type_recv
        CppCoord total_site
        std_vector[CppCoord] size_node_send
        std_vector[CppCoord] coor_node_send
        std_vector[CppCoord] size_node_recv
        std_vector[CppCoord] coor_node_recv
        CppLong num_selected_points_send
        CppLong num_selected_points_recv
        std_vector[CppLong] n_points_selected_points_send
        std_vector[CppLong] n_points_selected_points_recv
        void init() except +qlat_latdata_handler

    void set_selected_shuffle_plan_l_from_g(
            CppSelectedShufflePlan& ssp, const CppPS& psel,
            const CppInt root) except +qlat_latdata_handler
    void set_selected_shuffle_plan_l_from_g(
            CppSelectedShufflePlan& ssp, const std_vector[CppPS]& psel_vec,
            const std_vector[CppInt]& root_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_g_from_l(
            CppSelectedShufflePlan& ssp, const CppPS& psel,
            const CppInt root,
            const CppGeometry& geo) except +qlat_latdata_handler
    void set_selected_shuffle_plan_g_from_l(
            CppSelectedShufflePlan& ssp, const std_vector[CppPS]& psel_vec,
            const std_vector[CppInt]& root_vec,
            const std_vector[CppGeometry]& geo_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_r_from_l(
            CppSelectedShufflePlan& ssp, const CppPS& psel,
            const CppGeometry& geo,
            const CppRngState& rs) except +qlat_latdata_handler
    void set_selected_shuffle_plan_r_from_l(
            CppSelectedShufflePlan& ssp, const std_vector[CppPS]& psel_vec,
            const std_vector[CppGeometry]& geo_vec,
            const CppRngState& rs) except +qlat_latdata_handler
    void set_selected_shuffle_plan_dist_r_from_l(
            CppSelectedShufflePlan& ssp, const CppPS& psel,
            const CppGeometry& geo, const CppRngState& rs,
            const std_vector[CppInt]& id_node_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_t_slice_from_l(
            CppSelectedShufflePlan& ssp, const std_vector[CppPS]& psel_vec,
            const std_vector[CppGeometry]& geo_vec) except +qlat_latdata_handler
    void set_selected_shuffle_plan_dist_t_slice_from_l(
            CppSelectedShufflePlan& ssp, const CppPS& psel,
            const CppGeometry& geo,
            const CppInt num_field) except +qlat_latdata_handler

    void shuffle_points_selection(
            CppPS& psel, const CppPS& psel0,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(
            CppPS& psel, const CppPS& psel0,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection(
            std_vector[CppPS]& psel_vec,
            const std_vector[CppPS]& psel0_vec,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_points_selection_back(
            std_vector[CppPS]& psel_vec,
            const std_vector[CppPS]& psel0_vec,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler

    void shuffle_selected_points(
            CppSP& sp, const CppSP& sp0,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back(
            CppSP& sp, const CppSP& sp0,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_vec(
            std_vector[CppSP]& sp_vec,
            const std_vector[CppSP]& sp0_vec,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_points_back_vec(
            std_vector[CppSP]& sp_vec,
            const std_vector[CppSP]& sp0_vec,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_field_selection(
            CppPS& psel, const CppFS& fsel0,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler
    void shuffle_selected_field(
            CppSP& sp, const CppSF& sf,
            const CppSelectedShufflePlan& ssp) except +qlat_latdata_handler

class q:
    from qlat_utils import timer

### -------------------------------------------------------------------

def _make_shuffle_dst(cls, ctype):
    """Create a destination object for SelectedShufflePlan.shuffle_sp."""
    try:
        return cls(dtype=ctype)
    except TypeError:
        try:
            return cls(ctype)
        except TypeError:
            return cls()

def _wrap_psel_obj(core):
    from .field_selection import PointsSelection
    out = PointsSelection.__new__(PointsSelection)
    out._adopt_core(core)
    return out

def _wrap_fsel_obj(core):
    from .field_selection import FieldSelection
    out = FieldSelection.__new__(FieldSelection)
    out._adopt_core(core)
    return out

def _wrap_psel_list(cores):
    return [None if c is None else _wrap_psel_obj(c) for c in cores]

def _wrap_fsel_list(cores):
    return [None if c is None else _wrap_fsel_obj(c) for c in cores]

def _new_sp_char(psel=None):
    from .field import SelectedPoints
    return SelectedPoints(DataTypePy.Char, psel, 0)

cdef class SelectedShufflePlan:

    cdef CppSelectedShufflePlan xx
    cdef public list psel_src_list
    cdef public list psel_dst_list
    cdef public list fsel_src_list
    cdef public list fsel_dst_list
    cdef public list geo_src_list
    cdef public list geo_dst_list

    def __init__(self, *args):
        """
        SelectedShufflePlan()
        SelectedShufflePlan("l_from_g", psel_src, root)
        SelectedShufflePlan("l_from_g", psel_src_list, root_list)
        SelectedShufflePlan("g_from_l", psel_src, root, geo)
        SelectedShufflePlan("g_from_l", psel_src_list, root_list, geo_src_list)
        SelectedShufflePlan("r_from_l", psel_src, geo, rs)
        SelectedShufflePlan("r_from_l", psel_src_list, geo_src_list, rs)
        SelectedShufflePlan("dist_r_from_l", psel_src, geo, rs, id_node_list)
        SelectedShufflePlan("t_slice_from_l", psel_src_list, geo_src_list)
        SelectedShufflePlan("dist_t_slice_from_l", psel_src, geo, num_field)
        """
        self.psel_src_list = None
        self.psel_dst_list = None
        self.fsel_src_list = None
        self.fsel_dst_list = None
        self.geo_src_list = None
        self.geo_dst_list = None
        self.xx.init()
        if len(args) == 0:
            return
        elif len(args) == 1:
            return
        elif args[0] == "l_from_g" and isinstance(args[1], PointsSelectionCore):
            self.init_from_psel_l_from_g(*args[1:])
        elif args[0] == "l_from_g" and isinstance(args[1], list) and len(args[1]) > 0 and isinstance(args[1][0], PointsSelectionCore):
            self.init_from_psel_list_l_from_g(*args[1:])
        elif args[0] == "g_from_l" and isinstance(args[1], PointsSelectionCore):
            self.init_from_psel_g_from_l(*args[1:])
        elif args[0] == "g_from_l" and isinstance(args[1], list) and len(args[1]) > 0 and isinstance(args[1][0], PointsSelectionCore):
            self.init_from_psel_list_g_from_l(*args[1:])
        elif args[0] == "r_from_l" and isinstance(args[1], PointsSelectionCore):
            self.init_from_psel_r_from_l(*args[1:])
        elif args[0] == "r_from_l" and isinstance(args[1], list) and len(args[1]) > 0 and isinstance(args[1][0], PointsSelectionCore):
            self.init_from_psel_list_r_from_l(*args[1:])
        elif args[0] == "dist_r_from_l" and isinstance(args[1], PointsSelectionCore):
            self.init_from_psel_dist_r_from_l(*args[1:])
        elif args[0] == "t_slice_from_l" and isinstance(args[1], list) and len(args[1]) > 0 and isinstance(args[1][0], PointsSelectionCore):
            self.init_from_psel_list_t_slice_from_l(*args[1:])
        elif args[0] == "dist_t_slice_from_l" and isinstance(args[1], PointsSelectionCore):
            self.init_from_psel_list_dist_t_slice_from_l(*args[1:])
        else:
            raise Exception(f"SelectedShufflePlan.__init__ {args}")

    @q.timer
    def init_from_psel_l_from_g(self, PointsSelectionCore psel_src, cc.Int root):
        """
        shuffle to PointsDistType::Local ("l") from PointsDistType::Global ("g").
        """
        cdef cc.Int id_node = cc.get_id_node()
        cdef PointsSelectionCore psel_dst = PointsSelectionCore()
        self.xx.init()
        set_selected_shuffle_plan_l_from_g(self.xx, psel_src.xx, root)
        psel_dst.xx.points_dist_type = self.xx.points_dist_type_recv
        shuffle_points_selection(psel_dst.xx, psel_src.xx, self.xx)
        if root == id_node:
            self.psel_src_list = [ psel_src, ]
        else:
            self.psel_src_list = [ None, ]
        self.psel_dst_list = [ _wrap_psel_obj(psel_dst), ]

    @q.timer
    def init_from_psel_list_l_from_g(self, list psel_src_list, list root_list):
        """
        shuffle to PointsDistType::Local ("l") from PointsDistType::Global ("g").
        """
        assert len(root_list) == len(psel_src_list)
        cdef cc.Int id_node = cc.get_id_node()
        cdef cc.Int root
        cdef cc.std_vector[cc.Int] root_vec
        root_vec.resize(len(root_list))
        for i in range(root_vec.size()):
            root = root_list[i]
            root_vec[i] = root
        self.psel_src_list = []
        for i in range(root_vec.size()):
            root = root_vec[i]
            if root == id_node:
                self.psel_src_list.append(psel_src_list[i])
            else:
                self.psel_src_list.append(None)
        cdef cc.std_vector[CppPS] psel_src_vec
        psel_src_vec.resize(len(self.psel_src_list))
        cdef PointsSelectionCore psel
        for i in range(psel_src_vec.size()):
            psel = self.psel_src_list[i]
            if psel is not None:
                qswap_psel(psel.xx, psel_src_vec[i])
        self.xx.init()
        set_selected_shuffle_plan_l_from_g(self.xx, psel_src_vec, root_vec)
        cdef cc.std_vector[CppPS] psel_dst_vec
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        for i in range(psel_src_vec.size()):
            psel = self.psel_src_list[i]
            if psel is not None:
                qswap_psel(psel.xx, psel_src_vec[i])
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    @q.timer
    def init_from_psel_g_from_l(self, PointsSelectionCore psel_src, cc.Int root, GeometryPy geo_src):
        """
        shuffle to PointsDistType::Global ("g") from PointsDistType::Local ("l").
        """
        cdef PointsSelectionCore psel_dst = PointsSelectionCore()
        self.xx.init()
        set_selected_shuffle_plan_g_from_l(self.xx, psel_src.xx, root, geo_src.xx)
        psel_dst.xx.points_dist_type = self.xx.points_dist_type_recv
        shuffle_points_selection(psel_dst.xx, psel_src.xx, self.xx)
        self.psel_src_list = [ psel_src, ]
        self.psel_dst_list = [ _wrap_psel_obj(psel_dst), ]

    @q.timer
    def init_from_psel_list_g_from_l(self, list psel_src_list, list root_list, list geo_src_list):
        """
        shuffle to PointsDistType::Global ("g") from PointsDistType::Local ("l").
        """
        assert len(root_list) == len(psel_src_list)
        assert len(geo_src_list) == len(psel_src_list)
        cdef cc.std_vector[CppPS] psel_src_vec
        psel_src_vec.resize(len(psel_src_list))
        cdef PointsSelectionCore psel
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        cdef cc.Int root
        cdef cc.std_vector[cc.Int] root_vec
        root_vec.resize(len(root_list))
        for i in range(root_vec.size()):
            root = root_list[i]
            root_vec[i] = root
        cdef cc.std_vector[CppGeometry] geo_src_vec
        geo_src_vec.resize(len(geo_src_list))
        cdef GeometryPy geo
        for i in range(geo_src_vec.size()):
            geo = geo_src_list[i]
            geo_src_vec[i] = geo.xx
        self.xx.init()
        set_selected_shuffle_plan_g_from_l(self.xx, psel_src_vec, root_vec, geo_src_vec)
        cdef cc.std_vector[CppPS] psel_dst_vec
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_src_list = psel_src_list
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    @q.timer
    def init_from_psel_r_from_l(self, PointsSelectionCore psel_src, GeometryPy geo_src, RngState rs):
        """
        shuffle to PointsDistType::Random ("r") from PointsDistType::Local ("l").
        """
        cdef PointsSelectionCore psel_dst = PointsSelectionCore()
        self.xx.init()
        set_selected_shuffle_plan_r_from_l(self.xx, psel_src.xx, geo_src.xx, rs.xx)
        psel_dst.xx.points_dist_type = self.xx.points_dist_type_recv
        shuffle_points_selection(psel_dst.xx, psel_src.xx, self.xx)
        self.psel_src_list = [ psel_src, ]
        self.psel_dst_list = [ _wrap_psel_obj(psel_dst), ]

    @q.timer
    def init_from_psel_list_r_from_l(self, list psel_src_list, list geo_src_list, RngState rs):
        """
        shuffle to PointsDistType::Random ("r") from PointsDistType::Local ("l").
        """
        assert len(geo_src_list) == len(psel_src_list)
        cdef cc.std_vector[CppPS] psel_src_vec
        psel_src_vec.resize(len(psel_src_list))
        cdef PointsSelectionCore psel
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        cdef cc.std_vector[CppGeometry] geo_src_vec
        geo_src_vec.resize(len(geo_src_list))
        cdef GeometryPy geo
        for i in range(geo_src_vec.size()):
            geo = geo_src_list[i]
            geo_src_vec[i] = geo.xx
        self.xx.init()
        set_selected_shuffle_plan_r_from_l(self.xx, psel_src_vec, geo_src_vec, rs.xx)
        cdef cc.std_vector[CppPS] psel_dst_vec
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_src_list = psel_src_list
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    @q.timer
    def init_from_psel_dist_r_from_l(self, PointsSelectionCore psel_src, GeometryPy geo_src, RngState rs, list id_node_list=None):
        """
        shuffle to PointsDistType::Random ("r") (limited to ``id_node_list``) from PointsDistType::Local ("l").
        """
        cdef cc.std_vector[CppPS] psel_src_vec
        psel_src_vec.resize(1)
        qswap_psel(psel_src.xx, psel_src_vec[0])
        cdef cc.Int id_node
        cdef cc.std_vector[cc.Int] id_node_vec
        if id_node_list is not None:
            id_node_vec.resize(len(id_node_list))
            for i in range(id_node_vec.size()):
                id_node = id_node_list[i]
                id_node_vec[i] = id_node
        self.xx.init()
        set_selected_shuffle_plan_dist_r_from_l(self.xx, psel_src.xx, geo_src.xx, rs.xx, id_node_vec)
        cdef cc.std_vector[CppPS] psel_dst_vec
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        qswap_psel(psel_src.xx, psel_src_vec[0])
        cdef PointsSelectionCore psel
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_src_list = [ psel_src, ]
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    @q.timer
    def init_from_psel_list_t_slice_from_l(self, list psel_src_list, list geo_src_list):
        """
        shuffle to PointsDistType::Local ("l") from PointsDistType::Local ("l").
        """
        assert len(geo_src_list) == len(psel_src_list)
        cdef cc.std_vector[CppPS] psel_src_vec
        cdef cc.std_vector[CppPS] psel_dst_vec
        cdef PointsSelectionCore psel
        psel_src_vec.resize(len(psel_src_list))
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        cdef cc.std_vector[CppGeometry] geo_src_vec
        geo_src_vec.resize(len(geo_src_list))
        cdef GeometryPy geo
        for i in range(geo_src_vec.size()):
            geo = geo_src_list[i]
            geo_src_vec[i] = geo.xx
        self.xx.init()
        set_selected_shuffle_plan_t_slice_from_l(self.xx, psel_src_vec, geo_src_vec)
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        for i in range(psel_src_vec.size()):
            psel = psel_src_list[i]
            qswap_psel(psel.xx, psel_src_vec[i])
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_src_list = psel_src_list
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    @q.timer
    def init_from_psel_list_dist_t_slice_from_l(self, PointsSelectionCore psel_src, GeometryPy geo, int num_field):
        """
        shuffle to PointsDistType::Local ("l") from PointsDistType::Local ("l").
        match ``init_from_psel_list_t_slice_from_l``.
        Example use case:
            Perform spatial smearing for propagators (see ``q.prop_spatial_smear``):
            (1) shuffle propagators with "t_slice_from_l".
            (2) shuffle gauge field with "dist_t_slice_from_l".
        """
        cdef cc.std_vector[CppPS] psel_src_vec
        cdef cc.std_vector[CppPS] psel_dst_vec
        cdef PointsSelectionCore psel
        psel_src_vec.resize(1)
        qswap_psel(psel_src.xx, psel_src_vec[0])
        self.xx.init()
        set_selected_shuffle_plan_dist_t_slice_from_l(self.xx, psel_src_vec[0], geo.xx, num_field)
        shuffle_points_selection(psel_dst_vec, psel_src_vec, self.xx)
        psel_dst_list = [ PointsSelectionCore() for i in range(psel_dst_vec.size()) ]
        qswap_psel(psel_src.xx, psel_src_vec[0])
        for i in range(psel_dst_vec.size()):
            psel = psel_dst_list[i]
            qswap_psel(psel.xx, psel_dst_vec[i])
        self.psel_src_list = [ psel_src, ]
        self.psel_dst_list = _wrap_psel_list(psel_dst_list)

    def shuffle_psel(self, object psel, bint is_reverse=False):
        cdef PointsSelectionCore src
        cdef PointsSelectionCore out = PointsSelectionCore()
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "SelectedShufflePlan.shuffle_psel: expected a PointsSelection"
            )
        src = <PointsSelectionCore>psel
        if (len(self.psel_send_list) == 1
                and (self.psel_send_list[0] is psel
                     or self.psel_send_list[0] is None)
                and not is_reverse):
            assert len(self.psel_recv_list) == 1
            if self.psel_recv_list[0] is not None:
                out._init_from_psel(self.psel_recv_list[0])
            return _wrap_psel_obj(out)
        if (len(self.psel_recv_list) == 1
                and self.psel_recv_list[0] is psel
                and is_reverse):
            assert len(self.psel_send_list) == 1
            if self.psel_send_list[0] is not None:
                out._init_from_psel(self.psel_send_list[0])
            return _wrap_psel_obj(out)
        out._init_empty()
        if is_reverse:
            out.xx.points_dist_type = self.xx.points_dist_type_send
            shuffle_points_selection_back(out.xx, src.xx, self.xx)
        else:
            out.xx.points_dist_type = self.xx.points_dist_type_recv
            shuffle_points_selection(out.xx, src.xx, self.xx)
        return _wrap_psel_obj(out)

    @property
    def points_dist_type_send(self):
        return as_str_std(show_points_dist_type(self.xx.points_dist_type_send))

    @property
    def points_dist_type_recv(self):
        return as_str_std(show_points_dist_type(self.xx.points_dist_type_recv))

    @property
    def num_selected_points_send(self):
        return self.xx.num_selected_points_send

    @property
    def num_selected_points_recv(self):
        return self.xx.num_selected_points_recv

    @property
    def psel_send_list(self):
        return self.psel_src_list

    @property
    def psel_recv_list(self):
        return self.psel_dst_list

    @property
    def geo_send_list(self):
        if self.geo_src_list is not None:
            return self.geo_src_list
        self.geo_src_list = []
        assert self.xx.size_node_send.size() == self.xx.coor_node_send.size()
        cdef cc.Int num_geo = self.xx.size_node_send.size()
        cdef Coordinate total_site = Coordinate()
        total_site.xx = self.xx.total_site
        cdef Coordinate size_node = Coordinate()
        cdef Coordinate coor_node = Coordinate()
        cdef Coordinate node_site = Coordinate()
        cdef GeometryPy geo
        if total_site == Coordinate():
            return self.geo_src_list
        cdef list geo_list = []
        for i in range(num_geo):
            size_node.xx = self.xx.size_node_send[i]
            coor_node.xx = self.xx.coor_node_send[i]
            node_site.xx = total_site.xx / size_node.xx
            assert node_site * size_node == total_site
            geo = GeometryPy(coor_node, size_node, node_site)
            geo_list.append(geo)
        self.geo_src_list = geo_list
        return self.geo_src_list

    @property
    def geo_recv_list(self):
        if self.geo_dst_list is not None:
            return self.geo_dst_list
        self.geo_dst_list = []
        assert self.xx.size_node_recv.size() == self.xx.coor_node_recv.size()
        cdef cc.Int num_geo = self.xx.size_node_recv.size()
        cdef Coordinate total_site = Coordinate()
        total_site.xx = self.xx.total_site
        cdef Coordinate size_node = Coordinate()
        cdef Coordinate coor_node = Coordinate()
        cdef Coordinate node_site = Coordinate()
        cdef GeometryPy geo
        if total_site == Coordinate():
            return self.geo_dst_list
        cdef list geo_list = []
        for i in range(num_geo):
            size_node.xx = self.xx.size_node_recv[i]
            coor_node.xx = self.xx.coor_node_recv[i]
            node_site.xx = total_site.xx / size_node.xx
            assert node_site * size_node == total_site
            geo = GeometryPy(coor_node, size_node, node_site)
            geo_list.append(geo)
        self.geo_dst_list = geo_list
        return self.geo_dst_list

    @property
    def fsel_send_list(self):
        if self.fsel_src_list is not None:
            return self.fsel_src_list
        self.fsel_src_list = []
        if self.points_dist_type_send not in [ "l", "f", ]:
            return self.fsel_src_list
        if len(self.psel_send_list) != len(self.geo_send_list):
            return self.fsel_src_list
        cdef FieldSelectionCore fsel
        cdef list fsel_list = []
        for psel, geo in zip(self.psel_send_list, self.geo_send_list):
            fsel = FieldSelectionCore()
            fsel._init_from_psel(psel, geo, 1024 * 1024 * 1024 * 1024 * 1024)
            fsel_list.append(fsel)
        self.fsel_src_list = _wrap_fsel_list(fsel_list)
        return self.fsel_src_list

    @property
    def fsel_recv_list(self):
        if self.fsel_dst_list is not None:
            return self.fsel_dst_list
        self.fsel_dst_list = []
        if self.points_dist_type_recv not in [ "l", "f", ]:
            return self.fsel_dst_list
        if len(self.psel_recv_list) != len(self.geo_recv_list):
            return self.fsel_dst_list
        cdef FieldSelectionCore fsel
        cdef list fsel_list = []
        for psel, geo in zip(self.psel_recv_list, self.geo_recv_list):
            fsel = FieldSelectionCore()
            fsel._init_from_psel(psel, geo, 1024 * 1024 * 1024 * 1024 * 1024)
            fsel_list.append(fsel)
        self.fsel_dst_list = _wrap_fsel_list(fsel_list)
        return self.fsel_dst_list

    @q.timer
    def shuffle(self, SelectedPointsCore sp_src, *, bint is_reverse=False):
        """
        shuffle `sp_src` with this plan
        return `sp_dst`
        The type for all `sp` is SelectedPoints with Char element type.
        """
        assert 1 == len(self.psel_send_list)
        assert 1 == len(self.psel_recv_list)
        assert isinstance(sp_src, SelectedPointsCore)
        assert sp_src._get_dtype() is DataTypePy.Char
        psel_src = self.psel_send_list[0]
        psel_dst = self.psel_recv_list[0]
        psel = sp_src._get_psel_core()
        cdef SelectedPointsCore sp_dst
        if is_reverse:
            if psel_dst is not None and psel._get_n_points() > 0:
                assert psel._equals_core(psel_dst)
            sp_dst = <SelectedPointsCore>_new_sp_char(psel_src)
            shuffle_selected_points_back(sp_dst.xx, sp_src.xx, self.xx)
        else:
            if psel_src is not None and psel._get_n_points() > 0:
                assert psel._equals_core(psel_src)
            sp_dst = <SelectedPointsCore>_new_sp_char(psel_dst)
            shuffle_selected_points(sp_dst.xx, sp_src.xx, self.xx)
        return sp_dst

    @q.timer
    def shuffle_list(self, list sp_src_list, *, bint is_reverse=False):
        """
        shuffle `sp_src_list` with this plan
        return `sp_dst_list`
        The type for all `sp` is SelectedPoints with Char element type.
        """
        if is_reverse:
            psel_src_list = self.psel_recv_list
            psel_dst_list = self.psel_send_list
        else:
            psel_src_list = self.psel_send_list
            psel_dst_list = self.psel_recv_list
        assert len(sp_src_list) == len(psel_src_list)
        for sp_src, psel_src in zip(sp_src_list, psel_src_list):
            assert isinstance(sp_src, SelectedPointsCore)
            assert sp_src._get_dtype() is DataTypePy.Char
            psel = sp_src._get_psel_core()
            if psel_src is not None and psel._get_n_points() > 0:
                assert psel._equals_core(psel_src)
        cdef cc.std_vector[CppSP] sp_src_vec
        cdef cc.std_vector[CppSP] sp_dst_vec
        cdef SelectedPointsCore sp
        cdef int i
        sp_src_vec.resize(len(psel_src_list))
        for i in range(sp_src_vec.size()):
            sp_src_vec[i] = CppSP(cc.dtype_from_name(as_bytes("Char")))
            sp = <SelectedPointsCore>sp_src_list[i]
            qswap_field(sp.xx, sp_src_vec[i])
        if is_reverse:
            shuffle_selected_points_back_vec(sp_dst_vec, sp_src_vec, self.xx)
        else:
            shuffle_selected_points_vec(sp_dst_vec, sp_src_vec, self.xx)
        assert <cc.Long>sp_dst_vec.size() == len(psel_dst_list)
        sp_dst_list = [ _new_sp_char(psel) for psel in psel_dst_list ]
        for i in range(sp_src_vec.size()):
            sp = <SelectedPointsCore>sp_src_list[i]
            qswap_field(sp.xx, sp_src_vec[i])
        for i in range(sp_dst_vec.size()):
            sp = <SelectedPointsCore>sp_dst_list[i]
            if psel_dst_list[i] is not None:
                assert sp._get_psel_core()._equals_core(psel_dst_list[i])
            qswap_field(sp.xx, sp_dst_vec[i])
            if psel_dst_list[i] is not None:
                sp._share_psel_core(psel_dst_list[i])
        return sp_dst_list

    def _shuffle_sf_to_sp(self, cls, object src, bint is_reverse=False):
        cdef SelectedFieldCore src_c
        cdef SelectedPointsCore dst
        cdef FieldSelectionCore fsel_c
        cdef PointsSelectionCore psel_out = PointsSelectionCore()
        if not isinstance(src, SelectedFieldCore):
            raise TypeError(
                "SelectedShufflePlan: expected a SelectedField source"
            )
        src_c = <SelectedFieldCore>src
        dst = <SelectedPointsCore>_make_shuffle_dst(cls, src_c._get_dtype())
        psel_out._init_empty()
        if is_reverse:
            psel_out.xx.points_dist_type = self.xx.points_dist_type_send
        else:
            psel_out.xx.points_dist_type = self.xx.points_dist_type_recv
        fsel_c = src_c._get_fsel_core()
        shuffle_field_selection(psel_out.xx, fsel_c.xx, self.xx)
        shuffle_selected_field(dst.xx, src_c.xx, self.xx)
        dst._share_psel_core(psel_out)
        return dst

    @q.timer
    def shuffle_sp(self, cls, object src, *, bint is_reverse=False):
        """
        shuffle `src` with this plan
        return `sp_dst`
        The type for the returned object is `cls`
        """
        assert len(self.psel_send_list) == 1
        assert len(self.psel_recv_list) == 1
        cdef SelectedPointsCore spc_src
        cdef SelectedPointsCore spc_dst
        cdef GeometryPy geo
        cdef list geo_send_list
        cdef list geo_recv_list
        src_ctype = src._get_dtype()
        if isinstance(src, SelectedFieldCore) and issubclass(
                cls, SelectedPointsCore):
            return self._shuffle_sf_to_sp(cls, src, is_reverse)
        if is_reverse:
            geo_send_list = self.geo_recv_list
            geo_recv_list = self.geo_send_list
        else:
            geo_send_list = self.geo_send_list
            geo_recv_list = self.geo_recv_list
        cdef GeometryPy geo_send = None
        cdef GeometryPy geo_recv = None
        if geo_send_list is not None:
            if len(geo_send_list) == 1:
                geo_send = geo_send_list[0]
        if geo_recv_list is not None:
            if len(geo_recv_list) == 1:
                geo_recv = geo_recv_list[0]
        spc_src = <SelectedPointsCore>_new_sp_char(None)
        if isinstance(src, SelectedPointsCore):
            (<SelectedPointsCore>src)._swap_cast_core(spc_src)
            spc_dst = self.shuffle(spc_src, is_reverse=is_reverse)
            (<SelectedPointsCore>src)._swap_cast_core(spc_src)
        elif isinstance(src, SelectedFieldCore):
            geo = GeometryPy()
            geo = (<SelectedFieldCore>src)._swap_sp_cast_core(spc_src, geo)
            if geo_send is not None:
                assert geo == geo_send
            spc_dst = self.shuffle(spc_src, is_reverse=is_reverse)
            geo = (<SelectedFieldCore>src)._swap_sp_cast_core(spc_src, geo)
        elif isinstance(src, FieldCore):
            geo = GeometryPy()
            geo = (<FieldCore>src)._swap_sp_cast_core(spc_src, geo)
            if geo_send is not None:
                assert geo == geo_send
            spc_dst = self.shuffle(spc_src, is_reverse=is_reverse)
            geo = (<FieldCore>src)._swap_sp_cast_core(spc_src, geo)
        else:
            assert False
        dst = _make_shuffle_dst(cls, src_ctype)
        if geo_recv is None:
            geo_recv = GeometryPy()
        geo = geo_recv.copy()
        if isinstance(src, SelectedPointsCore):
            (<SelectedPointsCore>dst)._swap_cast_core(spc_dst)
            if is_reverse:
                psel_list = self.psel_send_list
            else:
                psel_list = self.psel_recv_list
            assert len(psel_list) == 1
            if psel_list[0] is not None:
                (<SelectedPointsCore>dst)._share_psel_core(psel_list[0])
        elif isinstance(src, SelectedFieldCore):
            geo = (<SelectedFieldCore>dst)._swap_sp_cast_core(spc_dst, geo)
            if is_reverse:
                fsel_list = self.fsel_send_list
            else:
                fsel_list = self.fsel_recv_list
            if len(fsel_list) == 1:
                if fsel_list[0] is not None:
                    (<SelectedFieldCore>dst)._share_fsel_core(fsel_list[0])
        elif isinstance(src, FieldCore):
            geo = (<FieldCore>dst)._swap_sp_cast_core(spc_dst, geo)
        else:
            assert False
        return dst

    @q.timer
    def shuffle_sp_list(self, cls, list src_list, *, bint is_reverse=False):
        """
        shuffle `src_list` with this plan
        return `sp_dst_list`
        The type for the returned list of objects are `cls`
        """
        cdef list geo_send_list
        cdef list geo_recv_list
        cdef list psel_send_list
        cdef list psel_recv_list
        cdef int num_send
        cdef int num_recv
        src_ctype = src_list[0]._get_dtype() if len(src_list) > 0 else None
        if len(src_list) > 0 and isinstance(
                src_list[0], SelectedFieldCore) and issubclass(
                cls, SelectedPointsCore):
            return [
                self._shuffle_sf_to_sp(cls, src, is_reverse)
                for src in src_list
            ]
        if is_reverse:
            geo_send_list = self.geo_recv_list
            geo_recv_list = self.geo_send_list
            psel_send_list = self.psel_recv_list
            psel_recv_list = self.psel_send_list
            num_send = self.num_selected_points_recv
            num_recv = self.num_selected_points_send
        else:
            geo_send_list = self.geo_send_list
            geo_recv_list = self.geo_recv_list
            psel_send_list = self.psel_send_list
            psel_recv_list = self.psel_recv_list
            num_send = self.num_selected_points_send
            num_recv = self.num_selected_points_recv
        assert len(psel_send_list) == num_send
        assert len(psel_recv_list) == num_recv
        assert len(src_list) == num_send
        if len(geo_send_list) != 0:
            assert len(geo_send_list) == num_send
        else:
            geo_send_list = [ None for i in range(num_send) ]
        if len(geo_recv_list) != 0:
            assert len(geo_recv_list) == num_recv
        else:
            geo_recv_list = [ None for i in range(num_recv) ]
        spc_src_list = []
        geo_src_list = []
        cdef SelectedPointsCore spc_src
        for idx, (src, geo_send,) in enumerate(zip(src_list, geo_send_list)):
            spc_src = <SelectedPointsCore>_new_sp_char(None)
            geo_src = GeometryPy()
            if isinstance(src, SelectedPointsCore):
                (<SelectedPointsCore>src)._swap_cast_core(spc_src)
            elif isinstance(src, SelectedFieldCore):
                geo_src = (<SelectedFieldCore>src)._swap_sp_cast_core(spc_src, geo_src)
                assert geo_send is not None
                assert geo_src == geo_send
                if is_reverse:
                    fsel_list = self.fsel_recv_list
                else:
                    fsel_list = self.fsel_send_list
                assert len(fsel_list) == num_send
            elif isinstance(src, FieldCore):
                geo_src = (<FieldCore>src)._swap_sp_cast_core(spc_src, geo_src)
                assert geo_send is not None
                assert geo_src == geo_send
                assert spc_src._get_n_points() == geo_send.local_volume_expanded
            else:
                assert False
            spc_src_list.append(spc_src)
            geo_src_list.append(geo_src)
        assert len(spc_src_list) == num_send
        spc_dst_list = self.shuffle_list(spc_src_list, is_reverse=is_reverse)
        assert len(spc_dst_list) == num_recv
        for src, spc_src, geo_src in zip(src_list, spc_src_list, geo_src_list):
            if isinstance(src, SelectedPointsCore):
                (<SelectedPointsCore>src)._swap_cast_core(<SelectedPointsCore>spc_src)
            elif isinstance(src, SelectedFieldCore):
                geo_src = (<SelectedFieldCore>src)._swap_sp_cast_core(<SelectedPointsCore>spc_src, geo_src)
            elif isinstance(src, FieldCore):
                geo_src = (<FieldCore>src)._swap_sp_cast_core(<SelectedPointsCore>spc_src, geo_src)
            else:
                assert False
        dst_list = []
        cdef GeometryPy geo
        for idx, (spc_dst, geo_recv,) in enumerate(zip(spc_dst_list, geo_recv_list)):
            dst = _make_shuffle_dst(cls, src_ctype)
            if isinstance(src, SelectedPointsCore):
                (<SelectedPointsCore>dst)._swap_cast_core(<SelectedPointsCore>spc_dst)
                if psel_recv_list[idx] is not None:
                    assert (<SelectedPointsCore>dst)._get_psel_core()._equals_core(
                        psel_recv_list[idx]
                    )
            elif isinstance(src, SelectedFieldCore):
                assert geo_recv is not None
                geo = geo_recv.copy()
                geo = (<SelectedFieldCore>dst)._swap_sp_cast_core(<SelectedPointsCore>spc_dst, geo)
                if is_reverse:
                    fsel_list = self.fsel_send_list
                else:
                    fsel_list = self.fsel_recv_list
                assert len(fsel_list) == num_recv
                if fsel_list[idx] is not None:
                    (<SelectedFieldCore>dst)._share_fsel_core(fsel_list[idx])
            elif isinstance(src, FieldCore):
                assert geo_recv is not None
                geo = geo_recv.copy()
                assert geo.local_volume_expanded == spc_dst._get_n_points()
                geo = (<FieldCore>dst)._swap_sp_cast_core(<SelectedPointsCore>spc_dst, geo)
            else:
                assert False
            dst_list.append(dst)
        assert len(dst_list) == num_recv
        return dst_list
