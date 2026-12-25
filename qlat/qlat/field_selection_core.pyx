# cython: binding=True, embedsignature=True

"""
Module ``qlat.field_selection_core``
====================================\n
Private Cython leaf for the non-template selection handles.  Public
``qlat.field_selection`` classes subclass these cores; no public modules are
imported here.
"""

from cpython.buffer cimport Py_buffer

from qlat_utils.everything cimport (
        Coordinate as CppCoordinate,
        DataView,
        Int,
        Long,
        MemType,
        qlat_latdata_handler,
        )
from qlat_utils.types cimport (
        Buffer,
        mem_type_to_name,
        parse_mem_type_name,
        )
from qlat_utils.coordinate cimport Coordinate as CoordinatePy
from qlat_utils.rng_state cimport RngState as RngStatePy
from qlat_utils.lat_data cimport LatData as LatDataPy

from .geometry cimport CppGeometry, Geometry as GeometryPy

cdef class PointsSelectionCore:
    """C++-backed handle core for a points selection."""

    def __cinit__(self, *args, **kwargs):
        pass

    def set_mem_type(self, object mem_type):
        """Set the metadata storage memory type; returns None.\n
        Accepts the C++ ``MemType`` names (``Cpu``/``Acc``/``Uvm``/``Both``/
        ``Comm``/``CommAcc``) and their lowercase names, case-insensitively.
        Changing the type while a host view is active raises ``BufferError``.
        """
        cdef MemType mt = parse_mem_type_name(mem_type)
        self.xx.set_mem_type(mt)
        return None

    def get_mem_type(self):
        """Return the current metadata memory type as a lowercase name."""
        return mem_type_to_name(self.xx.get_mem_type())

    def _set_cpu_core(self):
        """Internal host-boundary helper: switch the metadata storage to Cpu."""
        self.xx.set_mem_type(MemType.Cpu)
        return None

    @property
    def view_count(self):
        """Number of live host views pinned on the selection metadata slot."""
        return int(self.xx.get_view_count())

    def _init_empty(self):
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        self.xx.init()

    def _init_total_site(self, object total_site, object n_points=0,
                         object points_dist_type=None):
        cdef CoordinatePy ts
        cdef CppCoordinate ts_xx
        cdef PointsDistType pdt
        cdef bytes pdt_b
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(total_site, CoordinatePy):
            raise TypeError(
                "PointsSelectionCore: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        ts = <CoordinatePy>total_site
        if points_dist_type is None:
            pdt = read_points_dist_type(b"g")
        else:
            pdt_b = str(points_dist_type).encode()
            pdt = read_points_dist_type(pdt_b)
        ts_xx = ts.xx
        self.xx.init(ts_xx, <Long>int(n_points), pdt)

    def _init_from_geo(self, object geo):
        cdef GeometryPy geo_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(geo, GeometryPy):
            raise TypeError(
                f"PointsSelectionCore: geo must be a Geometry, got {type(geo).__name__}"
            )
        geo_c = <GeometryPy>geo
        set_psel_full(self.xx, geo_c.xx)

    def _init_from_psel(self, object psel):
        cdef PointsSelectionCore psel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "PointsSelectionCore: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        psel_c = <PointsSelectionCore>psel
        self.xx = psel_c.xx

    def _init_from_fsel(self, object fsel):
        cdef FieldSelectionCore fsel_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                "PointsSelectionCore: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        fsel_c = <FieldSelectionCore>fsel
        set_psel_from_fsel(self.xx, fsel_c.xx)

    def _set_xg_list(self, object xg_list):
        cdef Py_ssize_t i
        cdef Py_ssize_t n = len(xg_list)
        cdef CoordinatePy xg
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot change data while a view is active"
            )
        for i in range(n):
            if not isinstance(xg_list[i], CoordinatePy):
                raise TypeError(
                    "PointsSelectionCore: xg_list entries must be Coordinate, got "
                    f"{type(xg_list[i]).__name__}"
                )
            xg = <CoordinatePy>xg_list[i]
            self.xx[i] = xg.xx
        # Host writes through operator[] must be published to the device side
        # of a dual-buffer (Both) metadata slot.
        self.xx.sync_to_acc()

    def _set_rand_core(self, object total_site, object n_points, object rng):
        cdef CoordinatePy ts
        cdef RngStatePy rng_c
        cdef CppCoordinate ts_xx
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(total_site, CoordinatePy):
            raise TypeError(
                f"PointsSelectionCore: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                f"PointsSelectionCore: rng must be an RngState, got {type(rng).__name__}"
            )
        ts = <CoordinatePy>total_site
        rng_c = <RngStatePy>rng
        ts_xx = ts.xx
        self.xx = mk_random_points_selection(ts_xx, <Long>int(n_points), rng_c.xx)

    def _init_tslice_core(self, object total_site, object t_dir=3):
        cdef CoordinatePy ts
        cdef CppCoordinate ts_xx
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(total_site, CoordinatePy):
            raise TypeError(
                f"PointsSelectionCore: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        ts = <CoordinatePy>total_site
        ts_xx = ts.xx
        self.xx = mk_tslice_points_selection(ts_xx, <Int>int(t_dir))

    def _get_total_site(self):
        cdef CoordinatePy total = CoordinatePy()
        total.xx = self.xx.total_site
        return total

    def _set_total_site(self, object total_site):
        cdef CoordinatePy ts
        if not isinstance(total_site, CoordinatePy):
            raise TypeError(
                f"PointsSelectionCore: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        ts = <CoordinatePy>total_site
        self.xx.total_site = ts.xx

    def _get_points_dist_type(self):
        return show(self.xx.points_dist_type).decode()

    def _set_points_dist_type(self, object value):
        cdef bytes value_b = str(value).encode()
        self.xx.points_dist_type = read_points_dist_type(value_b)

    def _get_n_points(self):
        return int(self.xx.size())
    def _is_initialized(self):
        return True if self.xx.initialized else False

    def _copy_core(self):
        cdef PointsSelectionCore out = PointsSelectionCore()
        out.xx = self.xx
        return out

    def _adopt_core(self, object other):
        cdef PointsSelectionCore other_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot adopt a handle while a view is active"
            )
        if not isinstance(other, PointsSelectionCore):
            raise TypeError(
                f"PointsSelectionCore: other must be a PointsSelection, got "
                f"{type(other).__name__}"
            )
        other_c = <PointsSelectionCore>other
        # Share the existing PointsSelection payload/slot (same pattern as
        # FieldSelectionCore._adopt_core): the adopted wrapper must share the
        # C++ slot so host-view pins and explicit memory types stay visible
        # on every Python wrapper (e.g. SelectedPoints.psel and the
        # PointsSelection it was built from).
        share_points_selection(self.xx, other_c.xx)

    def _equals_core(self, object other):
        cdef PointsSelectionCore other_c
        if not isinstance(other, PointsSelectionCore):
            return False
        other_c = <PointsSelectionCore>other
        return True if self.xx == other_c.xx else False

    def _to_lat_data_core(self, object ld):
        cdef LatDataPy ld_c
        if not isinstance(ld, LatDataPy):
            raise TypeError(
                f"PointsSelectionCore: ld must be a LatData, got {type(ld).__name__}"
            )
        ld_c = <LatDataPy>ld
        lat_data_from_points_selection(ld_c.xx, self.xx)

    def _from_lat_data_core(self, object ld):
        cdef LatDataPy ld_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(ld, LatDataPy):
            raise TypeError(
                f"PointsSelectionCore: ld must be a LatData, got {type(ld).__name__}"
            )
        ld_c = <LatDataPy>ld
        points_selection_from_lat_data(self.xx, ld_c.xx)

    def _bcast_core(self, int root=0):
        cdef Int ret = bcast(self.xx, <Int>root)
        return int(ret)

    def _save_core(self, object path, bint is_sync_node=True):
        cdef bytes path_b = str(path).encode()
        if is_sync_node:
            save_points_selection_info(self.xx, path_b)
        else:
            save_points_selection(self.xx, path_b)

    def _load_core(self, object path, bint is_sync_node=True):
        cdef bytes path_b = str(path).encode()
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "PointsSelectionCore: cannot re-initialize while a view is active"
            )
        if is_sync_node:
            self.xx = load_points_selection_info(path_b)
        else:
            self.xx = load_points_selection(path_b)

    def _intersect_fsel_core(self, object fsel):
        cdef FieldSelectionCore fsel_c
        cdef PointsSelectionCore out = PointsSelectionCore()
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                "PointsSelectionCore: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        fsel_c = <FieldSelectionCore>fsel
        out.xx = intersect(fsel_c.xx, self.xx)
        return out

    def _is_containing_psel_core(self, object psel_small):
        cdef PointsSelectionCore small_c
        if not isinstance(psel_small, PointsSelectionCore):
            raise TypeError(
                f"PointsSelectionCore: expected PointsSelection, got "
                f"{type(psel_small).__name__}"
            )
        small_c = <PointsSelectionCore>psel_small
        return True if is_containing(self.xx, small_c.xx) else False

    def _is_containing_fsel_core(self, object fsel_small):
        cdef FieldSelectionCore small_c
        if not isinstance(fsel_small, FieldSelectionCore):
            raise TypeError(
                f"PointsSelectionCore: expected FieldSelection, got "
                f"{type(fsel_small).__name__}"
            )
        small_c = <FieldSelectionCore>fsel_small
        return True if is_containing(self.xx, small_c.xx) else False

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

cdef class FieldSelectionCore:
    """C++-backed handle core for a field selection."""

    def __cinit__(self, *args, **kwargs):
        pass

    def set_mem_type(self, object mem_type):
        """Set the metadata storage memory type; returns None.\n
        Accepts the C++ ``MemType`` names (``Cpu``/``Acc``/``Uvm``/``Both``/
        ``Comm``/``CommAcc``) and their lowercase names, case-insensitively.
        Changing the type while a host view is active raises ``BufferError``;
        for a field selection the check is preflighted across all four
        metadata containers so a refused change never leaves a mixed state.
        """
        cdef MemType mt = parse_mem_type_name(mem_type)
        self.xx.set_mem_type(mt)
        return None

    def get_mem_type(self):
        """Return the current metadata memory type as a lowercase name."""
        return mem_type_to_name(self.xx.get_mem_type())

    def _set_cpu_core(self):
        """Internal host-boundary helper: switch the metadata storage to Cpu."""
        self.xx.set_mem_type(MemType.Cpu)
        return None

    @property
    def view_count(self):
        """Total number of live host views pinned on the selection metadata."""
        return int(self.xx.get_view_count())

    def _init_empty(self):
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldSelectionCore: cannot re-initialize while a view is active"
            )
        self.xx.init()

    def _init_from_geo(self, object geo, object rank=-1):
        cdef GeometryPy geo_c
        cdef PointsSelection psel
        cdef CppCoordinate total
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(geo, GeometryPy):
            raise TypeError(
                f"FieldSelectionCore: geo must be a Geometry, got {type(geo).__name__}"
            )
        geo_c = <GeometryPy>geo
        psel.init()
        if int(rank) < 0:
            total = geo_c.xx.total_site()
            psel.init(total, <Long>0, read_points_dist_type(b"g"))
            set_fsel_from_psel(self.xx, psel, geo_c.xx, <Long>0)
        else:
            set_psel_full(psel, geo_c.xx)
            set_fsel_from_psel(self.xx, psel, geo_c.xx, <Long>int(rank))

    def _init_from_psel(self, object psel, object geo, object rank_psel):
        cdef PointsSelectionCore psel_c
        cdef GeometryPy geo_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldSelectionCore: cannot re-initialize while a view is active"
            )
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "FieldSelectionCore: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        if not isinstance(geo, GeometryPy):
            raise TypeError(
                f"FieldSelectionCore: geo must be a Geometry, got {type(geo).__name__}"
            )
        psel_c = <PointsSelectionCore>psel
        geo_c = <GeometryPy>geo
        set_fsel_from_psel(
            self.xx, psel_c.xx, geo_c.xx, <Long>int(rank_psel)
        )

    def _set_rand_core(self, object total_site, long n_per_tslice,
                       object rng):
        cdef CoordinatePy total_c
        cdef RngStatePy rng_c
        if self.xx.get_view_count() > 0:
            raise ValueError(
                "FieldSelection: cannot re-initialize while viewed"
            )
        if not isinstance(total_site, CoordinatePy):
            raise TypeError(
                "FieldSelection.set_rand: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        if not isinstance(rng, RngStatePy):
            raise TypeError(
                "FieldSelection.set_rand: rng must be an RngState, got "
                f"{type(rng).__name__}"
            )
        total_c = <CoordinatePy>total_site
        rng_c = <RngStatePy>rng
        mk_field_selection(
            self.xx.f_rank, total_c.xx, n_per_tslice, rng_c.xx
        )

    def _set_uniform(self, object geo, object val=0):
        self._init_from_geo(geo, val)

    def _copy_core(self):
        cdef FieldSelectionCore out = FieldSelectionCore()
        if self.xx.f_rank.initialized:
            out.xx = self.xx
        else:
            share_field_selection(out.xx, self.xx)
        return out

    def _adopt_core(self, object other):
        cdef FieldSelectionCore other_c
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldSelectionCore: cannot adopt a handle while a view is active"
            )
        if not isinstance(other, FieldSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: other must be a FieldSelection, got "
                f"{type(other).__name__}"
            )
        other_c = <FieldSelectionCore>other
        share_field_selection(self.xx, other_c.xx)

    def _update_core(self):
        update_field_selection(self.xx)

    def _get_geo_core(self):
        cdef GeometryPy geo = GeometryPy()
        if self.xx.f_rank.initialized:
            geo.xx = self.xx.get_geo()
        return geo

    def _get_n_elems(self):
        return int(self.xx.n_elems)

    def _is_initialized(self):
        return True if self.xx.f_rank.initialized else False

    def _to_psel_core(self):
        cdef PointsSelectionCore out = PointsSelectionCore()
        out.xx = psel_from_fsel(self.xx)
        return out

    def _to_psel_local_core(self):
        cdef PointsSelectionCore out = PointsSelectionCore()
        out.xx = psel_from_fsel_local(self.xx)
        return out

    def _is_matching_fsel_core(self, object other):
        cdef FieldSelectionCore other_c
        if not isinstance(other, FieldSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: expected FieldSelection, got {type(other).__name__}"
            )
        other_c = <FieldSelectionCore>other
        return True if is_matching_fsel(self.xx, other_c.xx) else False

    def _is_containing_fsel_core(self, object fsel_small):
        cdef FieldSelectionCore small_c
        if not isinstance(fsel_small, FieldSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: expected FieldSelection, got "
                f"{type(fsel_small).__name__}"
            )
        small_c = <FieldSelectionCore>fsel_small
        return True if is_containing(self.xx, small_c.xx) else False

    def _is_containing_psel_core(self, object psel_small):
        cdef PointsSelectionCore small_c
        if not isinstance(psel_small, PointsSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: expected PointsSelection, got "
                f"{type(psel_small).__name__}"
            )
        small_c = <PointsSelectionCore>psel_small
        return True if is_containing(self.xx, small_c.xx) else False

    def _intersect_with_core(self, object other):
        cdef FieldSelectionCore other_c
        if not isinstance(other, FieldSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: expected FieldSelection, got {type(other).__name__}"
            )
        other_c = <FieldSelectionCore>other
        intersect_with(self.xx, other_c.xx)

    def _intersect_core(self, object other):
        cdef FieldSelectionCore other_c
        cdef FieldSelectionCore out = FieldSelectionCore()
        if not isinstance(other, FieldSelectionCore):
            raise TypeError(
                f"FieldSelectionCore: expected FieldSelection, got {type(other).__name__}"
            )
        other_c = <FieldSelectionCore>other
        out.xx = self.xx
        intersect_with(out.xx, other_c.xx)
        return out

    def _save_core(self, object path):
        cdef bytes path_b = str(path).encode()
        return int(write_field_selection(self.xx, path_b))

    def _load_core(self, object path):
        cdef bytes path_b = str(path).encode()
        if self.xx.get_view_count() > 0:
            raise BufferError(
                "FieldSelectionCore: cannot re-initialize while a view is active"
            )
        return int(read_field_selection(self.xx, path_b))

    def _coordinate_from_idx_core(self, object idx):
        cdef Long i = <Long>int(idx)
        cdef GeometryPy geo = self._get_geo_core()
        cdef CppCoordinate xl
        cdef CppCoordinate xg
        cdef CoordinatePy out = CoordinatePy()
        if i < 0 or i >= self.xx.indices.size():
            raise IndexError("FieldSelection index out of range")
        xl = geo.xx.coordinate_from_index(self.xx.indices[i])
        xg = geo.xx.coordinate_g_from_l(xl)
        out.xx = xg
        return out

    def _idx_from_coordinate_core(self, object xg):
        cdef CoordinatePy xg_c
        cdef GeometryPy geo = self._get_geo_core()
        cdef CppCoordinate xl
        cdef Long local_idx
        cdef Py_ssize_t i
        if not isinstance(xg, CoordinatePy):
            raise TypeError(
                f"FieldSelectionCore: xg must be a Coordinate, got {type(xg).__name__}"
            )
        xg_c = <CoordinatePy>xg
        xl = geo.xx.coordinate_l_from_g(xg_c.xx)
        local_idx = geo.xx.index_from_coordinate(xl)
        for i in range(self.xx.indices.size()):
            if self.xx.indices[i] == local_idx:
                return int(i)
        return -1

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
