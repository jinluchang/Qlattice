"""
Module ``qlat.field_selection``
===============================\n
Public pure-Python ``PointsSelection`` and ``FieldSelection`` classes over
the private non-template Cython selection handles.\n
Memory-type boundary rule: see ``qlat.field``.  Python host access to the
selection metadata goes through the buffer protocol (``np.asarray(self)`` and
``self[...]``), where the Cython core moves ``Acc``/``Comm``/``CommAcc`` to
``Cpu`` and pins the C++ view count.  A dual-buffer ``Both`` metadata slot
(the normal selection-metadata type on CUDA) is synced host<->device around
the view instead of being converted to ``Cpu``; that metadata exception is
intentional.  Payloads of ``SelectedField``/``SelectedPoints`` follow the
same host-access rule as ``Field`` data.  Direct C++-backed Cython calls are
not pure-Python operations and follow C++ memory-type policy.
"""

import numpy as np
from qlat_utils import (
    Coordinate,
    DataType,
    LatData,
    get_id_node,
    get_num_node,
)

from .field_selection_core import FieldSelectionCore, PointsSelectionCore
from .geometry import Geometry
from .selected_shuffle_core import SelectedShufflePlan  # noqa: F401

_DEFAULT_RANK_PSEL = 1024 * 1024 * 1024 * 1024 * 1024

def _wrap_psel_core(core, cls):
    out = cls.__new__(cls)
    out._adopt_core(core)
    return out

def _wrap_fsel_core(core, cls):
    out = cls.__new__(cls)
    out._adopt_core(core)
    return out

class PointsSelection(PointsSelectionCore):
    """Selection of lattice points (global coordinates ``xg``)."""

    def __init__(self, *args):
        if len(args) == 0:
            self._init_empty()
        elif isinstance(args[0], Coordinate):
            self.init_from_total_site(*args)
        elif isinstance(args[0], Geometry):
            self.init_from_geo(*args)
        elif isinstance(args[0], FieldSelectionCore):
            self.init_from_fsel(*args)
        elif isinstance(args[0], PointsSelectionCore):
            self.init_from_psel(*args)
        else:
            raise TypeError(f"PointsSelection: unsupported arguments {args!r}")

    def init_from_total_site(self, total_site, xg_arr=None, points_dist_type=None):
        """Initialize from total_site and optional point count/coordinates."""
        if not isinstance(total_site, Coordinate):
            raise TypeError(
                "PointsSelection: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        if points_dist_type is None:
            pdt = "g"
        elif isinstance(points_dist_type, str):
            pdt = points_dist_type
        else:
            raise TypeError("PointsSelection: points_dist_type must be a str or None")
        if xg_arr is None:
            self._init_total_site(total_site, 0, pdt)
            return
        if isinstance(xg_arr, (int, np.integer)):
            if int(xg_arr) < 0:
                raise ValueError("PointsSelection: n_points must be non-negative")
            self._init_total_site(total_site, int(xg_arr), pdt)
            return
        if isinstance(xg_arr, Coordinate):
            self._init_total_site(total_site, 1, pdt)
            self._set_xg_list([xg_arr])
            return
        if isinstance(xg_arr, np.ndarray):
            arr = np.asarray(xg_arr)
            if arr.ndim != 2 or arr.shape[1] != 4:
                raise ValueError(
                    f"PointsSelection: xg_arr shape must be (n, 4), got {arr.shape}"
                )
            self._init_total_site(total_site, int(arr.shape[0]), pdt)
            if arr.shape[0] > 0:
                view = np.asarray(self)
                view[...] = arr.astype(view.dtype)
                del view
            return
        if isinstance(xg_arr, list):
            conv = [
                item if isinstance(item, Coordinate) else Coordinate(item)
                for item in xg_arr
            ]
            self._init_total_site(total_site, len(conv), pdt)
            if conv:
                self._set_xg_list(conv)
            return
        raise TypeError(
            "PointsSelection: xg_arr must be int, Coordinate, ndarray, list or None"
        )

    def init_from_geo(self, geo):
        """Initialize as the full selection of all local points of geo."""
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"PointsSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        self._init_from_geo(geo)

    def init_from_psel(self, psel, ssp=None, is_reverse=False):
        if ssp is not None:
            if not isinstance(psel, PointsSelectionCore):
                raise TypeError(
                    "PointsSelection: psel must be a PointsSelection, got "
                    f"{type(psel).__name__}"
                )
            out = ssp.shuffle_psel(psel, bool(is_reverse))
            self._adopt_core(out)
            return
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "PointsSelection: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        self._init_from_psel(psel)

    def init_from_fsel(self, fsel, ssp=None):
        if ssp is not None:
            raise NotImplementedError(
                "PointsSelection.init_from_fsel: SelectedShufflePlan is not ported yet"
            )
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                "PointsSelection: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        self._init_from_fsel(fsel)

    def copy(self):
        return _wrap_psel_core(self._copy_core(), type(self))

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    @property
    def points_dist_type(self):
        return self._get_points_dist_type()

    @points_dist_type.setter
    def points_dist_type(self, value):
        if not isinstance(value, str):
            raise TypeError("PointsSelection: points_dist_type must be a str")
        self._set_points_dist_type(value)

    @property
    def total_site(self):
        return self._get_total_site()

    @total_site.setter
    def total_site(self, value):
        if not isinstance(value, Coordinate):
            raise TypeError("PointsSelection: total_site must be a Coordinate")
        self._set_total_site(value)

    @property
    def geo(self):
        return Geometry(self.total_site)

    @property
    def n_points(self):
        return self._get_n_points()

    @property
    def points(self):
        return np.asarray(self, dtype=np.int32)

    def size(self):
        return self._get_n_points()

    @property
    def xg_arr(self):
        return np.asarray(self, dtype=np.int32)

    @xg_arr.setter
    def xg_arr(self, value):
        if self.view_count > 0:
            raise ValueError("PointsSelection: cannot re-initialize while viewed")
        self.init_from_total_site(self.total_site, value, self.points_dist_type)

    def set_rand(self, total_site, n_points, rs):
        if self.view_count > 0:
            raise ValueError("PointsSelection: cannot re-initialize while viewed")
        self._set_rand_core(total_site, n_points, rs)

    def to_lat_data(self):
        ld = LatData(dtype=DataType.Int)
        self._to_lat_data_core(ld)
        return ld

    def from_lat_data(self, ld):
        if not isinstance(ld, LatData):
            raise TypeError(
                f"PointsSelection.from_lat_data: ld must be LatData, got "
                f"{type(ld).__name__}"
            )
        if self.view_count > 0:
            raise ValueError("PointsSelection: cannot re-initialize while viewed")
        if ld.dtype != DataType.Int:
            raise ValueError(
                f"PointsSelection.from_lat_data: expected dtype Int; got {ld.dtype}"
            )
        if ld.dim_names() != ["idx", "mu"]:
            raise ValueError(
                "PointsSelection.from_lat_data: expected logical dims idx/mu; "
                f"got {ld.dim_names()}"
            )
        sizes = ld.dim_sizes()
        if sizes[0] < 1:
            raise ValueError("PointsSelection.from_lat_data: idx dim size must be >= 1")
        if sizes[1] != 4:
            raise ValueError(
                f"PointsSelection.from_lat_data: mu dim size must be 4; got {sizes[1]}"
            )
        idx_indices = ld.dim_indices(0)
        if len(idx_indices) < 1 or idx_indices[0] != "total_site":
            raise ValueError(
                "PointsSelection.from_lat_data: first idx label must be 'total_site'"
            )
        self._from_lat_data_core(ld)

    def bcast_via_ld(self, root=0):
        if get_num_node() != 1:
            if get_id_node() == root:
                ld = self.to_lat_data()
            else:
                ld = LatData(dtype=DataType.Int)
            ld.bcast(root)
            if get_id_node() != root:
                self.from_lat_data(ld)
        return self

    def bcast(self, root=0):
        self._bcast_core(int(root))
        return self

    def save_str(self):
        if get_id_node() == 0:
            return self.to_lat_data().save_str()
        return b""

    def load_str(self, content):
        ld = LatData(dtype=DataType.Int)
        if get_id_node() == 0:
            ld.load_str(content)
        ld.bcast()
        self.from_lat_data(ld)

    def save(self, path, is_sync_node=True):
        self._save_core(path, bool(is_sync_node))

    def to_bytes(self):
        return self.to_lat_data().save_str()

    def from_bytes(self, content):
        if not isinstance(content, bytes):
            raise TypeError(
                f"PointsSelection.from_bytes: content must be bytes, got "
                f"{type(content).__name__}"
            )
        ld = LatData(dtype=DataType.Int)
        ld.load_str(content)
        self.from_lat_data(ld)
        return self

    def load(self, path, geo=None, *, is_sync_node=True):
        if self.view_count > 0:
            raise ValueError("PointsSelection: cannot re-initialize while viewed")
        path_str = str(path)
        self._load_core(path_str, bool(is_sync_node))
        if path_str.endswith(".lati"):
            if geo is not None:
                if not isinstance(geo, Geometry):
                    raise TypeError("PointsSelection: geo must be a Geometry")
                if self.total_site != geo.total_site:
                    raise ValueError(
                        "PointsSelection.load: file total_site does not match geo"
                    )
        else:
            if geo is None:
                raise ValueError(
                    "PointsSelection.load: geo is required for this format"
                )
            if not isinstance(geo, Geometry):
                raise TypeError("PointsSelection: geo must be a Geometry")
            if self.total_site != Coordinate():
                raise ValueError(
                    "PointsSelection.load: expected unset total_site in file"
                )
            self.total_site = geo.total_site

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def __iter__(self):
        for idx in range(self.n_points):
            yield self.coordinate_from_idx(idx)

    def __len__(self):
        return self.n_points

    def __eq__(self, other):
        if not isinstance(other, PointsSelectionCore):
            return NotImplemented
        return self._equals_core(other)

    def coordinate_from_idx(self, idx):
        arr = self.xg_arr
        return Coordinate([int(x) for x in arr[int(idx)]])

    def intersect(self, fsel):
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError("PointsSelection.intersect: expected FieldSelection")
        return _wrap_psel_core(self._intersect_fsel_core(fsel), type(self))

    def is_containing_psel(self, psel_small):
        return self._is_containing_psel_core(psel_small)

    def is_containing_fsel(self, fsel_small):
        return self._is_containing_fsel_core(fsel_small)

    def is_containing(self, sel_small):
        if isinstance(sel_small, PointsSelectionCore):
            return self.is_containing_psel(sel_small)
        if isinstance(sel_small, FieldSelectionCore):
            return self.is_containing_fsel(sel_small)
        raise TypeError("PointsSelection: expected PointsSelection or FieldSelection")

    def __repr__(self):
        return (
            f"PointsSelection({self.points_dist_type}, {self.total_site}, "
            f"{self.xg_arr.tolist()})"
        )

    def hash_sha256(self):
        """Return an MPI-consistent SHA256 hash of the selection."""
        from qlat_utils import hash_sha256
        #
        from .mpi_utils import get_comm
        #
        v = hash_sha256(
            (
                "PointsSelection:",
                self.xg_arr,
                self.total_site,
                self.points_dist_type,
            )
        )
        v_list = get_comm().allgather(v)
        if self.points_dist_type == "g":
            for v1 in v_list:
                if v != v1:
                    return hash_sha256(v_list)
            return v
        return hash_sha256(v_list)

    def __reduce__(self):
        return (
            _unpickle_points_selection,
            (
                np.array(self.xg_arr, copy=True),
                self.total_site,
                self.points_dist_type,
            ),
        )

    def __getstate__(self):
        return [self.xg_arr, self.total_site, self.points_dist_type]

    def __setstate__(self, state):
        if self.view_count > 0:
            raise ValueError("PointsSelection: cannot load while viewed")
        xg_arr, total_site, points_dist_type = state
        self.__init__(total_site, xg_arr, points_dist_type)

class FieldSelection(FieldSelectionCore):
    """Selection of local field sites as a rank array."""

    def __init__(self, *args):
        if len(args) == 0:
            self._init_empty()
        elif isinstance(args[0], Geometry):
            self.init_from_geo(*args)
        elif isinstance(args[0], PointsSelectionCore):
            self.init_from_psel(*args)
        else:
            raise TypeError(f"FieldSelection: unsupported arguments {args!r}")

    def init_from_geo(self, geo, rank=-1):
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"FieldSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        self._init_from_geo(geo, int(rank))

    def init_from_psel(self, psel, geo=None, rank_psel=_DEFAULT_RANK_PSEL):
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                f"FieldSelection: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        if geo is None:
            geo = Geometry(psel.total_site)
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"FieldSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        self._init_from_psel(psel, geo, int(rank_psel))

    def copy(self):
        return _wrap_fsel_core(self._copy_core(), type(self))

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def update(self):
        self._update_core()

    @property
    def initialized(self):
        return self._is_initialized()

    def size(self):
        return self.n_elems

    @property
    def indices(self):
        arr = np.asarray(self)
        if arr.size == 0:
            return np.zeros((0,), dtype=np.int64)
        flat = arr.reshape(-1)
        return np.nonzero(flat >= 0)[0].astype(np.int64)

    @property
    def ranks(self):
        arr = np.asarray(self)
        if arr.size == 0:
            return np.zeros((0,), dtype=np.int64)
        flat = arr.reshape(-1)
        return flat[flat >= 0].astype(np.int64)

    def add_psel(self, psel, rank_psel=_DEFAULT_RANK_PSEL):
        if not self.initialized:
            raise ValueError("FieldSelection.add_psel: selection is uninitialized")
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                f"FieldSelection.add_psel: expected PointsSelection, got "
                f"{type(psel).__name__}"
            )
        geo = self.geo
        arr = np.asarray(self)
        ranks = arr if arr.ndim == 1 else arr[:, 0]
        rank_value = int(rank_psel)
        for xg in psel:
            xl = geo.coordinate_l_from_g(xg)
            if not geo.is_local(xl):
                continue
            li = geo.index_from_coordinate(xl)
            if ranks[li] < 0 or ranks[li] > rank_value:
                ranks[li] = rank_value
        # Release the metadata host view before update(): the view pins the
        # f_rank C++ slot, and update_field_selection() reads/syncs the
        # metadata (a dual Both slot must be written back through
        # release_buffer first, and a view would block any relocation).
        del ranks, arr
        self.update()
        return self

    def add_fsel(self, fsel):
        if not self.initialized:
            raise ValueError("FieldSelection.add_fsel: selection is uninitialized")
        if not isinstance(fsel, FieldSelectionCore):
            raise TypeError(
                f"FieldSelection.add_fsel: expected FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        arr = np.asarray(self)
        ranks = arr if arr.ndim == 1 else arr[:, 0]
        for full_index, rank in zip(fsel.indices, fsel.ranks):
            i = int(full_index)
            r = int(rank)
            if ranks[i] < 0 or ranks[i] > r:
                ranks[i] = r
        # Release the metadata host view before update() (see add_psel).
        del ranks, arr
        self.update()
        return self

    def set_empty(self, geo):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot re-initialize while viewed")
        self._set_uniform(geo, -1)

    def set_uniform(self, geo, val=0):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot re-initialize while viewed")
        self._set_uniform(geo, val)

    def set_rand(self, total_site, n_per_tslice, rs):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot re-initialize while viewed")
        self._set_rand_core(total_site, int(n_per_tslice), rs)
        self.update()

    def set_rand_psel(self, total_site, n_per_tslice, rs, psel=None):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot re-initialize while viewed")
        self.set_rand(total_site, n_per_tslice, rs)
        if psel is not None:
            self.add_psel(psel)
        self.update()

    def intersect_with(self, fsel):
        self._intersect_with_core(fsel)

    def intersect(self, fsel):
        return _wrap_fsel_core(self._intersect_core(fsel), type(self))

    def is_containing_psel(self, psel_small):
        return self._is_containing_psel_core(psel_small)

    def is_containing_fsel(self, fsel_small):
        return self._is_containing_fsel_core(fsel_small)

    def is_containing(self, sel_small):
        if isinstance(sel_small, PointsSelectionCore):
            return self.is_containing_psel(sel_small)
        if isinstance(sel_small, FieldSelectionCore):
            return self.is_containing_fsel(sel_small)
        raise TypeError("FieldSelection: expected PointsSelection or FieldSelection")

    def to_psel(self):
        return _wrap_psel_core(self._to_psel_core(), PointsSelection)

    def to_psel_local(self):
        return PointsSelection(self)

    def save(self, path):
        return self._save_core(path)

    def load(self, path):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot load while viewed")
        return self._load_core(path)

    @property
    def geo(self):
        return self._get_geo_core()

    @property
    def total_site(self):
        return self.geo.total_site

    @property
    def n_elems(self):
        return self._get_n_elems()

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def __iter__(self):
        for idx in range(self.n_elems):
            yield self.coordinate_from_idx(idx)

    def __len__(self):
        return self.n_elems

    def idx_from_coordinate(self, xg):
        if not isinstance(xg, Coordinate):
            raise TypeError("FieldSelection: xg must be a Coordinate")
        return self._idx_from_coordinate_core(xg)

    def coordinate_from_idx(self, idx):
        return self._coordinate_from_idx_core(idx)

    def __reduce__(self):
        return (
            _unpickle_field_selection,
            (np.array(self[:], copy=True), self.geo),
        )

    def __getstate__(self):
        return [self[:].copy(), self.geo]

    def __setstate__(self, state):
        if self.view_count > 0:
            raise ValueError("FieldSelection: cannot load while viewed")
        fsel_arr, geo = state
        self.__init__()
        self.set_empty(geo)
        self[:] = fsel_arr
        self.update()

def _unpickle_points_selection(xg_arr, total_site, points_dist_type):
    return PointsSelection(total_site, xg_arr, points_dist_type)

def _unpickle_field_selection(fsel_arr, geo):
    fsel = FieldSelection()
    fsel.set_empty(geo)
    fsel[:] = fsel_arr
    fsel.update()
    return fsel

def is_matching_fsel(fsel1, fsel2):
    if not isinstance(fsel1, FieldSelectionCore):
        raise TypeError("is_matching_fsel: fsel1 must be a FieldSelection")
    if not isinstance(fsel2, FieldSelectionCore):
        raise TypeError("is_matching_fsel: fsel2 must be a FieldSelection")
    return fsel1._is_matching_fsel_core(fsel2)

def get_psel_single(total_site, xg=None):
    if xg is None:
        xg = Coordinate()
    elif not isinstance(xg, Coordinate):
        raise TypeError("get_psel_single: xg must be a Coordinate or None")
    return PointsSelection(total_site, [xg])

def get_psel_tslice(total_site, *, t_dir=3):
    psel = PointsSelection()
    psel._init_tslice_core(total_site, int(t_dir))
    return psel

def load_points_selection(path):
    """Load a PointsSelection from a ``.lati`` file."""
    psel = PointsSelection()
    psel.load(path)
    return psel

def save_points_selection(psel, path):
    """Save a PointsSelection to a ``.lati`` file."""
    if not isinstance(psel, PointsSelectionCore):
        raise TypeError("save_points_selection: expected a PointsSelection")
    return psel.save(path)

def lat_data_from_points_selection(ld_or_psel=None, psel=None):
    """Return the Int LatData of a PointsSelection.\n
    Accepts ``lat_data_from_points_selection(psel)`` or an existing LatData
    first argument plus ``psel`` (matching the C++ style call).
    """
    if psel is None:
        psel = ld_or_psel
        if not isinstance(psel, PointsSelectionCore):
            raise TypeError(
                "lat_data_from_points_selection: expected a PointsSelection"
            )
        return psel.to_lat_data()
    if not isinstance(psel, PointsSelectionCore):
        raise TypeError("lat_data_from_points_selection: expected a PointsSelection")
    if isinstance(ld_or_psel, LatData):
        tmp = psel.to_lat_data()
        ld_or_psel.load_str(tmp.save_str())
        return ld_or_psel
    return psel.to_lat_data()

def points_selection_from_lat_data(ld, geo=None):
    """Construct a PointsSelection from an Int LatData object."""
    if not isinstance(ld, LatData):
        raise TypeError("points_selection_from_lat_data: expected LatData")
    psel = PointsSelection()
    psel.from_lat_data(ld)
    return psel
