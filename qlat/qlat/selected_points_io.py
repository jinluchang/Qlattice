"""
Module ``qlat.selected_points_io``
===================================\n
Utilities for loading and saving ``SelectedPoints`` objects across MPI ranks.\n
Documentation: ``docs/qlat/qlat_selected_points_io.md``
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils import DataType

class q:
    from qlat_utils import (
        DataType,
        get_fname,
        get_id_node,
        get_num_node,
        timer,
    )

    from .field import SelectedPoints
    from .field_selection import (
        PointsSelection,
        SelectedShufflePlan,
    )

@q.timer
def load_selected_points_list(cls, psel_list, path_list, *, dtype=None):
    """
    Load SelectedPoints from disk and shuffle to Local distribution.\n
    Distributed read: each file is assigned to one MPI rank (round-robin).
    That rank loads both the psel and sp from disk. Non-loading ranks
    contribute no data. The ``"l_from_g"`` shuffle plan then redistributes
    the data so every node holds only its locally-owned points.\n
    - ``cls``: the public ``q.SelectedPoints`` class (with ``dtype`` set to
      the element DataType, e.g. ``q.DataType.RealD``) or an internal typed class.
    - ``psel_list``: list of PointsSelection (Global) or file paths (str),
      or a single PointsSelection / file path string.
      If a string, the psel is loaded from the path on the owning node only.
      If a PointsSelection, it is used directly (must be Global type).
      If a single value (not a list), it is applied to all entries in path_list.
    - ``path_list``: list of sp file paths, each saved by ``sp.save(path)``.\n
    Returns a list of locally-distributed SelectedPoints objects.
    """
    from .field import SelectedPoints as _GenericSelectedPoints
    #
    is_generic = cls is _GenericSelectedPoints
    if is_generic and dtype is None:
        raise ValueError(
            "load_selected_points_list: dtype is required when cls is q.SelectedPoints"
        )
    if dtype is not None and not isinstance(dtype, DataType):
        raise TypeError("load_selected_points_list: dtype must be a DataType")
    #
    def make_sp(psel=None):
        if is_generic:
            if psel is None:
                return cls(dtype)
            return cls(dtype, psel)
        if psel is None:
            return cls()
        return cls(psel)
    #
    id_node = q.get_id_node()
    num_node = q.get_num_node()
    n_paths = len(path_list)
    root_list = [i * num_node // n_paths for i in range(n_paths)]
    if isinstance(psel_list, (str, q.PointsSelection)):
        # Single psel for all paths: resolve once, shuffle one-by-one.
        if isinstance(psel_list, str):
            psel = q.PointsSelection()
            psel.load(psel_list, is_sync_node=False)
        else:
            psel = psel_list
        sp_list = []
        for i, path in enumerate(path_list):
            root = root_list[i]
            sp = make_sp(psel)
            if root == id_node:
                sp.load(path, is_sync_node=False)
            sp_list.append(sp)
        sp_dst_list = []
        psel_l = None
        for i, path in enumerate(path_list):
            root = root_list[i]
            sp = sp_list[i]
            ssp = q.SelectedShufflePlan("l_from_g", psel, root)
            sp_dst = ssp.shuffle_sp(cls, sp)
            if psel_l is None:
                psel_l = sp_dst.psel
            else:
                assert psel_l == sp_dst.psel
            sp_dst_list.append(sp_dst)
        return sp_dst_list
    # List of psels: use batch shuffle.
    assert len(psel_list) == n_paths
    psel_empty = q.PointsSelection()
    # Load psel and sp from file only on the owning node
    psel_list_resolved = []
    sp_list = []
    for i, path in enumerate(path_list):
        if root_list[i] == id_node:
            if isinstance(psel_list[i], str):
                psel = q.PointsSelection()
                psel.load(psel_list[i], is_sync_node=False)
            else:
                psel = psel_list[i]
            sp = make_sp(psel)
            sp.load(path, is_sync_node=False)
        else:
            psel = psel_empty
            sp = make_sp()
        sp_list.append(sp)
        psel_list_resolved.append(psel)
    ssp = q.SelectedShufflePlan("l_from_g", psel_list_resolved, root_list)
    sp_dst_list = ssp.shuffle_sp_list(cls, sp_list)
    return sp_dst_list

@q.timer
def convert_selected_points_dist_type(
    sp, points_dist_type, *, sp_points_dist_type=None, root=None
):
    fname = q.get_fname()
    cls = type(sp)
    if sp_points_dist_type is not None:
        assert sp.points_dist_type == sp_points_dist_type
    if sp.points_dist_type == "l":
        if points_dist_type == "g":
            psel = sp.psel
            if root is None:
                root = 0
                is_bcast = True
            else:
                is_bcast = False
            geo = psel.geo
            ssp = q.SelectedShufflePlan("g_from_l", psel, root, geo)
            sp = ssp.shuffle_sp(cls, sp)
            if is_bcast:
                sp.bcast(root=root)
            return sp
        else:
            raise Exception(f"{fname}: {sp.points_dist_type=} {points_dist_type=}")
    elif sp.points_dist_type == "g":
        if points_dist_type == "l":
            psel = sp.psel
            if root is None:
                root = 0
            ssp = q.SelectedShufflePlan("l_from_g", psel, root)
            sp = ssp.shuffle_sp(cls, sp)
            return sp
        else:
            raise Exception(f"{fname}: {sp.points_dist_type=} {points_dist_type=}")
    else:
        raise Exception(f"{fname}: {sp.points_dist_type=}")
