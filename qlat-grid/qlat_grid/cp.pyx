# cython: binding=True, embedsignature=True

from qlat_utils.all cimport *
from qlat.field_core cimport FieldCore
from . cimport everything as cc

import sys

class q:
    from qlat import (
        get_comm,
        Coordinate,
        default_size_node_list,
        get_id_node,
        set_comm,
        clean_cache,
    )

def begin_with_grid(size_node_list = None):
    assert q.get_comm() is None
    if size_node_list is None:
        size_node_list = []
    else:
        assert isinstance(size_node_list, list)
        size_node_list = list(map(q.Coordinate, size_node_list))
    size_node_list = size_node_list + q.default_size_node_list
    cdef cc.Long vec_size = len(size_node_list)
    cdef cc.std_vector[cc.Coordinate] size_node_vec = cc.std_vector[cc.Coordinate](vec_size)
    cdef cc.Long i
    cdef Coordinate size_node
    for i in range(vec_size):
        size_node = Coordinate(size_node_list[i])
        size_node_vec[i] = size_node.xx
    cdef cc.std_vector[cc.std_string] sargs_v = [as_bytes(x) for x in sys.argv]
    cc.begin_with_grid(sargs_v, size_node_vec)
    #
    # Set the qlat communicator the same way as ``qlat_gpt.begin_with_gpt``, so
    # that ``q.get_comm().rank == q.get_id_node()``.  The C++ ``grid_begin``
    # derives ``id_node`` from the Grid processor coordinates, which does not
    # necessarily coincide with the ``MPI_COMM_WORLD`` rank.
    from mpi4py import MPI
    #
    id_node = q.get_id_node()
    q.set_comm(MPI.COMM_WORLD.Split(color=0, key=id_node))

def end_with_grid(is_preserving_cache = False):
    if q.get_comm() is not None:
        q.get_comm().Free()
        q.set_comm(None)
    if not is_preserving_cache:
        q.clean_cache()
    cc.end_with_grid(is_preserving_cache)

def save_grid_prop_float(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.save_grid_prop_float(field.xx, as_bytes(path))
    else:
        raise TypeError(f"save_grid_prop_float: expected Prop, got {type(prop).__name__}")

def save_grid_prop_double(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.save_grid_prop_double(field.xx, as_bytes(path))
    else:
        raise TypeError(f"save_grid_prop_double: expected Prop, got {type(prop).__name__}")

def load_grid_prop_float(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.load_grid_prop_float(field.xx, as_bytes(path))
    else:
        raise TypeError(f"load_grid_prop_float: expected Prop, got {type(prop).__name__}")

def load_grid_prop_double(prop, path):
    assert isinstance(path, str)
    cdef FieldCore field
    if isinstance(prop, FieldCore):
        field = prop
        cc.load_grid_prop_double(field.xx, as_bytes(path))
    else:
        raise TypeError(f"load_grid_prop_double: expected Prop, got {type(prop).__name__}")
