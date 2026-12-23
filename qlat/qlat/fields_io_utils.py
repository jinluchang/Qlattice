"""
Module ``qlat.fields_io_utils``
================================\n
Pure-Python helpers for shuffled field I/O that do not call C++ functions
directly: opening a field container by mode and checking its contents.\n
"""

class q:
    from qlat_utils import (
        timer,
        Coordinate,
    )
    from .fields_io import (
        ShuffledFieldsReader,
        ShuffledFieldsWriter,
        properly_truncate_fields,
    )

@q.timer
def open_fields(path, mode="r", new_size_node=None):
    """
    path can be the folder path or the 'geon-info.txt' path
    """
    if path[-14:] == "/geon-info.txt":
        path = path[:-14]
    if mode == "r":
        return q.ShuffledFieldsReader(path, new_size_node)
    elif mode == "w":
        assert new_size_node is not None
        return q.ShuffledFieldsWriter(path, new_size_node)
    elif mode == "a":
        if new_size_node is None:
            new_size_node = q.Coordinate()
        return q.ShuffledFieldsWriter(path, new_size_node, True)
    else:
        raise Exception("open_fields")

def fields_has_duplicates(path, new_size_node=None):
    sfr = open_fields(path, "r", new_size_node)
    try:
        return sfr.has_duplicates()
    finally:
        sfr.close()

@q.timer
def check_fields(path, is_check_all=True, new_size_node=None):
    """
    return list of field that is stored successful
    """
    if path[-14:] == "/geon-info.txt":
        path = path[:-14]
    is_only_check = True
    return q.properly_truncate_fields(path, is_check_all, is_only_check, new_size_node)
