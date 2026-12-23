"""
Module ``qlat.fields_io``
=========================\n
Public pure-Python shuffled-fields archive writer/reader API over the private
``fields_io_core`` leaf.
"""

from qlat_utils import Coordinate, DataType

from .fields_io_core import (
    ShuffledBitSetCore,
    ShuffledFieldsReaderCore,
    ShuffledFieldsWriterCore,
    _check_compressed_eigen_vectors_core,
    _eigen_system_repartition_core,
    _properly_truncate_fields_core,
    _show_all_shuffled_fields_writer_core,
    _truncate_fields_core,
)

def _as_new_size_node(new_size_node):
    if new_size_node is None:
        return Coordinate()
    if isinstance(new_size_node, Coordinate):
        return new_size_node
    if isinstance(new_size_node, (list, tuple)):
        if len(new_size_node) != 4:
            raise ValueError("new_size_node must have four components")
        return Coordinate([int(x) for x in new_size_node])
    raise TypeError(
        f"new_size_node must be a Coordinate, four-element sequence or None, got "
        f"{type(new_size_node).__name__}"
    )

class ShuffledBitSet:
    """Bit-set helper for selected-field archive layouts."""

    def __init__(self, fsel, new_size_node):
        from .field_selection import FieldSelection
        #
        if not isinstance(fsel, FieldSelection):
            raise TypeError(
                f"ShuffledBitSet: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        if not isinstance(new_size_node, Coordinate):
            raise TypeError(
                f"ShuffledBitSet: new_size_node must be a Coordinate, got "
                f"{type(new_size_node).__name__}"
            )
        self._core = ShuffledBitSetCore()
        self._core._init_from_fsel(fsel, new_size_node)

class ShuffledFieldsWriter(ShuffledFieldsWriterCore):
    """Writer for a shuffled-fields archive."""

    def __init__(self, path, new_size_node=None, is_append=False):
        if not isinstance(is_append, bool):
            raise TypeError("ShuffledFieldsWriter: is_append must be a bool")
        self._init_writer(path, _as_new_size_node(new_size_node), is_append)

    def close(self):
        self._close()

    def path(self):
        return self._path()

    def new_size_node(self):
        return self._new_size_node()

    @property
    def num_node(self):
        nsn = self._new_size_node().to_tuple()
        return int(nsn[0] * nsn[1] * nsn[2] * nsn[3])

    def list(self):
        return self._list()

    def has(self, fn):
        return self._has(fn)

    def __contains__(self, fn):
        return self.has(fn)

    def flush(self):
        return self._flush()

    def write(self, fn, obj):
        return obj.save(self, field_name=fn)

class ShuffledFieldsReader(ShuffledFieldsReaderCore):
    """Reader for a shuffled-fields archive."""

    def __init__(self, path, new_size_node=None):
        self._init_reader(path, _as_new_size_node(new_size_node))

    def close(self):
        self._close()

    def path(self):
        return self._path()

    def new_size_node(self):
        return self._new_size_node()

    def list(self):
        return self._list()

    def has(self, fn):
        return self._has(fn)

    def __contains__(self, fn):
        return self.has(fn)

    def is_sparse_field(self, fn):
        return self._is_sparse_field(fn)

    def has_duplicates(self):
        return self._has_duplicates()

    def read_raw(self, fn):
        """Read an archive entry as raw Char Field/SelectedField."""
        if not self.has(fn):
            return None
        from .field import Field, SelectedField
        #
        if self.is_sparse_field(fn):
            obj = SelectedField(DataType.Char)
        else:
            obj = Field(DataType.Char)
        obj.load(self, field_name=fn, precision=None, endian="auto")
        return obj

    def read(self, fn, obj):
        return obj.load(self, field_name=fn)

def open_fields(path, mode="r", new_size_node=None):
    path = _strip_geon_info(path)
    if mode == "r":
        return ShuffledFieldsReader(path, new_size_node)
    if mode == "w":
        if new_size_node is None:
            raise ValueError("open_fields: new_size_node is required for mode 'w'")
        return ShuffledFieldsWriter(path, new_size_node)
    if mode == "a":
        if new_size_node is None:
            new_size_node = Coordinate()
        return ShuffledFieldsWriter(path, new_size_node, is_append=True)
    raise ValueError(f"open_fields: mode must be 'r', 'w' or 'a', got {mode!r}")

def list_fields(path, new_size_node=None):
    sfr = open_fields(path, "r", new_size_node)
    try:
        return sfr.list()
    finally:
        sfr.close()

def fields_has_duplicates(path, new_size_node=None):
    sfr = open_fields(path, "r", new_size_node)
    try:
        return sfr.has_duplicates()
    finally:
        sfr.close()

def fields_build_index(path, new_size_node=None):
    sfr = open_fields(path, "r", new_size_node)
    try:
        sfr._build_index()
    finally:
        sfr.close()

def load_fields(path, new_size_node=None):
    return open_fields(path, "r", new_size_node)

def save_fields(path, new_size_node=None):
    return open_fields(path, "w", new_size_node)

def _strip_geon_info(path):
    path = str(path)
    if path[-14:] == "/geon-info.txt":
        path = path[:-14]
    return path

def properly_truncate_fields(
    path, is_check_all=False, is_only_check=False, new_size_node=None
):
    """Remove trailing incomplete fields from a shuffled archive."""
    path = _strip_geon_info(path)
    nsn = _as_new_size_node(new_size_node)
    return _properly_truncate_fields_core(
        path, bool(is_check_all), bool(is_only_check), nsn
    )

def truncate_fields(path, fns_keep, new_size_node=None):
    """Truncate a shuffled archive to the ordered list ``fns_keep``."""
    path = _strip_geon_info(path)
    nsn = _as_new_size_node(new_size_node)
    return _truncate_fields_core(path, list(fns_keep), nsn)

def check_compressed_eigen_vectors(path):
    """Return True if the compressed-eigen data has a problem."""
    path = _strip_geon_info(path)
    return _check_compressed_eigen_vectors_core(path)

def eigen_system_repartition(new_size_node, path, path_new=""):
    """Repartition a compressed-eigen archive to a new node layout."""
    path = _strip_geon_info(path)
    path_new = _strip_geon_info(path_new) if path_new else path_new
    nsn = _as_new_size_node(new_size_node)
    return _eigen_system_repartition_core(nsn, path, path_new)

def show_all_shuffled_fields_writer():
    """Return string representations of all live shuffled archive writers."""
    return _show_all_shuffled_fields_writer_core()

def check_fields(path, is_check_all=True, new_size_node=None):
    """Return the list of stored fields that pass consistency checks."""
    return properly_truncate_fields(path, bool(is_check_all), True, new_size_node)
