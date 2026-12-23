# cython: binding=True, embedsignature=True

"""
Module ``qlat.fields_io_core``
==============================\n
Private Cython leaf for the shuffled-fields archive writer/reader handles.
No public field or selection classes are imported here.
"""

from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport Coordinate, Int, Long
from qlat_utils.coordinate cimport Coordinate as CoordinatePy
from qlat_utils.string_utils cimport as_str_std

from .field_selection_core cimport FieldSelectionCore as CleanFieldSelectionCore

cdef class ShuffledFieldsWriterCore:
    def __cinit__(self, *args, **kwargs):
        pass

    def _init_writer(self, object path, object new_size_node,
                     bint is_append=False):
        cdef CoordinatePy nsn
        cdef bytes path_b = str(path).encode()
        if not isinstance(new_size_node, CoordinatePy):
            raise TypeError(
                "ShuffledFieldsWriter: new_size_node must be a Coordinate"
            )
        nsn = <CoordinatePy>new_size_node
        self.xx.init(path_b, nsn.xx, <bool>is_append, <bool>False)

    def _close(self):
        self.xx.close()

    def _path(self):
        return as_str_std(self.xx.path)

    def _new_size_node(self):
        cdef CoordinatePy out = CoordinatePy()
        out.xx = self.xx.new_size_node
        return out

    def _flush(self):
        return int(flush(self.xx))

    def _list(self):
        cdef std_vector[std_string] fns = list_fields(
            self.xx, <bool>False
        )
        return [as_str_std(fn) for fn in fns]

    def _has(self, object fn):
        cdef bytes fn_b = str(fn).encode()
        return True if does_file_exist_sync_node(self.xx, fn_b) else False

cdef class ShuffledFieldsReaderCore:
    def __cinit__(self, *args, **kwargs):
        pass

    def _init_reader(self, object path, object new_size_node=None):
        cdef CoordinatePy nsn
        cdef bytes path_b = str(path).encode()
        if new_size_node is None:
            nsn = CoordinatePy()
        elif isinstance(new_size_node, CoordinatePy):
            nsn = <CoordinatePy>new_size_node
        else:
            raise TypeError(
                "ShuffledFieldsReader: new_size_node must be a Coordinate or None"
            )
        self.xx.init(path_b, nsn.xx)

    def _close(self):
        self.xx.close()

    def _path(self):
        return as_str_std(self.xx.path)

    def _new_size_node(self):
        cdef CoordinatePy out = CoordinatePy()
        out.xx = self.xx.new_size_node
        return out

    def _list(self):
        cdef std_vector[std_string] fns = list_fields(
            self.xx, <bool>False
        )
        return [as_str_std(fn) for fn in fns]

    def _has(self, object fn):
        cdef bytes fn_b = str(fn).encode()
        return True if does_file_exist_sync_node(self.xx, fn_b) else False

    def _is_sparse_field(self, object fn):
        cdef bytes fn_b = str(fn).encode()
        return True if is_sparse_field_sync_node(self.xx, fn_b) else False

    def _has_duplicates(self):
        return True if has_duplicates(self.xx) else False

    def _build_index(self):
        fields_build_index(self.xx)

def _properly_truncate_fields_core(object path, bint is_check_all,
                                   bint is_only_check, object new_size_node):
    cdef CoordinatePy nsn = new_size_node
    cdef bytes path_b = str(path).encode()
    cdef std_vector[std_string] vs = properly_truncate_fields_sync_node(
        path_b, <bool>is_check_all, <bool>is_only_check, nsn.xx
    )
    return [as_str_std(v) for v in vs]

def _truncate_fields_core(object path, object fns_keep, object new_size_node):
    cdef CoordinatePy nsn = new_size_node
    cdef bytes path_b = str(path).encode()
    cdef std_vector[std_string] fns_v = [
        str(x).encode() for x in fns_keep
    ]
    cdef Int ret = truncate_fields_sync_node(path_b, fns_v, nsn.xx)
    if ret != 0:
        raise RuntimeError(f"truncate_fields: error {ret}")
    return None

def _check_compressed_eigen_vectors_core(object path):
    cdef bytes path_b = str(path).encode()
    return True if check_compressed_eigen_vectors(path_b) else False

def _eigen_system_repartition_core(object new_size_node, object path,
                                   object path_new):
    cdef CoordinatePy nsn = new_size_node
    cdef bytes path_b = str(path).encode()
    cdef bytes path_new_b = str(path_new).encode()
    return True if eigen_system_repartition(
        nsn.xx, path_b, path_new_b
    ) else False

def _show_all_shuffled_fields_writer_core():
    cdef std_vector[std_string] vs = show_all_shuffled_fields_writer()
    return [as_str_std(v) for v in vs]

cdef class ShuffledBitSetCore:
    def __cinit__(self, *args, **kwargs):
        pass

    def _init_from_fsel(self, object fsel, object new_size_node):
        cdef CoordinatePy nsn
        cdef CleanFieldSelectionCore fsel_c
        if not isinstance(fsel, CleanFieldSelectionCore):
            raise TypeError("ShuffledBitSet: fsel must be a FieldSelection")
        if not isinstance(new_size_node, CoordinatePy):
            raise TypeError(
                "ShuffledBitSet: new_size_node must be a Coordinate"
            )
        fsel_c = <CleanFieldSelectionCore>fsel
        nsn = <CoordinatePy>new_size_node
        self.xx = mk_shuffled_bitset(fsel_c.xx, nsn.xx)
