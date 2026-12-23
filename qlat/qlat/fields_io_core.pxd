from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        Coordinate,
        Int,
        Long,
        qlat_latdata_handler,
        )
from .field_selection_core cimport FieldSelection

cdef extern from "qlat/field-archive.h" namespace "qlat":
    cdef cppclass ShuffledFieldsWriter:
        std_string path
        Coordinate new_size_node
        ShuffledFieldsWriter()
        void init(const std_string& path_, const Coordinate& new_size_node_,
                  const bool is_append, const bool is_removing_old) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
    cdef cppclass ShuffledFieldsReader:
        std_string path
        Coordinate new_size_node
        ShuffledFieldsReader()
        void init(const std_string& path_,
                  const Coordinate& new_size_node_) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
    Long flush(ShuffledFieldsWriter& sfw) except +qlat_latdata_handler
    bool does_file_exist_sync_node(
            const ShuffledFieldsReader& sfr,
            const std_string& fn) except +qlat_latdata_handler
    bool does_file_exist_sync_node(
            const ShuffledFieldsWriter& sfw,
            const std_string& fn) except +qlat_latdata_handler
    bool is_sparse_field_sync_node(
            const ShuffledFieldsReader& sfr,
            const std_string& fn) except +qlat_latdata_handler
    std_vector[std_string] list_fields(
            const ShuffledFieldsReader& sfr,
            const bool is_skipping_check) except +qlat_latdata_handler
    std_vector[std_string] list_fields(
            const ShuffledFieldsWriter& sfw,
            const bool is_skipping_check) except +qlat_latdata_handler
    bool has_duplicates(
            const ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    void fields_build_index(
            const ShuffledFieldsReader& sfr) except +qlat_latdata_handler
    Int truncate_fields_sync_node(
            const std_string& path,
            const std_vector[std_string]& fns_keep,
            const Coordinate& new_size_node) except +qlat_latdata_handler
    std_vector[std_string] properly_truncate_fields_sync_node(
            const std_string& path,
            const bool is_check_all,
            const bool is_only_check,
            const Coordinate& new_size_node) except +qlat_latdata_handler
    std_vector[std_string] show_all_shuffled_fields_writer(
            ) except +qlat_latdata_handler
    cdef cppclass ShuffledBitSet:
        FieldSelection fsel
        std_vector[FieldSelection] fsels
        ShuffledBitSet()
    ShuffledBitSet mk_shuffled_bitset(
            const FieldSelection& fsel,
            const Coordinate& new_size_node) except +qlat_latdata_handler

cdef extern from "qlat/compressed-eigen-io.h" namespace "qlat":
    bool check_compressed_eigen_vectors(
            const std_string& path) except +qlat_latdata_handler
    bool eigen_system_repartition(
            const Coordinate& new_size_node,
            const std_string& path,
            const std_string& new_path) except +qlat_latdata_handler

cdef class ShuffledFieldsWriterCore:
    cdef ShuffledFieldsWriter xx

cdef class ShuffledFieldsReaderCore:
    cdef ShuffledFieldsReader xx

cdef class ShuffledBitSetCore:
    cdef ShuffledBitSet xx
