from qlat.everything cimport *
from qlat.field_core cimport Field as FieldHandle

cdef extern from "qlat-grid/qlat-grid.h" namespace "qlat":

    void begin_with_grid(const std_vector[std_string]& sargs,
                         const std_vector[Coordinate]& node_size_list) except +qlat_latdata_handler

    void end_with_grid(const bool is_preserving_cache) except +qlat_latdata_handler

    void save_grid_prop_float(const Field& prop, const std_string& path) except +qlat_latdata_handler

    void save_grid_prop_double(const Field& prop, const std_string& path) except +qlat_latdata_handler

    void load_grid_prop_float(Field& prop, const std_string& path) except +qlat_latdata_handler

    void load_grid_prop_double(Field& prop, const std_string& path) except +qlat_latdata_handler

cdef extern from "qlat-grid/qlat-grid.h" namespace "qlat":

    void save_grid_prop_float(
            const FieldHandle& prop,
            const std_string& path) except +qlat_latdata_handler

    void save_grid_prop_double(
            const FieldHandle& prop,
            const std_string& path) except +qlat_latdata_handler

    void load_grid_prop_float(
            FieldHandle& prop,
            const std_string& path) except +qlat_latdata_handler

    void load_grid_prop_double(
            FieldHandle& prop,
            const std_string& path) except +qlat_latdata_handler
