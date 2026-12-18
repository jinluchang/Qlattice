from qlat.everything cimport *

cdef extern from "qlat-cps/qlat-cps.h" namespace "qlat":

    void begin_with_cps(const std_vector[std_string]& sargs,
                        const Coordinate& total_site) except +qlat_latdata_handler

    void end_with_cps(const bool is_preserving_cache) except +qlat_latdata_handler

    void save_cps_prop_double(const Field[WilsonMatrix]& prop, const std_string& path) except +qlat_latdata_handler

    void load_cps_prop_double(Field[WilsonMatrix]& prop, const std_string& path) except +qlat_latdata_handler
