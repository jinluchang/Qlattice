from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        Coordinate,
        CoordinateD,
        Int,
        qlat_latdata_handler,
        )
from .field_core cimport Field, FieldCore
from .geometry cimport CppGeometry, Geometry as GeometryPy

cdef extern from "qlat/field-expand.h" namespace "qlat":
    cdef cppclass CommPlan:
        CommPlan()

cdef extern from "qlat/field-ops.h" namespace "qlat":
    Field field_handle_copy(const Field& src) except +qlat_latdata_handler
    void field_handle_take(Field& dst, Field& src) except +qlat_latdata_handler
    void field_handle_sync_to_acc(Field& f) except +qlat_latdata_handler
    void py_set_marks_field_all(
            Field& marks, const CppGeometry& geo,
            const Int multiplicity,
            const std_string& tag) except +qlat_latdata_handler
    void py_set_phase_field(
            Field& f,
            const CoordinateD& lmom) except +qlat_latdata_handler
    void field_shift(
            Field& f, const Field& f1,
            const Coordinate& shift) except +qlat_latdata_handler
    void reflect_field(Field& f) except +qlat_latdata_handler
    void shuffle_field_vec(
            std_vector[Field]& fs, const Field& f,
            const Coordinate& new_size_node) except +qlat_latdata_handler
    void shuffle_field_back_vec(
            Field& f, const std_vector[Field]& fs,
            const Coordinate& new_size_node) except +qlat_latdata_handler
    void py_fft_complex_fields_vec(
            std_vector[Field]& vec,
            const std_vector[int]& fft_dirs,
            const std_vector[int]& fft_is_forwards,
            const bool is_normalizing) except +qlat_latdata_handler

cdef extern from "qlat/field-ops.h" namespace "qlat":
    CommPlan make_comm_plan(
            const Field& marks) except +qlat_latdata_handler
    void refresh_expanded(
            Field& f, const CommPlan& plan) except +qlat_latdata_handler
    void refresh_expanded(
            Field& f) except +qlat_latdata_handler
    void refresh_expanded_1(
            Field& f) except +qlat_latdata_handler

cdef class CommPlanCore:
    cdef CommPlan xx
    cdef readonly int view_count
