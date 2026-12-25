# all cpp level import

from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector
from libcpp.optional cimport optional
from libc.string cimport memcpy

cimport libcpp.complex
from libc.stdint cimport uint64_t
from libc.stdint cimport int64_t
from libc.stdint cimport uint32_t
from libc.stdint cimport int32_t
from libc.stdint cimport uint8_t
from libc.stdint cimport int8_t

from cpython.ref cimport PyObject

from .string_utils cimport *

### --------------------------------------------------------

cdef extern from "qlat-utils/complex.h" namespace "qlat":

    cdef cppclass ComplexD:
        ComplexD()
    cdef cppclass ComplexF:
        ComplexF()

ctypedef double complex PyComplexD
ctypedef float complex PyComplexF

# Python complex cast utilities

cdef inline PyComplexD pycc_d(ComplexD x):
    return (<PyComplexD*>(&x))[0]

cdef inline PyComplexF pycc_f(ComplexF x):
    return (<PyComplexF*>(&x))[0]

cdef inline ComplexD ccpy_d(PyComplexD x):
    return (<ComplexD*>(&x))[0]

cdef inline ComplexF ccpy_f(PyComplexF x):
    return (<ComplexF*>(&x))[0]

### --------------------------------------------------------

ctypedef bool Bool

ctypedef uint64_t UInt64t

ctypedef uint32_t UInt32t

ctypedef uint8_t UInt8t

ctypedef int64_t Int64t

ctypedef int32_t Int32t

ctypedef int8_t Int8t

ctypedef uint32_t crc32_t

ctypedef double RealD

ctypedef float RealF


ctypedef Int64t Long

ctypedef Int32t Int

ctypedef Int8t Char

ctypedef UInt64t ULong

ctypedef UInt32t UInt

ctypedef UInt8t UChar

ctypedef std_vector[std_vector[RealD]] DataTable

### --------------------------------------------------------

ctypedef void (*DisplayPtr)(const std_string& str)

### --------------------------------------------------------

cdef extern from *:
    """
    #include "qlat-utils/lat-data-func.h"
    #include <exception>
    #include <stdexcept>
    #include <string>
    static inline bool qlat_latdata_set_error_from_tag(const char* what) {
      const std::string text(what);
      const std::size_t sep = text.find(": ");
      if (sep == std::string::npos) {
        return false;
      }
      const std::string tag = text.substr(0, sep);
      const std::string message = text.substr(sep + 2);
      if (tag == "TypeError") {
        PyErr_SetString(PyExc_TypeError, message.c_str());
      } else if (tag == "ValueError") {
        PyErr_SetString(PyExc_ValueError, message.c_str());
      } else if (tag == "BufferError") {
        PyErr_SetString(PyExc_BufferError, message.c_str());
      } else if (tag == "FileNotFoundError") {
        PyErr_SetString(PyExc_FileNotFoundError, message.c_str());
      } else if (tag == "OSError") {
        PyErr_SetString(PyExc_OSError, message.c_str());
      } else if (tag == "RuntimeError") {
        PyErr_SetString(PyExc_RuntimeError, message.c_str());
      } else {
        return false;
      }
      return true;
    }
    [[maybe_unused]] static inline void qlat_latdata_handler() {
      try {
        throw;
      } catch (const std::invalid_argument& e) {
        if (not qlat_latdata_set_error_from_tag(e.what())) {
          PyErr_SetString(PyExc_ValueError, e.what());
        }
      } catch (const std::runtime_error& e) {
        if (not qlat_latdata_set_error_from_tag(e.what())) {
          PyErr_SetString(PyExc_RuntimeError, e.what());
        }
      } catch (const std::exception& e) {
        if (not qlat_latdata_set_error_from_tag(e.what())) {
          PyErr_SetString(PyExc_RuntimeError, e.what());
        }
      } catch (...) {
        PyErr_SetString(PyExc_RuntimeError, "Unknown exception");
      }
    }
    """
    void qlat_latdata_handler() except+

cdef extern from "qlat-utils/qacc.h" namespace "qlat":

    cdef enum class MemType:
        Cpu
        Acc
        Uvm
        Both
        Comm
        CommAcc
        SIZE
    std_string show(const MemType mem_type) except +qlat_latdata_handler

cdef extern from "qlat-utils/mat-vec.h" namespace "qlat":

    cdef cppclass ColorMatrix:
        ColorMatrix()
        ComplexD* data()
    cdef cppclass SpinMatrix:
        SpinMatrix()
        ComplexD* data()
    cdef cppclass WilsonMatrix:
        WilsonMatrix()
        ComplexD* data()
    cdef cppclass NonRelWilsonMatrix:
        NonRelWilsonMatrix()
        ComplexD* data()
    cdef cppclass IsospinMatrix:
        IsospinMatrix()
        ComplexD* data()
    cdef cppclass WilsonVector:
        WilsonVector()
        ComplexD* data()

### --------------------------------------------------------

cdef extern from "qlat-utils/aligned-storage.h" namespace "qlat":

    cdef cppclass QlatAlignedStorage[T]:
        QlatAlignedStorage()
        T* ptr()
        T* construct()
        void destroy()
        size_t alignment()
        size_t capacity()
        char* base()

cdef extern from "qlat-utils/handle.h" namespace "qlat":

    cdef cppclass Handle[T]:
        T* p
        Handle()
        Handle(const T& obj)
        void init()
        void init(const T& obj)
        T& val() except +qlat_latdata_handler
    cdef cppclass HandleGeneric[T]:
        T* p
        HandleGeneric()
        HandleGeneric(T& obj)
        void init()
        void init(T& obj)
        T& val() except +qlat_latdata_handler
    cdef cppclass ConstHandleGeneric[T]:
        const T* p
        ConstHandleGeneric()
        ConstHandleGeneric(const T& obj)
        void init()
        void init(const T& obj)
        const T& val() except +qlat_latdata_handler
    cdef cppclass VectorGeneric[T]:
        T* p
        Long n
        VectorGeneric()
        VectorGeneric(const T* p, const Long n)
        T& operator[](const Long i) except +qlat_latdata_handler
        T* data()
        Long size()
        Long data_size()
    cdef cppclass Vector[T]:
        T* p
        Long n
        Vector()
        Vector(const T* p, const Long n)
        T& operator[](const Long i) except +qlat_latdata_handler
        T* data()
        Long size()
        Long data_size()

cdef extern from "qlat-utils/vector.h" namespace "qlat":

    cdef cppclass vector[T]:
        Long n
        vector()
        void init()
        void resize(const Long size) except +qlat_latdata_handler
        void resize_zero(const Long size) except +qlat_latdata_handler
        Long size() except +qlat_latdata_handler
        Long data_size() except +qlat_latdata_handler
        T* data() except +qlat_latdata_handler
        T& operator[](const Long i) except +qlat_latdata_handler
    cdef cppclass box[T]:
        box()
        void init()
        bool null() except +qlat_latdata_handler

cdef extern from "qlat-utils/utils-vec.h" namespace "qlat":

    void assign_direct[M, N](M& x, const N& y) except +qlat_latdata_handler
    void iadd_direct[M, N](M& x, const N& y) except +qlat_latdata_handler
    void isub_direct[M, N](M& x, const N& y) except +qlat_latdata_handler
    void imul_direct[M, N](M& x, const N& y) except +qlat_latdata_handler

cdef extern from "qlat-utils/mat.h" namespace "qlat":

    void set_zero(RealD& x)
    void set_zero(RealF& x)
    void set_zero(ComplexD& x)
    void set_zero(ComplexF& x)
    void set_zero(ColorMatrix& x)
    void set_zero(SpinMatrix& x)
    void set_zero(WilsonMatrix& x)
    void set_zero(NonRelWilsonMatrix& x)
    void set_zero(IsospinMatrix& x)
    void set_zero(WilsonVector& x)
    Vector[ComplexD] get_data(const ColorMatrix& x)
    Vector[ComplexD] get_data(const SpinMatrix& x)
    Vector[ComplexD] get_data(const WilsonMatrix& x)
    Vector[ComplexD] get_data(const NonRelWilsonMatrix& x)
    Vector[ComplexD] get_data(const IsospinMatrix& x)
    Vector[ComplexD] get_data(const WilsonVector& x)
    ComplexD matrix_trace(const SpinMatrix& m)
    ComplexD matrix_trace(const ColorMatrix& m)
    ComplexD matrix_trace(const WilsonMatrix& m)
    ComplexD matrix_trace(const WilsonMatrix& m1, const WilsonMatrix& m2)
    ComplexD matrix_trace(const WilsonMatrix& m1, const SpinMatrix& m2)
    ComplexD matrix_trace(const SpinMatrix& m1, const WilsonMatrix& m2)
    ComplexD matrix_trace(const SpinMatrix& m1, const SpinMatrix& m2)
    ComplexD matrix_trace(const WilsonMatrix& m1, const ColorMatrix& m2)
    ComplexD matrix_trace(const ColorMatrix& m1, const WilsonMatrix& m2)
    ComplexD matrix_trace(const ColorMatrix& m1, const ColorMatrix& m2)
    const SpinMatrix& get_gamma_matrix(const int mu) except +qlat_latdata_handler
    void benchmark_matrix_functions(const Long count) except +qlat_latdata_handler
    WilsonMatrix g5_herm(const WilsonMatrix& m)
    SpinMatrix operator*(const ComplexD& a, const SpinMatrix& m)
    SpinMatrix operator*(const SpinMatrix& m, const ComplexD& a)
    SpinMatrix operator*(const SpinMatrix& m1, const SpinMatrix& m2)
    ColorMatrix operator*(const ComplexD& a, const ColorMatrix& m)
    ColorMatrix operator*(const ColorMatrix& m, const ComplexD& a)
    ColorMatrix operator*(const ColorMatrix& m1, const ColorMatrix& m2)
    WilsonMatrix operator*(const ComplexD& a, const WilsonMatrix& m)
    WilsonMatrix operator*(const WilsonMatrix& m, const ComplexD& a)
    WilsonMatrix operator*(const WilsonMatrix& m1, const WilsonMatrix& m2)
    WilsonMatrix operator*(const SpinMatrix& m1, const WilsonMatrix& m2)
    WilsonMatrix operator*(const WilsonMatrix& m1, const SpinMatrix& m2)
    WilsonMatrix operator*(const ColorMatrix& m1, const WilsonMatrix& m2)
    WilsonMatrix operator*(const WilsonMatrix& m1, const ColorMatrix& m2)
    WilsonMatrix operator+(const WilsonMatrix& m1, const WilsonMatrix& m2)
    SpinMatrix operator+(const SpinMatrix& m1, const SpinMatrix& m2)
    ColorMatrix operator+(const ColorMatrix& m1, const ColorMatrix& m2)
    WilsonMatrix operator-(const WilsonMatrix& m1, const WilsonMatrix& m2)
    SpinMatrix operator-(const SpinMatrix& m1, const SpinMatrix& m2)
    ColorMatrix operator-(const ColorMatrix& m1, const ColorMatrix& m2)
    WilsonMatrix matrix_conjugate(const WilsonMatrix& m)
    WilsonMatrix matrix_transpose(const WilsonMatrix& m)
    WilsonMatrix matrix_adjoint(const WilsonMatrix& m)
    SpinMatrix matrix_conjugate(const SpinMatrix& m)
    SpinMatrix matrix_transpose(const SpinMatrix& m)
    SpinMatrix matrix_adjoint(const SpinMatrix& m)
    ColorMatrix matrix_conjugate(const ColorMatrix& m)
    ColorMatrix matrix_transpose(const ColorMatrix& m)
    ColorMatrix matrix_adjoint(const ColorMatrix& m)
    RealD qnorm(const WilsonMatrix& x)
    RealD qnorm(const SpinMatrix& x)
    RealD qnorm(const ColorMatrix& x)
    ComplexD epsilon_contraction(const int v_s1, const int b_s1, const int v_s2,
                                 const int b_s2, const int v_s3, const int b_s3,
                                 const WilsonMatrix& wm1, const WilsonMatrix& wm2,
                                 const WilsonMatrix& wm3) except +qlat_latdata_handler

cdef extern from "qlat-utils/env.h" namespace "qlat":

    RealD& get_time_limit() except +qlat_latdata_handler
    Long get_time_limit_default() except +qlat_latdata_handler
    Long& get_verbose_level() except +qlat_latdata_handler
    Long get_verbose_level_default() except +qlat_latdata_handler
    RealD& get_time_budget() except +qlat_latdata_handler
    RealD get_time_budget_default() except +qlat_latdata_handler
    Long& get_qar_multi_vol_max_size() except +qlat_latdata_handler
    Long get_qar_multi_vol_max_size_default() except +qlat_latdata_handler

cdef extern from "qlat-utils/show.h" namespace "qlat":

    void display_c_stdout(const std_string& str) except +qlat_latdata_handler
    DisplayPtr& get_display_ptr() except +qlat_latdata_handler
    void set_display_ptr() except +qlat_latdata_handler
    void set_display_ptr(DisplayPtr f) except +qlat_latdata_handler
    void display(const std_string& str) except +qlat_latdata_handler

cdef extern from "qlat-utils/eigen.h" namespace "qlat":

    std_string get_eigen_type() except +qlat_latdata_handler

cdef extern from "qlat-utils/timer.h" namespace "qlat":

    int get_id_node() except +qlat_latdata_handler
    int get_num_node() except +qlat_latdata_handler
    void sync_node() except +qlat_latdata_handler
    void sync_node(const std_string& tag) except +qlat_latdata_handler
    RealD get_time() except +qlat_latdata_handler
    RealD& get_start_time() except +qlat_latdata_handler
    RealD& get_actual_start_time() except +qlat_latdata_handler
    RealD get_total_time() except +qlat_latdata_handler
    RealD get_actual_total_time() except +qlat_latdata_handler
    RealD get_remaining_time() except +qlat_latdata_handler
    cdef cppclass Timer:
        Long flops
        Timer() except +qlat_latdata_handler
        Timer(const std_string& fname) except +qlat_latdata_handler
        void start() except +qlat_latdata_handler
        void start(bool is_verbose) except +qlat_latdata_handler
        void stop() except +qlat_latdata_handler
        void stop(bool is_verbose) except +qlat_latdata_handler
        @staticmethod
        void display(const std_string& tag) except +qlat_latdata_handler
        @staticmethod
        void autodisplay() except +qlat_latdata_handler
        @staticmethod
        void display_stack() except +qlat_latdata_handler
        @staticmethod
        void display_stack_always() except +qlat_latdata_handler
        @staticmethod
        void reset(Long max_call_times_for_always_show_info) except +qlat_latdata_handler
        @staticmethod
        void fork(Long max_call_times_for_always_show_info) except +qlat_latdata_handler
        @staticmethod
        void merge() except +qlat_latdata_handler

cdef extern from "qlat-utils/mpi-auto.h" namespace "qlat":

    std_string mpi_auto_error(const std_string& local_error,
                              const Int priority) except +qlat_latdata_handler

cdef extern from "qlat-utils/utils-io.h" namespace "qlat":

    std_string basename(const std_string& fn) except +qlat_latdata_handler
    std_string dirname(const std_string& fn) except +qlat_latdata_handler
    std_vector[std_string] all_dirname_vec(const std_string& fn) except +qlat_latdata_handler
    std_string remove_trailing_slashes(const std_string& fn) except +qlat_latdata_handler
    std_vector[std_string] qls(const std_string& path, const bool is_sort) except +qlat_latdata_handler
    std_vector[std_string] qls_all(const std_string& path, const bool is_folder_before_files, const bool is_sort) except +qlat_latdata_handler
    bool does_file_exist(const std_string& fn) except +qlat_latdata_handler
    bool is_directory(const std_string& fn) except +qlat_latdata_handler
    bool is_regular_file(const std_string& fn) except +qlat_latdata_handler
    int qmkdir(const std_string& path) except +qlat_latdata_handler
    int qmkdir_p(const std_string& path) except +qlat_latdata_handler
    int qrename(const std_string& old_path, const std_string& new_path) except +qlat_latdata_handler
    int qremove(const std_string& path) except +qlat_latdata_handler
    int qremove_all(const std_string& path) except +qlat_latdata_handler
    int qtruncate(const std_string& path, const Long offset) except +qlat_latdata_handler
    #
    void clear_is_directory_cache() except +qlat_latdata_handler
    void remove_entry_directory_cache(const std_string& dir_) except +qlat_latdata_handler
    void add_entry_directory_cache(const std_string& dir_, bool is_directory) except +qlat_latdata_handler
    bool is_directory_cache(const std_string& dir_) except +qlat_latdata_handler
    bool is_regular_file_cache(const std_string& fn) except +qlat_latdata_handler
    bool does_file_exist_cache(const std_string& fn) except +qlat_latdata_handler
    #
    int qmkdir_info(const std_string& path) except +qlat_latdata_handler
    int qmkdir_p_info(const std_string& path) except +qlat_latdata_handler
    int qrename_info(const std_string& old_path, const std_string& new_path) except +qlat_latdata_handler
    int qremove_info(const std_string& path) except +qlat_latdata_handler
    int qremove_all_info(const std_string& path) except +qlat_latdata_handler
#
    std_vector[std_string] qls_sync_node(const std_string& path, const bool is_sort) except +qlat_latdata_handler
    std_vector[std_string] qls_all_sync_node(const std_string& path, const bool is_folder_before_files, const bool is_sort) except +qlat_latdata_handler
    bool does_file_exist_sync_node(const std_string& fn) except +qlat_latdata_handler
    bool is_directory_sync_node(const std_string& fn) except +qlat_latdata_handler
    bool is_regular_file_sync_node(const std_string& fn) except +qlat_latdata_handler
    int qmkdir_sync_node(const std_string& path) except +qlat_latdata_handler
    int qmkdir_p_sync_node(const std_string& path) except +qlat_latdata_handler
    int qremove_sync_node(const std_string& path) except +qlat_latdata_handler
    int qremove_all_sync_node(const std_string& path) except +qlat_latdata_handler

cdef extern from "qlat-utils/rng-state.h" namespace "qlat":

    cdef cppclass RngState:
        RngState()
        RngState(const std_string& seed) except +qlat_latdata_handler
        RngState(const RngState& rs0, const std_string& sindex) except +qlat_latdata_handler
        RngState split(const std_string& sindex) except +qlat_latdata_handler
        RngState newtype(const unsigned long type) except +qlat_latdata_handler
    uint64_t rand_gen(RngState& rs) except +qlat_latdata_handler
    RealD u_rand_gen(RngState& rs, const RealD lower, const RealD upper) except +qlat_latdata_handler
    std_string get_rng_state_bytes(const RngState& rs) except +qlat_latdata_handler
    void set_rng_state_bytes(RngState& rs, const std_string& data) except +qlat_latdata_handler
    RealD g_rand_gen(RngState& rs, const RealD center, const RealD sigma) except +qlat_latdata_handler
    void random_permute[T](std_vector[T]& vec, const RngState& rs) except +qlat_latdata_handler

cdef extern from "qlat-utils/coordinate-d.h" namespace "qlat":

    cdef cppclass Coordinate:
        Coordinate()
        Coordinate(Int x, Int y, Int z, Int t)
        Int* data() except +qlat_latdata_handler
        Int& operator[](size_t i) except +qlat_latdata_handler
    cdef cppclass CoordinateD:
        CoordinateD()
        CoordinateD(const Coordinate& x)
        CoordinateD(RealD x, RealD y, RealD z, RealD t)
        RealD* data() except +qlat_latdata_handler
        RealD& operator[](size_t i) except +qlat_latdata_handler
    Coordinate coordinate_from_index(Long index, const Coordinate& size)
    Long index_from_coordinate(const Coordinate& x, const Coordinate& size)
    int eo_from_coordinate(const Coordinate& xl)
    Coordinate mod(const Coordinate& x, const Coordinate& size) except +qlat_latdata_handler
    Coordinate smod(const Coordinate& x, const Coordinate& size) except +qlat_latdata_handler
    Coordinate smod_sym(const Coordinate& x, const Coordinate& size) except +qlat_latdata_handler
    Coordinate middle_mod(const Coordinate& x, const Coordinate& y, const Coordinate& size) except +qlat_latdata_handler
    Coordinate operator+(const Coordinate& x, const Coordinate& y)
    Coordinate operator-(const Coordinate& x, const Coordinate& y)
    Coordinate operator*(const Coordinate& x, const Coordinate& y)
    Coordinate operator*(const Coordinate& x, const int y) except +qlat_latdata_handler
    Coordinate operator*(const int x, const Coordinate& y) except +qlat_latdata_handler
    Coordinate operator/(const Coordinate& x, const Coordinate& y) except +qlat_latdata_handler
    Coordinate operator/(const Coordinate& x, const int y) except +qlat_latdata_handler
    bool operator==(const Coordinate& x, const Coordinate& y)
    Coordinate c_rand_gen(RngState& rs, const Coordinate& size)
    Long sqr(const Coordinate& xg)
    Long volume(const Coordinate& coor)
    CoordinateD mod(const CoordinateD& x, const CoordinateD& size) except +qlat_latdata_handler
    CoordinateD smod(const CoordinateD& x, const CoordinateD& size) except +qlat_latdata_handler
    CoordinateD smod_sym(const CoordinateD& x, const CoordinateD& size) except +qlat_latdata_handler
    CoordinateD middle_mod(const CoordinateD& x, const CoordinateD& y, const CoordinateD& size) except +qlat_latdata_handler
    CoordinateD operator+(const CoordinateD& x, const CoordinateD& y)
    CoordinateD operator-(const CoordinateD& x, const CoordinateD& y)
    CoordinateD operator*(const CoordinateD& x, const CoordinateD& y)
    CoordinateD operator*(const CoordinateD& x, const RealD y)
    CoordinateD operator*(const RealD x, const CoordinateD& y)
    CoordinateD operator/(const CoordinateD& x, const CoordinateD& y) except +qlat_latdata_handler
    CoordinateD operator/(const CoordinateD& x, const RealD y) except +qlat_latdata_handler
    CoordinateD operator/(const RealD x, const CoordinateD& y) except +qlat_latdata_handler
    bool operator==(const CoordinateD& x, const CoordinateD& y)
    RealD sqr(const CoordinateD& xg)


cdef extern from "qlat-utils/qar.h" namespace "qlat":

    # QFile must be complete before the lat-data.h block below uses it; a
    # separate forward `cdef cppclass QFile: pass` is not merged by Cython.
    cdef cppclass QFileType:
        pass
    cdef cppclass QFileMode:
        pass
    cdef cppclass QFile:
        QFile() except +qlat_latdata_handler
        void init() except +qlat_latdata_handler
        void init(const QFileType ftype, const std_string& path, const QFileMode mode) except +qlat_latdata_handler
        void init(const QFileType ftype, const std_string& path, const QFileMode mode, std_string& content) except +qlat_latdata_handler
        void init(const QFile& qfile, const Long q_offset_start, const Long q_offset_end) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
        bool null()
        const std_string& path() except +qlat_latdata_handler
        QFileMode mode() except +qlat_latdata_handler
        const std_string& content() except +qlat_latdata_handler

cdef extern from "qlat-utils/data-type.h" namespace "qlat":

    cdef enum class DataType:
        RealD
        RealF
        ComplexD
        ComplexF
        Long
        Int
        Char
        CoordinateD
        Coordinate
        ColorMatrix
        ColorMatrixF
        AdjointColorMatrix
        AdjointColorMatrixF
        WilsonMatrix
        WilsonMatrixF
        NonRelWilsonMatrix
        NonRelWilsonMatrixF
        IsospinMatrix
        IsospinMatrixF
        SpinMatrix
        SpinMatrixF
        WilsonVector
        WilsonVectorF
    bool is_valid_dtype(const DataType dtype)
    bool is_lat_data_dtype(const DataType dtype)
    bool dtype_is_complex(const DataType dtype)
    bool dtype_is_integer(const DataType dtype)
    std_string dtype_name(const DataType dtype) except +qlat_latdata_handler
    DataType dtype_from_name(const std_string& name)
    size_t dtype_itemsize(const DataType dtype)
    std_string dtype_format(const DataType dtype) except +qlat_latdata_handler
    std_vector[Long] dtype_shape(const DataType dtype) except +qlat_latdata_handler
    size_t dtype_byte_size(const DataType dtype)
    bool can_cast(const DataType dtype_from, const DataType to,
                  const bool is_unsafe)

cdef extern from "qlat-utils/data-view.h" namespace "qlat":

    cdef cppclass DataView:
        DataType dtype
        const void* data
        void* data_mut
        size_t element_count
        size_t itemsize
        std_vector[Long] shape
        std_vector[Long] strides
        std_string format

cdef extern from "qlat-utils/lat-data.h" namespace "qlat":

    cdef cppclass LatDim:
        std_string name
        Long size
        std_vector[std_string] indices
        LatDim()
    ctypedef std_vector[LatDim] LatInfo

    cdef cppclass LatData:
        DataType dtype
        LatData()
        LatData(const DataType) except +qlat_latdata_handler
        @staticmethod
        LatData from_info(const LatInfo& info,
                          const DataType dtype) except +qlat_latdata_handler
        bool is_scalar() except +qlat_latdata_handler
        bool is_empty() except +qlat_latdata_handler
        bool is_complex() except +qlat_latdata_handler
        LatInfo info() except +qlat_latdata_handler
        DataView view() except +qlat_latdata_handler
        Long get_view_count() except +qlat_latdata_handler
        void acquire_view() except +qlat_latdata_handler
        void release_view() except +qlat_latdata_handler
        void assert_no_host_views(const char* operation) except +qlat_latdata_handler
        void set_info_in_place(const LatInfo& info) except +qlat_latdata_handler
        void save(const std_string& path) except +qlat_latdata_handler
        void save_node(const std_string& path) except +qlat_latdata_handler
        std_string save_str() except +qlat_latdata_handler
        void load(const std_string& path, optional[DataType] target) except +qlat_latdata_handler
        void load_node(const std_string& path, optional[DataType] target) except +qlat_latdata_handler
        void load_str(std_string& content, optional[DataType] target) except +qlat_latdata_handler
        void load(QFile& qfile, optional[DataType] target) except +qlat_latdata_handler

cdef extern from "qlat-utils/lat-data-func.h" namespace "qlat":

    LatDim lat_dim_number(const std_string& name, const Long start, const Long end) except +qlat_latdata_handler
    LatDim lat_dim_number(const std_string& name, const Long start, const Long end, const Long inc) except +qlat_latdata_handler
    LatDim lat_dim_string(const std_string& name, const std_vector[std_string]& indices) except +qlat_latdata_handler
    Long lat_dim_idx(const LatDim& dim, const std_string& idx) except +qlat_latdata_handler
    Int bcast(LatData& ld, const Int root) except +qlat_latdata_handler
    Int glb_sum_in_place(LatData& ld) except +qlat_latdata_handler
    LatData glb_sum(const LatData& ld) except +qlat_latdata_handler
    std_string check_consistency(const LatInfo& info,
                                 const DataType dtype) except +qlat_latdata_handler
    RealD qnorm(const LatData& ld) except +qlat_latdata_handler
    LatData cast(const LatData& ld, const DataType to,
                    const bool is_unsafe) except +qlat_latdata_handler

cdef extern from "qlat-utils/qar.h" namespace "qlat":

    cdef cppclass QarFile:
        std_string path
        QFileMode mode
        Long qar_index_size_saved;
        QarFile() except +qlat_latdata_handler
        QarFile(const std_string& path_qar, const QFileMode mode) except +qlat_latdata_handler
        void init() except +qlat_latdata_handler
        void init(const std_string& path_qar, const QFileMode mode) except +qlat_latdata_handler
        void close() except +qlat_latdata_handler
        bool null()
        bool flush() except +qlat_latdata_handler
        Long index_size() except +qlat_latdata_handler
        void save_index(const Long max_diff) except +qlat_latdata_handler
    #
    QFileType read_qfile_type(const std_string& ftype) except +qlat_latdata_handler
    std_string show(const QFileType ftype) except +qlat_latdata_handler
    QFileMode read_qfile_mode(const std_string& mode) except +qlat_latdata_handler
    std_string show(const QFileMode mode) except +qlat_latdata_handler
    int clean_up_qfile_map() except +qlat_latdata_handler
    std_vector[std_string] show_all_qfile() except +qlat_latdata_handler
    QFile qfopen(const std_string& path, const QFileMode mode) except +qlat_latdata_handler
    QFile qfopen(const QFileType ftype, const std_string& path, const QFileMode mode) except +qlat_latdata_handler
    QFile qfopen(const QFileType ftype, const std_string& path, const QFileMode mode, std_string& content) except +qlat_latdata_handler
    void qfclose(QFile& qfile) except +qlat_latdata_handler
    bool qfeof(const QFile& qfile) except +qlat_latdata_handler
    Long qftell(const QFile& qfile) except +qlat_latdata_handler
    int qfflush(const QFile& qfile) except +qlat_latdata_handler
    int qfseek_set(QFile& qfile, const Long q_offset) except +qlat_latdata_handler
    int qfseek_end(QFile& qfile, const Long q_offset) except +qlat_latdata_handler
    int qfseek_cur(QFile& qfile, const Long q_offset) except +qlat_latdata_handler
    Long qfile_size(QFile& qfile) except +qlat_latdata_handler
    Long qfile_remaining_size(QFile& qfile) except +qlat_latdata_handler
    #
    std_string qgetline(QFile& qfile) except +qlat_latdata_handler
    std_vector[std_string] qgetlines(QFile& qfile) except +qlat_latdata_handler
    Long qwrite_data(const std_string& line, QFile& qfile) except +qlat_latdata_handler
    Long qwrite_data(const std_vector[std_string]& lines, QFile& qfile) except +qlat_latdata_handler
    Long write_from_qfile(QFile& qfile_out, QFile& qfile_in) except +qlat_latdata_handler
    std_string qcat(QFile& qfile) except +qlat_latdata_handler
    #
    std_vector[std_string] list(const QarFile& qar) except +qlat_latdata_handler
    bool has_regular_file(const QarFile& qar, const std_string& fn) except +qlat_latdata_handler
    bool has(const QarFile& qar, const std_string& fn) except +qlat_latdata_handler
    QFile read(const QarFile& qar, const std_string& fn) except +qlat_latdata_handler
    std_string read_data(const QarFile& qar, const std_string& fn) except +qlat_latdata_handler
    std_string read_info(const QarFile& qar, const std_string& fn) except +qlat_latdata_handler
    bool verify_index(const QarFile& qar) except +qlat_latdata_handler
    Long write_from_qfile(QarFile& qar, const std_string& fn, const std_string& info, QFile& qfile_in) except +qlat_latdata_handler
    Long write_from_data(QarFile& qar, const std_string& fn, const std_string& info, const std_string& data) except +qlat_latdata_handler
    Long write_from_data(QarFile& qar, const std_string& fn, const std_string& info, const std_vector[std_string]& data) except +qlat_latdata_handler
    #
    std_vector[std_string] properly_truncate_qar_file(const std_string& path) except +qlat_latdata_handler
    #
    std_string show_qar_index(const QarFile& qar) except +qlat_latdata_handler
    int read_qar_index(const QarFile& qar, const std_string& qar_index_content) except +qlat_latdata_handler
    #
    bool does_regular_file_exist_qar(const std_string& path) except +qlat_latdata_handler
    bool does_file_exist_qar(const std_string& path) except +qlat_latdata_handler
    int qar_build_index(const std_string& path_qar) except +qlat_latdata_handler
    int qar_create(const std_string& path_qar, const std_string& path_folder,
                   const bool is_remove_folder_after) except +qlat_latdata_handler
    int qar_extract(const std_string& path_qar, const std_string& path_folder,
                    const bool is_remove_qar_after) except +qlat_latdata_handler
    int qcopy_file(const std_string& path_src, const std_string& path_dst) except +qlat_latdata_handler
    std_vector[std_string] list_qar(const std_string& path) except +qlat_latdata_handler
    #
    std_string qcat(const std_string& path) except +qlat_latdata_handler
    int qtouch(const std_string& path) except +qlat_latdata_handler
    int qtouch(const std_string& path, const std_string& content) except +qlat_latdata_handler
    int qtouch(const std_string& path, const std_vector[std_string]& content) except +qlat_latdata_handler
    int qappend(const std_string& path, const std_string& content) except +qlat_latdata_handler
    int qappend(const std_string& path, const std_vector[std_string]& content) except +qlat_latdata_handler
    #
    DataTable qload_datatable(const std_string& path, const bool is_par) except +qlat_latdata_handler
    #
    crc32_t compute_crc32(QFile& qfile) except +qlat_latdata_handler
    crc32_t compute_crc32(const std_string& path) except +qlat_latdata_handler
    #
    int qar_build_index_info(const std_string& path_qar) except +qlat_latdata_handler
    int qar_create_info(const std_string& path_qar, const std_string& path_folder_, const bool is_remove_folder_after) except +qlat_latdata_handler
    int qar_extract_info(const std_string& path_qar, const std_string& path_folder_, const bool is_remove_qar_after) except +qlat_latdata_handler
    int qcopy_file_info(const std_string& path_src, const std_string& path_dst) except +qlat_latdata_handler
    std_string qcat_info(const std_string& path) except +qlat_latdata_handler
    int qtouch_info(const std_string& path) except +qlat_latdata_handler
    int qtouch_info(const std_string& path, const std_string& content) except +qlat_latdata_handler
    int qtouch_info(const std_string& path, const std_vector[std_string]& content) except +qlat_latdata_handler
    int qappend_info(const std_string& path, const std_string& content) except +qlat_latdata_handler
    int qappend_info(const std_string& path, const std_vector[std_string]& content) except +qlat_latdata_handler
    void check_all_files_crc32_info(const std_string& path) except +qlat_latdata_handler
    #
    bool does_regular_file_exist_qar_sync_node(const std_string& fn) except +qlat_latdata_handler
    bool does_file_exist_qar_sync_node(const std_string& fn) except +qlat_latdata_handler
    int qar_create_sync_node(const std_string& path_qar, const std_string& path_folder_, const bool is_remove_folder_after) except +qlat_latdata_handler
    int qar_extract_sync_node(const std_string& path_qar, const std_string& path_folder_, const bool is_remove_qar_after) except +qlat_latdata_handler
    int qcopy_file_sync_node(const std_string& path_src, const std_string& path_dst) except +qlat_latdata_handler
    std_string qcat_sync_node(const std_string& path) except +qlat_latdata_handler
    DataTable qload_datatable_sync_node(const std_string& path, const bool is_par) except +qlat_latdata_handler

cdef extern from "qlat-utils/cache.h" namespace "qlat":

    std_vector[std_string] get_all_caches_info() except +qlat_latdata_handler

cdef extern from "qlat-utils/memory.h" namespace "qlat":

    void displayln_malloc_stats() except +qlat_latdata_handler
    void clear_mem_cache() except +qlat_latdata_handler
    void clear_all_caches() except +qlat_latdata_handler

### --------------------------------------------------------

cdef fused FieldType:
    ColorMatrix
    WilsonMatrix
    NonRelWilsonMatrix
    IsospinMatrix
    SpinMatrix
    WilsonVector
    ComplexD
    ComplexF
    RealD
    RealF
    Long
    Int
    Int64t
    Int32t
    Int8t
    Char

### --------------------------------------------------------
