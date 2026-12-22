"""
Module ``qlat_utils.c``
=======================\n
Central C extension loader and public API aggregator for qlat-utils.\n
Loads the native shared library and re-exports symbols from submodules
(timer, cutils, types, coordinate, lat_data, rng_state, qar, mat).\n
Documentation: ``docs/qlat-utils/qlat_c.md``\n
.. note:: Update the documentation when updating this source file.
"""

# ----------------------------------

__all__ = []

__all__ += [
    "Coordinate",
    "CoordinateD",
    "coordinate_from_index",
    "index_from_coordinate",
    "middle_mod_coordinate",
    "middle_mod_coordinate_d",
    "mod_coordinate",
    "mod_coordinate_d",
    "smod_coordinate",
    "smod_coordinate_d",
    "smod_sym_coordinate",
    "smod_sym_coordinate_d",
]

__all__ += [
    "RngState",
    "get_data_sig",
    "random_permute",
]

__all__ += [
    "ColorMatrix",
    "SpinMatrix",
    "WilsonMatrix",
    "as_wilson_matrix",
    "as_wilson_matrix_g5_herm",
    "benchmark_matrix_functions",
    "get_gamma_matrix",
    "mat_add_cm_cm",
    "mat_add_sm_sm",
    "mat_add_wm_wm",
    "mat_epsilon_contraction_wm_wm_wm",
    "mat_mul_a_cm",
    "mat_mul_a_sm",
    "mat_mul_a_wm",
    "mat_mul_cm_cm",
    "mat_mul_cm_wm",
    "mat_mul_sm_sm",
    "mat_mul_sm_wm",
    "mat_mul_wm_cm",
    "mat_mul_wm_sm",
    "mat_mul_wm_wm",
    "mat_tr_cm",
    "mat_tr_cm_cm",
    "mat_tr_cm_wm",
    "mat_tr_sm",
    "mat_tr_sm_sm",
    "mat_tr_sm_wm",
    "mat_tr_wm",
    "mat_tr_wm_cm",
    "mat_tr_wm_sm",
    "mat_tr_wm_wm",
    "wilson_matrix_g5_herm",
]

__all__ += [
    "DataType",
    "ElemType",
    "ElemTypeChar",
    "ElemTypeColorMatrix",
    "ElemTypeComplexD",
    "ElemTypeComplexF",
    "ElemTypeCoordinate",
    "ElemTypeCoordinateD",
    "ElemTypeInt",
    "ElemTypeInt8t",
    "ElemTypeInt32t",
    "ElemTypeInt64t",
    "ElemTypeIsospinMatrix",
    "ElemTypeLong",
    "ElemTypeNonRelWilsonMatrix",
    "ElemTypeRealD",
    "ElemTypeRealF",
    "ElemTypeSpinMatrix",
    "ElemTypeWilsonMatrix",
    "ElemTypeWilsonVector",
]

__all__ += [
    "Timer",
    "TimerNone",
    "displayln",
    "displayln_info",
    "get_actual_start_time",
    "get_actual_total_time",
    "get_id_node",
    "get_num_node",
    "get_remaining_time",
    "get_start_time",
    "get_time",
    "get_time_budget",
    "get_time_limit",
    "get_total_time",
    "get_verbose_level",
    "set_actual_start_time",
    "set_display_method",
    "set_start_time",
    "set_time_budget",
    "set_time_limit",
    "set_verbose_level",
    "sync_node",
    "timer",
    "timer_autodisplay",
    "timer_display",
    "timer_display_stack",
    "timer_display_stack_always",
    "timer_flops",
    "timer_flops_fname",
    "timer_fname",
    "timer_fork",
    "timer_merge",
    "timer_reset",
    "timer_verbose",
    "timer_verbose_flops",
    "timer_verbose_flops_fname",
    "timer_verbose_fname",
]

__all__ += [
    "DEFAULT_DTYPE",
    "SUPPORTED_DTYPES",
    "LatData",
    "load_lat_data",
    "mk_lat_data",
]

__all__ += [
    "all_dirname_vec",
    "basename",
    "clear_is_directory_cache",
    "clear_mem_cache",
    "dirname",
    "displayln_malloc_stats",
    "does_file_exist",
    "does_file_exist_cache",
    "does_file_exist_sync_node",
    "get_all_caches_info",
    "get_eigen_type",
    "is_directory",
    "is_directory_cache",
    "is_directory_sync_node",
    "is_regular_file",
    "is_regular_file_cache",
    "is_regular_file_sync_node",
    "qls",
    "qls_all",
    "qls_all_sync_node",
    "qls_sync_node",
    "qmkdir",
    "qmkdir_info",
    "qmkdir_p",
    "qmkdir_p_info",
    "qmkdir_p_sync_node",
    "qmkdir_sync_node",
    "qremove",
    "qremove_all",
    "qremove_all_info",
    "qremove_all_sync_node",
    "qremove_info",
    "qremove_sync_node",
    "qrename",
    "qrename_info",
    "qtruncate",
    "remove_entry_directory_cache",
    "remove_trailing_slashes",
]

__all__ += [
    "Gobble",
    "QFile",
    "QarFile",
    "check_all_files_crc32_info",
    "clean_up_qfile_map",
    "compute_crc32",
    "does_file_exist_qar",
    "does_file_exist_qar_sync_node",
    "does_regular_file_exist_qar",
    "does_regular_file_exist_qar_sync_node",
    "get_qar_multi_vol_max_size",
    "list_qar",
    "open_qar",
    "open_qar_info",
    "open_qfile",
    "open_qfile_str",
    "properly_truncate_qar_file",
    "qappend",
    "qappend_info",
    "qar_build_index",
    "qar_build_index_info",
    "qar_create",
    "qar_create_info",
    "qar_create_sync_node",
    "qar_extract",
    "qar_extract_info",
    "qar_extract_sync_node",
    "qcat",
    "qcat_bytes",
    "qcat_bytes_sync_node",
    "qcat_sync_node",
    "qcopy_file",
    "qcopy_file_info",
    "qcopy_file_sync_node",
    "qload_datatable",
    "qload_datatable_sync_node",
    "qtouch",
    "qtouch_info",
    "set_qar_multi_vol_max_size",
    "show_all_qfile",
]

# ----------------------------------

import ctypes
import os
import sys

flags = sys.getdlopenflags()
sys.setdlopenflags(flags | os.RTLD_GLOBAL)

lib_path = os.path.join(os.path.dirname(__file__), "lib/libqlat-utils.so")

if not os.path.isfile(lib_path):
    lib_path = os.path.join(os.path.dirname(__file__), "lib/libqlat-utils.dylib")

assert os.path.isfile(lib_path)

ctypes.CDLL(lib_path, mode=ctypes.RTLD_GLOBAL)

from .coordinate import *
from .cutils import *
from .lat_data import *
from .mat import *
from .qar import *
from .rng_state import *
from .timer import *
from .types import *

sys.setdlopenflags(flags)
