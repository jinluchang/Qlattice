#!/usr/bin/env python3

import numpy as np

import qlat as q

q.begin_with_mpi()

rs = q.RngState("test")

info_list = [
    [
        "dim1",
        4,
    ],
    [
        "dim2 name",
        3,
    ],
    [
        "dim3",
        2,
        [
            "u",
            "d",
        ],
    ],
    [
        "dim4",
        5,
    ],
]

ld = q.mk_lat_data(info_list)

q.displayln_info(ld.info())

ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view

arr = ld.to_numpy()

if q.get_id_node() == 0:
    ld.save("results/ld.lat")
q.sync_node()

ld = q.LatData()

ld.load("results/ld.lat")

assert q.qnorm(np.asarray(ld) - arr) == 0
q.json_results_append("lat-data: ld roundtrip", float(q.qnorm(np.asarray(ld) - arr)))

ld1 = q.load_lat_data("results/ld.lat")

assert q.qnorm(np.asarray(ld1) - arr) == 0
q.json_results_append("lat-data: ld1 roundtrip", float(q.qnorm(np.asarray(ld1) - arr)))

ld1 = q.mk_lat_data(info_list, dtype=q.DataType.ComplexF)

q.displayln_info(ld1.info())

ld1.from_numpy(ld.to_numpy())

arr1 = ld1.to_numpy()

if q.get_id_node() == 0:
    ld1.save("results/ld1.latf")
q.sync_node()

ld1 = q.load_lat_data("results/ld1.latf")

assert ld1.dtype == q.DataType.ComplexF
assert q.qnorm(np.asarray(ld1) - arr1) == 0
q.json_results_append(
    "lat-data: ld1f roundtrip", float(q.qnorm(np.asarray(ld1) - arr1))
)

ld2 = q.mk_lat_data(info_list, dtype=q.DataType.Long)
arr2 = ld2[:]
arr2.ravel()[:] = np.arange(len(arr2.ravel()))

if q.get_id_node() == 0:
    ld2.save("results/ld2.latl")
q.sync_node()

ld2 = q.load_lat_data("results/ld2.latl")

assert ld2.dtype == q.DataType.Long
assert q.qnorm(ld2[:] - arr2) == 0
q.json_results_append("lat-data: ld2 roundtrip", float(q.qnorm(ld2[:] - arr2)))

ld3 = q.mk_lat_data(info_list, dtype=q.DataType.Int)
arr3 = ld3[:]
arr3.ravel()[:] = np.arange(len(arr3.ravel()))

if q.get_id_node() == 0:
    ld3.save("results/ld3.latl")
q.sync_node()

ld3 = q.load_lat_data("results/ld3.latl")

assert ld3.dtype == q.DataType.Int
assert q.qnorm(ld3[:] - arr3) == 0
q.json_results_append("lat-data: ld3 roundtrip", float(q.qnorm(ld3[:] - arr3)))

q.check_all_files_crc32_info("results")

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-14)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")
