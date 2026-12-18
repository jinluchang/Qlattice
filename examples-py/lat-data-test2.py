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
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append("lat-data-test2: v0 qnorm", ld.qnorm())
q.json_results_append(f"lat-data-test2: v0 ndim={ld.ndim()}")
q.json_results_append(f"lat-data-test2: v0 dim_sizes={ld.dim_sizes()}")
q.json_results_append(
    f"lat-data-test2: v0 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v0 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
q.json_results_append(
    "lat-data-test2: v0 data_sig rs1", q.get_data_sig(ld, rs.split("1")), 1e-14
)
ld_view = np.asarray(ld)
ld_view[...] = 0
del ld_view
q.json_results_append(
    f"lat-data-test2: v1 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v1 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v1.lat")
ld = q.load_lat_data("results/v1.lat")
q.json_results_append(
    f"lat-data-test2: v2 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v2 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append(
    "lat-data-test2: v3 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
q.json_results_append(
    f"lat-data-test2: v3 info={ld.info()} is_complex={ld.is_complex()}"
)
ld.save("results/v3.lat")
ld = q.load_lat_data("results/v3.lat")
q.json_results_append(
    f"lat-data-test2: v4 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v4 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
arr = ld.to_numpy()
ld.from_numpy(arr)
q.json_results_append(
    "lat-data-test2: v5 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
q.json_results_append(
    f"lat-data-test2: v5 info={ld.info()} is_complex={ld.is_complex()}"
)

ld = q.mk_lat_data(info_list, dtype=q.DataType.RealD)
q.json_results_append(
    f"lat-data-test2: v6 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v6 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v6.lat")
ld = q.load_lat_data("results/v6.lat")
q.json_results_append(
    f"lat-data-test2: v7 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v7 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append(
    f"lat-data-test2: v8 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v8 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v8.lat")
ld = q.load_lat_data("results/v8.lat")
arr = ld.to_numpy()
ld.from_numpy(arr, dtype=q.DataType.RealD)
q.json_results_append(
    "lat-data-test2: v9 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
q.json_results_append(
    f"lat-data-test2: v9 info={ld.info()} is_complex={ld.is_complex()}"
)

info_list = [
    [
        "dim",
        3,
        [
            "a",
            "b",
            "c",
        ],
    ],
]

ld = q.mk_lat_data(info_list)
q.json_results_append(
    f"lat-data-test2: v10 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v10 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append(
    f"lat-data-test2: v11 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v11 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v11.lat")
ld = q.load_lat_data("results/v11.lat")
arr = ld.to_numpy()
ld.from_numpy(arr)
q.json_results_append(
    f"lat-data-test2: v12 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v12 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)

ld = q.mk_lat_data(info_list, dtype=q.DataType.RealD)
q.json_results_append(
    f"lat-data-test2: v13 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v13 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v13.lat")
ld = q.load_lat_data("results/v13.lat")
arr = ld.to_numpy()
ld.from_numpy(arr, dtype=q.DataType.RealD)
q.json_results_append(
    f"lat-data-test2: v14 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v14 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)

info_list = []

ld = q.mk_lat_data(info_list)
q.json_results_append(
    f"lat-data-test2: v15 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v15 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append(
    f"lat-data-test2: v16 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v16 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v16.lat")
ld = q.load_lat_data("results/v16.lat")
arr = ld.to_numpy()
ld.from_numpy(arr)
q.json_results_append(
    f"lat-data-test2: v17 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v17 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)

ld = q.mk_lat_data(info_list, dtype=q.DataType.RealD)
q.json_results_append(
    f"lat-data-test2: v18 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v18 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld_view = np.asarray(ld).ravel().view(np.float64)
ld_view[...] = rs.copy().g_rand_arr(ld_view.shape)
del ld_view
q.json_results_append(
    f"lat-data-test2: v19 info={ld.info()} is_complex={ld.is_complex()}"
)
q.json_results_append(
    "lat-data-test2: v19 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
ld.save("results/v19.lat")
ld = q.load_lat_data("results/v19.lat")
arr = ld.to_numpy()
ld.from_numpy(arr, dtype=q.DataType.RealD)
q.json_results_append(
    "lat-data-test2: v20 data_sig", q.get_data_sig(ld, rs.copy()), 1e-14
)
q.json_results_append(
    f"lat-data-test2: v20 info={ld.info()} is_complex={ld.is_complex()}"
)

q.check_all_files_crc32_info("results")

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-14)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")
