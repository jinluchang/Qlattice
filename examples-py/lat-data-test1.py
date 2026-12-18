#!/usr/bin/env python3

import numpy as np

import qlat as q

q.begin_with_mpi()

ld = q.LatData()

dim_sizes = [
    2,
    4,
    3,
]

ld.set_dim_sizes(dim_sizes)
ld.set_dim_name(0, "index0", ["u", "d"])
ld.set_dim_name(1, "index1")
ld.set_dim_name(2, "index2")

ld_view = np.asarray(ld)
ld_view[...] = 0
del ld_view

q.json_results_append(f"lat-data-test1: ld ndim={ld.ndim()}")
q.json_results_append(f"lat-data-test1: ld dim_sizes={ld.dim_sizes()}")
for dim in range(ld.ndim()):
    q.json_results_append(
        f"lat-data-test1: ld dim_name {dim} {ld.dim_name(dim)} {ld.dim_indices(dim)}"
    )

for i0 in range(dim_sizes[0]):
    for i1 in range(dim_sizes[1]):
        for i2 in range(dim_sizes[2]):
            ld[
                (
                    i0,
                    i1,
                    i2,
                )
            ] = 1e6 + i0 * 1e4 + i1 * 1e2 + i2

q.displayln_info("ld:")
q.displayln_info(ld.show())

q.json_results_append("ld.qnorm", ld.qnorm())

ld[
    (
        0,
        1,
    )
] = [i * 3 + i * 1j for i in range(3)]

q.json_results_append(
    "lat-data-test1: ld[(0,)] values",
    np.array([x.real for x in np.asarray(ld[(0,)]).ravel()]),
)
q.json_results_append(
    "lat-data-test1: ld[(0,)] sig",
    q.get_data_sig(np.asarray(ld[(0,)]), q.RngState("ld0")),
)
q.json_results_append(
    "lat-data-test1: ld[(1,2)] values",
    np.array([x.real for x in np.asarray(ld[(1, 2)]).ravel()]),
)
q.json_results_append(
    "lat-data-test1: ld[(1,2)] sig",
    q.get_data_sig(np.asarray(ld[(1, 2)]), q.RngState("ld12")),
)

ld.save("results/test.lat")

ld = q.LatData()
ld.load("results/test.lat")
q.json_results_append(
    "lat-data-test1: ld[(1,3)] values",
    np.array([x.real for x in np.asarray(ld[(1, 3)]).ravel()]),
)
q.json_results_append(
    "lat-data-test1: ld[(1,3)] sig",
    q.get_data_sig(np.asarray(ld[(1, 3)]), q.RngState("ld13")),
)

ld1 = ld.copy()
ld1_view = np.asarray(ld1)
ld1_view += ld1_view
ld1_view *= 0.5
ld1_view -= np.asarray(ld)
del ld1_view
q.displayln_info(ld1.show())
q.json_results_append("lat-data-test1: ld1 qnorm", ld1.qnorm())

q.displayln_info(ld.to_list())

ld1.from_list(ld.to_list())

q.displayln_info(ld1.show())
q.json_results_append("lat-data-test1: ld1 from_list qnorm", ld1.qnorm())

q.check_all_files_crc32_info("results")

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-14)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")
