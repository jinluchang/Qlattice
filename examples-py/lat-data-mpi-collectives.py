#!/usr/bin/env python3

"""MPI collectives on labelled LatData tables.\n
Each rank contributes a local table; ``glb_sum`` / ``glb_sum_in_place``
combine the contributions over the job, and ``bcast(root)`` distributes one
table owned by an arbitrary root (here the last node, a non-zero root when
running on more than one rank).  The example exercises all four numeric
layouts: complex double (``LatData``), real float32 (``LatDataRealF``), int32
(``LatDataInt``) and int64 (``LatDataLong``).
"""

import numpy as np

import qlat as q

TAU_LIST = [0, 1, 2]
CHANNELS = ["ch0", "ch1"]
INFO_LIST = [["t", len(TAU_LIST), [f"t{t}" for t in TAU_LIST]], ["ch", 2, CHANNELS]]

def make_table(lat_data_cls, arr, is_complex):
    """Build a labelled table of ``lat_data_cls`` from a NumPy array."""
    ld = lat_data_cls()
    ld.set_info(INFO_LIST, is_complex=is_complex)
    ld.from_numpy(arr)
    return ld

def bcast_from_root(bcast_ld, baseline_ld, root):
    """Fill ``bcast_ld`` only on ``root``, broadcast it, and check the result."""
    if q.get_id_node() == root:
        bcast_ld @= baseline_ld
    else:
        assert bcast_ld.ndim() == 0
    ret = bcast_ld.bcast(root)
    assert ret is bcast_ld
    assert bcast_ld.info() == baseline_ld.info()
    assert np.array_equal(bcast_ld.to_numpy(), baseline_ld.to_numpy())
    return bcast_ld

q.begin_with_mpi()

id_node = q.get_id_node()
num_node = q.get_num_node()
# The last node owns the calibration/reference table, so the broadcast uses a
# non-zero root whenever the job has more than one rank.
root = num_node - 1
rank_sum = num_node * (num_node + 1) // 2
q.json_results_append(f"mpi: num_node={num_node} bcast_root={root}")

# --- glb_sum RealD: complex per-rank correlator contributions -------------
local_rd_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.complex128)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        local_rd_arr[it, ic] = (it + 1) + 0.25j * (id_node + 1) * (ic + 1)
local_rd = make_table(q.LatData, local_rd_arr, True)
reduced_rd = local_rd.glb_sum()
expected_rd = np.empty_like(local_rd_arr)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        expected_rd[it, ic] = num_node * (it + 1) + 0.25j * rank_sum * (ic + 1)
assert np.array_equal(reduced_rd.to_numpy(), expected_rd)
# glb_sum() works on a copy and leaves the rank-local table alone.
assert np.array_equal(local_rd.to_numpy(), local_rd_arr)
assert reduced_rd.info() == local_rd.info()
q.json_results_append(f"glb_sum RealD: rank_sum={rank_sum}")
q.json_results_append("glb_sum RealD: real part", reduced_rd.to_numpy().real, 1e-12)
q.json_results_append("glb_sum RealD: imag part", reduced_rd.to_numpy().imag, 1e-12)

# --- glb_sum_in_place RealF: real float32 per-rank contributions ----------
local_rf_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.float32)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        local_rf_arr[it, ic] = 0.25 * (it + 1) * (id_node + 1) * (ic + 1)
local_rf = make_table(q.LatDataRealF, local_rf_arr, False)
reduced_rf = local_rf.copy()
ret = reduced_rf.glb_sum_in_place()
assert ret is reduced_rf
expected_rf = np.empty_like(local_rf_arr)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        expected_rf[it, ic] = 0.25 * (it + 1) * rank_sum * (ic + 1)
assert np.array_equal(reduced_rf.to_numpy(), expected_rf)
assert np.array_equal(local_rf.to_numpy(), local_rf_arr)
assert reduced_rf.info() == local_rf.info()
q.json_results_append(
    f"glb_sum_in_place RealF: dtype={reduced_rf.to_numpy().dtype} original_untouched={np.array_equal(local_rf.to_numpy(), local_rf_arr)}"
)
q.json_results_append("glb_sum_in_place RealF: data", reduced_rf.to_numpy(), 1e-6)

# --- glb_sum Int: per-rank accepted-count histogram -----------------------
local_int_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.int32)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        local_int_arr[it, ic] = (it + 1) * 10 + (ic + 1) * (id_node + 1)
local_int = make_table(q.LatDataInt, local_int_arr, False)
reduced_int = local_int.glb_sum()
expected_int = np.empty_like(local_int_arr)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        expected_int[it, ic] = num_node * (it + 1) * 10 + (ic + 1) * rank_sum
assert np.array_equal(reduced_int.to_numpy(), expected_int)
assert np.array_equal(local_int.to_numpy(), local_int_arr)
assert reduced_int.info() == local_int.info()
q.json_results_append(
    f"glb_sum Int: dtype={reduced_int.to_numpy().dtype} values={reduced_int.to_numpy().tolist()} total={int(reduced_int.to_numpy().sum())}"
)

# --- glb_sum Long: per-rank large update counters -------------------------
local_long_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.int64)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        local_long_arr[it, ic] = (1 << 40) * (id_node + 1) + 100 * (it + 1) + (ic + 1)
local_long = make_table(q.LatDataLong, local_long_arr, False)
reduced_long = local_long.glb_sum()
expected_long = np.empty_like(local_long_arr)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        expected_long[it, ic] = (1 << 40) * rank_sum + num_node * (
            100 * (it + 1) + (ic + 1)
        )
assert np.array_equal(reduced_long.to_numpy(), expected_long)
assert np.array_equal(local_long.to_numpy(), local_long_arr)
assert reduced_long.info() == local_long.info()
q.json_results_append(
    f"glb_sum Long: dtype={reduced_long.to_numpy().dtype} values={reduced_long.to_numpy().tolist()}"
)

# --- bcast from a non-zero root: calibration tables -----------------------
#
# Each baseline is built identically on every rank only to check the received
# table; the table being broadcast is filled on `root` alone and starts empty
# on the other ranks.
baseline_rd_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.complex128)
baseline_rf_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.float32)
baseline_int_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.int32)
baseline_long_arr = np.empty((len(TAU_LIST), len(CHANNELS)), dtype=np.int64)
for it in range(len(TAU_LIST)):
    for ic in range(len(CHANNELS)):
        baseline_rd_arr[it, ic] = 0.5 * (it + 1) + 0.25j * (ic + 1)
        baseline_rf_arr[it, ic] = 0.5 * (it + 1) + 0.25 * (ic + 1)
        baseline_int_arr[it, ic] = 10 * (it + 1) + (ic + 1)
        baseline_long_arr[it, ic] = (1 << 40) + 100 * (it + 1) + (ic + 1)
baseline_rd = make_table(q.LatData, baseline_rd_arr, True)
bcast_rd = q.LatData()
bcast_from_root(bcast_rd, baseline_rd, root)
q.json_results_append("bcast RealD: qnorm", bcast_rd.qnorm(), 1e-12)
baseline_rf = make_table(q.LatDataRealF, baseline_rf_arr, False)
bcast_rf = q.LatDataRealF()
bcast_from_root(bcast_rf, baseline_rf, root)
q.json_results_append("bcast RealF: data", bcast_rf.to_numpy(), 1e-6)
baseline_int = make_table(q.LatDataInt, baseline_int_arr, False)
bcast_int = q.LatDataInt()
bcast_from_root(bcast_int, baseline_int, root)
q.json_results_append(
    f"bcast Int: values={bcast_int.to_numpy().tolist()} dtype={bcast_int.to_numpy().dtype}"
)
baseline_long = make_table(q.LatDataLong, baseline_long_arr, False)
bcast_long = q.LatDataLong()
bcast_from_root(bcast_long, baseline_long, root)
q.json_results_append(
    f"bcast Long: values={bcast_long.to_numpy().tolist()} dtype={bcast_long.to_numpy().dtype}"
)

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-12)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")
