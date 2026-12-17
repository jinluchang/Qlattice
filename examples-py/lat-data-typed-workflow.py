#!/usr/bin/env python3

"""Labelled LatData tables through a small analysis-and-archiving workflow.\n
One analysis job keeps a handful of small labelled tables for a single
ensemble, each stored as the single ``LatData`` class with an explicit
``dtype``:\n
* ``correlator``: complex two-point function C(t, p) in double precision
  (``dtype=DataType.ComplexD``);
* ``monitor``: the same table downcast to complex single precision
  (``dtype=DataType.ComplexF``);
* ``profile``: a real single-precision per-momentum profile
  (``dtype=DataType.RealF``);
* ``charge_hist``: integer topological-charge histogram
  (``dtype=DataType.Int``);
* ``ledger``: configuration serial numbers (``dtype=DataType.Long``).\n
The tables are built from NumPy arrays, combined through writable NumPy views,
printed with ``show()``, stored with ``save()`` and read back
through ``load_lat_data`` (auto-inferred dtype), and serialized with
``save_str()`` / ``load_str()`` as an archive would do.
"""

import numpy as np

import qlat as q

TAU_LIST = [0, 1, 2, 3]
MOMENTA = ["p0", "p1"]
RESULTS_DIR = "results/lat-data-typed-workflow"

def make_correlator(noise_seed, noise_scale):
    """Return one noisy estimate of C(t, p) as a labelled complex table."""
    rs = q.RngState(noise_seed)
    arr = np.empty((len(TAU_LIST), len(MOMENTA)), dtype=np.complex128)
    for it, tau in enumerate(TAU_LIST):
        for ip in range(len(MOMENTA)):
            energy = 0.6 + 0.25 * ip
            value = (1.0 + 0.2j * (ip + 1)) * np.exp(-energy * tau)
            noise = noise_scale * (rs.g_rand_gen() + 1.0j * rs.g_rand_gen())
            arr[it, ip] = value + noise
    ld = q.LatData(dtype=q.DataType.ComplexD)
    ld.from_numpy(arr, dim_names=["t", "p"])
    ld.set_dim_name(0, "t", [f"t{tau}" for tau in TAU_LIST])
    ld.set_dim_name(1, "p", MOMENTA)
    return ld

def make_free_correlator():
    """Return the free-field baseline on the same labelled grid."""
    free = q.mk_lat_data(
        [
            ["t", len(TAU_LIST), [f"t{tau}" for tau in TAU_LIST]],
            ["p", len(MOMENTA), MOMENTA],
        ],
        dtype=q.DataType.ComplexD,
    )
    arr = np.empty((len(TAU_LIST), len(MOMENTA)), dtype=np.complex128)
    for it, tau in enumerate(TAU_LIST):
        for ip in range(len(MOMENTA)):
            energy = 0.6 + 0.25 * ip
            arr[it, ip] = (1.0 + 0.2j * (ip + 1)) * np.exp(-energy * tau)
    free.from_numpy(arr)
    return free

def save_and_load(ld, path):
    """Save a table on node 0, then load it on every rank with ``load_lat_data``."""
    ld.save(path)
    q.sync_node()
    loaded = q.load_lat_data(path)
    assert loaded.dtype == ld.dtype
    assert type(loaded) is type(ld)
    assert loaded.is_match(ld)
    assert loaded.info() == ld.info()
    assert np.array_equal(loaded.to_numpy(), ld.to_numpy())
    return loaded

q.begin_with_mpi()

num_node = q.get_num_node()
q.json_results_append(f"workflow: num_node = {num_node}")
q.json_results_append(f"workflow: tau = {TAU_LIST} momenta = {MOMENTA}")

# --- ComplexD correlator: average two noisy estimates, subtract the baseline ---
#
# The accumulator is allocated from the schema with mk_lat_data, filled through
# its writable NumPy view, and finally rotated by the analysis phase.
estimate_a = make_correlator("lat-data-typed-workflow/estimate-a", 0.02)
estimate_b = make_correlator("lat-data-typed-workflow/estimate-b", 0.02)
correlator = q.mk_lat_data(
    [
        ["t", len(TAU_LIST), [f"t{tau}" for tau in TAU_LIST]],
        ["p", len(MOMENTA), MOMENTA],
    ],
    dtype=q.DataType.ComplexD,
)
correlator_view = np.asarray(correlator)
correlator_view += np.asarray(estimate_a)
correlator_view += np.asarray(estimate_b)
correlator_view *= 0.5
correlator_view -= np.asarray(make_free_correlator())
correlator_view *= 1.0 + 0.5j
del correlator_view
assert correlator.is_match(estimate_a)
assert correlator.is_complex()
assert correlator.dim_names() == ["t", "p"]
assert correlator.dim_sizes() == [len(TAU_LIST), len(MOMENTA)]
assert correlator.dim_indices(0) == ["t0", "t1", "t2", "t3"]
assert correlator.dim_indices(1) == MOMENTA
assert correlator.dim_idx(1, "p1") == 1
q.json_results_append(
    f"correlator: dim_names={correlator.dim_names()} dim_sizes={correlator.dim_sizes()}"
)
q.json_results_append(
    f"correlator: dim_indices(0)={correlator.dim_indices(0)} dim_idx(1, 'p1')={correlator.dim_idx(1, 'p1')}"
)
q.json_results_append(
    f"correlator: is_complex={correlator.is_complex()} ndim={correlator.ndim()}"
)
q.json_results_append("correlator: qnorm", correlator.qnorm(), 1e-12)
noise_diff = estimate_a.copy()
noise_diff_view = np.asarray(noise_diff)
noise_diff_view -= np.asarray(estimate_b)
del noise_diff_view
q.json_results_append("noise residual: qnorm", noise_diff.qnorm(), 1e-12)

# show() renders the labelled table row by row, using the dimension metadata.
q.displayln_info(correlator.show())

# --- NumPy interop --------------------------------------------------------
#
# to_numpy() returns an owning copy; np.asarray() exposes a writable
# zero-copy view of the same buffer (a live view blocks shape changes).
snapshot = correlator.to_numpy()
assert snapshot.dtype == np.complex128
assert snapshot.shape == (len(TAU_LIST), len(MOMENTA))
old_value = snapshot[0, 0].copy()
snapshot[0, 0] = -999.0
is_copy = bool(correlator[0, 0] != -999.0)
view = np.asarray(correlator)
view[0, 0] = 0.0
is_view = bool(correlator[0, 0] == 0.0)
view[0, 0] = old_value
del view
assert is_copy and is_view
assert correlator[0, 0] == old_value
q.json_results_append(
    f"numpy: to_numpy dtype={snapshot.dtype} shape={snapshot.shape} copy={is_copy} writable_view={is_view}"
)

# --- DataType.ComplexF: single-precision monitor copy ---------------------
#
# The online monitor only keeps single precision: `astype` copies the
# ComplexD table into a new ComplexF object with the same metadata.
monitor = correlator.astype(q.DataType.ComplexF)
assert monitor.is_complex()
assert monitor.info() == correlator.info()
assert np.asarray(monitor).dtype == np.complex64
q.json_results_append(
    f"monitor: dtype={np.asarray(monitor).dtype} info_matches={monitor.info() == correlator.info()}"
)
# The sum of squared moduli is computed with NumPy in double precision.
monitor_norm = float(np.sum(np.abs(monitor.to_numpy().astype(np.complex128)) ** 2))
q.json_results_append("monitor: norm^2", monitor_norm, 1e-6)
monitor_loaded = save_and_load(monitor, f"{RESULTS_DIR}/monitor.latf")
q.json_results_append(
    f"monitor: load_lat_data dim_names={monitor_loaded.dim_names()} dim_indices(1)={monitor_loaded.dim_indices(1)} dtype={monitor_loaded.to_numpy().dtype}"
)

# --- DataType.RealF: real per-momentum profile ----------------------------
#
# A time-averaged magnitude profile is real-valued, so dtype=DataType.RealF is
# used; the object exposes a single-precision NumPy buffer with no hidden
# re-im dimension.
profile_arr = np.mean(np.abs(correlator.to_numpy()), axis=0).astype(np.float32)
profile = q.mk_lat_data([["p", len(MOMENTA), MOMENTA]], dtype=q.DataType.RealF)
profile.from_numpy(profile_arr)
assert not profile.is_complex()
assert profile.dim_names() == ["p"]
assert np.asarray(profile).dtype == np.float32
profile_loaded = save_and_load(profile, f"{RESULTS_DIR}/profile.latf")
assert not profile_loaded.is_complex()
q.json_results_append(
    f"profile: is_complex={profile_loaded.is_complex()} dtype={profile_loaded.to_numpy().dtype} dim_names={profile_loaded.dim_names()}"
)
q.json_results_append("profile: values", profile_loaded.to_numpy(), 1e-6)

# --- DataType.Int: integer topological-charge histogram -------------------
charges = [-2, -1, 0, 1, 2]
counts = np.array([4, 17, 35, 12, 3], dtype=np.int32)
charge_hist = q.mk_lat_data(
    [["Q", len(charges), [str(qv) for qv in charges]]], dtype=q.DataType.Int
)
charge_hist.from_numpy(counts)
assert not charge_hist.is_complex()
assert charge_hist.dim_names() == ["Q"]
assert charge_hist.dim_idx(0, "0") == 2
assert np.asarray(charge_hist).dtype == np.int32
charge_hist_loaded = save_and_load(charge_hist, f"{RESULTS_DIR}/charge_hist.lati")
q.json_results_append(
    f"charge_hist: dim_indices={charge_hist_loaded.dim_indices(0)} dim_idx(0, '0')={charge_hist_loaded.dim_idx(0, '0')} dtype={charge_hist_loaded.to_numpy().dtype}"
)
q.json_results_append(
    f"charge_hist: counts={charge_hist_loaded.to_numpy().tolist()} total={int(charge_hist_loaded.to_numpy().sum())}"
)

# --- DataType.Long: configuration serial-number ledger ---------------------
#
# Configuration serial numbers exceed the 32-bit range, so the ledger uses the
# DataType.Long dtype.
ledger_ids = np.array([3_000_000_000, 3_000_250_000, 3_000_500_000], dtype=np.int64)
ledger = q.mk_lat_data(
    [["cfg", len(ledger_ids), ["cfg-a", "cfg-b", "cfg-c"]]], dtype=q.DataType.Long
)
ledger.from_numpy(ledger_ids)
assert not ledger.is_complex()
assert ledger.dim_names() == ["cfg"]
assert np.asarray(ledger).dtype == np.int64
ledger_loaded = save_and_load(ledger, f"{RESULTS_DIR}/ledger.latl")
q.json_results_append(
    f"ledger: dim_indices={ledger_loaded.dim_indices(0)} dtype={ledger_loaded.to_numpy().dtype}"
)
q.json_results_append(
    f"ledger: ids={ledger_loaded.to_numpy().tolist()} first_gt_Int={bool(ledger_loaded.to_numpy()[0] > np.iinfo(np.int32).max)}"
)

# --- Serialization: save_str() / load_str() archive round-trips -----------
#
# Every table serializes to a self-describing byte string, as an analysis job
# would store in a QAR archive or pass to a worker process.
tables = [
    ("correlator", correlator),
    ("monitor", monitor),
    ("profile", profile),
    ("charge_hist", charge_hist),
    ("ledger", ledger),
]
for name, table in tables:
    content = table.save_str()
    restored = q.LatData()
    restored.load_str(content)
    assert restored.is_match(table)
    assert restored.info() == table.info()
    assert np.array_equal(restored.to_numpy(), table.to_numpy())
    header = content.split(b"\n", 1)[0].decode()
    assert header.startswith("#!/usr/bin/env lat-io-")
    q.json_results_append(f"archive: {name} header={header} bytes={len(content)}")

q.check_all_files_crc32_info("results")

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-12)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")
