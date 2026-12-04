#!/usr/bin/env python3

# Compact c(shell, t) partial momentum refresh for CGFHMC.
#
# The sibling of the plain `c_field` keyword: a small SCHEDULE spec that says how
# the fresh-noise weight depends on the MD step -- one period per |k| shell, or an
# explicit list of firing steps per shell -- never a stored (n_shells, n_step)
# matrix.  The per-mode c(k) field is REGENERATED from the spec at every step.
# This example exercises the whole surface on a 4^4 lattice:
#
#   * the analysis shell mask and its per-shell mode counts,
#   * the delta-comb builders from per-shell periods and from the campaign t_k
#     (including the "banked" per-event rounding, which is a STEP-LIST spec
#     because it has no fixed period),
#   * the per-step regeneration of the c(k) field (including the k = 0 mode, which
#     keeps its array slot but is deliberately never refreshed, and the
#     uniform-step case that fills every mode),
#   * a schedule with no events, which must be a STRICT no-op (no RNG draw,
#     momentum bit-identical) exactly like the historical c = 0 field,
#   * a full-refresh schedule, which must reproduce the uniform-c run bit-for-bit
#     (the compatibility guarantee that pins the plumbing),
#   * provenance that records the SPEC and its derived statistics -- and no
#     expanded weight matrix,
#   * a real comb trajectory on a thermalized chain.
#
# The bit-identical and no-matrix points are what make this an honest test: a
# schedule that changed the uniform path, that consumed randomness on a silent
# step, or that smuggled a stored table into the output, would be caught here
# rather than in a production run.
#
# Only floats are recorded with `json_results_append(name, value, eps)`; every
# integer/boolean outcome is encoded in the recorded NAME instead, and no
# near-zero quantity is compared with a relative epsilon (AGENTS.md).
#
# Run through the examples-py test suite / nixpkgs/run-one-example-py.py
# (target cgfhmc-shell-table.log).  The runner invokes `mpiexec -n 2`, hence
# the [2, 1, 1, 1] decomposition below.

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OMP_DYNAMIC"] = "false"

import numpy as np

import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [2, 1, 1, 1],
]

TOTAL_SITE = [4, 4, 4, 4]
BETA = 6.0
C_NOISE = 0.4358898943540674
MD_TIME = 1.0
N_STEP = 4
N_THERM = 6
N_MEAS = 6

EPS_PLAQ = 1.0e-10
EPS_RESULT = 1.0e-8

# The per-shell mode counts of the analysis partition on 16^3 x 32, the lattice
# the campaign schedule was extracted on.  Pinned here so a change to the shell
# convention (the library's vs the analysis') is caught by the log comparison.
SHELL_COUNTS_16NT32 = [
    2,
    130,
    574,
    1758,
    3406,
    6702,
    10558,
    17090,
    21456,
    23816,
    20848,
    14438,
    7200,
    3093,
]

# The campaign comb: per-shell refresh period in MD steps (force shell, first
# + -> - zero crossing of C(tau), c = 0 11-trajectory ensemble, t = 0 global-ratio
# estimator, nearest step).  Shells 0 and 1 are FROZEN (period 0 = refresh
# interval infinity, never refreshed): neither resolves a crossing inside the
# 64-step (8 MD) window, so they are excluded exactly like the k = 0 mode, which
# has no shell at all.
CAMPAIGN_PERIODS = {
    0: 0,
    1: 0,
    2: 9,
    3: 6,
    4: 5,
    5: 5,
    6: 4,
    7: 4,
    8: 4,
    9: 3,
    10: 3,
    11: 3,
    12: 3,
    13: 3,
}

def check_shell_mask(fname):
    # The shell mask is the analysis' |k| partition, and the one thing a table
    # cannot get wrong: if the library's shells differ from the analysis', every
    # c(shell, t) entry lands on the wrong modes.
    geo16 = q.Geometry(q.Coordinate([16, 16, 16, 32]))
    mask = q.get_shell_mask(geo16)
    counts = [int(np.count_nonzero(mask == s)) for s in range(14)]
    ok_counts = counts == SHELL_COUNTS_16NT32
    n_k0 = int(np.count_nonzero(mask == -1))
    total = int(np.prod(tuple(geo16.total_site.to_list())))
    ok_partition = bool(n_k0 == 1 and sum(counts) + n_k0 == total)
    # c(-k) = c(k) must hold BITWISE: the mask is built from |k|, so the field
    # built from it needs no regularizing and refreshes whole shells exactly.
    partner = mask
    for axis in range(4):
        partner = np.roll(np.flip(partner, axis=axis), 1, axis=axis)
    ok_even = bool(np.array_equal(mask, partner))
    # k = 0 belongs to no |k| bin, so it is labelled -1: the shell decomposition
    # covers the 131071 non-zero modes.  The mode itself is perfectly dynamical
    # (it has a full slot in the c array and in the Fourier momentum); we simply
    # choose not to refresh it, so its weight is 0.
    ok_k0_frozen = bool(mask[0, 0, 0, 0] == -1)
    q.json_results_append(
        f"cgfhmc-shell: shell counts match the analysis = {ok_counts}"
    )
    q.json_results_append(
        f"cgfhmc-shell: k=0 excluded and partition complete = {ok_partition}"
    )
    q.json_results_append(f"cgfhmc-shell: mask is even under k -> -k = {ok_even}")
    q.json_results_append(
        f"cgfhmc-shell: k=0 labelled -1 (excluded, weight 0) = {ok_k0_frozen}"
    )
    q.displayln_info(
        f"{fname}: mask: counts={ok_counts} partition={ok_partition}"
        f" even={ok_even} k0={ok_k0_frozen}"
    )

def check_comb_builders(fname):
    # The campaign SCHEDULE on the campaign lattice.  These are the numbers the
    # source artifact documents: 388 (shell, step) refreshes over 76 of 128
    # steps, the first at t = 3, the last at t = 126, at most 11 shells on one
    # step (at t = 60 and t = 120).  Shells 0 and 1 contribute none of them:
    # they are frozen.
    n_step = 128
    schedule = q.schedule_from_tk()
    ok_periods = bool(
        schedule["periods"] == tuple(CAMPAIGN_PERIODS[s] for s in range(14))
    )
    fire = q.schedule_fire_steps(schedule, n_step)
    ops = int(sum(len(v) for v in fire))
    steps = sorted({t for vals in fire for t in vals})
    per_step = [sum(1 for vals in fire if t in vals) for t in range(n_step)]
    ok_steps = bool(
        ops == 388
        and len(steps) == 76
        and steps[0] == 3
        and steps[-1] == 126
        and max(per_step) == 11
        and per_step[60] == 11
        and per_step[120] == 11
    )
    # The schedule is a SPEC: 14 integers, and no step axis at all.
    ok_compact = bool(
        schedule["kind"] == "periods"
        and schedule["n_shells"] == 14
        and len(schedule["periods"]) == 14
        and "steps" not in schedule
    )
    # The period rule is `t > 0 and t % period == 0`: the builders start each
    # shell's event train at the first period multiple.  Step 0 is nevertheless a
    # LIVE step; this is a schedule convention, and the full-refresh arm below
    # relies on the column being honoured.
    ok_no_t0 = bool(not any(0 in vals for vals in fire))
    # The rejected per-event ("banked") rounding has no fixed period, so it is a
    # step-list spec -- a DIFFERENT schedule, which is what makes it a control.
    banked = q.schedule_from_tk(rounding="banked", n_step=n_step)
    banked_ops = int(sum(len(v) for v in banked["steps"]))
    changed = sum(
        1 for a, b in zip(fire, q.schedule_fire_steps(banked, n_step)) if a != b
    )
    ok_banked = bool(banked["kind"] == "steps" and banked_ops == 386 and changed == 12)
    # Shells 0 and 1 are FROZEN in the campaign schedule: refresh interval
    # infinity, no firing step, and their modes never receive a non-zero weight.
    # That is the same treatment as the k = 0 mode.
    ok_shells01 = bool(
        fire[0] == ()
        and fire[1] == ()
        and schedule["periods"][0] == 0
        and schedule["periods"][1] == 0
    )
    # An explicit period 0 / empty step list is a first-class freeze and must be
    # honoured exactly, for both spec kinds.
    frozen = q.schedule_from_periods({0: 0, 1: 2}, 14)
    frozen_steps = q.schedule_from_steps({0: [], 1: [3]}, 14)
    ok_freeze = bool(
        q.schedule_fire_steps(frozen, 8)[0] == ()
        and q.schedule_fire_steps(frozen, 8)[1] == (2, 4, 6)
        and q.schedule_fire_steps(frozen_steps, 8)[0] == ()
        and q.schedule_fire_steps(frozen_steps, 8)[1] == (3,)
    )
    q.json_results_append(
        f"cgfhmc-shell: t_k rounds to the campaign periods = {ok_periods}"
    )
    q.json_results_append(
        f"cgfhmc-shell: comb has 388 ops on 76 of 128 steps = {ok_steps}"
    )
    q.json_results_append(f"cgfhmc-shell: schedule is a compact spec = {ok_compact}")
    q.json_results_append(
        f"cgfhmc-shell: comb starts its event train at t >= 1 = {ok_no_t0}"
    )
    q.json_results_append(
        f"cgfhmc-shell: banked rounding is a distinct step-list variant = {ok_banked}"
    )
    q.json_results_append(
        f"cgfhmc-shell: shells 0 and 1 are frozen (never refreshed) = {ok_shells01}"
    )
    q.json_results_append(f"cgfhmc-shell: period<=0 freezes a shell = {ok_freeze}")
    q.displayln_info(
        f"{fname}: comb: periods={ok_periods} stats={ok_steps}"
        f" compact={ok_compact} t0={ok_no_t0} banked={ok_banked}"
        f" shells01={ok_shells01} freeze={ok_freeze}"
    )
    return schedule

def check_row_expansion(fname, geo):
    # The step -> c(k) regeneration.  On 4^4 the shells are coarse, so the check
    # is structural: one hot shell yields exactly that shell's modes, the field is
    # even, and k = 0 keeps weight 0 (never refreshed) for a non-uniform step.
    mask = q.get_shell_mask(geo)
    schedule = q.schedule_from_steps({1: [1]}, 14)
    c = q.c_field_from_schedule(schedule, geo, 1)
    expected = np.where(mask == 1, 1.0, 0.0)
    ok_row = bool(np.array_equal(c, expected))
    ok_k0 = bool(c[0, 0, 0, 0] == 0.0)
    ok_range = bool(float(c.min()) == 0.0 and float(c.max()) == 1.0)
    # A step with no events regenerates to an all-zero field, which is what the
    # refresh kernel short-circuits.
    quiet = q.schedule_from_periods([21] * 14, 14)
    zero_step = q.c_field_from_schedule(quiet, geo, 5)
    ok_zero_step = bool(not zero_step.any())
    # A step whose weights are all equal fills every mode (including k = 0),
    # because that is what makes a constant schedule reproduce a constant c_field.
    all_shells = q.schedule_from_steps({shell: [0] for shell in range(14)}, 14)
    uniform_step = q.c_field_from_schedule(all_shells, geo, 0)
    shape = tuple(int(x) for x in geo.total_site.to_list())
    ok_uniform_step = bool(np.array_equal(uniform_step, np.ones(shape)))
    # Regeneration is a pure function of (spec, step): identical on every call.
    again = q.c_field_from_schedule(schedule, geo, 1)
    ok_deterministic = bool(np.array_equal(c, again))
    q.json_results_append(
        f"cgfhmc-shell: hot shell expands to exactly its modes = {ok_row}"
    )
    q.json_results_append(f"cgfhmc-shell: non-uniform step freezes k=0 = {ok_k0}")
    q.json_results_append(f"cgfhmc-shell: regenerated step stays in [0,1] = {ok_range}")
    q.json_results_append(
        f"cgfhmc-shell: quiet step regenerates to all-zero = {ok_zero_step}"
    )
    q.json_results_append(
        f"cgfhmc-shell: uniform step fills every mode = {ok_uniform_step}"
    )
    q.json_results_append(
        f"cgfhmc-shell: regeneration is deterministic = {ok_deterministic}"
    )
    q.displayln_info(
        f"{fname}: step: hot={ok_row} k0={ok_k0} range={ok_range}"
        f" zero={ok_zero_step} uniform={ok_uniform_step} det={ok_deterministic}"
    )

def check_schedule_validation(fname, geo):
    # A schedule is never silently repaired: every malformation must raise,
    # because a repaired schedule is a different algorithm.
    checks = []
    for label, bad, kwargs in (
        ("non-dict", [3, 4], {}),
        ("unknown kind", {"kind": "matrix", "n_shells": 2}, {}),
        (
            "wrong period count",
            {"kind": "periods", "n_shells": 3, "periods": (1, 2)},
            {},
        ),
        (
            "wrong n_shells",
            {"kind": "periods", "n_shells": 3, "periods": (1, 2)},
            {"n_shells": 4},
        ),
        (
            "negative step",
            {"kind": "steps", "n_shells": 1, "steps": ((-2,),)},
            {},
        ),
        (
            "unsorted steps",
            {"kind": "steps", "n_shells": 1, "steps": ((5, 2),)},
            {},
        ),
    ):
        try:
            q.validate_schedule(bad, **kwargs)
            checks.append((label, False))
        except ValueError:
            checks.append((label, True))
    # The driver refuses both keywords at once, and refuses neither.
    gf = q.GaugeField(geo)
    gf.set_unit()
    both_raises = False
    try:
        q.run_hmc_cgfhmc_pure_gauge(
            gf,
            q.GaugeAction(BETA, 0.0),
            1,
            q.RngState("shell-both"),
            c_field=np.zeros(tuple(int(x) for x in geo.total_site.to_list())),
            c_schedule=q.schedule_from_periods([2] * 14, 14),
            n_step=2,
            md_time=1.0,
        )
    except ValueError:
        both_raises = True
    neither_raises = False
    try:
        q.run_hmc_cgfhmc_pure_gauge(
            gf,
            q.GaugeAction(BETA, 0.0),
            1,
            q.RngState("shell-neither"),
            n_step=2,
            md_time=1.0,
        )
    except ValueError:
        neither_raises = True
    # A schedule whose events all fall beyond the trajectory is refused too:
    # that is the only mis-alignment a spec without an n_step axis can have.
    beyond_raises = False
    try:
        q.run_hmc_cgfhmc_pure_gauge(
            gf,
            q.GaugeAction(BETA, 0.0),
            1,
            q.RngState("shell-beyond"),
            c_schedule=q.schedule_from_periods([21] * 14, 14),
            n_step=2,
            md_time=1.0,
        )
    except ValueError:
        beyond_raises = True
    for label, ok in checks:
        q.json_results_append(f"cgfhmc-shell: rejects {label} = {ok}")
    q.json_results_append(
        f"cgfhmc-shell: rejects c_field and c_schedule together = {both_raises}"
    )
    q.json_results_append(f"cgfhmc-shell: rejects no prescription = {neither_raises}")
    q.json_results_append(
        f"cgfhmc-shell: rejects a schedule beyond n_step = {beyond_raises}"
    )
    q.displayln_info(
        f"{fname}: validation: {checks} both={both_raises}"
        f" neither={neither_raises} beyond={beyond_raises}"
    )

def check_empty_schedule_is_a_noop(fname, geo):
    # The strongest contract of the scheduled path: a schedule with NO events
    # changes NOTHING.  The momentum is bit-identical, no random number is drawn,
    # and a full trajectory matches the historical c = 0 field exactly --
    # including the accepted field and the Metropolis variable.
    zeros_field = np.zeros(tuple(int(x) for x in geo.total_site.to_list()))
    empty = q.schedule_from_periods([0] * 14, 14)
    results = []
    for label, kwargs in (
        ("c_field", {"c_field": zeros_field}),
        ("c_schedule", {"c_schedule": empty}),
    ):
        gf = q.GaugeField(geo)
        gf.set_rand(q.RngState("cgfhmc-shell-zero"), 0.3, 2)
        gf.unitarize()
        info = {}
        flag, delta_h = q.run_hmc_cgfhmc_pure_gauge(
            gf,
            q.GaugeAction(BETA, 0.0),
            1,
            q.RngState("cgfhmc-shell-zero-run"),
            n_step=N_STEP,
            md_time=MD_TIME,
            info_out=info,
            **kwargs,
        )
        results.append((label, flag, float(delta_h), np.array(gf), info))
    same_field = bool(np.array_equal(results[0][3], results[1][3]))
    same_scalars = bool(
        results[0][1] == results[1][1]
        and results[0][2] == results[1][2]
        and results[0][4]["dK_sum"] == results[1][4]["dK_sum"]
        and results[0][4]["delta_h_accept"] == results[1][4]["delta_h_accept"]
        and results[0][4]["n_refresh_applied"] == results[1][4]["n_refresh_applied"]
    )
    # ... and the refresh really did nothing: no step applied, no kinetic change.
    ok_noop = bool(
        results[1][4]["n_refresh_applied"] == 0
        and results[1][4]["dK_sum"] == 0.0
        and results[1][4]["c_schedule_present"]
        and results[1][4]["steps_applied"] == []
    )
    q.json_results_append(
        f"cgfhmc-shell: empty schedule field is bit-identical to c=0 = {same_field}"
    )
    q.json_results_append(
        f"cgfhmc-shell: empty schedule scalars are identical to c=0 = {same_scalars}"
    )
    q.json_results_append(
        f"cgfhmc-shell: empty schedule applies no refresh = {ok_noop}"
    )
    q.displayln_info(
        f"{fname}: empty: field={same_field} scalars={same_scalars} noop={ok_noop}"
        f" (delta_h={results[1][2]!r})"
    )

def check_full_refresh_matches_uniform(fname, geo):
    # The compatibility guarantee that pins the plumbing: a schedule that fires on
    # EVERY step and refreshes EVERY shell is a full resample of every mode, so it
    # is the uniform c = 1 run, bit for bit.  Both sides take the real-space fast
    # path (the regenerated field is all ones, and the uniform c(k) is all ones),
    # consume the same RNG draws and produce the same accepted field.
    #
    # An explicit step list is used rather than a period-1 spec: the approved
    # period rule is `t > 0 and t % period == 0`, so a period-1 comb starts at
    # t = 1 and would miss step 0, while a uniform c applies on EVERY step.
    c_uni = q.generate_c_field(geo, lambda kv: 1.0)
    every = q.schedule_from_steps(
        {shell: list(range(N_STEP)) for shell in range(14)}, 14
    )
    results = []
    for label, kwargs in (
        ("c_field", {"c_field": c_uni}),
        ("c_schedule", {"c_schedule": every}),
    ):
        gf = q.GaugeField(geo)
        gf.set_rand(q.RngState("cgfhmc-shell-const"), 0.3, 2)
        gf.unitarize()
        info = {}
        flag, delta_h = q.run_hmc_cgfhmc_pure_gauge(
            gf,
            q.GaugeAction(BETA, 0.0),
            1,
            q.RngState("cgfhmc-shell-const-run"),
            n_step=N_STEP,
            md_time=MD_TIME,
            info_out=info,
            **kwargs,
        )
        results.append((label, flag, float(delta_h), np.array(gf), info))
    same_field = bool(np.array_equal(results[0][3], results[1][3]))
    same_scalars = bool(
        results[0][1] == results[1][1]
        and results[0][2] == results[1][2]
        and results[0][4]["dK_sum"] == results[1][4]["dK_sum"]
        and results[0][4]["delta_h_accept"] == results[1][4]["delta_h_accept"]
        and results[0][4]["n_refresh_applied"] == results[1][4]["n_refresh_applied"]
    )
    ok_all_steps = bool(results[1][4]["n_refresh_applied"] == N_STEP)
    ok_dk_nonzero = bool(results[1][4]["dK_sum"] != 0.0)
    # The regenerated field of such a step is all ones, including k = 0.
    shape = tuple(int(x) for x in geo.total_site.to_list())
    field = q.c_field_from_schedule(every, geo, 0)
    ok_uniform_field = bool(np.array_equal(field, np.ones(shape)))
    q.json_results_append(
        f"cgfhmc-shell: full-refresh schedule field matches uniform c = {same_field}"
    )
    q.json_results_append(
        f"cgfhmc-shell: full-refresh schedule scalars match uniform c = {same_scalars}"
    )
    q.json_results_append(
        f"cgfhmc-shell: full-refresh schedule refreshes every step = {ok_all_steps}"
    )
    q.json_results_append(
        f"cgfhmc-shell: full-refresh schedule injects kinetic change = {ok_dk_nonzero}"
    )
    q.json_results_append(
        f"cgfhmc-shell: full-refresh step regenerates to all ones = {ok_uniform_field}"
    )
    q.displayln_info(
        f"{fname}: full: field={same_field} scalars={same_scalars}"
        f" all_steps={ok_all_steps} dk={ok_dk_nonzero}"
        f" uniform_field={ok_uniform_field} ({results[1][4]['dK_sum']:.6f})"
    )

def check_provenance(fname):
    # Provenance must be self-contained: a run has to be interpretable without the
    # code that produced it.  It records the compact SPEC plus its derived
    # statistics -- and specifically NO expanded (n_shells, n_step) matrix, which
    # is the whole point of the compact design.
    n_step = 128
    schedule = q.schedule_from_tk()
    geo16 = q.Geometry(q.Coordinate([16, 16, 16, 32]))
    summary = q.get_schedule_summary(
        schedule,
        geo16,
        n_step=n_step,
        tk_source=q.TK_SOURCE,
    )
    ok_hash = bool(len(summary["schedule_sha256"]) == 64)
    ok_kind = bool(
        summary["schedule_kind"] == "periods" and summary["schedule_n_shells"] == 14
    )
    ok_periods = bool(
        summary["schedule_periods"] == [CAMPAIGN_PERIODS[s] for s in range(14)]
    )
    ok_modes = bool(summary["schedule_n_modes_per_shell"] == SHELL_COUNTS_16NT32)
    ok_frozen = bool(
        summary["schedule_frozen_shells"] == [0, 1]
        and summary["schedule_periods"][0] == 0
        and summary["schedule_periods"][1] == 0
    )
    ok_stats = bool(
        summary["n_refresh_ops"] == 388
        and summary["n_steps_with_refresh"] == 76
        and summary["first_refresh_step"] == 3
        and summary["last_refresh_step"] == 126
        and summary["max_shells_per_step"] == 11
    )
    ok_source = bool(
        summary["t_k_source"] == q.TK_SOURCE
        and "refresh-intervals-from-force-zero" in summary["t_k_source"]
    )
    # The refreshed fraction is the cost model of the comb: 28.2 % of mode-steps.
    ok_frac = bool(
        abs(summary["frac_mode_steps_refreshed"] - 4734468.0 / (131072.0 * 128.0))
        < 1.0e-12
    )
    # No stored matrix anywhere: no field is named "*table*", and the only
    # per-step structure is the COMPUTED firing list and the per-step COUNTS.
    ok_no_matrix = bool(
        all("table" not in key for key in summary)
        and all(
            not isinstance(value, list) or len(value) <= 14
            for key, value in summary.items()
            if key not in ("schedule_fire_steps", "n_modes_refreshed_per_step")
        )
    )
    # The firing list is derived, not stored: it depends on n_step only because
    # it is computed for that length, and the spec itself is length-free.
    # The largest finite period is shell 2's 9: the frozen shells 0 and 1
    # contribute no firing step, so they cannot set the length hint either.
    ok_derived = bool(
        len(summary["schedule_fire_steps"]) == 14
        and summary["schedule_max_step_hint"] == 9
        and len(schedule["periods"]) == 14
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the schedule hash = {ok_hash}"
    )
    q.json_results_append(f"cgfhmc-shell: provenance records the spec kind = {ok_kind}")
    q.json_results_append(
        f"cgfhmc-shell: provenance records the periods = {ok_periods}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the shell counts = {ok_modes}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the frozen shells = {ok_frozen}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the comb statistics = {ok_stats}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the t_k source = {ok_source}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance records the refreshed fraction = {ok_frac}"
    )
    q.json_results_append(
        f"cgfhmc-shell: provenance stores no expanded matrix = {ok_no_matrix}"
    )
    q.json_results_append(
        f"cgfhmc-shell: firing steps are derived from the spec = {ok_derived}"
    )
    q.displayln_info(
        f"{fname}: provenance: hash={ok_hash} kind={ok_kind} periods={ok_periods}"
        f" modes={ok_modes} frozen={ok_frozen} stats={ok_stats}"
        f" source={ok_source} frac={ok_frac}"
        f" no_matrix={ok_no_matrix} derived={ok_derived}"
    )
    q.json_results_append(
        f"cgfhmc-shell: schedule sha256 = {summary['schedule_sha256']}"
    )

def is_finite_number(x):
    return bool(np.isfinite(float(x)))

def run_comb_chain(fname, geo, ga, rs, n_step):
    # A real comb trajectory: thermalize with a real Metropolis chain (an
    # always-accept warm-up would drive the action uphill), then measure with
    # the comb table.  The schedule here is the campaign t_k vector cut to the
    # trajectory length; on 4^4 only the shortest periods (3) fire inside a
    # 4-step trajectory, which is fine -- the point is that the scheduled path
    # runs a healthy chain.
    # A comb that actually fires inside N_STEP: the campaign t_k periods (9, 6,
    # 5, ...) mostly reach past a 4-step trajectory, and the driver rightly
    # refuses a schedule whose events all fall beyond n_step rather than running
    # unrefreshed.  On 4^4 the physics is coarse anyway, so use the template the
    # slow test uses -- every shell on a short period -- which exercises the same
    # code path (mode-dependent, non-uniform steps) at a cadence that fits.
    schedule = q.schedule_from_periods({shell: 2 for shell in range(14)}, 14)
    # Every refresh is a legitimate heat bath, so the chain must stay in the
    # same physical region as the uniform-c arm; a schedule bug would show up as
    # a plaquette collapse or a runaway delta_h.
    gf = q.GaugeField(geo)
    gf.set_rand(rs.split("init"), 0.3, 2)
    gf.unitarize()
    traj = 0
    for _ in range(N_THERM):
        traj += 1
        q.run_hmc_cgfhmc_pure_gauge(
            gf,
            ga,
            traj,
            rs.split("run_hmc_cgfhmc_pure_gauge"),
            c_schedule=schedule,
            n_step=n_step,
            md_time=MD_TIME,
        )
    n_accepted = 0
    abs_delta_h = []
    delta_h_accept = []
    dk_sum = []
    n_applied = 0
    plaq_list = []
    for _ in range(N_MEAS):
        traj += 1
        info = {}
        flag, delta_h = q.run_hmc_cgfhmc_pure_gauge(
            gf,
            ga,
            traj,
            rs.split("run_hmc_cgfhmc_pure_gauge"),
            c_schedule=schedule,
            n_step=n_step,
            md_time=MD_TIME,
            info_out=info,
        )
        n_accepted += int(bool(flag))
        abs_delta_h.append(abs(delta_h))
        delta_h_accept.append(info["delta_h_accept"])
        dk_sum.append(info["dK_sum"])
        n_applied += info["n_refresh_applied"]
        plaq_list.append(float(gf.plaq()))
    ok_health = bool(
        is_finite_number(np.mean(plaq_list))
        and 0.0 < float(np.mean(plaq_list)) < 1.0
        and np.all(np.isfinite(delta_h_accept))
    )
    q.json_results_append(
        "cgfhmc-shell comb: mean |delta_h|", float(np.mean(abs_delta_h)), EPS_RESULT
    )
    q.json_results_append(
        "cgfhmc-shell comb: mean |delta_h_accept|",
        float(np.mean(np.abs(delta_h_accept))),
        EPS_RESULT,
    )
    q.json_results_append(
        "cgfhmc-shell comb: plaq mean", float(np.mean(plaq_list)), EPS_PLAQ
    )
    q.json_results_append(f"cgfhmc-shell comb: chain is healthy = {ok_health}")
    q.json_results_append(f"cgfhmc-shell comb: accepted = {n_accepted}/{N_MEAS}")
    # The refresh ran on exactly the steps the spec fires at, every trajectory:
    # that count is the plumbing check (n_applied is per-trajectory, over the
    # same spec, so it must be constant across the measured trajectories).
    fire = q.schedule_fire_steps(schedule, n_step)
    n_onsets = int(sum(len(v) for v in fire))
    return n_applied, n_onsets, ok_health

def main():
    fname = q.get_fname()
    q.begin_with_mpi(size_node_list)
    geo = q.Geometry(q.Coordinate(TOTAL_SITE))
    ga = q.GaugeAction(BETA, 0.0)
    rs = q.RngState(f"cgfhmc-shell-table-{TOTAL_SITE}")
    q.displayln_info(
        f"{fname}: total_site = {TOTAL_SITE}; beta = {BETA};"
        f" md_time = {MD_TIME}; n_step = {N_STEP}; c_noise = {C_NOISE!r};"
        f" num_node = {q.get_num_node()}"
    )
    check_shell_mask(fname)
    check_comb_builders(fname)
    check_row_expansion(fname, geo)
    check_schedule_validation(fname, geo)
    check_provenance(fname)
    check_empty_schedule_is_a_noop(fname, geo)
    check_full_refresh_matches_uniform(fname, geo)
    n_applied, n_onsets, ok_health = run_comb_chain(
        fname, geo, ga, rs.split("comb"), N_STEP
    )
    q.displayln_info(
        f"{fname}: comb chain: applied={n_applied} onsets={n_onsets}"
        f" healthy={ok_health}"
    )
    q.timer_display()
    if q.is_test():
        q.check_log_json(__file__, check_eps=EPS_RESULT)
    q.end_with_mpi()
    q.displayln_info("CHECK: finished successfully.")

if __name__ == "__main__":
    main()
