#!/usr/bin/env python3

# Cross-check of the public qlat gauge-fixing API (``qlat.gauge_fixing``)
# against the pure-NumPy reference package `qlat-ref`.
#
# This script is NOT part of the CI test suite: it is a manual (non-CI) check
# with no reference ``.log``/``.log.json`` and it is not registered in
# ``examples-py/Makefile``.  Its `assert`s are self-checking, so it cannot fail
# silently from a missing reference, but it also gives no CI regression
# protection.  Run it manually from a checkout with the nix environment:
#
#   source result-py-local/bin/setenv-qlat.sh
#   mpiexec -n 2 --oversubscribe --bind-to none \
#     python3 -m mpi4py examples-py/gauge-fixing-cross-check.py
#
# `qlat-ref` is an installed package in the nix dev environment (it is part of
# ``qlat-jhub-env``), so ``import qlat_ref`` normally just works.  The
# ``sys.path`` fallback below only covers a checkout without a rebuilt
# environment: it adds the sibling ``qlat-ref/`` source directory.  The script
# is not run by the nix example build (that derivation does not depend on
# `qlat-ref`), which is the other reason it is not in CI.
#
# It builds one deterministic random gauge field with `qlat-ref`, fixes it
# with both implementations (same max_iter/eps/alpha) and compares the
# converged functional, the RMS divergence, the unitarity error and (on the
# locally owned sites of each MPI rank) the fixed link matrices.
#
# Coulomb gauge uses the spatial directions (0, 1, 2).  Component 3 is time in
# qlat's own convention (``Geometry::total_site`` is (Lx, Ly, Lz, Lt),
# ``Geometry::spatial_volume`` divides out component 3, ``get_psel_tslice``
# slices ``t_dir=3``, and ``qlat_gpt.gauge_fix_coulomb`` separates axis 3), so
# ``q.fix_coulomb_gauge`` sums the functional over {0, 1, 2}, and
# ``qr.fix_coulomb_gauge`` uses the same set.  The cross-check compares the two
# public fixers directly (``qr.fix_coulomb_gauge`` against
# ``q.fix_coulomb_gauge``).  It also asserts that ``q.fix_coulomb_gauge``
# converges on (0, 1, 2), does not converge on (1, 2, 3), and equals
# ``q.fix_gauge(gf, dirs=[0, 1, 2])`` to round-off, i.e. that the Coulomb entry
# point is exactly the explicit-direction fixer with the spatial direction set.
#
# Both implementations return ``(gt, info)`` and neither mutates its input
# field.  The returned ``gt`` is **not unique**: it depends on the convergence
# path and is only defined up to the residual stabiliser (a global center
# element already gives a different ``gt`` for a bit-identical fixed field).
# The comparison therefore applies both transforms to the SAME original field
# and compares the resulting fixed fields, never the raw ``gt`` arrays.

import os
import sys

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OMP_DYNAMIC"] = "false"

import numpy as np

import qlat as q

def import_qlat_ref():
    """
    Import `qlat_ref`, preferring a build that has the topic modules.\n
    The pure-NumPy package was reorganised from one ``qlat_ref.gauge`` module
    into ``base``/``mat``/``field``/``observables``/``gauge_fixing``/
    ``gauge_action``.  An installed copy from before that reorganisation still
    imports fine but has the pre-reorganisation API, and using it would make
    this cross-check measure stale code.  ``qlat_ref`` is pure Python, so
    falling back to the sibling source tree is safe and always current.
    """
    try:
        import qlat_ref as qr
        #
        if hasattr(qr, "gauge_fixing"):
            return qr
        # Stale installed build: drop it from the module cache so that the
        # source tree below is actually the one that gets imported.
        for name in [
            n for n in sys.modules if n == "qlat_ref" or n.startswith("qlat_ref.")
        ]:
            del sys.modules[name]
    except ImportError:
        pass
    repl = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    src = os.path.join(repl, "qlat-ref")
    if not os.path.isdir(src):
        raise ImportError(
            "neither an installed qlat_ref with the topic modules nor a"
            f" sibling qlat-ref/ source tree at {src}"
        )
    sys.path.insert(0, src)
    import qlat_ref as qr
    #
    if not hasattr(qr, "gauge_fixing"):
        raise ImportError(
            f"the qlat_ref at {qr.__file__} has no topic modules; rebuild the"
            " nix environment or update the checkout"
        )
    q.displayln_info(
        f"gauge-fixing-cross-check: using the source tree qlat_ref at"
        f" {qr.__file__} (the installed package is stale; rebuild the nix"
        " environment to test the installed copy)"
    )
    return qr

qr = import_qlat_ref()

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [2, 2, 2, 2],
]

TOTAL_SITE = (2, 2, 2, 2)
SEED = 731
SCALE = 0.7
MAX_ITER = 10000
EPS = 1.0e-10
ALPHA = 0.1

# ``check_every=1``: the cross-check compares the convergence paths, so it runs
# the historical per-sweep checking on both sides.  A larger cadence would make
# the two implementations stop at different sweeps (the check points differ).
CHECK_EVERY = 1

TOLERANCE_FUNCTIONAL = 1.0e-8
TOLERANCE_FIELD = 1.0e-6

def get_buffer_layout(U):
    """Global NumPy field -> (Nt,Nx,Ny,Nz,4,3,3), the qlat buffer layout."""
    return np.transpose(U, (1, 2, 3, 4, 0, 5, 6))

def get_local_buffer(arr, U, geo):
    """Pick the locally owned part of a global NumPy field."""
    xg_arr = geo.xg_arr()
    U_layout = get_buffer_layout(U)
    return U_layout[xg_arr[:, 0], xg_arr[:, 1], xg_arr[:, 2], xg_arr[:, 3]]

def gf_from_numpy(geo, U):
    """Create a qlat GaugeField from a global NumPy field (on every rank)."""
    gf = q.GaugeField(geo)
    arr = np.asarray(gf)
    assert arr.shape == (geo.local_volume, 4, 3, 3)
    arr[...] = get_local_buffer(arr, U, geo)
    return gf

def get_local_difference(gf, U, geo):
    """Max |gf - U| over the locally owned sites."""
    arr = np.asarray(gf)
    return float(np.max(np.abs(arr - get_local_buffer(arr, U, geo))))

# The spatial directions, i.e. all directions except time.  Component 3 is
# time, so this is (0, 1, 2), which is also what ``q.fix_coulomb_gauge`` uses.
SPATIAL_DIRS = (0, 1, 2)

def check_gauge(qr_fix, qg_fix, geo, fname, dirs):
    U = qr.get_random_gauge_field(TOTAL_SITE, seed=SEED, scale=SCALE)
    gf = gf_from_numpy(geo, U)
    gf_arr_before = np.asarray(gf).copy()
    # ``check_every=1`` on both sides: the per-sweep history and the exact
    # stopping sweep are shared by both implementations only at that cadence,
    # and a converged run then stops at the same sweep on both sides.  The
    # cadence is checked separately (examples-py/gauge-fixing.py), and it does
    # not change the fixed field.
    gt_ref, ref_info = qr_fix(
        U, max_iter=MAX_ITER, eps=EPS, alpha=ALPHA, check_every=CHECK_EVERY
    )
    gt_qlat, gf_info = qg_fix(
        gf,
        max_iter=MAX_ITER,
        eps=EPS,
        alpha=ALPHA,
        check_every=CHECK_EVERY,
    )
    gauge = ref_info["gauge"]
    functional_difference = abs(gf_info["functional"] - ref_info["functional"])
    # Apply both transforms to the SAME original field, then compare the
    # resulting fixed fields: the transforms themselves are path-dependent and
    # only defined up to the residual stabiliser.
    U_ref_fixed = qr.apply_gauge_transform(U, gt_ref)
    gf_qlat_fixed = gt_qlat * gf
    local_field_difference = get_local_difference(gf_qlat_fixed, U_ref_fixed, geo)
    unitarity_ref = qr.get_unitarity_error(U_ref_fixed)
    unitarity_qlat = q.get_unitarity_error(gf_qlat_fixed)
    # The transforms are not unique, so only compare their unitarity.  Both
    # getters accept a GaugeField and a GaugeTransform (qlat-issue-11), so the
    # typed call works on both sides and no numpy workaround is needed.
    unitarity_gt_ref = qr.get_unitarity_error(gt_ref)
    unitarity_gt_qlat = q.get_unitarity_error(gt_qlat)
    assert ref_info["converged"]
    assert gf_info["converged"]
    assert ref_info["divergence"] <= EPS
    assert gf_info["divergence"] <= EPS
    assert functional_difference <= TOLERANCE_FUNCTIONAL
    assert local_field_difference <= TOLERANCE_FIELD
    assert unitarity_ref <= 1.0e-12
    assert unitarity_qlat <= 1.0e-12
    assert unitarity_gt_ref <= 1.0e-12
    assert unitarity_gt_qlat <= 1.0e-12
    # The applied fixed field satisfies the gauge condition over `dirs`.
    assert q.get_gauge_divergence(gf_qlat_fixed, list(dirs)) <= EPS
    # Neither implementation may modify its input field.
    assert np.array_equal(np.asarray(gf), gf_arr_before)
    q.displayln_info(
        f"{fname}: {gauge}: F_ref = {ref_info['functional']:.15e};"
        f" F_qlat = {gf_info['functional']:.15e};"
        f" |dF| = {functional_difference:.3e}"
    )
    q.displayln_info(
        f"{fname}: {gauge}: theta_ref = {ref_info['divergence']:.3e};"
        f" theta_qlat = {gf_info['divergence']:.3e}"
    )
    q.displayln_info(
        f"{fname}: {gauge}: max|U_ref_fixed - U_qlat_fixed| (local sites) ="
        f" {local_field_difference:.3e}; unitarity_ref = {unitarity_ref:.3e};"
        f" unitarity_qlat = {unitarity_qlat:.3e}"
    )
    q.displayln_info(
        f"{fname}: {gauge}: max|gt gt^dag - 1|: gt_ref = {unitarity_gt_ref:.3e};"
        f" gt_qlat = {unitarity_gt_qlat:.3e}"
    )

def check_coulomb_directions(geo, fname):
    """
    Check the direction set of `q.fix_coulomb_gauge`.\n
    Component 3 is time, so the spatial directions are (0, 1, 2).  The fixed
    field must satisfy the gauge condition over (0, 1, 2) and not over
    (1, 2, 3), and `q.fix_coulomb_gauge` must equal
    `q.fix_gauge(gf, dirs=[0, 1, 2])` (same algorithm, explicit direction set).
    """
    U = qr.get_random_gauge_field(TOTAL_SITE, seed=SEED, scale=SCALE)
    gf = gf_from_numpy(geo, U)
    gt_qlat, info_qlat = q.fix_coulomb_gauge(
        gf, max_iter=MAX_ITER, eps=EPS, alpha=ALPHA, check_every=CHECK_EVERY
    )
    fixed_qlat = gt_qlat * gf
    theta_spatial = q.get_gauge_divergence(fixed_qlat, list(SPATIAL_DIRS))
    theta_non_spatial = q.get_gauge_divergence(fixed_qlat, [1, 2, 3])
    # qlat converges the spatial condition but not the (1, 2, 3) set.
    assert theta_spatial <= EPS, (
        f"{fname}: qlat fix_coulomb_gauge did not converge the spatial dirs"
        f" (0,1,2): theta = {theta_spatial:.3e}"
    )
    assert theta_non_spatial > 1.0e-2, (
        f"{fname}: qlat fix_coulomb_gauge unexpectedly converged the (1,2,3)"
        f" dirs: theta = {theta_non_spatial:.3e}"
    )
    # The algorithm is the same; only the explicit direction set is added.
    gt_explicit, info_explicit = q.fix_gauge(
        gf,
        dirs=list(SPATIAL_DIRS),
        max_iter=MAX_ITER,
        eps=EPS,
        alpha=ALPHA,
        check_every=CHECK_EVERY,
    )
    agree = np.max(np.abs(np.asarray(gt_explicit * gf) - np.asarray(fixed_qlat)))
    assert agree <= TOLERANCE_FIELD, (
        f"{fname}: fix_coulomb_gauge is not fix_gauge(dirs=[0,1,2]): {agree:.3e}"
    )
    assert info_explicit["converged"]
    assert (
        abs(info_explicit["functional"] - info_qlat["functional"])
        <= TOLERANCE_FUNCTIONAL
    )
    q.displayln_info(
        f"{fname}: coulomb: fix_coulomb_gauge uses spatial dirs (0,1,2);"
        f" theta(0,1,2) = {theta_spatial:.3e} (converged);"
        f" theta(1,2,3) = {theta_non_spatial:.3e} (not converged);"
        f" it equals fix_gauge(dirs=[0,1,2]) to {agree:.3e}."
    )

def main():
    fname = q.get_fname()
    q.begin_with_mpi(size_node_list)
    geo = q.Geometry(q.Coordinate(list(TOTAL_SITE)))
    q.displayln_info(
        f"{fname}: total_site = {TOTAL_SITE}; num_node = {q.get_num_node()};"
        f" local_volume = {geo.local_volume}"
    )
    check_gauge(qr.fix_landau_gauge, q.fix_landau_gauge, geo, fname, (0, 1, 2, 3))
    # Coulomb: compare the two public fixers directly; both use the spatial
    # directions (0, 1, 2) (see the top-of-file comment).
    check_gauge(qr.fix_coulomb_gauge, q.fix_coulomb_gauge, geo, fname, SPATIAL_DIRS)
    check_coulomb_directions(geo, fname)
    q.end_with_mpi()
    q.displayln_info("CHECK: cross-check finished successfully.")

if __name__ == "__main__":
    main()
