#pragma once

#include <qlat/qlat.h>

namespace qlat
{

// Plain local steepest-descent gauge fixing (Landau and Coulomb) on a
// distributed gauge field.
//
// The gauge functional is
//
//   F = sum_{x, mu in dirs} Re Tr U_mu(x) / (V * len(dirs) * 3)
//
// and the local update of one Jacobi sweep is
//
//   g(x) = exp(alpha * D(x))
//
// where D(x) is the anti-hermitian traceless part of the staple-sum matrix
// K(x) = sum_{mu in dirs} (U_mu(x) + U_mu(x-mu)^dagger), i.e. the local
// ascent direction of the functional.  The gauge field is then updated by
//
//   U_mu(x) -> g(x) U_mu(x) g(x+mu)^dagger.
//
// The gauge-fixed field is NOT returned: the functions return the accumulated
// gauge transformation `gt` instead, and leave the input field unmodified.
// On output `gt * gf` is the gauge-fixed field, i.e.
//
//   (gt * gf)_mu(x) = gt(x) gf_mu(x) gt(x+mu)^dagger
//
// (see `gf_apply_gauge_transformation`).  `gt` is initialised by the callee, so
// the caller may pass an uninitialised `GaugeTransform`.
//
// One sweep is a Jacobi sweep over all sites.  The loop stops when the RMS
// divergence theta (which vanishes exactly in the gauge) is at most eps or
// after max_iter sweeps.  There is no Fourier acceleration and no FFT.
//
// The local update of a sweep is unchanged by `check_every`: it only uses the
// local gradient D(x), which is computed by a single pass over the sites with
// no global reduction.  What `check_every` throttles is the *check* of a sweep,
// i.e. the global reduction that produces the functional and the divergence,
// the history entries, and the convergence test.  A sweep is checked when
// `n_iter % check_every == 0` or when it is the last allowed sweep
// (`n_iter == max_iter`), so with `check_every = 1` every sweep is checked and
// the behaviour is exactly the historical per-sweep one.  With a larger
// `check_every` the number of global reductions per fixing drops by that
// factor, while the sequence of gauge updates -- and therefore the gauge-fixed
// field for a run of a given number of sweeps -- is bit-identical.  The price
// is that convergence is only detected at a check point, i.e. up to
// `check_every - 1` sweeps late, and the recorded history has one entry per
// check point instead of one entry per sweep.

// Convergence history and final values of a gauge-fixing run.
//
// `functional_list` and `divergence_list` hold one entry per *check point*
// (see `check_every`), in sweep order; with `check_every = 1` that is one
// entry per sweep.  `functional` and `divergence` are always the values of the
// returned field, recomputed after the loop, so they are the last recorded
// values only when the run converged (a run that exhausts `max_iter` performs
// its final gauge update after the last check point).
struct GaugeFixingInfo {
  bool converged;
  Int n_iter;
  Int max_iter;
  RealD eps;
  RealD alpha;
  RealD functional;
  RealD divergence;
  std::vector<RealD> functional_list;
  std::vector<RealD> divergence_list;
};

// Normalized gauge functional:
//   F = sum_{x, mu in dirs} Re Tr U_mu(x) / (V * len(dirs) * 3)
RealD gf_gauge_functional(const GaugeField& gf, const std::vector<Int>& dirs);

// Local gradient field D(x) of the gauge functional (anti-hermitian,
// traceless).  The gauge condition is D(x) = 0.
void gf_gauge_gradient(FieldT<ColorMatrix>& D, const GaugeField& gf,
                       const std::vector<Int>& dirs);

// RMS divergence theta = sqrt(sum_x Tr[D(x) D(x)^dagger] / (V * 3))
RealD gf_gauge_divergence_from_gradient(const FieldT<ColorMatrix>& D);

RealD gf_gauge_divergence(const GaugeField& gf, const std::vector<Int>& dirs);

// Maximal |(U U^dagger - 1)_{ij}| over all matrices of a matrix field.
// Defined for any `FieldT<ColorMatrix>`: a gauge field has multiplicity 4 (all
// link directions), a gauge transformation multiplicity 1 (one matrix per
// site), and the maximal deviation from the unit matrix is meaningful for
// both.
RealD gf_gauge_unitarity_error(const FieldT<ColorMatrix>& f);

// Gauge-fix `gf` into the gauge transformation `gt`, leaving `gf` unmodified.
// `gt * gf` is the gauge-fixed field.  `gt` is initialised by the callee.
// `gt` is not unique: it depends on the convergence path and is defined only up
// to the residual stabiliser of the fixed field.
//
// `check_every` is the cadence of the (globally reduced) check of a sweep: see
// the comment at the top of this file.  It must be at least 1; `check_every =
// 1` checks every sweep, which is the historical behaviour.
GaugeFixingInfo gf_fix_gauge(GaugeTransform& gt, const GaugeField& gf,
                             const std::vector<Int>& dirs,
                             const Int max_iter = 10000,
                             const RealD eps = 1e-10, const RealD alpha = 0.1,
                             const bool verbose = false,
                             const Int check_every = 10);

GaugeFixingInfo gf_fix_landau_gauge(GaugeTransform& gt, const GaugeField& gf,
                                    const Int max_iter = 10000,
                                    const RealD eps = 1e-10,
                                    const RealD alpha = 0.1,
                                    const bool verbose = false,
                                    const Int check_every = 10);

// Coulomb gauge: sum the functional over the spatial directions {0, 1, 2};
// component 3 is time, so the time-direction links are not part of the gauge
// condition.  The resulting transformation is still applied to all four link
// directions by the caller.
GaugeFixingInfo gf_fix_coulomb_gauge(GaugeTransform& gt, const GaugeField& gf,
                                     const Int max_iter = 10000,
                                     const RealD eps = 1e-10,
                                     const RealD alpha = 0.1,
                                     const bool verbose = false,
                                     const Int check_every = 10);

}  // namespace qlat
