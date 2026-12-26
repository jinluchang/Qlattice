#pragma once

#include <qlat-utils/matrix.h>
#include <qlat/core.h>
#include <qlat/field-fft.h>
#include <qlat/field.h>

#include <cmath>

namespace qlat
{  //

template <typename T = RealD>
struct QedGaugeFieldT : FieldM<ComplexT<T>, DIMN> {
};

template <typename T = RealD>
struct ComplexScalerFieldT : FieldM<ComplexT<T>, 1> {
};

template <typename T = RealD>
struct SpinPropagator4dT : FieldM<SpinMatrixT<T>, 1> {
};

#ifndef QLAT_NO_DEFAULT_TYPE

using QedGaugeField = QedGaugeFieldT<>;

using ComplexScalerField = ComplexScalerFieldT<>;

using SpinPropagator4d = SpinPropagator4dT<>;

using SpinProp = SpinPropagator4d;

#endif

template <typename T>
inline void take_real_part_and_multiply_sqrt2(FieldT<T>& f)
{
  TIMER("take_real_part_and_multiply_sqrt2");
  with_host_field(f, [&](FieldT<T>& f_h) {
    const Geometry& geo = f_h.geo();
    // const Int multiplicity = f.multiplicity;
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      Vector<T> fv = f_h.get_elems(xl);
      for (Int m = 0; m < f_h.multiplicity; ++m) {
        fv[m] = sqrt(2.0) * fv[m].real();
      }
    }
  });
}

template <typename T>
inline void set_mom_stochastic_qed_field_feynman(FieldT<T>& f,
                                                 const Geometry& geo,
                                                 const Int multiplicity,
                                                 const RngState& rs)
// use QED_L scheme: all spatial zero mode removed.
{
  TIMER("set_mom_stochastic_qed_field_feynman");
  f.init(geo, multiplicity);
  const RealD total_volume = geo.total_volume();
  with_host_field(f, [&](FieldT<T>& f_h) {
    const Geometry& geo = f_h.geo();
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate kl = geo.coordinate_from_index(index);
      const Coordinate kg = geo.coordinate_g_from_l(kl);
      const Long gindex = geo.g_index_from_g_coordinate(kg);
      RngState rst = rs.newtype(gindex);
      RealD s2 = 0.0;
      array<RealD, DIMN> kk;
      for (Int i = 0; i < DIMN; i++) {
        const Coordinate total_site = geo.total_site();
        kk[i] = 2.0 * PI * smod(kg[i], total_site[i]) / (RealD)total_site[i];
        s2 += 4.0 * sqr(std::sin(kk[i] / 2.0));
      }
      Vector<ComplexD> fv = f_h.get_elems(kl);
      if (0.0 == kk[0] && 0.0 == kk[1] && 0.0 == kk[2]) {
        for (Int m = 0; m < multiplicity; ++m) {
          fv[m] = 0.0;
        }
      } else {
        const RealD sigma = std::sqrt(1.0 / (2.0 * total_volume * s2));
        for (Int m = 0; m < multiplicity; ++m) {
          const RealD re = g_rand_gen(rst, 0.0, sigma);
          const RealD im = g_rand_gen(rst, 0.0, sigma);
          fv[m] = T(re, im);
        }
      }
    }
  });
}

template <typename T>
inline void set_stochastic_qed_field_feynman(FieldT<T>& f, const Geometry& geo,
                                             const Int multiplicity,
                                             const RngState& rs)
{
  TIMER("set_stochastic_qed_field_feynman");
  set_mom_stochastic_qed_field_feynman(f, geo, multiplicity, rs);
  fft_complex_field(f, false);
  take_real_part_and_multiply_sqrt2(f);
}

template <typename T>
inline void set_mom_stochastic_qed_field_mass(FieldT<T>& f, const Geometry& geo,
                                              const Int multiplicity,
                                              const RealD mass,
                                              const RngState& rs)
// use mass scheme, all zero modes are kept
{
  TIMER("set_mom_stochastic_qed_field_mass");
  f.init(geo, multiplicity);
  const RealD total_volume = geo.total_volume();
  with_host_field(f, [&](FieldT<T>& f_h) {
    const Geometry& geo = f_h.geo();
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate kl = geo.coordinate_from_index(index);
      const Coordinate kg = geo.coordinate_g_from_l(kl);
      const Long gindex = geo.g_index_from_g_coordinate(kg);
      RngState rst = rs.newtype(gindex);
      RealD s2 = sqr(mass);
      array<RealD, DIMN> kk;
      for (Int i = 0; i < DIMN; i++) {
        const Coordinate total_site = geo.total_site();
        kk[i] = 2.0 * PI * smod(kg[i], total_site[i]) / (RealD)total_site[i];
        s2 += 4.0 * sqr(std::sin(kk[i] / 2.0));
      }
      Vector<ComplexD> fv = f_h.get_elems(kl);
      const RealD sigma = std::sqrt(1.0 / (2.0 * total_volume * s2));
      for (Int m = 0; m < multiplicity; ++m) {
        const RealD re = g_rand_gen(rst, 0.0, sigma);
        const RealD im = g_rand_gen(rst, 0.0, sigma);
        fv[m] = T(re, im);
      }
    }
  });
}

template <typename T>
inline void set_stochastic_qed_field_mass(FieldT<T>& f, const Geometry& geo,
                                          const RealD mass, const RngState& rs)
{
  TIMER("set_stochastic_qed_field_mass");
  set_mom_stochastic_qed_field_mass(f, geo, mass, rs);
  fft_complex_field(f, false);
  take_real_part_and_multiply_sqrt2(f);
}

inline void prop_mom_photon_invert(QedGaugeField& egf,
                                   const CoordinateD& momtwist)
// Feynman Gauge
// All spatial zero mode removed.
// egf in momentum space.
{
  TIMER("prop_mom_photon_invert");
  const Geometry& geo = egf.geo();
  const Int multiplicity = egf.multiplicity;
  FieldT<ComplexD>& egf_base = egf;
  with_host_field(egf_base, [&](FieldT<ComplexD>& egf_h) {
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate kl = geo.coordinate_from_index(index);
      Coordinate kg = geo.coordinate_g_from_l(kl);
      array<RealD, DIMN> kk;
      RealD s2 = 0.0;
      for (Int i = 0; i < DIMN; i++) {
        const Coordinate total_site = geo.total_site();
        kg[i] = smod(kg[i], total_site[i]);
        kk[i] = 2.0 * PI * (kg[i] + momtwist[i]) / (RealD)total_site[i];
        s2 += 4.0 * sqr(std::sin(kk[i] / 2.0));
      }
      if (0.0 == kk[0] && 0.0 == kk[1] && 0.0 == kk[2]) {
        for (Int mu = 0; mu < multiplicity; ++mu) {
          egf_h.get_elem(kl, mu) *= 0.0;
        }
      } else {
        RealD s2inv = 1.0 / s2;
        for (Int mu = 0; mu < multiplicity; ++mu) {
          egf_h.get_elem(kl, mu) *= s2inv;
        }
      }
    }
  });
}

inline void prop_photon_invert(QedGaugeField& egf, const CoordinateD& momtwist)
// Feynman Gauge
// All spatial zero mode removed.
// egf in coordinate space.
{
  TIMER_VERBOSE("prop_photon_invert");
  const Geometry geo = egf.geo();
  fft_complex_field(egf, true);
  prop_mom_photon_invert(egf, momtwist);
  fft_complex_field(egf, false);
  egf *= 1.0 / geo.total_volume();
}

inline void prop_mom_complex_scalar_invert(ComplexScalerField& csf,
                                           const RealD mass,
                                           const CoordinateD& momtwist)
{
  TIMER("prop_mom_complex_scalar_invert");
  const Geometry& geo = csf.geo();
  const Int multiplicity = csf.multiplicity;
  FieldT<ComplexD>& csf_base = csf;
  with_host_field(csf_base, [&](FieldT<ComplexD>& csf_h) {
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate kl = geo.coordinate_from_index(index);
      Coordinate kg = geo.coordinate_g_from_l(kl);
      array<RealD, DIMN> kk;
      RealD s2 = sqr(mass);
      for (Int i = 0; i < DIMN; i++) {
        Coordinate total_site = geo.total_site();
        kg[i] = smod(kg[i], total_site[i]);
        kk[i] = 2.0 * PI * (kg[i] + momtwist[i]) / (RealD)total_site[i];
        s2 += 4.0 * sqr(std::sin(kk[i] / 2.0));
      }
      RealD s2inv = 1.0 / s2;
      for (Int mu = 0; mu < multiplicity; ++mu) {
        csf_h.get_elem(kl, mu) *= s2inv;
      }
    }
  });
}

inline void prop_complex_scalar_invert(ComplexScalerField& csf,
                                       const RealD mass,
                                       const CoordinateD& momtwist)
{
  TIMER_VERBOSE("prop_complex_scalar_invert");
  const Geometry& geo = csf.geo();
  fft_complex_field(csf, true);
  prop_mom_complex_scalar_invert(csf, mass, momtwist);
  fft_complex_field(csf, false);
  csf *= 1.0 / geo.total_volume();
}

qacc RealD acosh(const RealD x)
{
  return std::log(x + std::sqrt(x + 1.0) * std::sqrt(x - 1.0));
}

inline void free_scalar_mom_invert(FieldT<ComplexD>& f, const RealD mass,
                                   const CoordinateD& momtwist)
{
  TIMER("free_scalar_mom_invert");
  ensure_acc(f);
  const Geometry& geo = f.geo();
  const Coordinate total_site = geo.total_site();
  const RealD m_pi_sq = 4.0 * sqr(std::sinh(mass / 2.0));
  qacc_for(index, geo.local_volume(), {
    const Coordinate kl = geo.coordinate_from_index(index);
    Coordinate kg = geo.coordinate_g_from_l(kl);
    CoordinateD kk, ks;
    RealD s2 = 0.0;
    for (Int i = 0; i < DIMN; i++) {
      kg[i] = smod(kg[i], total_site[i]);
      kk[i] = 2.0 * PI * (kg[i] + momtwist[i]) / (RealD)total_site[i];
      ks[i] = 2.0 * std::sin(kk[i] / 2.0);
      s2 += sqr(ks[i]);
    }
    const RealD fac = 1.0 / (m_pi_sq + s2);
    Vector<ComplexD> v = f.get_elems(kl);
    for (Int i = 0; i < v.size(); ++i) {
      v[i] *= fac;
    }
  }) sync_after_write(f.field, MemType::Acc);
}

inline void free_scalar_deriv_mom(FieldT<ComplexD>& f,
                                  const array<Int, DIMN>& deriv_order,
                                  const CoordinateD& momtwist,
                                  const bool is_even_deriv_central = true)
// f is in momentum space.
// f(k) <- [ prod_mu g_mu(k)^{deriv_order[mu]} ] f(k),
// with k_mu = 2 pi ( smod(n_mu, L_mu) + momtwist_mu ) / L_mu.
//
// Each derivative order is split into an even and an odd part,
// deriv_order[mu] = 2 m + e with e in {0, 1}, and the factor is
//   g_mu(k)^{2 m} = d_even(k_mu)^m,
//   g_mu(k)^{1}   = ii sin(k_mu).
// The leftover odd factor is always the symmetric (central) difference factor
// ii sin(k_mu).  The even kernel d_even is selected by is_even_deriv_central:
//   true  ("central") d_even = ( ii sin(k_mu) )^2 = -sin^2(k_mu), the square
//                    of the odd kernel, so every order is a power of the
//                    symmetric difference factor ii sin(k_mu) (the default);
//   false ("half")   d_even = ( 2 ii sin(k_mu / 2) )^2 = -4 sin^2(k_mu / 2),
//                    which is minus the mu term of the D(k) used by
//                    free_scalar_mom_invert, so even derivative orders
//                    (in particular deriv_order[mu] = 2) are the laplacian
//                    powers.
//
// At the self-conjugate momentum k_mu = pi ( smod(n_mu, L_mu) + momtwist_mu =
// +- L_mu / 2 ) the odd factor ii sin(k_mu) vanishes identically; it is set to
// exactly 0 there, so that mode is dropped for odd derivative orders.  With
// the "central" even kernel, which is its square, the mode is dropped for even
// orders as well; with the "half" kernel the mode is kept ((-4)^m).
//
// The bare lattice derivative factor, with no mass and no 1 / D(k).  It is
// meant to be composed with free_scalar_mom_invert, which commutes with it.
{
  TIMER("free_scalar_deriv_mom");
  ensure_acc(f);
  const Geometry& geo = f.geo();
  const Coordinate total_site = geo.total_site();
  qacc_for(index, geo.local_volume(), {
    const Coordinate kl = geo.coordinate_from_index(index);
    Coordinate kg = geo.coordinate_g_from_l(kl);
    ComplexD fac = 1.0;
    for (Int i = 0; i < DIMN; i++) {
      kg[i] = smod(kg[i], total_site[i]);
      const RealD kk = 2.0 * PI * (kg[i] + momtwist[i]) / (RealD)total_site[i];
      ComplexD d_odd = ComplexD(0.0, std::sin(kk));
      const RealD rem2 = 2.0 * (kg[i] + momtwist[i]);
      if (std::abs(rem2 - (RealD)total_site[i]) < 1.0e-12 ||
          std::abs(rem2 + (RealD)total_site[i]) < 1.0e-12) {
        d_odd = ComplexD(0.0, 0.0);
      }
      const ComplexD d_even = is_even_deriv_central
                                  ? d_odd * d_odd
                                  : -4.0 * sqr(std::sin(kk / 2.0));
      const Int n = deriv_order[i];
      for (Int m = 0; m < n / 2; ++m) {
        fac *= d_even;
      }
      if (0 != n % 2) {
        fac *= d_odd;
      }
    }
    Vector<ComplexD> v = f.get_elems(kl);
    for (Int i = 0; i < v.size(); ++i) {
      v[i] *= fac;
    }
  }) sync_after_write(f.field, MemType::Acc);
}

inline void free_scalar_deriv_mom(FieldT<ComplexD>& f,
                                  const vector<Int>& deriv_order,
                                  const CoordinateD& momtwist,
                                  const bool is_even_deriv_central = true)
// host-only overload for the Cython boundary (`array` is not bound there)
{
  qassert((Long)deriv_order.size() == DIMN);
  array<Int, DIMN> deriv_order_arr;
  for (Int i = 0; i < DIMN; ++i) {
    deriv_order_arr[i] = deriv_order[i];
  }
  free_scalar_deriv_mom(f, deriv_order_arr, momtwist, is_even_deriv_central);
}

template <typename T>
void prop_mom_spin_propagator4d(SpinPropagator4dT<T>& sp4d, const RealD mass,
                                const RealD m5, const CoordinateD& momtwist)
// DWF infinite L_s
// M_5 <= 1.0
{
  TIMER("prop_mom_spin_propagator4d");
  const Geometry& geo = sp4d.geo();
  FieldT<SpinMatrixT<T>>& sp4d_base = sp4d;
  ensure_acc(sp4d_base);
  // In-place kernel: on a dual Both target make the Acc side current before
  // the read-modify-write, as other qacc compute ops do for Both inputs.
  if (is_both_dual_mem_type(sp4d_base.get_mem_type())) {
    sp4d_base.sync_to_acc();
  }
  const Coordinate total_site = geo.total_site();
  const array<SpinMatrixT<T>, 4> cps_gammas =
      SpinMatrixConstantsT<T>::get_cps_gammas();
  qacc_for(index, geo.local_volume(), {
    const Coordinate kl = geo.coordinate_from_index(index);
    Coordinate kg = geo.coordinate_g_from_l(kl);
    array<RealD, DIMN> kk, ks;
    RealD p2 = 0.0;
    RealD wp = 1.0 - m5;
    SpinMatrixT<T> pg;
    set_zero(pg);
    for (Int i = 0; i < DIMN; ++i) {
      kg[i] = smod(kg[i], total_site[i]);
      kk[i] = 2.0 * PI * (kg[i] + momtwist[i]) / (RealD)total_site[i];
      ks[i] = std::sin(kk[i]);
      pg += cps_gammas[i] * (ComplexT<T>)ks[i];
      p2 += sqr(ks[i]);
      wp += 2.0 * sqr(std::sin(kk[i] / 2.0));
    }
    const RealD calpha = (1.0 + sqr(wp) + p2) / 2.0 / wp;
    const RealD alpha = acosh(calpha);
    const RealD lwa = 1.0 - wp * std::exp(-alpha);
    SpinMatrixT<T> m;
    set_unit(m, mass * lwa);
    SpinMatrixT<T> ipgm = pg;
    ipgm *= ComplexT<T>(0.0, -1.0);
    ipgm += m;
    ipgm *= lwa / (p2 + sqr(mass * lwa));
    if (1.0e-10 > p2 && 1.0e-10 > lwa) {
      // if (0.0 != qnorm(ipgm)) {
      //   Display(cname, fname, "kg = %s\n", show(kg).c_str());
      //   Display(cname, fname, "p2         = %13.5E\n", p2);
      //   Display(cname, fname, "wp         = %13.5E\n", wp);
      //   Display(cname, fname, "alpha      = %13.5E\n", alpha);
      //   Display(cname, fname, "lwa        = %13.5E\n", lwa);
      //   Display(cname, fname, "qnorm(ipgm) = %13.5E\n", qnorm(ipgm));
      // }
      set_zero(sp4d_base.get_elem(kl));
      qacc_continue;
    }
    ipgm *= sp4d_base.get_elem(kl);
    sp4d_base.get_elem(kl) = ipgm;
  }) sync_after_write(sp4d_base.field, MemType::Acc);
}

template <typename T>
void prop_spin_propagator4d(SpinPropagator4dT<T>& sp4d, const RealD mass,
                            const RealD m5, const CoordinateD& momtwist)
{
  TIMER_VERBOSE("prop_spin_propagator4d");
  const Geometry geo = sp4d.geo();
  fft_complex_field(sp4d, true);
  prop_mom_spin_propagator4d(sp4d, mass, m5, momtwist);
  fft_complex_field(sp4d, false);
  sp4d *= 1.0 / geo.total_volume();
}

inline void set_point_source_plusm(QedGaugeField& f, const ComplexD& coef,
                                   const Coordinate& xg, const Int mu)
{
  TIMER("set_point_source_plusm");
  const Geometry& geo = f.geo();
  Coordinate xl = geo.coordinate_l_from_g(xg);
  if (geo.is_local(xl)) {
    FieldT<ComplexD>& f_base = f;
    with_host_field(
        f_base, [&](FieldT<ComplexD>& f_h) { f_h.get_elem(xl, mu) += coef; });
  }
}

template <typename T>
void set_box_source_plusm(SpinPropagator4dT<T>& f, const ComplexD& coef,
                          const Coordinate& xg1, const Coordinate& xg2)
// 0 <= xg1 <= xg2 <= total_site
// FIXME: Do not handle the cross boundary case very well.
{
  TIMER("set_box_source_plusm");
  const Geometry& geo = f.geo();
  SpinMatrixT<T> sm;
  set_unit(sm, coef);
  FieldT<SpinMatrixT<T>>& f_base = f;
  with_host_field(f_base, [&](FieldT<SpinMatrixT<T>>& f_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate xl = geo.coordinate_from_index(index);
      Coordinate xg = geo.coordinate_g_from_l(xl);
      if (xg1 <= xg && xg < xg2) {
        f_h.get_elem(xl) += sm;
      }
    }
  });
}

template <typename T>
void set_wall_source_plusm(SpinPropagator4dT<T>& f, const ComplexD& coef,
                           const Int t)
{
  TIMER("set_wall_source_plusm");
  const Geometry& geo = f.geo();
  Coordinate total_site = geo.total_site();
  qassert(0 <= t && t < total_site[3]);
  const Coordinate xg1(0, 0, 0, t);
  const Coordinate xg2(total_site[0], total_site[1], total_site[2], t + 1);
  set_box_source_plusm(f, coef, xg1, xg2);
}

template <typename T>
void sequential_photon_spin_propagator_plusm(SpinPropagator4dT<T>& src,
                                             const ComplexD coef,
                                             const QedGaugeField& egf,
                                             const SpinPropagator4dT<T>& sol)
{
  TIMER("sequential_photon_spin_propagator_plusm");
  const Geometry& geo = sol.geo();
  FieldT<SpinMatrixT<T>>& src_base = src;
  HostFieldRead<FieldT<ComplexD>> egf_host(egf);
  HostFieldRead<FieldT<SpinMatrixT<T>>> sol_host(sol);
  const FieldT<ComplexD>& egf_h = egf_host.get();
  const FieldT<SpinMatrixT<T>>& sol_h = sol_host.get();
  with_host_field(src_base, [&](FieldT<SpinMatrixT<T>>& src_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate xl = geo.coordinate_from_index(index);
      for (Int mu = 0; mu < DIMN; mu++) {
        // a = A_\mu(x)
        ComplexD a = egf_h.get_elem(xl, mu);
        // tmp = \gamma_\mu \psi(x)
        SpinMatrixT<T> tmp =
            SpinMatrixConstantsT<T>::get_cps_gamma(mu) * sol_h.get_elem(xl);
        // tmp = coef * \gamma_\mu A_\mu(x) \psi(x)
        tmp *= (ComplexT<T>)(a * coef);
        src_h.get_elem(xl) += tmp;
      }
    }
  });
}

template <typename T>
SpinMatrixT<T> contract_spin_propagator4d(const SpinPropagator4dT<T>& snk,
                                          const SpinPropagator4dT<T>& src)
{
  TIMER("contractSpinPropagator");
  const Geometry& geo = src.geo();
  SpinMatrixT<T> sum;
  set_zero(sum);
  HostFieldRead<FieldT<SpinMatrixT<T>>> snk_host(snk);
  HostFieldRead<FieldT<SpinMatrixT<T>>> src_host(src);
  const FieldT<SpinMatrixT<T>>& snk_h = snk_host.get();
  const FieldT<SpinMatrixT<T>>& src_h = src_host.get();
#pragma omp parallel
  {
    SpinMatrixT<T> psum;
    set_zero(psum);
#pragma omp for nowait
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate xl = geo.coordinate_from_index(index);
      psum += matrix_adjoint(snk_h.get_elem(xl)) * src_h.get_elem(xl);
    }
    for (Int i = 0; i < omp_get_num_threads(); ++i) {
#pragma omp barrier
      if (omp_get_thread_num() == i) {
        sum += psum;
      }
    }
  }
  glb_sum_in_place(sum);
  return sum;
}

void set_left_expanded_gauge_field(FieldT<ComplexD>& gf1,
                                   const FieldT<ComplexD>& gf);

void free_invert(SpinProp& sp_sol, SpinProp& sp_src, const RealD mass,
                 const RealD m5 = 1.0,
                 const CoordinateD& momtwist = CoordinateD());

// Apply the free DWF inverse in momentum space (no Fourier transform is
// performed; `sp_src` is assumed to already be in momentum space, as produced
// by a forward FFT).  This is the per-momentum kernel used by `free_invert`.
void free_mom_invert(SpinProp& sp_sol, const SpinProp& sp_src, const RealD mass,
                     const RealD m5 = 1.0,
                     const CoordinateD& momtwist = CoordinateD());

void invert_qed(
    SpinProp& sp_sol, const SpinProp& sp_src, const FieldT<ComplexD>& gf1,
    const RealD mass, const RealD m5, const Int ls,
    const vector<ComplexD>& t_wick_phase_factor_vec = vector<ComplexD>(),
    const bool is_dagger = false, const RealD stop_rsd = 1e-8,
    const Long max_num_iter = 50000);

void fermion_field_4d_from_5d_qed(FieldT<ComplexD>& ff4d,
                                  const FieldT<ComplexD>& ff5d, const Int ls,
                                  const Int upper, const Int lower);

void fermion_field_5d_from_4d_qed(FieldT<ComplexD>& ff5d,
                                  const FieldT<ComplexD>& ff4d, const Int ls,
                                  const Int upper, const Int lower);

Long invert_dwf_qed(
    FieldT<ComplexD>& f_out4d, const FieldT<ComplexD>& f_in4d,
    const FieldT<ComplexD>& gf1, const RealD mass, const RealD m5, const Int ls,
    const vector<ComplexD>& t_wick_phase_factor_vec = vector<ComplexD>(),
    const bool is_dagger = false, const RealD stop_rsd = 1e-8,
    const Long max_num_iter = 50000);

ComplexD dot_product(const FieldT<ComplexD>& ff1, const FieldT<ComplexD>& ff2);

Long cg_with_m_dwf_qed(
    FieldT<ComplexD>& f_out5d, const FieldT<ComplexD>& f_in5d,
    const FieldT<ComplexD>& gf1, const RealD mass, const RealD m5, const Int ls,
    const vector<ComplexD>& t_wick_phase_factor_vec = vector<ComplexD>(),
    const bool is_dagger = false, const RealD stop_rsd = 1e-8,
    const Long max_num_iter = 50000);

void multiply_m_dwf_qed(
    FieldT<ComplexD>& f_out5d, const FieldT<ComplexD>& f_in5d,
    const FieldT<ComplexD>& gf1, const RealD mass, const RealD m5, const Int ls,
    const vector<ComplexD>& t_wick_phase_factor_vec = vector<ComplexD>(),
    const bool is_dagger = false);

}  // namespace qlat
