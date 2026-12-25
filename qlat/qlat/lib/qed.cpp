#include <qlat-utils/matrix.h>
#include <qlat-utils/qacc-func.h>
#include <qlat-utils/types.h>
#include <qlat/core.h>
#include <qlat/dslash.h>
#include <qlat/qed.h>

namespace qlat
{  //

void set_left_expanded_gauge_field(FieldT<ComplexD>& gf1,
                                   const FieldT<ComplexD>& gf)
{
  TIMER("set_left_expanded_gauge_field(qed-gf)");
  const Coordinate expansion_left(1, 1, 1, 1);
  const Coordinate expansion_right(0, 0, 0, 0);
  const Geometry geo1 = geo_resize(gf.geo(), expansion_left, expansion_right);
  gf1.init(geo1, 4);
  Qassert(gf1.geo() == geo1);
  gf1 = gf;
  refresh_expanded_1(gf1);
}

void free_invert(SpinProp& sp_sol, SpinProp& sp_src, const RealD mass,
                 const RealD m5, const CoordinateD& momtwist)
{
  TIMER("free_invert(qed-ff)");
  sp_sol.init(sp_src);
  prop_spin_propagator4d(sp_sol, mass, m5, momtwist);
}

void free_mom_invert(SpinProp& sp_sol, const SpinProp& sp_src, const RealD mass,
                     const RealD m5, const CoordinateD& momtwist)
{
  TIMER("free_mom_invert(qed-ff)");
  sp_sol.init(sp_src);
  prop_mom_spin_propagator4d(sp_sol, mass, m5, momtwist);
}

void invert_qed(SpinProp& sp_sol, const SpinProp& sp_src,
                const FieldT<ComplexD>& gf1, const RealD mass, const RealD m5,
                const Int ls, const vector<ComplexD>& t_wick_phase_factor_vec,
                const bool is_dagger, const RealD stop_rsd,
                const Long max_num_iter)
// sp_sol and sp_src are 4d spin propagator.
// They cannot be the same object.
//
// mass is the masss of the fermion, for example, its value can be `0.1`.
// m5 should typically to 1.0
// ls should typically to a large even integer, such as 64.
//
// set_left_expanded_gauge_field(gf1, gf);
{
  TIMER("invert_qed(qed-sp)");
  Qassert(sp_src.multiplicity == 1);
  const Geometry& geo = sp_src.geo();
  Qassert(geo.is_only_local);
  Qassert(&sp_sol != &sp_src);
  sp_sol.init(geo, sp_src.multiplicity);
  Qassert(sp_sol.geo() == geo);
  Qassert(sp_sol.multiplicity == 1);
  FieldT<ComplexD> sp_sol_c, sp_src_c;
  qswap_cast(sp_sol_c, sp_sol);
  sp_src_c = sp_src.as_type<ComplexD>();
  Qassert(sp_sol_c.multiplicity == 4 * 4);
  Qassert(sp_src_c.multiplicity == 4 * 4);
  FieldT<ComplexD> sol4d, src4d;
  sol4d.init(geo, 4);
  src4d.init(geo, 4);
  ensure_acc(sp_sol_c);
  ensure_acc(sp_src_c);
  ensure_acc(sol4d);
  ensure_acc(src4d);
  for (Int i = 0; i < 4; ++i) {
    for (Int j = 0; j < 4; ++j) {
      set_field_m(src4d, sp_src_c, j, j * 4 + i);
    }
    invert_dwf_qed(sol4d, src4d, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                   is_dagger, stop_rsd, max_num_iter);
    for (Int j = 0; j < 4; ++j) {
      set_field_m(sp_sol_c, sol4d, j * 4 + i, j);
    }
  }
  qswap_cast(sp_sol, sp_sol_c);
}

void fermion_field_4d_from_5d_qed(FieldT<ComplexD>& ff4d,
                                  const FieldT<ComplexD>& ff5d, const Int ls,
                                  const Int upper, const Int lower)
// upper componets are right handed
// lower componets are left handed
{
  TIMER("fermion_field_4d_from_5d_qed(qed-ff)");
  Qassert(ff5d.multiplicity == 4 * ls);
  const Geometry& geo = ff5d.geo();
  Qassert(geo.is_only_local);
  ensure_acc(ff4d);
  ensure_acc(ff5d);
  ff4d.init(geo, 4);
  set_zero(ff4d);
  qacc_for(index, geo.local_volume(), {
    const ConstVector<ComplexD> iv = ff5d.get_elems_const(index);
    Vector<ComplexD> v = ff4d.get_elems(index);
    v[0] = iv[upper * 4 + 0];
    v[1] = iv[upper * 4 + 1];
    v[2] = iv[lower * 4 + 2];
    v[3] = iv[lower * 4 + 3];
  });
}

void fermion_field_5d_from_4d_qed(FieldT<ComplexD>& ff5d,
                                  const FieldT<ComplexD>& ff4d, const Int ls,
                                  const Int upper, const Int lower)
// upper componets are right handed
// lower componets are left handed
{
  TIMER("fermion_field_5d_from_4d_qed");
  Qassert(ff4d.multiplicity == 4);
  const Geometry& geo = ff4d.geo();
  Qassert(geo.is_only_local);
  ensure_acc(ff5d);
  ensure_acc(ff4d);
  ff5d.init(geo, 4 * ls);
  set_zero(ff5d);
  qacc_for(index, geo.local_volume(), {
    const ConstVector<ComplexD> iv = ff4d.get_elems_const(index);
    Vector<ComplexD> v = ff5d.get_elems(index);
    v[upper * 4 + 0] = iv[0];
    v[upper * 4 + 1] = iv[1];
    v[lower * 4 + 2] = iv[2];
    v[lower * 4 + 3] = iv[3];
  });
}

Long invert_dwf_qed(FieldT<ComplexD>& f_out4d, const FieldT<ComplexD>& f_in4d,
                    const FieldT<ComplexD>& gf1, const RealD mass,
                    const RealD m5, const Int ls,
                    const vector<ComplexD>& t_wick_phase_factor_vec,
                    const bool is_dagger, const RealD stop_rsd,
                    const Long max_num_iter)
// properly project to 4d fermion field
// if is_dagger is false (default), then M out = in
// if is_dagger is true, then M^dag out = in
//
// mass is the masss of the fermion, for example, its value can be `0.1`.
// m5 should typically to 1.0
// ls should typically to a large even integer, such as 64.
//
// set_left_expanded_gauge_field(gf1, gf);
{
  TIMER("invert_dwf_qed(qed-ff)");
  const Geometry& geo = f_in4d.geo();
  Qassert(geo.is_only_local);
  FieldT<ComplexD> sol5d, src5d;
  sol5d.init(geo, 4 * ls);
  src5d.init(geo, 4 * ls);
  fermion_field_5d_from_4d_qed(src5d, f_in4d, ls, 0, ls - 1);
  set_zero(sol5d);
  multiply_m_dwf_qed(src5d, src5d, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                     !is_dagger);
  const Long iter = cg_with_m_dwf_qed(sol5d, src5d, gf1, mass, m5, ls,
                                      t_wick_phase_factor_vec, is_dagger,
                                      stop_rsd, max_num_iter);
  fermion_field_4d_from_5d_qed(f_out4d, sol5d, ls, ls - 1, 0);
  return iter;
}

ComplexD dot_product(const FieldT<ComplexD>& ff1, const FieldT<ComplexD>& ff2)
// return ff1^dag * ff2
{
  TIMER("dot_product(qed-ff)");
  Qassert(ff1.geo().is_only_local);
  Qassert(ff2.geo().is_only_local);
  Qassert(ff1.geo() == ff2.geo());
  Qassert(ff1.multiplicity == ff2.multiplicity);
  const Geometry& geo = ff1.geo();
  ensure_acc(ff1);
  ensure_acc(ff2);
  FieldT<ComplexD> fsum;
  init_for_compute(fsum, geo, 1);
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const ConstVector<ComplexD> v1 = ff1.get_elems_const(xl);
    const ConstVector<ComplexD> v2 = ff2.get_elems_const(xl);
    qassert(v1.size() == v2.size());
    ComplexD s = 0.0;
    for (Int k = 0; k < v1.size(); ++k) {
      s += qconj(v1[k]) * v2[k];
    }
    fsum.get_elem(index) = s;
  });
  const std::vector<ComplexD> sum = field_glb_sum(fsum);
  return sum[0];
}

Long cg_with_m_dwf_qed(FieldT<ComplexD>& f_out5d,
                       const FieldT<ComplexD>& f_in5d,
                       const FieldT<ComplexD>& gf1, const RealD mass,
                       const RealD m5, const Int ls,
                       const vector<ComplexD>& t_wick_phase_factor_vec,
                       const bool is_dagger, const RealD stop_rsd,
                       const Long max_num_iter)
// if is_dagger is false, then M^dag M out = in
// if is_dagger is true, then M M^dag out = in
//
// mass is the masss of the fermion, for example, its value can be `0.1`.
// m5 should typically to 1.0
// ls should typically to a large even integer, such as 64.
//
// set_left_expanded_gauge_field(gf1, gf);
{
  TIMER("cg_with_m_dwf_qed");
  // Qassert(mass > 0.0);
  Qassert(ls > 0);
  Qassert(stop_rsd >= 0.0);
  Qassert(max_num_iter >= 0);
  Qassert(f_in5d.geo().is_only_local);
  ensure_acc(f_out5d);
  ensure_acc(f_in5d);
  ensure_acc(gf1);
  // Treat out as initial guess (zero if not provided)
  f_out5d.init_zero(f_in5d.geo(), f_in5d.multiplicity);
  Qassert(f_out5d.geo().is_only_local);
  Qassert(f_out5d.multiplicity == f_in5d.multiplicity);
  Qassert(gf1.multiplicity == 4);
  Qassert(is_matching_geo(gf1.geo(), f_in5d.geo()));
  if (max_num_iter == 0) {
    return 0;
  }
  // implement conjugate gradient with normal equation solver
  FieldT<ComplexD> r, p, tmp, ap;
  r = f_in5d;
  multiply_m_dwf_qed(tmp, f_out5d, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                     is_dagger);
  multiply_m_dwf_qed(tmp, tmp, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                     !is_dagger);
  r -= tmp;
  p = r;
  const RealD qnorm_in = qnorm(f_in5d);
  displayln_info(
      fname +
      ssprintf(
          ": start max_num_iter=%4ld        sqrt(qnorm_in)=%.3E stop_rsd=%.3E",
          max_num_iter, sqrt(qnorm_in), stop_rsd));
  RealD qnorm_r = qnorm(r);
  for (Long iter = 1; iter <= max_num_iter; ++iter) {
    multiply_m_dwf_qed(ap, p, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                       is_dagger);
    multiply_m_dwf_qed(ap, ap, gf1, mass, m5, ls, t_wick_phase_factor_vec,
                       !is_dagger);
    const RealD alpha = qnorm_r / dot_product(p, ap).real();
    tmp = p;
    tmp *= alpha;
    f_out5d += tmp;
    tmp = ap;
    tmp *= alpha;
    r -= tmp;
    const RealD new_qnorm_r = qnorm(r);
    if (is_cg_verbose()) {
      displayln_info(
          fname +
          ssprintf(": iter=%4ld sqrt(qnorm_r/qnorm_in)=%.3E stop_rsd=%.3E",
                   iter, sqrt(new_qnorm_r / qnorm_in), stop_rsd));
    }
    if (new_qnorm_r <= qnorm_in * sqr(stop_rsd)) {
      displayln_info(
          fname +
          ssprintf(
              ": final iter=%4ld sqrt(qnorm_r/qnorm_in)=%.3E stop_rsd=%.3E",
              iter, sqrt(new_qnorm_r / qnorm_in), stop_rsd));
      return iter;
    }
    const RealD beta = new_qnorm_r / qnorm_r;
    p *= beta;
    p += r;
    qnorm_r = new_qnorm_r;
  }
  displayln_info(fname + ssprintf(": final iter=%4ld (exceeded max_num_iter) "
                                  "sqrt(qnorm_r/qnorm_in)=%.3E stop_rsd=%.3E",
                                  max_num_iter + 1, sqrt(qnorm_r / qnorm_in),
                                  stop_rsd));
  return max_num_iter + 1;
}

void multiply_m_dwf_qed(FieldT<ComplexD>& f_out5d,
                        const FieldT<ComplexD>& f_in5d,
                        const FieldT<ComplexD>& gf1, const RealD mass,
                        const RealD m5, const Int ls,
                        const vector<ComplexD>& t_wick_phase_factor_vec,
                        const bool is_dagger)
// in.geo() should not be expanded.
// out can be the same object as in.
// mass is the masss of the fermion, for example, its value can be `0.1`.
// m5 should typically to 1.0
// ls should typically to a large even integer, such as 64.
//
// \Pi_k exp(-H a_t) -> \Pi_k exp(-t_wick_phase_factor_vec[k] H a_t)
// Here a_t is the lattice spacing in the time direction.
// Wick rotation rule:
// a_t -> t_wick_phase_factor_vec[k] a_t
// 1 / a_t -> 1 / t_wick_phase_factor_vec[k] (1 / a_t)
// 1 / a_t^2 -> 1 / t_wick_phase_factor_vec[k]^2 (1 / a_t)^2
//
// set_left_expanded_gauge_field(gf1, gf);
{
  TIMER("multiply_m_dwf_qed");
  // Qassert(mass > 0.0);
  Qassert(ls > 0);
  const Geometry& geo = f_in5d.geo();
  Qassert(f_in5d.geo().is_only_local);
  const Geometry& geo_gf1 = gf1.geo();
  Qassert(is_matching_geo(geo, geo_gf1));
  const Coordinate size_node = geo_gf1.geon.size_node;
  for (Int mu = 0; mu < DIMN; ++mu) {
    if (size_node[mu] > 1) {
      Qassert(geo_gf1.expansion_left[mu] == 1);
      Qassert(geo_gf1.expansion_right[mu] == 0);
    }
  }
  const Int t_size = geo.total_site()[3];
  if (t_wick_phase_factor_vec.size() > 0) {
    Qassert(t_wick_phase_factor_vec.size() == t_size);
  }
  Qassert(gf1.multiplicity == 4);
  Qassert(f_in5d.multiplicity == 4 * ls);
  Qassert(geo.is_only_local == true);
  ensure_acc(f_out5d);
  ensure_acc(f_in5d);
  ensure_acc(gf1);
  if (t_wick_phase_factor_vec.size() > 0) {
    // The Wick-rotation table is read inside the device kernel; stage it to
    // the device side in place (legacy Uvm inputs are already device-side).
    ensure_acc(const_cast<vector<ComplexD>&>(t_wick_phase_factor_vec));
  }
  const Coordinate expansion_left(1, 1, 1, 1);
  const Coordinate expansion_right(1, 1, 1, 1);
  const Geometry geo1 = geo_resize(geo, expansion_left, expansion_right);
  Qassert(geo.eo == 0);
  Qassert(geo1.eo == 0);
  Qassert(geo_gf1.eo == 0);
  const boxGeneric<SpinMatrixConstants>& smc = get_spin_matrix_constants();
  FieldT<ComplexD> in1;
  init_for_compute(in1, geo1, 4 * ls);
  in1 = f_in5d;
  refresh_expanded_1(in1);
  f_out5d.init(geo, 4 * ls);
  Qassert(f_out5d.geo().is_only_local);
  set_zero(f_out5d);
  const RealD dagger_factor = is_dagger ? -1.0 : 1.0;
  qacc_for(index, geo.local_volume(), {
    const SpinMatrix& gamma_5 = smc().gamma5;
    const array<SpinMatrix, 4>& gammas = smc().cps_gammas;
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Int tg = xg[3];
    ComplexD t_wick_phase_factor = 1.0;
    ComplexD t_wick_phase_factor_m = 1.0;
    if (t_wick_phase_factor_vec.size() > 0) {
      qassert(tg >= 0 and tg < t_size);
      t_wick_phase_factor = t_wick_phase_factor_vec[tg];
      t_wick_phase_factor_m =
          t_wick_phase_factor_vec[(tg - 1 + t_size) % t_size];
    }
    if (is_dagger) {
      t_wick_phase_factor = qconj(t_wick_phase_factor);
      t_wick_phase_factor_m = qconj(t_wick_phase_factor_m);
    }
    const ComplexD t_wick_phase_factor_avg =
        0.5 * t_wick_phase_factor + 0.5 * t_wick_phase_factor_m;
    const ComplexD t_wick_phase_factor_inv_avg =
        0.5 / t_wick_phase_factor + 0.5 / t_wick_phase_factor_m;
    Vector<ComplexD> v = f_out5d.get_elems(index);
    {
      const ConstVector<ComplexD> iv = in1.get_elems_const(xl);
      vec_plusm(v,
                (ComplexD)((4.0 - m5) * t_wick_phase_factor_avg +
                           t_wick_phase_factor_inv_avg),
                iv);
      const Vector<ComplexD> iv_m(iv.p + 4, 4 * (ls - 1));
      const Vector<ComplexD> iv_p(iv.p, 4 * (ls - 1));
      const Vector<ComplexD> iv_m0(iv.p, 4);
      const Vector<ComplexD> iv_p0(iv.p + 4 * (ls - 1), 4);
      Vector<ComplexD> v_m(v.p, 4 * (ls - 1));
      Vector<ComplexD> v_p(v.p + 4, 4 * (ls - 1));
      Vector<ComplexD> v_m0(v.p + 4 * (ls - 1), 4);
      Vector<ComplexD> v_p0(v.p, 4);
      vec_plusm(v_m, (ComplexD)(-0.5 * t_wick_phase_factor_avg), iv_m);
      vec_plusm(v_p, (ComplexD)(-0.5 * t_wick_phase_factor_avg), iv_p);
      vec_plusm(v_m0, (ComplexD)(0.5 * mass * t_wick_phase_factor_avg), iv_m0);
      vec_plusm(v_p0, (ComplexD)(0.5 * mass * t_wick_phase_factor_avg), iv_p0);
      mat_mul_multi_vec_plusm(
          v_m, (ComplexD)(dagger_factor * 0.5 * t_wick_phase_factor_avg),
          gamma_5, iv_m);
      mat_mul_multi_vec_plusm(
          v_p, (ComplexD)(-dagger_factor * 0.5 * t_wick_phase_factor_avg),
          gamma_5, iv_p);
      mat_mul_multi_vec_plusm(
          v_m0,
          (ComplexD)(-dagger_factor * 0.5 * mass * t_wick_phase_factor_avg),
          gamma_5, iv_m0);
      mat_mul_multi_vec_plusm(
          v_p0,
          (ComplexD)(dagger_factor * 0.5 * mass * t_wick_phase_factor_avg),
          gamma_5, iv_p0);
    }
    for (Int mu = 0; mu < 4; ++mu) {
      const Coordinate xl_p = coordinate_shifts(xl, mu);
      const Coordinate xl_m = coordinate_shifts(xl, -mu - 1);
      ComplexD u_p = gf1.get_elem(xl, mu);
      ComplexD u_m = 1.0 / gf1.get_elem(xl_m, mu);
      if (is_dagger) {
        u_p = qconj(1.0 / u_p);
        u_m = qconj(1.0 / u_m);
      }
      ComplexD tf_1 = 1.0;
      ComplexD tfm_1 = 1.0;
      ComplexD tf_2 = 1.0;
      ComplexD tfm_2 = 1.0;
      if (mu == 3) {
        tf_1 = 1.0;
        tfm_1 = 1.0;
        tf_2 = 1.0 / t_wick_phase_factor;
        tfm_2 = 1.0 / t_wick_phase_factor_m;
      } else {
        tf_1 = t_wick_phase_factor_avg;
        tfm_1 = t_wick_phase_factor_avg;
        tf_2 = t_wick_phase_factor_avg;
        tfm_2 = t_wick_phase_factor_avg;
      }
      const ConstVector<ComplexD> iv_p = in1.get_elems_const(xl_p);
      const ConstVector<ComplexD> iv_m = in1.get_elems_const(xl_m);
      vec_plusm(v, (ComplexD)(-(0.5 * tf_2) * u_p), iv_p);
      vec_plusm(v, (ComplexD)(-(0.5 * tfm_2) * u_m), iv_m);
      mat_mul_multi_vec_plusm(v, (ComplexD)(dagger_factor * 0.5 * u_p * tf_1),
                              gammas[mu], iv_p);
      mat_mul_multi_vec_plusm(v, (ComplexD)(-dagger_factor * 0.5 * u_m * tfm_1),
                              gammas[mu], iv_m);
    }
  });
}

}  // namespace qlat
