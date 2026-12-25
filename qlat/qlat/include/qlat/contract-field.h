#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat/contract-wall-src-prop.h>

namespace qlat
{  //

namespace contract_field_detail
{  //

template <typename M>
M get_vector_elem_host(const vector<M>& v, const Long offset)
// Read a single element on the host without changing `v`'s memory type.
// Host-accessible payloads (Cpu/Uvm/Comm) are read directly; a dual Both
// payload syncs just the requested element; a device-only payload (Acc)
// copies just that element from the device side.  This keeps per-element
// contraction reads from staging an entire selection for every lookup.
{
  qassert(0 <= offset and offset < v.size());
  const MemType mem_type = v.get_mem_type();
#ifdef QLAT_USE_ACC
  if (not is_host_accessible(mem_type)) {
    M elem;
    const char* p_acc = (const char*)v.memory_view.get_storage_p_acc();
    qassert(p_acc != NULL);
    copy_mem((void*)&elem, MemType::Cpu,
             (const void*)(p_acc + offset * (Long)sizeof(M)), MemType::Acc,
             (Long)sizeof(M));
    return elem;
  }
#endif
  if (is_both_dual_mem_type(mem_type)) {
    v.sync_to_cpu(offset, 1);
  }
  return v[offset];
}

template <typename M, bool B>
M get_sel_elem_host(const SelectedFieldT<M, B>& sf, const Long idx)
{
  qassert(1 == sf.multiplicity);
  return get_vector_elem_host(sf.field, idx);
}

template <typename M, bool B>
M get_psel_elem_host(const SelectedPointsT<M, B>& sp, const Long idx)
{
  qassert(1 == sp.multiplicity);
  return get_vector_elem_host(sp.points, idx);
}

}  // namespace contract_field_detail

template <typename M>
void acc_field(FieldT<M>& f, const SelectedFieldT<M>& sf,
               const ShiftShufflePlan& ssp)
{
  TIMER("acc_field(f,coef,sf,ssp)");
  SelectedFieldT<M> sf_shifted;
  field_shift(sf_shifted, sf, ssp);
  acc_field(f, sf_shifted, ssp.fsel);
}

inline void contract_psel_fsel_distribution_acc(FieldM<ComplexD, 1>& pos,
                                                const Coordinate& xg_y,
                                                const FieldSelection& fsel,
                                                const ShiftShufflePlan& ssp)
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
{
  TIMER_VERBOSE("contract_psel_fsel_distribution");
  Qassert(ssp.shift == -xg_y);
  Qassert(ssp.is_reflect == false);
  SelectedFieldT<ComplexD> s_pos;
  s_pos.init(fsel, 1);
  const ComplexD coef = 1.0 / get_fsel_prob(fsel);
#pragma omp parallel for
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    s_pos.get_elem(idx) = coef;
  }
  acc_field(pos, s_pos, ssp);
}

template <typename M>
void rescale_field_with_psel_fsel_distribution(
    FieldT<M>& f, const FieldM<ComplexD, 1>& pfdist)
{
  TIMER_VERBOSE("rescale_field_with_psel_fsel_distribution");
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  HostFieldRead<FieldT<ComplexD>> pfdist_host(pfdist);
  const FieldT<ComplexD>& pfdist_h = pfdist_host.get();
  with_host_field(f, [&](FieldT<M>& f_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const ComplexD factor = pfdist_h.get_elem(xl);
      Vector<M> fv = f_h.get_elems(xl);
      if (factor != 0.0) {
        const ComplexD coef = 1.0 / factor;
        for (Int m = 0; m < multiplicity; ++m) {
          fv[m] *= coef;
        }
      } else {
        const Coordinate xg = geo.coordinate_g_from_l(xl);
        displayln(fname +
                  ssprintf(": WARNING: pfdist[%s] = 0.", show(xg).c_str()));
        qassert(qnorm(fv) == 0.0);
      }
    }
  });
}

API array<SpinMatrix, 8>& get_va_matrices();

// -----------------------------------------------------------------------------------

inline void field_permute_mu_nu(FieldM<ComplexD, 8 * 8>& f)
{
  TIMER_VERBOSE("field_permute_mu_nu");
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  FieldT<ComplexD>& f_base = f;
  HostFieldRead<FieldT<ComplexD>> f_old_host(f_base);
  FieldM<ComplexD, 8 * 8> f0;
  f0.init(geo, multiplicity);
  static_cast<FieldT<ComplexD>&>(f0) = f_old_host.get();
  with_host_field(f_base, [&](FieldT<ComplexD>& f_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const ConstVector<ComplexD> fv0 = f0.get_elems_const(index);
      Vector<ComplexD> fv = f_h.get_elems(index);
      for (Int mu = 0; mu < 8; ++mu) {
        for (Int nu = 0; nu < 8; ++nu) {
          fv[mu * 8 + nu] = fv0[nu * 8 + mu];
        }
      }
    }
  });
}

inline void field_conjugate_mu_nu(FieldM<ComplexD, 8 * 8>& f)
{
  TIMER_VERBOSE("field_conjugate_mu_nu");
  const Geometry& geo = f.geo();
  FieldT<ComplexD>& f_base = f;
  with_host_field(f_base, [&](FieldT<ComplexD>& f_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Vector<ComplexD> fv = f_h.get_elems(index);
      for (Int mu = 0; mu < 8; ++mu) {
        const double theta_mu = mu < 4 ? 1.0 : -1.0;
        for (Int nu = 0; nu < 8; ++nu) {
          const double theta_nu = nu < 4 ? 1.0 : -1.0;
          const double coef = theta_mu * theta_nu;
          fv[mu * 8 + nu] = coef * fv[mu * 8 + nu];
        }
      }
    }
  });
}

inline void field_complex_conjugate(FieldT<ComplexD>& f)
{
  TIMER_VERBOSE("field_complex_conjugate");
  const Geometry& geo = f.geo();
  with_host_field(f, [&](FieldT<ComplexD>& f_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Vector<ComplexD> fv = f_h.get_elems(index);
      for (Int m = 0; m < f_h.multiplicity; ++m) {
        fv[m] = qconj(fv[m]);
      }
    }
  });
}

// -----------------------------------------------------------------------------------

inline void contract_meson_vv_unshifted_acc_x(
    Vector<ComplexD> v, const ComplexD coef, const WallSrcProps& wsp1,
    const WallSrcProps& wsp2, const WilsonMatrix& wm3_x_y,
    const Coordinate& xg_x, const Long xg_x_idx, const Coordinate& xg_y,
    const Long xg_y_psel_idx, const Int t_wall, const bool exact)
{
  (void)xg_x;
  (void)xg_y;
  const array<SpinMatrix, 8>& va_ms = get_va_matrices();
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  if (exact) {
    Qassert(wsp1.exact_tslice_mask[t_wall]);
    Qassert(wsp2.exact_tslice_mask[t_wall]);
  }
  const WilsonMatrix wm1_x_tsrc = contract_field_detail::get_sel_elem_host(
      get_prop(wsp1, t_wall, exact), xg_x_idx);
  const WilsonMatrix wm2_y_tsrc = contract_field_detail::get_psel_elem_host(
      get_psel_prop(wsp2, t_wall, exact), xg_y_psel_idx);
  const WilsonMatrix wm1_tsrc_x =
      gamma5 * (WilsonMatrix)matrix_adjoint(wm1_x_tsrc) * gamma5;
  const WilsonMatrix wm_y_tsrc_x = wm2_y_tsrc * gamma5 * wm1_tsrc_x;
  for (Int mu = 0; mu < 8; ++mu) {
    const WilsonMatrix wm = wm_y_tsrc_x * va_ms[mu] * wm3_x_y;
    for (Int nu = 0; nu < 8; ++nu) {
      const Int mu_nu = 8 * mu + nu;
      v[mu_nu] += coef * matrix_trace(wm, va_ms[nu]);
    }
  }
}

inline void contract_meson_vv_unshifted_acc_x(
    Vector<ComplexD> v, const ComplexD coef, const WallSrcProps& wsp1,
    const WallSrcProps& wsp2, const WilsonMatrix& wm3_x_y,
    const Coordinate& xg_x, const Long xg_x_idx, const Coordinate& xg_y,
    const Long xg_y_psel_idx, const Int t_wall)
// perform AMA correction for wall src props
{
  Qassert(wsp1.exact_tslice_mask.size() == wsp2.exact_tslice_mask.size());
  Qassert(0 <= t_wall and t_wall < (int)wsp1.exact_tslice_mask.size());
  const bool has_exact = wsp1.exact_tslice_mask[t_wall];
  Qassert(wsp2.exact_tslice_mask[t_wall] == has_exact);
  if (has_exact) {
    const double sloppy_exact_ratio_1 = wsp1.sloppy_exact_ratio_1;
    Qassert(sloppy_exact_ratio_1 == wsp2.sloppy_exact_ratio_1);
    const ComplexD coef1 = sloppy_exact_ratio_1 * coef;
    const ComplexD coef2 = (1.0 - sloppy_exact_ratio_1) * coef;
    contract_meson_vv_unshifted_acc_x(v, coef1, wsp1, wsp2, wm3_x_y, xg_x,
                                      xg_x_idx, xg_y, xg_y_psel_idx, t_wall,
                                      true);
    contract_meson_vv_unshifted_acc_x(v, coef2, wsp1, wsp2, wm3_x_y, xg_x,
                                      xg_x_idx, xg_y, xg_y_psel_idx, t_wall,
                                      false);
  } else {
    contract_meson_vv_unshifted_acc_x(v, coef, wsp1, wsp2, wm3_x_y, xg_x,
                                      xg_x_idx, xg_y, xg_y_psel_idx, t_wall,
                                      false);
  }
}

inline void contract_meson_vv_unshifted(
    std::vector<SelectedFieldT<ComplexD>>& sfs, const WallSrcProps& wsp1,
    const WallSrcProps& wsp2, const SelProp& prop3_x_y, const Coordinate& xg_y,
    const Long xg_y_psel_idx, const Int tsep, const PointsSelection& psel,
    const FieldSelection& fsel)
// fsel.prob is NOT accounted.
{
  TIMER_VERBOSE("contract_meson_vv_acc_unshifted");
  Qassert(psel[xg_y_psel_idx] == xg_y);
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  const Int multiplicity = 8 * 8;
  clear(sfs);
  sfs.resize(2);
  for (Int i = 0; i < (int)sfs.size(); ++i) {
    sfs[i].init(fsel, multiplicity);
    set_zero(sfs[i]);
  }
  SelectedFieldT<ComplexD>& s_decay = sfs[0];
  SelectedFieldT<ComplexD>& s_fission = sfs[1];
  const Int yt = xg_y[3];
  HostFieldRead<SelProp> prop3_host(prop3_x_y);
  const SelProp& prop3_h = prop3_host.get();
#pragma omp parallel for
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    const Long xg_x_idx = idx;
    const Long index = fsel.indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Coordinate& xg_x = xg;
    const Int xt = xg[3];
    Int t_src, t_snk;
    if (smod(xt - yt, total_site[3]) >= 0) {
      t_src = mod(yt - tsep, total_site[3]);
      t_snk = mod(xt + tsep, total_site[3]);
    } else {
      t_src = mod(xt - tsep, total_site[3]);
      t_snk = mod(yt + tsep, total_site[3]);
    }
    const WilsonMatrix& wm3_x_y = prop3_h.get_elem(idx);
    Vector<ComplexD> vd = s_decay.get_elems(idx);
    Vector<ComplexD> vf = s_fission.get_elems(idx);
    contract_meson_vv_unshifted_acc_x(vd, 1.0, wsp1, wsp2, wm3_x_y, xg_x,
                                      xg_x_idx, xg_y, xg_y_psel_idx, t_src);
    contract_meson_vv_unshifted_acc_x(vf, 1.0, wsp1, wsp2, wm3_x_y, xg_x,
                                      xg_x_idx, xg_y, xg_y_psel_idx, t_snk);
  }
  SYNC_NODE();
}

inline void contract_meson_vv_acc(
    FieldM<ComplexD, 8 * 8>& decay, FieldM<ComplexD, 8 * 8>& fission,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const SelProp& prop3_x_y, const Coordinate& xg_y, const Long xg_y_psel_idx,
    const Int tsep, const PointsSelection& psel, const FieldSelection& fsel,
    const ShiftShufflePlan& ssp)
// xg_y = psel[xg_y_psel_idx] is the point src location for prop3_x_y
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
{
  TIMER_VERBOSE("contract_meson_vv_acc");
  const Geometry& geo = fsel.f_rank.geo();
  Qassert(is_initialized(decay) == is_initialized(fission));
  Qassert(geo == prop3_x_y.geo());
  Qassert(fsel.n_elems == prop3_x_y.n_elems);
  Qassert(is_initialized(wsp1));
  Qassert(is_initialized(wsp2));
  Qassert(is_initialized(prop3_x_y));
  Qassert(psel[xg_y_psel_idx] == xg_y);
  Qassert(ssp.shift == -xg_y);
  Qassert(ssp.is_reflect == false);
  std::vector<SelectedFieldT<ComplexD>> sfs;
  contract_meson_vv_unshifted(sfs, wsp1, wsp2, prop3_x_y, xg_y, xg_y_psel_idx,
                              tsep, psel, fsel);
  Qassert(sfs.size() == 2);
  SelectedFieldT<ComplexD>& s_decay = sfs[0];
  SelectedFieldT<ComplexD>& s_fission = sfs[1];
  const ComplexD coef = 1.0 / get_fsel_prob(fsel);
  s_decay *= coef;
  s_fission *= coef;
  acc_field(decay, s_decay, ssp);
  acc_field(fission, s_fission, ssp);
}

// -----------------------------------------------------------------------------------

inline WilsonMatrix get_wsnk_prop_avg(const WallSrcProps& wsp, const Int t_snk,
                                      const bool exact_snk, const Int t_src,
                                      const bool exact_src)
{
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  const WilsonMatrix wm_snk_src = contract_field_detail::get_psel_elem_host(
      get_wsnk_prop(wsp, t_src, exact_src), t_snk);
  const WilsonMatrix wm_src_snk = contract_field_detail::get_psel_elem_host(
      get_wsnk_prop(wsp, t_snk, exact_snk), t_src);
  return (ComplexD)0.5 *
         (wm_snk_src +
          gamma5 * (WilsonMatrix)matrix_adjoint(wm_src_snk) * gamma5);
}

inline void contract_meson_vv_meson_unshifted_acc_x(
    Vector<ComplexD> v, const ComplexD coef, const WallSrcProps& wsp1,
    const WallSrcProps& wsp2, const WallSrcProps& wsp3,
    const WilsonMatrix& wm4_x_y, const Coordinate& xg_x, const Long xg_x_idx,
    const Coordinate& xg_y, const Long xg_y_psel_idx, const Int t_wall_snk,
    const bool exact_snk, const Int t_wall_src, const bool exact_src)
{
  (void)xg_x;
  (void)xg_y;
  const array<SpinMatrix, 8>& va_ms = get_va_matrices();
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  if (exact_src) {
    Qassert(wsp1.exact_tslice_mask[t_wall_src]);
    Qassert(wsp2.exact_tslice_mask[t_wall_src]);
    Qassert(wsp3.exact_tslice_mask[t_wall_src]);
  }
  if (exact_snk) {
    Qassert(wsp1.exact_tslice_mask[t_wall_snk]);
    Qassert(wsp2.exact_tslice_mask[t_wall_snk]);
    Qassert(wsp3.exact_tslice_mask[t_wall_snk]);
  }
  const WilsonMatrix wm1_x_tsnk = contract_field_detail::get_sel_elem_host(
      get_prop(wsp1, t_wall_snk, exact_snk), xg_x_idx);
  const WilsonMatrix wm2_y_tsrc = contract_field_detail::get_psel_elem_host(
      get_psel_prop(wsp2, t_wall_src, exact_src), xg_y_psel_idx);
  const WilsonMatrix wm1_tsnk_x =
      gamma5 * (WilsonMatrix)matrix_adjoint(wm1_x_tsnk) * gamma5;
  const WilsonMatrix wm3_tsrc_tsnk =
      gamma5 *
      get_wsnk_prop_avg(wsp3, t_wall_src, exact_src, t_wall_snk, exact_snk) *
      gamma5;
  const WilsonMatrix wm_y_tsrc_tsnk_x = wm2_y_tsrc * wm3_tsrc_tsnk * wm1_tsnk_x;
  for (Int mu = 0; mu < 8; ++mu) {
    const WilsonMatrix wm = wm_y_tsrc_tsnk_x * va_ms[mu] * wm4_x_y;
    for (Int nu = 0; nu < 8; ++nu) {
      const Int mu_nu = 8 * mu + nu;
      v[mu_nu] += coef * matrix_trace(wm, va_ms[nu]);
    }
  }
}

inline void contract_meson_vv_meson_unshifted_acc_x(
    Vector<ComplexD> v, const ComplexD coef, const WallSrcProps& wsp1,
    const WallSrcProps& wsp2, const WallSrcProps& wsp3,
    const WilsonMatrix& wm4_x_y, const Coordinate& xg_x, const Long xg_x_idx,
    const Coordinate& xg_y, const Long xg_y_psel_idx, const Int t_wall_snk,
    const Int t_wall_src)
// perform AMA correction for wall src props
{
  Qassert(wsp1.exact_tslice_mask.size() == wsp2.exact_tslice_mask.size());
  Qassert(wsp1.exact_tslice_mask.size() == wsp3.exact_tslice_mask.size());
  Qassert(0 <= t_wall_snk and t_wall_snk < (int)wsp1.exact_tslice_mask.size());
  Qassert(0 <= t_wall_src and t_wall_src < (int)wsp1.exact_tslice_mask.size());
  const bool has_exact_snk = wsp1.exact_tslice_mask[t_wall_snk];
  Qassert(wsp2.exact_tslice_mask[t_wall_snk] == has_exact_snk);
  Qassert(wsp3.exact_tslice_mask[t_wall_snk] == has_exact_snk);
  const bool has_exact_src = wsp1.exact_tslice_mask[t_wall_src];
  Qassert(wsp2.exact_tslice_mask[t_wall_src] == has_exact_src);
  Qassert(wsp3.exact_tslice_mask[t_wall_src] == has_exact_src);
  if (t_wall_src == t_wall_snk and has_exact_src) {
    Qassert(has_exact_src == has_exact_snk);
    const double sloppy_exact_ratio_1 = wsp1.sloppy_exact_ratio_1;
    Qassert(sloppy_exact_ratio_1 == wsp2.sloppy_exact_ratio_1);
    const ComplexD coef1 = sloppy_exact_ratio_1 * coef;
    const ComplexD coef2 = (1.0 - sloppy_exact_ratio_1) * coef;
    contract_meson_vv_meson_unshifted_acc_x(v, coef1, wsp1, wsp2, wsp3, wm4_x_y,
                                            xg_x, xg_x_idx, xg_y, xg_y_psel_idx,
                                            t_wall_snk, true, t_wall_src, true);
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef2, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
        xg_y_psel_idx, t_wall_snk, false, t_wall_src, false);
  } else if (has_exact_src and has_exact_snk) {
    const double sloppy_exact_ratio_11 = wsp1.sloppy_exact_ratio_11;
    const double sloppy_exact_ratio_1 = wsp1.sloppy_exact_ratio_1;
    Qassert(sloppy_exact_ratio_1 == wsp2.sloppy_exact_ratio_1);
    const ComplexD coef1 = sloppy_exact_ratio_11 * coef;
    const ComplexD coef2 =
        (sloppy_exact_ratio_1 - sloppy_exact_ratio_11) * coef;
    const ComplexD coef3 =
        (1.0 - 2.0 * sloppy_exact_ratio_1 + sloppy_exact_ratio_11) * coef;
    contract_meson_vv_meson_unshifted_acc_x(v, coef1, wsp1, wsp2, wsp3, wm4_x_y,
                                            xg_x, xg_x_idx, xg_y, xg_y_psel_idx,
                                            t_wall_snk, true, t_wall_src, true);
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef2, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
        xg_y_psel_idx, t_wall_snk, false, t_wall_src, true);
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef2, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
        xg_y_psel_idx, t_wall_snk, true, t_wall_src, false);
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef3, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
        xg_y_psel_idx, t_wall_snk, false, t_wall_src, false);
  } else if (has_exact_snk or has_exact_src) {
    const double sloppy_exact_ratio_1 = wsp1.sloppy_exact_ratio_1;
    Qassert(sloppy_exact_ratio_1 == wsp2.sloppy_exact_ratio_1);
    const ComplexD coef1 = sloppy_exact_ratio_1 * coef;
    const ComplexD coef2 = (1.0 - sloppy_exact_ratio_1) * coef;
    if (has_exact_snk and (not has_exact_src)) {
      contract_meson_vv_meson_unshifted_acc_x(
          v, coef1, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
          xg_y_psel_idx, t_wall_snk, true, t_wall_src, false);
    } else if ((not has_exact_snk) and has_exact_src) {
      contract_meson_vv_meson_unshifted_acc_x(
          v, coef1, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
          xg_y_psel_idx, t_wall_snk, false, t_wall_src, true);
    } else {
      Qassert(false);
    }
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef2, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y,
        xg_y_psel_idx, t_wall_snk, false, t_wall_src, false);
  } else if ((not has_exact_snk) and (not has_exact_src)) {
    contract_meson_vv_meson_unshifted_acc_x(
        v, coef, wsp1, wsp2, wsp3, wm4_x_y, xg_x, xg_x_idx, xg_y, xg_y_psel_idx,
        t_wall_snk, false, t_wall_src, false);
  } else {
    Qassert(false);
  }
}

inline void contract_meson_vv_meson_unshifted(
    std::vector<SelectedFieldT<ComplexD>>& meson_vv_meson,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const WallSrcProps& wsp3, const SelProp& prop4_x_y, const Coordinate& xg_y,
    const Long xg_y_psel_idx, const Int tsep, const PointsSelection& psel,
    const FieldSelection& fsel)
// fsel.prob is NOT accounted.
{
  TIMER_VERBOSE("contract_meson_vv_meson_unshifted");
  Qassert(psel[xg_y_psel_idx] == xg_y);
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  const Int multiplicity = 7 * 7;
  clear(meson_vv_meson);
  meson_vv_meson.resize(2);
  for (Int i = 0; i < (int)meson_vv_meson.size(); ++i) {
    meson_vv_meson[i].init(fsel, multiplicity);
    set_zero(meson_vv_meson[i]);
  }
  SelectedFieldT<ComplexD>& meson_vv_meson_forward = meson_vv_meson[0];
  SelectedFieldT<ComplexD>& meson_vv_meson_backward = meson_vv_meson[1];
  const Int yt = xg_y[3];
  HostFieldRead<SelProp> prop4_host(prop4_x_y);
  const SelProp& prop4_h = prop4_host.get();
#pragma omp parallel for
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    const Long xg_x_idx = idx;
    const Long index = fsel.indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Coordinate& xg_x = xg;
    const Int xt = xg[3];
    Int t_src, t_snk;
    if (smod(xt - yt, total_site[3]) >= 0) {
      t_src = mod(yt - tsep, total_site[3]);
      t_snk = mod(xt + tsep, total_site[3]);
    } else {
      t_src = mod(xt - tsep, total_site[3]);
      t_snk = mod(yt + tsep, total_site[3]);
    }
    const WilsonMatrix& wm4_x_y = prop4_h.get_elem(idx);
    Vector<ComplexD> vf = meson_vv_meson_forward.get_elems(idx);
    Vector<ComplexD> vb = meson_vv_meson_backward.get_elems(idx);
    contract_meson_vv_meson_unshifted_acc_x(vf, 1.0, wsp1, wsp2, wsp3, wm4_x_y,
                                            xg_x, xg_x_idx, xg_y, xg_y_psel_idx,
                                            t_snk, t_src);
    contract_meson_vv_meson_unshifted_acc_x(vb, 1.0, wsp1, wsp2, wsp3, wm4_x_y,
                                            xg_x, xg_x_idx, xg_y, xg_y_psel_idx,
                                            t_src, t_snk);
  }
  SYNC_NODE();
}

inline void contract_meson_vv_meson_acc(
    FieldM<ComplexD, 8 * 8>& forward, FieldM<ComplexD, 8 * 8>& backward,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const WallSrcProps& wsp3, const SelProp& prop4_x_y, const Coordinate& xg_y,
    const Long xg_y_psel_idx, const Int tsep, const PointsSelection& psel,
    const FieldSelection& fsel, const ShiftShufflePlan& ssp)
// xg_y = psel[xg_y_psel_idx] is the point src location for prop3_x_y
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
{
  TIMER_VERBOSE("contract_meson_vv_meson_acc");
  const Geometry& geo = fsel.f_rank.geo();
  Qassert(is_initialized(forward) == is_initialized(backward));
  Qassert(geo == prop4_x_y.geo());
  Qassert(fsel.n_elems == prop4_x_y.n_elems);
  Qassert(is_initialized(wsp1));
  Qassert(is_initialized(wsp2));
  Qassert(is_initialized(wsp3));
  Qassert(is_initialized(prop4_x_y));
  Qassert(psel[xg_y_psel_idx] == xg_y);
  Qassert(ssp.shift == -xg_y);
  Qassert(ssp.is_reflect == false);
  std::vector<SelectedFieldT<ComplexD>> sfs;
  contract_meson_vv_meson_unshifted(sfs, wsp1, wsp2, wsp3, prop4_x_y, xg_y,
                                    xg_y_psel_idx, tsep, psel, fsel);
  Qassert(sfs.size() == 2);
  SelectedFieldT<ComplexD>& s_forward = sfs[0];
  SelectedFieldT<ComplexD>& s_backward = sfs[1];
  const ComplexD coef = 1.0 / get_fsel_prob(fsel);
  s_forward *= coef;
  s_backward *= coef;
  acc_field(forward, s_forward, ssp);
  acc_field(backward, s_backward, ssp);
}

// -----------------------------------------------------------------------------------

inline void contract_chvp(SelectedFieldT<ComplexD>& chvp,
                          const SelProp& prop1_x_y, const SelProp& prop2_x_y,
                          const FieldSelection& fsel)
// fsel.prob is NOT accounted.
{
  TIMER_VERBOSE("contract_chvp");
  const array<SpinMatrix, 8>& va_ms = get_va_matrices();
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  Qassert(fsel.n_elems == prop1_x_y.n_elems);
  Qassert(fsel.n_elems == prop2_x_y.n_elems);
  const Int multiplicity = 8 * 8;
  ensure_acc(chvp);
  ensure_acc(prop1_x_y);
  ensure_acc(prop2_x_y);
  chvp.init();
  chvp.init(fsel, multiplicity);
  qacc_for(idx, fsel.n_elems, {
    const WilsonMatrix& wm1_x_y = prop1_x_y.get_elem(idx);
    const WilsonMatrix& wm2_x_y = prop2_x_y.get_elem(idx);
    const WilsonMatrix wm2_y_x =
        gamma5 * (WilsonMatrix)matrix_adjoint(wm2_x_y) * gamma5;
    Vector<ComplexD> chvp_v = chvp.get_elems(idx);
    for (Int mu = 0; mu < 8; ++mu) {
      const WilsonMatrix wm = wm2_y_x * va_ms[mu] * wm1_x_y;
      for (Int nu = 0; nu < 8; ++nu) {
        const Int mu_nu = 8 * mu + nu;
        chvp_v[mu_nu] = matrix_trace(wm, va_ms[nu]);
      }
    }
  });
}

inline void contract_chvp_16(FieldM<ComplexD, 16>& chvp,
                             const Propagator4d& prop1_x_y,
                             const Propagator4d& prop2_x_y)
// chvp.get_elem(x, mu * 4 + nu) ==
// tr(g5_herm(prop2_x_y.get_elem(x)) * gammas[mu]
// * prop1_x_y.get_elem(x) * gammas[nu])
//
// mu: polarization at sink location x
// nu: polarization at source location y
{
  TIMER_VERBOSE("contract_chvp_16");
  const array<SpinMatrix, 4>& gammas = SpinMatrixConstants::get_cps_gammas();
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  const Geometry& geo = prop1_x_y.geo();
  const Int multiplicity = prop1_x_y.multiplicity;
  Qassert(multiplicity == 1);
  Qassert(is_matching_geo(geo, prop2_x_y.geo()));
  Qassert(prop1_x_y.geo().is_only_local);
  Qassert(prop2_x_y.geo().is_only_local);
  ensure_acc(static_cast<const FieldT<ComplexD>&>(chvp));
  ensure_acc(static_cast<const FieldT<WilsonMatrix>&>(prop1_x_y));
  ensure_acc(static_cast<const FieldT<WilsonMatrix>&>(prop2_x_y));
  chvp.init();
  chvp.init(geo);
  set_zero(chvp);
  Qassert(chvp.multiplicity == 16);
  qacc_for(index, geo.local_volume(), {
    const WilsonMatrix& wm1_x_y = prop1_x_y.get_elem(index);
    const WilsonMatrix& wm2_x_y = prop2_x_y.get_elem(index);
    const WilsonMatrix wm2_y_x =
        gamma5 * (WilsonMatrix)matrix_adjoint(wm2_x_y) * gamma5;
    Vector<ComplexD> chvp_v = chvp.get_elems(index);
    for (Int mu = 0; mu < 4; ++mu) {
      const WilsonMatrix wm = wm2_y_x * gammas[mu] * wm1_x_y;
      for (Int nu = 0; nu < 4; ++nu) {
        const Int mu_nu = 4 * mu + nu;
        chvp_v[mu_nu] = matrix_trace(wm, gammas[nu]);
      }
    }
  });
}

// -----------------------------------------------------------------------------------

inline LatDataT<ComplexD> meson_snk_src_shift(const LatDataT<ComplexD>& ld,
                                              const Int shift)
{
  TIMER_VERBOSE("meson_snk_src_shift");
  Qassert(ld.info.size() == 2);
  const Int t_size = ld.info[0].size;
  Qassert(t_size == ld.info[1].size);
  LatDataT<ComplexD> ld_s;
  ld_s.info = ld.info;
  lat_data_alloc(ld_s);
  set_zero(ld_s);
#pragma omp parallel for collapse(2)
  for (Int tsnk = 0; tsnk < t_size; ++tsnk) {
    for (Int tsrc = 0; tsrc < t_size; ++tsrc) {
      const array<int, 2> idx = make_array<int>(tsnk, tsrc);
      const Int tsnk_s = mod(tsnk + shift, t_size);
      const Int tsrc_s = mod(tsrc + shift, t_size);
      const array<int, 2> idx_s = make_array<int>(tsnk_s, tsrc_s);
      lat_data_get(ld_s, idx_s)[0] = lat_data_get_const(ld, idx)[0];
    }
  }
  return ld_s;
}

inline void contract_meson_chvp_acc(
    FieldM<ComplexD, 8 * 8>& mchvp,
    const LatDataT<ComplexD>& ld_meson_snk_src_1_2,
    const FieldM<ComplexD, 8 * 8>& chvp_3_4, const Int tsep)
// ld_meson_snk_src_1_2 should already shifted to origin (t_y -> 0)
// chvp_3_4 already should shifted to origin (xg_y -> 0)
{
  TIMER_VERBOSE("contract_meson_chvp_acc");
  Qassert(is_initialized(ld_meson_snk_src_1_2));
  Qassert(is_initialized(chvp_3_4));
  const Geometry& geo = chvp_3_4.geo();
  const Int multiplicity = chvp_3_4.multiplicity;
  const Coordinate total_site = geo.total_site();
  if (not is_initialized(mchvp)) {
    mchvp.init(geo);
    set_zero(mchvp);
  }
  FieldT<ComplexD>& mchvp_base = mchvp;
  HostFieldRead<FieldT<ComplexD>> chvp_host(chvp_3_4);
  const FieldT<ComplexD>& chvp_h = chvp_host.get();
  with_host_field(mchvp_base, [&](FieldT<ComplexD>& mchvp_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Int yt = 0;
      const Int xt = xg[3];
      Int t_src, t_snk;
      if (smod(xt - yt, total_site[3]) >= 0) {
        t_src = mod(yt - tsep, total_site[3]);
        t_snk = mod(xt + tsep, total_site[3]);
      } else {
        t_src = mod(xt - tsep, total_site[3]);
        t_snk = mod(yt + tsep, total_site[3]);
      }
      const array<int, 2> idx = make_array<int>(t_snk, t_src);
      const ComplexD mss = lat_data_get_const(ld_meson_snk_src_1_2, idx)[0];
      Vector<ComplexD> fv = mchvp_h.get_elems(xl);
      const ConstVector<ComplexD> fv0 = chvp_h.get_elems_const(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        fv[m] += mss * fv0[m];
      }
    }
  });
}

}  // namespace qlat
