#pragma once

#include "hlbl-sl-table.h"
#include "muon-line.h"

namespace qlat
{  //

void set_m_z_field_tag(SelectedPointsT<RealD>& smf_d,
                       const PointsSelection& psel_d, const Geometry& geo,
                       const Coordinate& xg_x, const Coordinate& xg_y,
                       const RealD a, const Int tag);

// ------------------------------------------------------------------------

qacc ManyMagneticMoments simple_pion_projection(const CoordinateD& x,
                                                const CoordinateD& y,
                                                const CoordinateD& z)
{
  const CoordinateD mid_yz = (y + z) / 2;
  const CoordinateD x_mid_yz = x - mid_yz;
  const CoordinateD y_z = y - z;
  array<array<RealD, 4>, 3> eps_eps_xyz;
  set_zero(eps_eps_xyz);
  for (Int i = 0; i < 3; ++i) {
    for (Int rho = 0; rho < 4; ++rho) {
      for (Int j = 0; j < 3; ++j) {
        for (Int k = 0; k < 3; ++k) {
          for (Int m = 0; m < 4; ++m) {
            eps_eps_xyz[i][rho] += epsilon_tensor_acc(i, j, k) *
                                   epsilon_tensor_acc(rho, k, j, m) *
                                   x_mid_yz[m];
          }
        }
      }
    }
  }
  array<array<RealD, 4>, 4> eps_yz_xyz;
  set_zero(eps_yz_xyz);
  for (Int sigma = 0; sigma < 4; ++sigma) {
    for (Int lambda = 0; lambda < 4; ++lambda) {
      for (Int r = 0; r < 4; ++r) {
        for (Int s = 0; s < 4; ++s) {
          eps_yz_xyz[sigma][lambda] +=
              epsilon_tensor_acc(sigma, lambda, r, s) * y_z[r] * x_mid_yz[s];
        }
      }
    }
  }
  ManyMagneticMoments ret;
  set_zero(ret);
  for (Int i = 0; i < 3; ++i) {
    for (Int rho = 0; rho < 4; ++rho) {
      for (Int sigma = 0; sigma < 4; ++sigma) {
        for (Int lambda = 0; lambda < 4; ++lambda) {
          get_m_comp(ret, i, rho, sigma, lambda) =
              0.5 * eps_eps_xyz[i][rho] * eps_yz_xyz[sigma][lambda];
        }
      }
    }
  }
  return ret;
}

qacc ManyMagneticMoments pion_projection(const CoordinateD& x,
                                         const CoordinateD& y,
                                         const CoordinateD& z)
// y z are close
// x and y z are two ends of the pion
{
  const ManyMagneticMoments mmm = simple_pion_projection(x, y, z);
  RealD sum = 0.0;
  for (Int i = 0; i < 3; ++i) {
    for (Int rho = 0; rho < 4; ++rho) {
      for (Int sigma = 0; sigma < 4; ++sigma) {
        for (Int lambda = 0; lambda < 4; ++lambda) {
          sum += sqr(get_m_comp(mmm, i, rho, sigma, lambda));
        }
      }
    }
  }
  if (sum == 0.0) {
    return mmm;
  } else {
    return (1.0 / sqrt(sum)) * mmm;
  }
}

qacc ManyMagneticMoments pion_projection(const Coordinate& x,
                                         const Coordinate& y,
                                         const Coordinate& z,
                                         const Coordinate& total_site,
                                         const bool is_permute)
// if is_permute == false,
// y z should be located on one end of the pion,
// x is on the other end.
{
  ManyMagneticMoments mmm;
  set_zero(mmm);
  const Coordinate xy = smod(x - y, total_site);
  const Coordinate xz = smod(x - z, total_site);
  const Coordinate zz = smod(z - z, total_site);
  const Coordinate yz = smod(y - z, total_site);
  if (xy != xz - yz) {
    return mmm;
  }
  const long xy_len = sqr(xy);
  const long xz_len = sqr(xz);
  const long yz_len = sqr(yz);
  if (is_permute) {
    if (yz_len <= xz_len and yz_len <= xy_len) {
      return pion_projection(xz, yz, zz);
    } else if (xy_len <= xz_len and xy_len <= yz_len) {
      return permute_rho_sigma_nu(pion_projection(zz, xz, yz), 1, 2, 0);
    } else if (xz_len <= xy_len and xz_len <= yz_len) {
      return permute_rho_sigma_nu(pion_projection(yz, zz, xz), 2, 0, 1);
    }
  } else {
    return pion_projection(xz, yz, zz);
  }
  qassert(false);
  return mmm;
}

// ------------------------------------------------------------------------

void set_local_current_from_props(SelectedPointsT<WilsonMatrix>& scf,
                                  const SelectedPointsT<WilsonMatrix>& sprop1,
                                  const SelectedPointsT<WilsonMatrix>& sprop2,
                                  const PointsSelection& psel_d,
                                  const Geometry& geo);

template <typename M>
struct CurrentMoments {
  vector<array<M, 3 * 3>> d;
  // moment = 0.5 * epsilon_tensor(i, j, k) * smod_sym(xg[j] - ref[j],
  // total_site[j]) * d[ xg[j] ][3*j + k]
  //
  void init() { clear(d); }
  void init(const Int lsize)
  {
    init();
    d.resize(lsize);
    set_zero(d);
  }
};

using CurrentMomentsWilsonMatrix = CurrentMoments<WilsonMatrix>;

namespace hlbl_contract_detail
{  //

template <typename M>
qacc array<M, 3> get_selected_points_prefix3(const SelectedPointsT<M>& sp,
                                             const Long idx)
// Read the first three elements of selected point `idx` without changing the
// container's memory type.  Host reads are staged element-by-element through
// the existing host helpers; device code reads the (Acc) payload directly.
{
  array<M, 3> ret;
#ifdef QLAT_IN_ACC
  for (Int k = 0; k < 3; ++k) {
    qassert(0 <= k and k < sp.multiplicity);
    ret[k] = sp.get_elem(idx, k);
  }
#else
  qassert(3 <= sp.multiplicity);
  const Long offset = idx * sp.multiplicity;
  for (Int k = 0; k < 3; ++k) {
    ret[k] = contract_field_detail::get_vector_elem_host(sp.points, offset + k);
  }
#endif
  return ret;
}

template <typename M>
qacc M get_selected_points_scalar(const SelectedPointsT<M>& sp, const Long idx)
// Read a multiplicity-1 selected point scalar, staging on the host when
// needed; device code reads the (Acc) payload directly.
{
#ifdef QLAT_IN_ACC
  return sp.get_elem(idx);
#else
  return contract_field_detail::get_psel_elem_host(sp, idx);
#endif
}

qacc Coordinate get_psel_coordinate(const PointsSelection& psel, const Long idx)
// Read `psel[idx]`, staging the coordinate metadata on the host when needed;
// device code reads the (Acc) payload directly.
{
#ifdef QLAT_IN_ACC
  return psel[idx];
#else
  return contract_field_detail::get_vector_elem_host(psel.xgs, idx);
#endif
}

}  // namespace hlbl_contract_detail

template <typename M>
qacc array<M, 3> simple_moment(const CurrentMoments<M>& cm,
                               const CoordinateD& ref,
                               const Coordinate& total_site)
{
  const Int lsize =
      std::max(total_site[0], std::max(total_site[1], total_site[2]));
  array<M, 3> ret;
  set_zero(ret);
#ifndef QLAT_IN_ACC
  // Host-only staging of the small per-site moment payload; Cpu/Both alias
  // the source (Both syncs to Cpu), Acc is copied once.  The source memory
  // type is left unchanged.
  HostReadView<array<M, 3 * 3>> cm_d_host(cm.d);
  const array<M, 3 * 3>* cm_d = cm_d_host.data();
#else
  const vector<array<M, 3 * 3>>& cm_d = cm.d;
#endif
  for (Int x = 0; x < lsize; ++x) {
    for (Int i = 0; i < 3; ++i) {
      for (Int j = 0; j < 3; ++j) {
        if (i == j) {
          continue;
        }
        for (Int k = 0; k < 3; ++k) {
          if (i == k or j == k) {
            continue;
          }
          ret[i] += (ComplexD)(0.5 * epsilon_tensor_acc(i, j, k) *
                               smod_sym(x - ref[j], (RealD)total_site[j])) *
                    cm_d[x][3 * j + k];
        }
      }
    }
  }
  return ret;
}

template <typename M>
qacc array<M, 3> simple_moment_with_contact_subtract(
    const CurrentMoments<M>& cm, const CoordinateD& ref,
    const Coordinate& total_site, const SelectedPointsT<M>& current,
    const PointsSelection& psel_d, const SelectedPointsT<RealD>& psel_d_prob_xy,
    const Long idx)
// subtract over weighting due to sparsening for both xg_z and xg_op.
{
  const Coordinate xg_op =
      hlbl_contract_detail::get_psel_coordinate(psel_d, idx);
  const RealD prob =
      hlbl_contract_detail::get_selected_points_scalar(psel_d_prob_xy, idx);
  const RealD weight = 1.0 / prob;
  const RealD sub_coef = 1.0 - weight;
  const array<M, 3> cv =
      hlbl_contract_detail::get_selected_points_prefix3(current, idx);
  array<M, 3> ret = simple_moment(cm, ref, total_site);
  for (Int i = 0; i < 3; ++i) {
    for (Int j = 0; j < 3; ++j) {
      if (i == j) {
        continue;
      }
      for (Int k = 0; k < 3; ++k) {
        if (i == k or j == k) {
          continue;
        }
        ret[i] +=
            (sub_coef * 0.5 * (ComplexD)epsilon_tensor_acc(i, j, k) *
             (ComplexD)smod_sym(xg_op[j] - ref[j], (RealD)total_site[j])) *
            cv[k];
      }
    }
  }
  return ret;
}

enum struct ChooseReferenceLabel : Int {
  RefFar,
  RefClose,
  RefCenter,
};

inline ChooseReferenceLabel choose_reference_label(const std::string& label)
{
  if (does_string_have_tag(label, "ref-far")) {
    return ChooseReferenceLabel::RefFar;
  } else if (does_string_have_tag(label, "ref-close")) {
    return ChooseReferenceLabel::RefClose;
  } else if (does_string_have_tag(label, "ref-center")) {
    return ChooseReferenceLabel::RefCenter;
  } else {
    Qassert(false);
    return ChooseReferenceLabel::RefFar;
  }
  Qassert(false);
  return ChooseReferenceLabel::RefFar;
}

qacc CoordinateD choose_reference(const Coordinate& xg_x,
                                  const Coordinate& xg_y,
                                  const Coordinate& xg_z,
                                  const Coordinate& total_site,
                                  const ChooseReferenceLabel& label)
{
  const long dis2_xy = sqr(smod(xg_x - xg_y, total_site));
  const long dis2_xz = sqr(smod(xg_x - xg_z, total_site));
  const long dis2_yz = sqr(smod(xg_y - xg_z, total_site));
  if (ChooseReferenceLabel::RefFar == label) {
    if (dis2_xy < dis2_xz and dis2_xy < dis2_yz) {
      return CoordinateD(xg_z);
    } else if (dis2_xz < dis2_xy and dis2_xz < dis2_yz) {
      return CoordinateD(xg_y);
    } else if (dis2_yz < dis2_xy and dis2_yz < dis2_xz) {
      return CoordinateD(xg_x);
    } else {
      return mod(
          CoordinateD(xg_z) + 1.0 / 3.0 *
                                  CoordinateD(smod(xg_x - xg_z, total_site) +
                                              smod(xg_y - xg_z, total_site)),
          total_site);
    }
  } else if (ChooseReferenceLabel::RefClose == label) {
    if (dis2_xy < dis2_xz and dis2_xy < dis2_yz) {
      return middle_mod(CoordinateD(xg_x), CoordinateD(xg_y),
                        CoordinateD(total_site));
    } else if (dis2_xz < dis2_xy and dis2_xz < dis2_yz) {
      return middle_mod(CoordinateD(xg_x), CoordinateD(xg_z),
                        CoordinateD(total_site));
    } else if (dis2_yz < dis2_xy and dis2_yz < dis2_xz) {
      return middle_mod(CoordinateD(xg_y), CoordinateD(xg_z),
                        CoordinateD(total_site));
    } else {
      return mod(
          CoordinateD(xg_z) + 1.0 / 3.0 *
                                  CoordinateD(smod(xg_x - xg_z, total_site) +
                                              smod(xg_y - xg_z, total_site)),
          total_site);
    }
  } else if (ChooseReferenceLabel::RefCenter == label) {
    return mod(
        CoordinateD(xg_z) + 1.0 / 3.0 *
                                CoordinateD(smod(xg_x - xg_z, total_site) +
                                            smod(xg_y - xg_z, total_site)),
        total_site);
  } else {
    qassert(false);
  }
  qassert(false);
  return CoordinateD();
}

RealD set_psel_d_prob_xy(SelectedPointsT<RealD>& psel_d_prob_xy,
                         const PointsSelection& psel,
                         SelectedPointsT<RealD>& psel_prob,
                         const PointsSelection& psel_d,
                         const SelectedPointsT<RealD>& psel_d_prob,
                         const Long idx_xg_x, const Long idx_xg_y);

void set_current_moments_from_current(
    CurrentMoments<WilsonMatrix>& cm,
    const SelectedPointsT<WilsonMatrix>& current, const PointsSelection& psel_d,
    const SelectedPointsT<RealD>& psel_d_prob_xy, const Geometry& geo);

Int glb_sum_in_place(CurrentMoments<WilsonMatrix>& cm);

void contract_four_loop(SelectedPointsT<ComplexD>& f_loop_i_rho_sigma_lambda,
                        const ComplexD& coef, const Coordinate& xg_x,
                        const Coordinate& xg_y,
                        const SelectedPointsT<WilsonMatrix>& c_xy,
                        const SelectedPointsT<WilsonMatrix>& c_yx,
                        const CurrentMoments<WilsonMatrix>& cm_xy,
                        const CurrentMoments<WilsonMatrix>& cm_yx,
                        const PointsSelection& psel_d,
                        const SelectedPointsT<RealD>& psel_d_prob_xy,
                        const Geometry& geo, const Long r_sq_limit,
                        const std::string& label);

void contract_four_combine(
    SlTable& t, SlTable& t_pi, const ComplexD& coef, const Geometry& geo,
    const Coordinate& xg_x, const Coordinate& xg_y,
    const SelectedPointsT<ComplexD>& f_loop_i_rho_sigma_lambda,
    const SelectedPointsT<RealD>& smf, const PointsSelection& psel_d,
    const Long r_sq_limit);

inline std::vector<std::string> get_clbl_inf_ref_tags(
    const std::string& job_tag)
{
  (void)job_tag;
  std::vector<std::string> tags;
  tags.push_back("ref-far");
  tags.push_back("ref-close");
  tags.push_back("ref-center");
  return tags;
}

// ------------------------------------------------------------------------

inline std::vector<std::string> contract_four_pair_labels(
    const std::vector<std::string>& tags)
{
  TIMER_VERBOSE("contract_four_pair_labels");
  std::vector<std::string> labels;
  for (Int i = 0; i < (int)tags.size(); ++i) {
    std::string label = tags[i] + " proj-all";
    std::string label_pi = tags[i] + " proj-pi";
    labels.push_back(label);
    labels.push_back(label_pi);
  }
  return labels;
}

std::vector<SlTable> contract_four_pair_no_glb_sum(
    const ComplexD& coef, const PointsSelection& psel,
    const PointsSelection& psel_d, const SelectedPointsT<RealD>& psel_d_prob_xy,
    const Geometry& geo, const Long idx_xg_x, const Long idx_xg_y,
    const SelectedPointsT<RealD>& smf_d,
    const SelectedPointsT<WilsonMatrix>& sc_xy,
    const SelectedPointsT<WilsonMatrix>& sc_yx,
    const CurrentMoments<WilsonMatrix>& cm_xy,
    const CurrentMoments<WilsonMatrix>& cm_yx, const Int inv_type,
    const std::vector<std::string>& tags, const Long r_sq_limit,
    const RealD muon_mass, const RealD z_v);

// ------------------------------------------------------------------------

inline std::vector<std::string> contract_two_plus_two_pair_labels()
{
  TIMER("contract_two_plus_two_pair_labels");
  std::vector<std::string> tags;
  tags.push_back("sub");
  tags.push_back("dsub");
  tags.push_back("sub pisl");
  tags.push_back("dsub pisl");
  std::vector<std::string> labels;
  for (Int i = 0; i < (int)tags.size(); ++i) {
    std::string label = tags[i] + " proj-all";
    std::string label_pi = tags[i] + " proj-pi";
    labels.push_back(label);
    labels.push_back(label_pi);
  }
  return labels;
}

std::vector<SlTable> contract_two_plus_two_pair_no_glb_sum(
    Long& n_points_selected, Long& n_points_computed, const ComplexD& coef,
    const Geometry& geo, const PointsSelection& psel,
    const SelectedPointsT<RealD>& psel_prob, const PointsSelection& psel_lps,
    const SelectedPointsT<RealD>& psel_lps_prob, const Long idx_xg_x,
    const SelectedPointsT<ComplexD>& lps_hvp_x,
    const SelectedPointsT<ComplexD>& edl_list_c, const Long r_sq_limit,
    const RealD muon_mass, const RealD z_v);

// Erased handle overloads.
inline void set_m_z_field_tag(SelectedPoints& smf_d,
                              const PointsSelection& psel_d,
                              const Geometry& geo, const Coordinate& xg_x,
                              const Coordinate& xg_y, const RealD a,
                              const Int tag)
{
  set_m_z_field_tag(smf_d.as_typed<RealD>(), psel_d, geo, xg_x, xg_y, a, tag);
}

inline void set_local_current_from_props(SelectedPoints& scf,
                                         const SelectedPoints& sprop1,
                                         const SelectedPoints& sprop2,
                                         const PointsSelection& psel_d,
                                         const Geometry& geo)
{
  set_local_current_from_props(scf.as_typed<WilsonMatrix>(),
                               sprop1.as_typed<WilsonMatrix>(),
                               sprop2.as_typed<WilsonMatrix>(), psel_d, geo);
}

inline RealD set_psel_d_prob_xy(SelectedPoints& psel_d_prob_xy,
                                const PointsSelection& psel,
                                SelectedPoints& psel_prob,
                                const PointsSelection& psel_d,
                                const SelectedPoints& psel_d_prob,
                                const Long idx_xg_x, const Long idx_xg_y)
{
  return set_psel_d_prob_xy(psel_d_prob_xy.as_typed<RealD>(), psel,
                            psel_prob.as_typed<RealD>(), psel_d,
                            psel_d_prob.as_typed<RealD>(), idx_xg_x, idx_xg_y);
}

inline void set_current_moments_from_current(
    CurrentMoments<WilsonMatrix>& cm, const SelectedPoints& current,
    const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy,
    const Geometry& geo)
{
  set_current_moments_from_current(cm, current.as_typed<WilsonMatrix>(), psel_d,
                                   psel_d_prob_xy.as_typed<RealD>(), geo);
}

inline std::vector<SlTable> contract_four_pair_no_glb_sum(
    const ComplexD& coef, const PointsSelection& psel,
    const PointsSelection& psel_d, const SelectedPoints& psel_d_prob_xy,
    const Geometry& geo, const Long idx_xg_x, const Long idx_xg_y,
    const SelectedPoints& smf_d, const SelectedPoints& sc_xy,
    const SelectedPoints& sc_yx, const CurrentMoments<WilsonMatrix>& cm_xy,
    const CurrentMoments<WilsonMatrix>& cm_yx, const Int inv_type,
    const std::vector<std::string>& tags, const Long r_sq_limit,
    const RealD muon_mass, const RealD z_v)
{
  return contract_four_pair_no_glb_sum(
      coef, psel, psel_d, psel_d_prob_xy.as_typed<RealD>(), geo, idx_xg_x,
      idx_xg_y, smf_d.as_typed<RealD>(), sc_xy.as_typed<WilsonMatrix>(),
      sc_yx.as_typed<WilsonMatrix>(), cm_xy, cm_yx, inv_type, tags, r_sq_limit,
      muon_mass, z_v);
}

inline std::vector<SlTable> contract_two_plus_two_pair_no_glb_sum(
    Long& n_points_selected, Long& n_points_computed, const ComplexD& coef,
    const Geometry& geo, const PointsSelection& psel,
    const SelectedPoints& psel_prob, const PointsSelection& psel_lps,
    const SelectedPoints& psel_lps_prob, const Long idx_xg_x,
    const SelectedPoints& lps_hvp_x, const SelectedPoints& edl_list_c,
    const Long r_sq_limit, const RealD muon_mass, const RealD z_v)
{
  return contract_two_plus_two_pair_no_glb_sum(
      n_points_selected, n_points_computed, coef, geo, psel,
      psel_prob.as_typed<RealD>(), psel_lps, psel_lps_prob.as_typed<RealD>(),
      idx_xg_x, lps_hvp_x.as_typed<ComplexD>(), edl_list_c.as_typed<ComplexD>(),
      r_sq_limit, muon_mass, z_v);
}

}  // namespace qlat
