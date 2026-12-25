#include <qlat/flowed-hmc.h>
#include <qlat/qcd-acc.h>

namespace qlat
{  //

std::string show(const FlowInfo& fi)
{
  std::ostringstream out;
  for (Int i = 0; i < (int)fi.v.size(); ++i) {
    const FlowStepInfo& fsi = fi.v[i];
    out << ssprintf("fi.v[%d]: mask=%d, mu=%d, epsilon=%.4f, flow_size=%d.", i,
                    fsi.mask, fsi.mu, fsi.epsilon, fsi.flow_size);
    if (i != (int)fi.v.size() - 1) {
      out << std::endl;
    }
  }
  return out.str();
}

FlowInfo mk_flow_info_step(const RngState& rs, const double epsilon)
{
  FlowInfo fi;
  fi.v.push_back(FlowStepInfo(2, 3, epsilon));
  fi.v.push_back(FlowStepInfo(1, 3, epsilon));
  fi.v.push_back(FlowStepInfo(2, 2, epsilon));
  fi.v.push_back(FlowStepInfo(1, 2, epsilon));
  fi.v.push_back(FlowStepInfo(2, 1, epsilon));
  fi.v.push_back(FlowStepInfo(1, 1, epsilon));
  fi.v.push_back(FlowStepInfo(2, 0, epsilon));
  fi.v.push_back(FlowStepInfo(1, 0, epsilon));
  random_permute(fi.v, rs);
  return fi;
}

FlowInfo mk_flow_info_step(const RngState& rs, const double epsilon,
                           const double epsilon2)
{
  std::vector<std::vector<FlowStepInfo>> fi1s(4), fi2s(4);
  if (epsilon != 0.0) {
    fi1s[3].push_back(FlowStepInfo(2, 3, epsilon));
    fi1s[3].push_back(FlowStepInfo(1, 3, epsilon));
    fi1s[2].push_back(FlowStepInfo(2, 2, epsilon));
    fi1s[2].push_back(FlowStepInfo(1, 2, epsilon));
    fi1s[1].push_back(FlowStepInfo(2, 1, epsilon));
    fi1s[1].push_back(FlowStepInfo(1, 1, epsilon));
    fi1s[0].push_back(FlowStepInfo(2, 0, epsilon));
    fi1s[0].push_back(FlowStepInfo(1, 0, epsilon));
  }
  if (epsilon2 != 0.0) {
    fi2s[3].push_back(FlowStepInfo(2, 3, epsilon2, 2));
    fi2s[3].push_back(FlowStepInfo(1, 3, epsilon2, 2));
    fi2s[2].push_back(FlowStepInfo(2, 2, epsilon2, 2));
    fi2s[2].push_back(FlowStepInfo(1, 2, epsilon2, 2));
    fi2s[1].push_back(FlowStepInfo(2, 1, epsilon2, 2));
    fi2s[1].push_back(FlowStepInfo(1, 1, epsilon2, 2));
    fi2s[0].push_back(FlowStepInfo(2, 0, epsilon2, 2));
    fi2s[0].push_back(FlowStepInfo(1, 0, epsilon2, 2));
  }
  for (Int i = 0; i < 4; ++i) {
    random_permute(fi1s[i], rs.split(ssprintf("fi1s-%d", i)));
    random_permute(fi2s[i], rs.split(ssprintf("fi2s-%d", i)));
    vector_append(fi1s[i], fi2s[i]);
  }
  random_permute(fi1s, rs);
  FlowInfo fi;
  fi.v = vector_concat(fi1s);
  return fi;
}

static qacc Int is_same_link(const Coordinate& xl, const Int mu,
                             const Coordinate& xl_ref, const Int mu_ref)
// return 0: not the same link
// return 1: the same link, same direction
// return -1: the same link, opposite direction
{
  if (0 <= mu) {
    return mu == mu_ref and xl == xl_ref ? 1 : 0;
  } else {
    return -mu - 1 == mu_ref and coordinate_shifts(xl, mu) == xl_ref ? -1 : 0;
  }
}

// static qacc Int mask_block2_node_from_geo(const Geometry& geo)
// {
//   const Coordinate& coor_node = geo.geon.coor_node;
//   const Coordinate& node_site = geo.node_site;
//   const Coordinate xl = coor_node * node_site;
//   return 2 - (xl[0] / 2 + xl[1] / 2 + xl[2] / 2 + xl[3] / 2) % 2;
// }

static qacc Int mask_block2_from_coordinate(const Coordinate& xl,
                                            const Int mask_block2_node)
{
  return 2 - (mask_block2_node + (xl[0] + 1024) / 2 + (xl[1] + 1024) / 2 +
              (xl[2] + 1024) / 2 + (xl[3] + 1024) / 2) %
                 2;
}

static qacc Int mask_from_coordinate(const Coordinate& xg, const Int flow_size)
{
  if (1 == flow_size) {
    return eo_from_coordinate(xg);
  } else if (2 == flow_size) {
    return mask_block2_from_coordinate(xg, 0);
  } else {
    qassert(false);
    return 0;
  }
}

static qacc Int multiplicity_flow_hmc_plaq(const bool is_same_mask_as_flow)
{
  if (is_same_mask_as_flow) {
    return 1 + 3 * 2;
  } else {
    return 6 + 3 * 2;
  }
}

static qacc Int multiplicity_flow_hmc_srect(const bool is_same_mask_as_flow)
// srect stand for special rectangular plaq
// (the short edge of the rectangule is the flowed link)
{
  if (is_same_mask_as_flow) {
    return 1 + 3 * 4;
  } else {
    return 6 + 3 * 4;
  }
}

static qacc Int multiplicity_flow_hmc_max(const Int flow_size)
{
  if (1 == flow_size) {
    return multiplicity_flow_hmc_plaq(false);
  } else if (2 == flow_size) {
    return multiplicity_flow_hmc_srect(false);
  } else {
    qassert(false);
    return 0;
  }
}

static qacc Int multiplicity_flow_hmc(const bool is_same_mask_as_flow,
                                      const Int flow_size)
{
  if (1 == flow_size) {
    return multiplicity_flow_hmc_plaq(is_same_mask_as_flow);
  } else if (2 == flow_size) {
    return multiplicity_flow_hmc_srect(is_same_mask_as_flow);
  } else {
    qassert(false);
    return 0;
  }
}

static const vector<Long>& get_flowed_hmc_indices_mask_flow_size(
    const Geometry& geo, const Int mask, const Int flow_size)
{
  static Cache<std::string, vector<Long>> cache("flowed_hmc_indices_cache", 8,
                                                2);
  const std::string key =
      ssprintf("%s-%d-%d", show(geo.node_site).c_str(), mask, flow_size);
  vector<Long>& vec = cache[key];
  if (vec.size() == 0) {
    // Metadata readable from both host (fill/plan) and device kernels.
    vec.set_mem_type(MemType::Both);
    Long count = 0;
    qfor(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Int mask_xl = mask_from_coordinate(xg, flow_size);
      if (mask_xl == mask) {
        count += 1;
      }
    });
    vec.resize(count);
    count = 0;
    qfor(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Int mask_xl = mask_from_coordinate(xg, flow_size);
      if (mask_xl == mask) {
        vec[count] = index;
        count += 1;
      }
    });
    vec.sync_to_acc();
  }
  return cache[key];
}

static qacc void set_xl_nu_from_mask_mu_yl_m_plaq(
    Coordinate& xl, int& nu, const Int mask, const Int mu, const Coordinate& yl,
    const Int m, const Geometry& geo, const Int flow_type)
// mask_from_coordinate(xg, 1) = mask
// mask, mu are the flow parameters
//
// xl, mu is the link to be flowed
// yl, nu is the link to calculate derivative
//
// given yl, m is the index of the pair: (xl, mu) (yl, nu)
//
// m: mu(1 xl), (mu+1)%4(2 xl), (mu+2)%4(2 xl), (mu+3)%4(2 xl)
// m: mu(6 xl), (mu+1)%4(2 xl), (mu+2)%4(2 xl), (mu+3)%4(2 xl)
{
  qassert(flow_type == 1);
  const Coordinate yg = geo.coordinate_g_from_l(yl);
  const Int mask_yl = mask_from_coordinate(yg, flow_type);
  if (mask == mask_yl) {
    const Int nu_size = 1;
    if (0 <= m and m < nu_size) {
      nu = mu;
      xl = yl;
    } else {
      qassert(nu_size <= m and m < nu_size + 3 * 2);
      const Int k = (m - nu_size) / 2;
      const Int l = (m - nu_size) % 2;
      nu = mod(mu + k + 1, 4);
      if (0 == l) {
        xl = yl;
      } else if (1 == l) {
        xl = coordinate_shifts(yl, nu, -mu - 1);
      } else {
        qassert(false);
      }
    }
  } else if (mask == 3 - mask_yl) {
    const Int nu_size = 6;
    if (0 <= m and m < nu_size) {
      nu = mu;
      const Int k = m / 2;
      const Int l = m % 2;
      Int dir = mod(nu + k + 1, 4);
      if (0 == l) {
        xl = coordinate_shifts(yl, dir);
      } else if (1 == l) {
        xl = coordinate_shifts(yl, -dir - 1);
      } else {
        qassert(false);
      }
    } else {
      qassert(nu_size <= m and m < nu_size + 3 * 2);
      const Int k = (m - nu_size) / 2;
      const Int l = (m - nu_size) % 2;
      nu = mod(mu + k + 1, 4);
      if (0 == l) {
        xl = coordinate_shifts(yl, -mu - 1);
      } else if (1 == l) {
        xl = coordinate_shifts(yl, nu);
      } else {
        qassert(false);
      }
    }
  } else {
    qassert(false);
  }
  // const Coordinate xg = geo.coordinate_g_from_l(xl);
  qassert(mask == mask_from_coordinate(geo.coordinate_g_from_l(xl), flow_type));
}

static qacc void set_xg_nu_from_mask_mu_yg_m_srect_nu_neq_mu(
    Coordinate& xg, int& nu, const Int mask_yl, const Int nu_size,
    const Int mask, const Int mu, const Coordinate& yg, const Int m,
    const Int flow_type)
{
  (void)mask_yl;
  qassert(flow_type == 2);
  qassert(nu_size <= m and m < nu_size + 3 * 4);
  const Int k = (m - nu_size) / 4;
  const Int l = (m - nu_size) % 4;
  nu = mod(mu + k + 1, 4);
  if (0 == l) {
    xg = coordinate_shifts(yg, -nu - 1);
    while (mask != mask_from_coordinate(xg, flow_type)) {
      xg = coordinate_shifts(xg, nu);
    }
  } else if (1 == l) {
    xg = coordinate_shifts(yg, nu, nu);
    while (mask != mask_from_coordinate(xg, flow_type)) {
      xg = coordinate_shifts(xg, -nu - 1);
    }
  } else if (2 == l) {
    xg = coordinate_shifts(yg, -mu - 1, -nu - 1);
    while (mask != mask_from_coordinate(xg, flow_type)) {
      xg = coordinate_shifts(xg, nu);
    }
  } else if (3 == l) {
    xg = coordinate_shifts(yg, -mu - 1, nu, nu);
    while (mask != mask_from_coordinate(xg, flow_type)) {
      xg = coordinate_shifts(xg, -nu - 1);
    }
  } else {
    qassert(false);
  }
}

static qacc void set_xl_nu_from_mask_mu_yl_m_srect(
    Coordinate& xl, int& nu, const Int mask, const Int mu, const Coordinate& yl,
    const Int m, const Geometry& geo, const Int flow_type)
// mask_from_coordinate(xg, 2) = mask
// mask, mu are the flow parameters
//
// xl, mu is the link to be flowed
// yl, nu is the link to calculate derivative
//
// given yl, m is the index of the pair: (xl, mu) (yl, nu)
//
// m: mu(1 xl), (mu+1)%4(4 xl), (mu+2)%4(4 xl), (mu+3)%4(4 xl)
// m: mu(6 xl), (mu+1)%4(4 xl), (mu+2)%4(4 xl), (mu+3)%4(4 xl)
{
  qassert(flow_type == 2);
  const Coordinate yg = geo.coordinate_g_from_l(yl);
  const Int mask_yl = mask_from_coordinate(yg, flow_type);
  Coordinate xg;
  if (mask == mask_yl) {
    const Int nu_size = 1;
    if (0 <= m and m < nu_size) {
      nu = mu;
      xg = yg;
    } else {
      set_xg_nu_from_mask_mu_yg_m_srect_nu_neq_mu(xg, nu, mask_yl, nu_size,
                                                  mask, mu, yg, m, flow_type);
    }
  } else if (mask == 3 - mask_yl) {
    const Int nu_size = 6;
    if (0 <= m and m < nu_size) {
      nu = mu;
      const Int k = m / 2;
      const Int l = m % 2;
      Int dir = mod(nu + k + 1, 4);
      if (0 == l) {
        xg = coordinate_shifts(yg, dir, dir);
      } else if (1 == l) {
        xg = coordinate_shifts(yg, -dir - 1, -dir - 1);
      } else {
        qassert(false);
      }
    } else {
      set_xg_nu_from_mask_mu_yg_m_srect_nu_neq_mu(xg, nu, mask_yl, nu_size,
                                                  mask, mu, yg, m, flow_type);
    }
  } else {
    qassert(false);
  }
  qassert(mask == mask_from_coordinate(xg, flow_type));
  xl = geo.coordinate_l_from_g(xg);
}

static qacc void set_xl_nu_from_mask_mu_yl_m(Coordinate& xl, int& nu,
                                             const Int mask, const Int mu,
                                             const Coordinate& yl, const Int m,
                                             const Geometry& geo,
                                             const Int flow_type)
{
  if (1 == flow_type) {
    set_xl_nu_from_mask_mu_yl_m_plaq(xl, nu, mask, mu, yl, m, geo, flow_type);
  } else if (2 == flow_type) {
    set_xl_nu_from_mask_mu_yl_m_srect(xl, nu, mask, mu, yl, m, geo, flow_type);
  } else {
    qassert(false);
  }
}

static qacc ColorMatrix gf_srect_staple_no_comm(const GaugeField& gf,
                                                const Coordinate& xl,
                                                const Int mu)
// transpose the same way as gf.get_elem(xl, mu)
//
// only compute subset of rectangular staple (link on the shorter edge)
{
  ColorMatrix acc;
  set_zero(acc);
  for (Int nu = -4; nu < 4; ++nu) {
    if (nu == mu or -nu - 1 == mu) {
      continue;
    }
    acc += gf_wilson_line_no_comm(
        gf, xl, make_array<int>(nu, nu, mu, -nu - 1, -nu - 1));
  }
  return acc;
}

static qacc ColorMatrix gf_flow_staple_no_comm(const GaugeField& gf,
                                               const Coordinate& xl,
                                               const Int mu,
                                               const Int flow_size)
// transpose the same way as gf.get_elem(xl, mu)
//
// only compute subset of rectangular staple (link on the shorter edge)
{
  if (1 == flow_size) {
    return gf_plaq_staple_no_comm(gf, xl, mu);
  } else if (2 == flow_size) {
    return gf_srect_staple_no_comm(gf, xl, mu);
  } else {
    qassert(false);
    return ColorMatrix();
  }
}

void set_flow_staple_mask_mu_no_comm(FieldM<ColorMatrix, 1>& cf,
                                     const GaugeField& gf_ext, const Int mask,
                                     const Int mu, const Int flow_size)
// cf will be initialized
// gf_ext need proper communication
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_flow_staple_mask_mu_no_comm");
  qassert(is_initialized(gf_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  qassert(flow_size == 1 or flow_size == 2);
  const Geometry geo = geo_resize(gf_ext.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(cf);
  ensure_acc(gf_ext);
  cf.init(geo);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    cf.get_elem(xl) = gf_flow_staple_no_comm(gf_ext, xl, mu, flow_size);
  });
}

void gf_flow_plaq_mask_mu_no_comm(GaugeField& gf, const GaugeField& gf0_ext,
                                  const Int mask, const Int mu,
                                  const double epsilon, const Int flow_size)
// mask: flow 1:odd / 2:even site
// mu: flow link direction
// epsilon: is the flow step size
{
  TIMER("gf_flow_plaq_mask_mu_no_comm");
  qassert(is_initialized(gf0_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry geo = geo_resize(gf0_ext.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(gf);
  ensure_acc(gf0_ext);
  gf.init(geo);
  gf = gf0_ext;
  FieldM<ColorMatrix, 1> cf;
  set_flow_staple_mask_mu_no_comm(cf, gf0_ext, mask, mu, flow_size);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const ColorMatrix& c_x_mu = cf.get_elem(xl);
    const ColorMatrix& u0_x_mu = gf0_ext.get_elem(xl, mu);
    const ColorMatrix z_u_x_mu =
        -make_tr_less_anti_herm_matrix(u0_x_mu * matrix_adjoint(c_x_mu));
    const ColorMatrix e_z_u_x_mu = (ComplexD)epsilon * z_u_x_mu;
    const ColorMatrix e_u_x_mu = make_color_matrix_exp(e_z_u_x_mu) * u0_x_mu;
    ColorMatrix& u_x_mu = gf.get_elem(xl, mu);
    u_x_mu = e_u_x_mu;
  });
}

void gf_flow_inv_plaq_mask_mu_no_comm(GaugeField& gf, const GaugeField& gf1_ext,
                                      const Int mask, const Int mu,
                                      const double epsilon, const Int flow_size,
                                      const Int n_iter = 50)
// mask: flow 1:odd / 2:even site
// mu: flow link direction
// epsilon: is the flow step size
{
  TIMER("gf_flow_inv_plaq_mask_mu_no_comm");
  qassert(is_initialized(gf1_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry geo = geo_resize(gf1_ext.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(gf);
  ensure_acc(gf1_ext);
  gf.init(geo);
  gf = gf1_ext;
  FieldM<ColorMatrix, 1> cf;
  set_flow_staple_mask_mu_no_comm(cf, gf1_ext, mask, mu, flow_size);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const ColorMatrix c_x_mu_dagger = matrix_adjoint(cf.get_elem(xl));
    const ColorMatrix& u1_x_mu = gf1_ext.get_elem(xl, mu);
    ColorMatrix u0_x_mu = u1_x_mu;
    for (Int n = 0; n < n_iter; ++n) {
      const ColorMatrix x_u_x_mu =
          -make_tr_less_anti_herm_matrix(u0_x_mu * c_x_mu_dagger);
      const ColorMatrix e_x_u_x_mu = (ComplexD)(-epsilon) * x_u_x_mu;
      u0_x_mu = make_color_matrix_exp(e_x_u_x_mu) * u1_x_mu;
    }
    ColorMatrix& u_x_mu = gf.get_elem(xl, mu);
    u_x_mu = u0_x_mu;
  });
}

void set_marks_flow_plaq_mask_mu(CommMarks& marks, const Geometry& geo,
                                 const Int multiplicity, const std::string& tag)
{
  TIMER_VERBOSE("set_marks_flow_plaq_mask_mu");
  qassert(multiplicity == 4);
  marks.init();
  ensure_acc(marks);
  marks.init(geo, multiplicity);
  set_zero(marks);
  const std::vector<std::string> words = split_line_with_spaces(tag);
  qassert(words.size() == 3);
  const Int mask = read_long(words[0]);
  const Int mu = read_long(words[1]);
  const Int flow_size = read_long(words[2]);
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    for (Int nu = -4; nu < 4; ++nu) {
      if (nu == mu or -nu - 1 == mu) {
        continue;
      }
      if (1 == flow_size) {
        set_marks_field_path(marks, xl, make_array<int>(nu, mu, -nu - 1));
      } else if (2 == flow_size) {
        set_marks_field_path(marks, xl,
                             make_array<int>(nu, nu, mu, -nu - 1, -nu - 1));
      } else {
        qassert(false);
      }
    }
  });
}

void refresh_expanded_gf_flow_plaq_mask_mu(GaugeField& gf_ext, const Int mask,
                                           const Int mu, const Int flow_size)
{
  TIMER("refresh_expanded_gf_flow_plaq_mask_mu");
  QLAT_PUSH_DIAGNOSTIC_DISABLE_DANGLING_REF;
  const CommPlan& plan = get_comm_plan(
      set_marks_flow_plaq_mask_mu, ssprintf("%d %d %d", mask, mu, flow_size),
      gf_ext.geo(), gf_ext.multiplicity);
  QLAT_DIAGNOSTIC_POP;
  refresh_expanded(gf_ext, plan);
}

void gf_flow(GaugeField& gf, const GaugeField& gf0, const FlowInfo& fi)
//
// gf0 is the gauge field which we perform HMC evolution
// gf is supposed to be the desired configuration
//
// The flow operation typically smooth the gauge field.
//
// Normally call this at the end of Flowed-HMC evolution step.
{
  TIMER("gf_flow");
  ensure_acc(gf);
  ensure_acc(gf0);
  const Coordinate expand_left(2, 2, 2, 2);
  const Coordinate expand_right(2, 2, 2, 2);
  const Geometry geo = geo_resize(gf0.geo());
  const Geometry geo_ext = geo_resize(gf0.geo(), expand_left, expand_right);
  GaugeField gf_ext;
  init_for_compute(gf_ext, geo_ext, DIMN);
  gf_ext = gf0;
  for (Int i = 0; i < (int)fi.v.size(); ++i) {
    const FlowStepInfo& fsi = fi.v[i];
    refresh_expanded_gf_flow_plaq_mask_mu(gf_ext, fsi.mask, fsi.mu,
                                          fsi.flow_size);
    gf_flow_plaq_mask_mu_no_comm(gf_ext, gf_ext, fsi.mask, fsi.mu, fsi.epsilon,
                                 fsi.flow_size);
  }
  gf.init(geo);
  gf = gf_ext;
}

void gf_flow_inv(GaugeField& gf, const GaugeField& gf1, const FlowInfo& fi)
//
// gf1 is supposed to be the desired configuration
// gf is the gauge field which we perform HMC evolution
//
// The flow operation typically smooth the gauge field
//
// Normally call this at the beginning of Flowed-HMC evolution step.
{
  TIMER("gf_flow_inv");
  ensure_acc(gf);
  ensure_acc(gf1);
  const Coordinate expand_left(2, 2, 2, 2);
  const Coordinate expand_right(2, 2, 2, 2);
  const Geometry geo = geo_resize(gf1.geo());
  const Geometry geo_ext = geo_resize(gf1.geo(), expand_left, expand_right);
  GaugeField gf_ext;
  init_for_compute(gf_ext, geo_ext, DIMN);
  gf_ext = gf1;
  for (Int i = (int)fi.v.size() - 1; i >= 0; --i) {
    const FlowStepInfo& fsi = fi.v[i];
    refresh_expanded_gf_flow_plaq_mask_mu(gf_ext, fsi.mask, fsi.mu,
                                          fsi.flow_size);
    gf_flow_inv_plaq_mask_mu_no_comm(gf_ext, gf_ext, fsi.mask, fsi.mu,
                                     fsi.epsilon, fsi.flow_size);
  }
  gf.init(geo);
  gf = gf_ext;
}

static qacc array<ColorMatrix, 2> d_uc_mat_plaq_site_no_comm(
    const FieldM<ColorMatrix, 1>& cf, const GaugeField& gf_ext,
    const Coordinate& xl, const Int mu, const Coordinate& yl, const Int nu)
{
  array<ColorMatrix, 2> uc_mats;
  ColorMatrix& uc_pre = uc_mats[0];
  ColorMatrix& uc_post = uc_mats[1];
  const ColorMatrix& u = gf_ext.get_elem(xl, mu);
  if (mu == nu and xl == yl) {
    const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
    set_unit(uc_pre);
    uc_post = u * c_dagger;
    return uc_mats;
  }
  const Coordinate& xl0 = xl;
  Int dir1, dir2, dir3;
  Coordinate xl1, xl2;
  Int n_step = 0;
  Int is_pos_dir = 0;
  for (Int k = -4; k < 4; ++k) {
    dir1 = k;
    dir2 = mu;
    dir3 = -k - 1;
    xl1 = coordinate_shifts(xl0, dir1);
    xl2 = coordinate_shifts(xl1, dir2);
    is_pos_dir = is_same_link(xl0, dir1, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 1;
      break;
    }
    is_pos_dir = is_same_link(xl1, dir2, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 2;
      break;
    }
    is_pos_dir = is_same_link(xl2, dir3, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 3;
      break;
    }
  }
  ColorMatrix d_c_d_s_pre, d_c_d_s_u, d_c_d_s_post;
  if (1 == n_step) {
    set_unit(d_c_d_s_pre);
    d_c_d_s_u = gf_get_link(gf_ext, xl0, dir1);
    d_c_d_s_post =
        gf_get_link(gf_ext, xl1, dir2) * gf_get_link(gf_ext, xl2, dir3);
  } else if (2 == n_step) {
    d_c_d_s_pre = gf_get_link(gf_ext, xl0, dir1);
    d_c_d_s_u = gf_get_link(gf_ext, xl1, dir2);
    d_c_d_s_post = gf_get_link(gf_ext, xl2, dir3);
  } else if (3 == n_step) {
    d_c_d_s_pre =
        gf_get_link(gf_ext, xl0, dir1) * gf_get_link(gf_ext, xl1, dir2);
    d_c_d_s_u = gf_get_link(gf_ext, xl2, dir3);
    set_unit(d_c_d_s_post);
  } else {
    qassert(false);
  }
  if (1 == is_pos_dir) {
    d_c_d_s_post = d_c_d_s_u * d_c_d_s_post;
  } else if (-1 == is_pos_dir) {
    d_c_d_s_pre =
        -d_c_d_s_pre * d_c_d_s_u;  // - sign due to dagger of d_c_d_s_u for T^b
  } else {
    qassert(false);
  }
  uc_pre =
      -u * matrix_adjoint(d_c_d_s_post);  // - sign due to c^\dagger for T^b
  uc_post = matrix_adjoint(d_c_d_s_pre);
  return uc_mats;
}

static qacc array<ColorMatrix, 2> d_uc_mat_srect_site_no_comm(
    const FieldM<ColorMatrix, 1>& cf, const GaugeField& gf_ext,
    const Coordinate& xl, const Int mu, const Coordinate& yl, const Int nu)
{
  array<ColorMatrix, 2> uc_mats;
  ColorMatrix& uc_pre = uc_mats[0];
  ColorMatrix& uc_post = uc_mats[1];
  const ColorMatrix& u = gf_ext.get_elem(xl, mu);
  if (mu == nu and xl == yl) {
    const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
    set_unit(uc_pre);
    uc_post = u * c_dagger;
    return uc_mats;
  }
  const Coordinate& xl0 = xl;
  Int dir1, dir2, dir3;
  Coordinate xl1, xl2, xl3, xl4;
  Int n_step = 0;
  Int is_pos_dir = 0;
  for (Int k = -4; k < 4; ++k) {
    dir1 = k;
    dir2 = mu;
    dir3 = -k - 1;
    xl1 = coordinate_shifts(xl0, dir1);
    xl2 = coordinate_shifts(xl1, dir1);
    xl3 = coordinate_shifts(xl2, dir2);
    xl4 = coordinate_shifts(xl3, dir3);
    is_pos_dir = is_same_link(xl0, dir1, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 1;
      break;
    }
    is_pos_dir = is_same_link(xl1, dir1, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 2;
      break;
    }
    is_pos_dir = is_same_link(xl2, dir2, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 3;
      break;
    }
    is_pos_dir = is_same_link(xl3, dir3, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 4;
      break;
    }
    is_pos_dir = is_same_link(xl4, dir3, yl, nu);
    if (0 != is_pos_dir) {
      n_step = 5;
      break;
    }
  }
  if (n_step == 0) {
#ifndef QLAT_USE_ACC
    qerr(ssprintf("xl=%s ; mu=%d ; yl=%s ; nu=%d", show(xl).c_str(), mu,
                  show(yl).c_str(), nu));
#else
    printf("mu=%d ; nu=%d", mu, nu);
    qassert(false);
#endif
  }
  ColorMatrix d_c_d_s_pre, d_c_d_s_u, d_c_d_s_post;
  if (1 == n_step) {
    set_unit(d_c_d_s_pre);
    d_c_d_s_u = gf_get_link(gf_ext, xl0, dir1);
    d_c_d_s_post =
        gf_get_link(gf_ext, xl1, dir1) * gf_get_link(gf_ext, xl2, dir2) *
        gf_get_link(gf_ext, xl3, dir3) * gf_get_link(gf_ext, xl4, dir3);
  } else if (2 == n_step) {
    d_c_d_s_pre = gf_get_link(gf_ext, xl0, dir1);
    d_c_d_s_u = gf_get_link(gf_ext, xl1, dir1);
    d_c_d_s_post = gf_get_link(gf_ext, xl2, dir2) *
                   gf_get_link(gf_ext, xl3, dir3) *
                   gf_get_link(gf_ext, xl4, dir3);
  } else if (3 == n_step) {
    d_c_d_s_pre =
        gf_get_link(gf_ext, xl0, dir1) * gf_get_link(gf_ext, xl1, dir1);
    d_c_d_s_u = gf_get_link(gf_ext, xl2, dir2);
    d_c_d_s_post =
        gf_get_link(gf_ext, xl3, dir3) * gf_get_link(gf_ext, xl4, dir3);
  } else if (4 == n_step) {
    d_c_d_s_pre = gf_get_link(gf_ext, xl0, dir1) *
                  gf_get_link(gf_ext, xl1, dir1) *
                  gf_get_link(gf_ext, xl2, dir2);
    d_c_d_s_u = gf_get_link(gf_ext, xl3, dir3);
    d_c_d_s_post = gf_get_link(gf_ext, xl4, dir3);
  } else if (5 == n_step) {
    d_c_d_s_pre =
        gf_get_link(gf_ext, xl0, dir1) * gf_get_link(gf_ext, xl1, dir1) *
        gf_get_link(gf_ext, xl2, dir2) * gf_get_link(gf_ext, xl3, dir3);
    d_c_d_s_u = gf_get_link(gf_ext, xl4, dir3);
    set_unit(d_c_d_s_post);
  } else {
    qassert(false);
  }
  if (1 == is_pos_dir) {
    d_c_d_s_post = d_c_d_s_u * d_c_d_s_post;
  } else if (-1 == is_pos_dir) {
    d_c_d_s_pre =
        -d_c_d_s_pre * d_c_d_s_u;  // - sign due to dagger of d_c_d_s_u for T^b
  } else {
    qassert(false);
  }
  uc_pre =
      -u * matrix_adjoint(d_c_d_s_post);  // - sign due to c^\dagger for T^b
  uc_post = matrix_adjoint(d_c_d_s_pre);
  return uc_mats;
}

static qacc array<ColorMatrix, 2> d_uc_mat_site_no_comm(
    const FieldM<ColorMatrix, 1>& cf, const GaugeField& gf_ext,
    const Coordinate& xl, const Int mu, const Coordinate& yl, const Int nu,
    const Int flow_size)
{
  if (1 == flow_size) {
    return d_uc_mat_plaq_site_no_comm(cf, gf_ext, xl, mu, yl, nu);
  } else if (2 == flow_size) {
    return d_uc_mat_srect_site_no_comm(cf, gf_ext, xl, mu, yl, nu);
  } else {
    qassert(false);
    return array<ColorMatrix, 2>();
  }
}

void set_d_uc_mat_plaq_mask_mu_no_comm(FieldT<ColorMatrix>& ducf,
                                       const FieldM<ColorMatrix, 1>& cf,
                                       const GaugeField& gf_ext, const Int mask,
                                       const Int mu, const Int flow_size)
// ducf does NOT need to be initialized.
// It will be initialized with no expansion
//
// See set_xl_nu_from_mask_mu_yl_m, n_mat_plaq_site_no_comm
//
// gf_ext need proper communication
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_d_uc_mat_plaq_mask_mu_no_comm");
  qassert(is_initialized(cf));
  qassert(cf.geo().eo == 0);
  qassert(is_initialized(gf_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry geo = geo_resize(gf_ext.geo());
  const Int multiplicity_max = multiplicity_flow_hmc_max(flow_size);
  ensure_acc(ducf);
  ensure_acc(cf);
  ensure_acc(gf_ext);
  ducf.init(geo, 2 * multiplicity_max);
  qacc_for(index, geo.local_volume(), {
    const Coordinate yl = geo.coordinate_from_index(index);
    const Coordinate yg = geo.coordinate_g_from_l(yl);
    const Int mask_yl = mask_from_coordinate(yg, flow_size);
    Vector<ColorMatrix> ducfv = ducf.get_elems(yl);
    for (Int m = 0; m < multiplicity_flow_hmc(mask_yl == mask, flow_size);
         ++m) {
      Coordinate xl;
      Int nu;
      set_xl_nu_from_mask_mu_yl_m(xl, nu, mask, mu, yl, m, geo, flow_size);
      const array<ColorMatrix, 2> uc_mats =
          d_uc_mat_site_no_comm(cf, gf_ext, xl, mu, yl, nu, flow_size);
      ducfv[2 * m] = uc_mats[0];
      ducfv[2 * m + 1] = uc_mats[1];
    }
  });
}

static qacc AdjointColorMatrix n_mat_plaq_site_no_comm(
    const array<ColorMatrix, 2>& uc_mats, const ColorMatrixConstants& cmcs)
{
  const array<ColorMatrix, 8>& ts = cmcs.ts;
  const ColorMatrix& uc_pre = uc_mats[0];
  const ColorMatrix& uc_post = uc_mats[1];
  AdjointColorMatrix n_mat;
  for (Int b = 0; b < 8; ++b) {
    const ColorMatrix d_c_d_s = uc_pre * ts[b] * uc_post;
    const ColorMatrix n_b = make_tr_less_anti_herm_matrix(d_c_d_s);
    const array<double, 8> basis_b =
        basis_projection_anti_hermitian_matrix(n_b);
    for (Int a = 0; a < 8; ++a) {
      n_mat(a, b) = basis_b[a];
    }
  }
  return n_mat;
}

void set_n_mat_plaq_mask_mu_no_comm(FieldT<AdjointColorMatrix>& nf,
                                    const FieldT<ColorMatrix>& ducf,
                                    const Int mask, const Int flow_size)
// nf does NOT need to be initialized.
// It will be initialized with ducf geometry.
{
  TIMER("set_n_mat_plaq_mask_mu_no_comm");
  qassert(is_initialized(ducf));
  const Int multiplicity_max = multiplicity_flow_hmc_max(flow_size);
  qassert(ducf.multiplicity == 2 * multiplicity_max);
  const Geometry& geo = ducf.geo();
  ensure_acc(nf);
  ensure_acc(ducf);
  nf.init(geo, multiplicity_max);
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  qacc_for(index, geo.local_volume(), {
    const Coordinate yl = geo.coordinate_from_index(index);
    const Coordinate yg = geo.coordinate_g_from_l(yl);
    const Int mask_yl = mask_from_coordinate(yg, flow_size);
    ConstVector<ColorMatrix> ducfv = ducf.get_elems_const(yl);
    Vector<AdjointColorMatrix> nfv = nf.get_elems(yl);
    for (Int m = 0; m < multiplicity_flow_hmc(mask_yl == mask, flow_size);
         ++m) {
      array<ColorMatrix, 2> uc_mats;
      uc_mats[0] = ducfv[2 * m];
      uc_mats[1] = ducfv[2 * m + 1];
      nfv[m] = n_mat_plaq_site_no_comm(uc_mats, cmcs());
    }
  });
}

static qacc AdjointColorMatrix n_mat_plaq_site_no_comm(
    const FieldM<ColorMatrix, 1>& cf, const GaugeField& gf,
    const Coordinate& xl, const Int mu, const ColorMatrixConstants& cmcs)
{
  const array<ColorMatrix, 8>& ts = cmcs.ts;
  const ColorMatrix& u = gf.get_elem(xl, mu);
  const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
  AdjointColorMatrix n_mat;
  for (Int b = 0; b < 8; ++b) {
    const ColorMatrix n_b = make_tr_less_anti_herm_matrix(ts[b] * u * c_dagger);
    const array<double, 8> basis_b =
        basis_projection_anti_hermitian_matrix(n_b);
    for (Int a = 0; a < 8; ++a) {
      n_mat(a, b) = basis_b[a];
    }
  }
  return n_mat;
}

void set_n_mat_plaq_mask_mu_no_comm(FieldM<AdjointColorMatrix, 1>& nf,
                                    const FieldM<ColorMatrix, 1>& cf,
                                    const GaugeField& gf_ext, const Int mask,
                                    const Int mu, const Int flow_size)
// nf does NOT need to be initialized.
// It will be initialized with no expansion
//
// nf: only xl, mu
//
// gf_ext need proper communication
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_n_mat_plaq_mask_mu_no_comm(nf)");
  qassert(is_initialized(cf));
  qassert(is_initialized(gf_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  const Geometry geo = geo_resize(gf_ext.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(nf);
  ensure_acc(cf);
  ensure_acc(gf_ext);
  nf.init(geo);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    AdjointColorMatrix& n_mat = nf.get_elem(xl);
    n_mat = n_mat_plaq_site_no_comm(cf, gf_ext, xl, mu, cmcs());
  });
}

void set_ad_x_and_j_n_x_plaq_mask_mu_no_comm(
    FieldM<AdjointColorMatrix, 2>& f_ad_x_and_j_n_x,
    const FieldM<ColorMatrix, 1>& cf, const GaugeField& gf, const Int mask,
    const Int mu, const double epsilon, const Int flow_size)
{
  TIMER("set_ad_x_and_j_n_x_plaq_mask_mu_no_comm");
  qassert(is_initialized(cf));
  qassert(is_initialized(gf));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  const Geometry geo = geo_resize(gf.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(f_ad_x_and_j_n_x);
  ensure_acc(cf);
  ensure_acc(gf);
  f_ad_x_and_j_n_x.init(geo);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const ColorMatrix& u = gf.get_elem(xl, mu);
    const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
    const ColorMatrix x_mat =
        (ComplexD)(-epsilon) * make_tr_less_anti_herm_matrix(u * c_dagger);
    Vector<AdjointColorMatrix> ad_x_and_j_n_x = f_ad_x_and_j_n_x.get_elems(xl);
    AdjointColorMatrix& ad_x_mat = ad_x_and_j_n_x[0];
    AdjointColorMatrix& j_n_x_mat = ad_x_and_j_n_x[1];
    ad_x_mat = make_adjoint_representation(x_mat, cmcs());
    j_n_x_mat = make_diff_exp_map(-ad_x_mat);
  });
}

static qacc AdjointColorMatrix m_mat_plaq_site_no_comm(
    const AdjointColorMatrix& n_mat,
    ConstVector<AdjointColorMatrix> ad_x_and_j_n_x, const Coordinate& xl,
    const Int mu, const Coordinate& yl, const Int nu, const double epsilon)
{
  const AdjointColorMatrix& ad_x_mat = ad_x_and_j_n_x[0];
  const AdjointColorMatrix& j_n_x_mat = ad_x_and_j_n_x[1];
  if (mu == nu and xl == yl) {
    return make_matrix_exp(ad_x_mat) - epsilon * j_n_x_mat * n_mat;
  } else {
    return -epsilon * j_n_x_mat * n_mat;
  }
}

void set_m_mat_plaq_mask_mu_no_comm(
    FieldT<AdjointColorMatrix>& mf, const FieldT<AdjointColorMatrix>& nf,
    const FieldM<AdjointColorMatrix, 2>& f_ad_x_and_j_n_x_ext, const Int mask,
    const Int mu, const double epsilon, const Int flow_size)
// mf and nf have the same structure
//
// See set_xl_nu_from_mask_mu_yl_m
//
// f_ad_x_and_j_n_x_ext need proper communication
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_m_mat_plaq_mask_mu_no_comm");
  qassert(is_initialized(nf));
  qassert(nf.multiplicity == multiplicity_flow_hmc_max(flow_size));
  qassert(is_initialized(f_ad_x_and_j_n_x_ext));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry& geo = nf.geo();
  ensure_acc(mf);
  ensure_acc(nf);
  ensure_acc(f_ad_x_and_j_n_x_ext);
  mf.init(geo, multiplicity_flow_hmc_max(flow_size));
  qacc_for(index, geo.local_volume(), {
    const Coordinate yl = geo.coordinate_from_index(index);
    const Coordinate yg = geo.coordinate_g_from_l(yl);
    const Int mask_yl = mask_from_coordinate(yg, flow_size);
    Vector<AdjointColorMatrix> mfv = mf.get_elems(yl);
    ConstVector<AdjointColorMatrix> nfv = nf.get_elems_const(yl);
    qassert(mfv.size() == nfv.size());
    for (Int m = 0; m < multiplicity_flow_hmc(mask == mask_yl, flow_size);
         ++m) {
      Coordinate xl;
      Int nu;
      set_xl_nu_from_mask_mu_yl_m(xl, nu, mask, mu, yl, m, geo, flow_size);
      ConstVector<AdjointColorMatrix> ad_x_and_j_n_x =
          f_ad_x_and_j_n_x_ext.get_elems_const(xl);
      mfv[m] = m_mat_plaq_site_no_comm(nfv[m], ad_x_and_j_n_x, xl, mu, yl, nu,
                                       epsilon);
    }
  });
}

static qacc AdjointColorMatrix mp_mat_plaq_site_no_comm(
    const AdjointColorMatrix& n_mat, const FieldM<ColorMatrix, 1>& cf,
    const GaugeField& gf, const Coordinate& xl, const Int mu,
    const double epsilon, const ColorMatrixConstants& cmcs)
{
  const ColorMatrix& u = gf.get_elem(xl, mu);
  const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
  const ColorMatrix x_mat =
      (ComplexD)(-epsilon) * make_tr_less_anti_herm_matrix(u * c_dagger);
  const AdjointColorMatrix j_x_mat = make_diff_exp_map(x_mat, cmcs);
  AdjointColorMatrix m_mat;
  set_unit(m_mat);
  m_mat -= epsilon * j_x_mat * n_mat;
  return m_mat;
}

void set_mp_mat_plaq_mask_mu_no_comm(FieldM<AdjointColorMatrix, 1>& mpf,
                                     const FieldT<AdjointColorMatrix>& nf,
                                     const FieldM<ColorMatrix, 1>& cf,
                                     const GaugeField& gf, const Int mask,
                                     const Int mu, const double epsilon,
                                     const Int flow_size)
// only use the first elem in each site of nf
//
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_mp_mat_plaq_no_comm(mpf)");
  qassert(is_initialized(nf));
  qassert(is_initialized(cf));
  qassert(is_initialized(gf));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  const Geometry geo = geo_resize(gf.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(mpf);
  ensure_acc(nf);
  ensure_acc(cf);
  ensure_acc(gf);
  mpf.init(geo);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const AdjointColorMatrix& n_mat = nf.get_elem(xl, 0);
    AdjointColorMatrix& m_mat = mpf.get_elem(xl);
    m_mat = mp_mat_plaq_site_no_comm(n_mat, cf, gf, xl, mu, epsilon, cmcs());
  });
}

static qacc void set_gm_force_from_flow_site_no_comm(
    GaugeMomentum& gm_force, const GaugeMomentum& gm_force_pre_ext,
    ConstVector<AdjointColorMatrix> m_mat_vec, const Int mask, const Int mu,
    const Int flow_size, const Coordinate& yl, const Geometry& geo)
{
  const Coordinate yg = geo.coordinate_g_from_l(yl);
  const Int mask_yl = mask_from_coordinate(yg, flow_size);
  Vector<ColorMatrix> fv = gm_force.get_elems(yl);
  set_zero(fv);
  for (Int m = 0; m < multiplicity_flow_hmc(mask == mask_yl, flow_size); ++m) {
    Coordinate xl;
    Int nu;
    set_xl_nu_from_mask_mu_yl_m(xl, nu, mask, mu, yl, m, geo, flow_size);
    const AdjointColorMatrix& m_mat = m_mat_vec[m];
    const ColorMatrix& force_x_mu = gm_force_pre_ext.get_elem(xl, mu);
    const array<double, 8> basis_b =
        basis_projection_anti_hermitian_matrix(force_x_mu);
    array<double, 8> basis_a;
    set_zero(basis_a);
    for (Int b = 0; b < 8; ++b) {
      for (Int a = 0; a < 8; ++a) {
        basis_a[a] += basis_b[b] * m_mat(b, a);
      }
    }
    fv[nu] += make_anti_hermitian_matrix(basis_a);
  }
  ConstVector<ColorMatrix> f_pre_v = gm_force_pre_ext.get_elems_const(yl);
  for (Int nu = 0; nu < 4; ++nu) {
    if (not(mask_yl == mask and mu == nu)) {
      fv[nu] += f_pre_v[nu];
    }
  }
}

void set_gm_force_from_flow_no_comm(GaugeMomentum& gm_force,
                                    const GaugeMomentum& gm_force_pre_ext,
                                    const FieldT<AdjointColorMatrix>& mf,
                                    const Int mask, const Int mu,
                                    const Int flow_size)
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_gm_force_from_flow_no_comm");
  qassert(is_initialized(gm_force_pre_ext));
  qassert(is_initialized(mf));
  qassert(mf.multiplicity == multiplicity_flow_hmc_max(flow_size));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry geo = geo_resize(gm_force_pre_ext.geo());
  ensure_acc(gm_force);
  ensure_acc(gm_force_pre_ext);
  ensure_acc(mf);
  gm_force.init(geo);
  qacc_for(index, geo.local_volume(), {
    const Coordinate yl = geo.coordinate_from_index(index);
    ConstVector<AdjointColorMatrix> m_mat_vec = mf.get_elems_const(yl);
    set_gm_force_from_flow_site_no_comm(gm_force, gm_force_pre_ext, m_mat_vec,
                                        mask, mu, flow_size, yl, geo);
  });
}

void set_f_det_util_plaq_mask_mu(
    FieldM<RealD, 8>& f_e2_dj_x_n_mp_inv,
    FieldM<AdjointColorMatrix, 1>& f_n_e_mp_inv_j_x,
    const FieldM<AdjointColorMatrix, 1>& mpf,
    const FieldT<AdjointColorMatrix>& nf, const FieldM<ColorMatrix, 1>& cf,
    const GaugeField& gf, const Int mask, const Int mu, const double epsilon,
    const Int flow_size)
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_f_det_util_plaq_mask_mu");
  qassert(is_initialized(mpf));
  qassert(is_initialized(nf));
  qassert(is_initialized(cf));
  qassert(is_initialized(gf));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  const Geometry geo = geo_resize(gf.geo());
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  ensure_acc(f_n_e_mp_inv_j_x);
  ensure_acc(f_e2_dj_x_n_mp_inv);
  ensure_acc(mpf);
  ensure_acc(nf);
  ensure_acc(cf);
  ensure_acc(gf);
  f_n_e_mp_inv_j_x.init(geo);
  f_e2_dj_x_n_mp_inv.init(geo);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const AdjointColorMatrix& mp_mat = mpf.get_elem(xl);
    const AdjointColorMatrix mp_inv_mat = matrix_inverse(mp_mat);
    const AdjointColorMatrix& n_mat = nf.get_elem(xl, 0);
    const ColorMatrix& u = gf.get_elem(xl, mu);
    const ColorMatrix c_dagger = matrix_adjoint(cf.get_elem(xl));
    const ColorMatrix x_mat =
        (ComplexD)(-epsilon) * make_tr_less_anti_herm_matrix(u * c_dagger);
    const AdjointColorMatrix j_x_mat = make_diff_exp_map(x_mat, cmcs());
    const AdjointColorMatrix e2_n_mp_inv_mat =
        sqr(epsilon) * n_mat * mp_inv_mat;
    Vector<RealD> basis = f_e2_dj_x_n_mp_inv.get_elems(xl);
    for (Int e = 0; e < 8; ++e) {
      basis[e] = matrix_trace(make_diff_exp_map_diff(x_mat, e, cmcs()),
                              e2_n_mp_inv_mat)
                     .real();
    }
    f_n_e_mp_inv_j_x.get_elem(xl) = (-epsilon) * mp_inv_mat * j_x_mat;
  });
}

void set_gm_force_from_flow_det_no_comm(
    GaugeMomentum& gm_force_det, const FieldM<RealD, 8>& f_e2_dj_x_n_mp_inv_ext,
    const FieldM<AdjointColorMatrix, 1>& f_n_e_mp_inv_j_x_ext,
    const FieldT<AdjointColorMatrix>& nf, const FieldT<ColorMatrix>& ducf,
    const Int mask, const Int mu, const Int flow_size)
// See set_xl_nu_from_mask_mu_yl_m
// mask: flow 1:odd / 2:even site
// mu: flow link direction
{
  TIMER("set_gm_force_from_flow_det_no_comm");
  const boxGeneric<ColorMatrixConstants>& cmcs =
      ColorMatrixConstants::get_instance_box();
  qassert(is_initialized(f_e2_dj_x_n_mp_inv_ext));
  qassert(f_e2_dj_x_n_mp_inv_ext.multiplicity == 8);
  qassert(is_initialized(f_n_e_mp_inv_j_x_ext));
  qassert(is_initialized(nf));
  qassert(nf.multiplicity == multiplicity_flow_hmc_max(flow_size));
  qassert(is_initialized(ducf));
  qassert(ducf.multiplicity == 2 * multiplicity_flow_hmc_max(flow_size));
  qassert(mask == 1 or mask == 2);
  qassert(0 <= mu and mu < 4);
  const Geometry geo = geo_resize(nf.geo());
  gm_force_det.init();
  ensure_acc(gm_force_det);
  gm_force_det.init(geo);
  ensure_acc(f_e2_dj_x_n_mp_inv_ext);
  ensure_acc(f_n_e_mp_inv_j_x_ext);
  ensure_acc(nf);
  ensure_acc(ducf);
  qacc_for(index, geo.local_volume(), {
    const Coordinate yl = geo.coordinate_from_index(index);
    const Coordinate yg = geo.coordinate_g_from_l(yl);
    const Int mask_yl = mask_from_coordinate(yg, flow_size);
    const array<ColorMatrix, 8>& ts = cmcs().ts;
    ConstVector<AdjointColorMatrix> nfv = nf.get_elems_const(yl);
    ConstVector<ColorMatrix> ducfv = ducf.get_elems_const(yl);
    Vector<ColorMatrix> gm_f_v = gm_force_det.get_elems(yl);
    set_zero(gm_f_v);
    for (Int m = 0; m < multiplicity_flow_hmc(mask == mask_yl, flow_size);
         ++m) {
      Coordinate xl;
      Int nu;
      set_xl_nu_from_mask_mu_yl_m(xl, nu, mask, mu, yl, m, geo, flow_size);
      const ConstVector<RealD> e2_dj_x_n_mp_inv =
          f_e2_dj_x_n_mp_inv_ext.get_elems_const(xl);
      const AdjointColorMatrix& n_e_mp_inv_j_x_mat =
          f_n_e_mp_inv_j_x_ext.get_elem(xl);
      const AdjointColorMatrix& n_mat = nfv[m];
      const ColorMatrix& uc_pre = ducfv[2 * m];
      const ColorMatrix& uc_post = ducfv[2 * m + 1];
      array<double, 8> f_det_basis;
      set_zero(f_det_basis);
      for (Int a = 0; a < 8; ++a) {
        for (Int e = 0; e < 8; ++e) {
          f_det_basis[a] += n_mat(e, a) * e2_dj_x_n_mp_inv[e];
        }
        const ColorMatrix uc = uc_pre * ts[a] * uc_post;
        for (Int c = 0; c < 8; ++c) {
          const ColorMatrix d_n = make_tr_less_anti_herm_matrix(ts[c] * uc);
          const array<double, 8> d_n_b =
              basis_projection_anti_hermitian_matrix(d_n);
          for (Int b = 0; b < 8; ++b) {
            f_det_basis[a] += n_e_mp_inv_j_x_mat(c, b) * d_n_b[b];
          }
        }
      }
      const ColorMatrix f_det =
          (ComplexD)0.5 * make_anti_hermitian_matrix(f_det_basis);
      gm_f_v[nu] += f_det;
    }
  });
}

double mf_ln_det_sum(const FieldT<AdjointColorMatrix>& mpf, const Int mask,
                     const Int flow_size)
{
  TIMER("mf_ln_det_sum");
  ensure_acc(mpf);
  const Geometry& geo = mpf.geo();
  const vector<Long>& flowed_indices =
      get_flowed_hmc_indices_mask_flow_size(geo, mask, flow_size);
  FieldM<double, 1> f_ln_det;
  f_ln_det.set_mem_type(MemType::Both);
  f_ln_det.init(geo);
  set_zero(f_ln_det);
  qacc_for(idx, flowed_indices.size(), {
    const Long index = flowed_indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const AdjointColorMatrix& m_mat = mpf.get_elem(xl, 0);
    f_ln_det.get_elem(xl) = std::log(matrix_determinant(m_mat));
  });
  f_ln_det.sync_to_cpu();
  double sum = 0.0;
  for (Long index = 0; index < geo.local_volume(); ++index) {
    sum += f_ln_det.get_elem(index);
  }
  return sum;
}

double gf_flow_and_ln_det_node(GaugeField& gf, const GaugeField& gf0,
                               const FlowInfo& fi)
//
// Return ln(det(d gf / d gf0)) of the flow (on this node ONLY).
// And set gf to be the flowed gauge field from gf0.
//
// Normally call this function to compute the hamilton for this node.
//
// Note the glb_sum is NOT perform for the return value ln_det_node.
//
// The ln_det_node returned is to be subtracted from the orignal gauge action.
//
{
  TIMER("gf_flow_ln_det_node");
  ensure_acc(gf);
  ensure_acc(gf0);
  const Coordinate expand_left(2, 2, 2, 2);
  const Coordinate expand_right(2, 2, 2, 2);
  const Geometry geo = geo_resize(gf0.geo());
  const Geometry geo_ext = geo_resize(gf0.geo(), expand_left, expand_right);
  GaugeField gf_ext;
  init_for_compute(gf_ext, geo_ext, DIMN);
  gf_ext = gf0;
  double ln_det_node = 0.0;
  for (Int i = 0; i < (int)fi.v.size(); ++i) {
    const FlowStepInfo& fsi = fi.v[i];
    refresh_expanded_gf_flow_plaq_mask_mu(gf_ext, fsi.mask, fsi.mu,
                                          fsi.flow_size);
    FieldM<ColorMatrix, 1> cf;
    set_flow_staple_mask_mu_no_comm(cf, gf_ext, fsi.mask, fsi.mu,
                                    fsi.flow_size);
    FieldM<AdjointColorMatrix, 1> nf;
    set_n_mat_plaq_mask_mu_no_comm(nf, cf, gf_ext, fsi.mask, fsi.mu,
                                   fsi.flow_size);
    FieldM<AdjointColorMatrix, 1> mpf;
    set_mp_mat_plaq_mask_mu_no_comm(mpf, nf, cf, gf_ext, fsi.mask, fsi.mu,
                                    fsi.epsilon, fsi.flow_size);
    ln_det_node += mf_ln_det_sum(mpf, fsi.mask, fsi.flow_size);
    gf_flow_plaq_mask_mu_no_comm(gf_ext, gf_ext, fsi.mask, fsi.mu, fsi.epsilon,
                                 fsi.flow_size);
  }
  gf.init(geo);
  gf = gf_ext;
  return ln_det_node;
}

double gf_hamilton_flowed_node(const GaugeField& gf0, const GaugeAction& ga,
                               const FlowInfo& fi)
{
  TIMER("gf_hamilton_flowed_node");
  GaugeField gf;
  const double ln_det_node = gf_flow_and_ln_det_node(gf, gf0, fi);
  return gf_hamilton_node(gf, ga) - ln_det_node;
}

void gf_hamilton_flowed(double& flowed_action, double& ln_det,
                        const GaugeField& gf0, const GaugeAction& ga,
                        const FlowInfo& fi)
// effective hamilton for U_0 = flowed_action - ln_det
{
  TIMER("gf_hamilton_flowed");
  GaugeField gf;
  ln_det = gf_flow_and_ln_det_node(gf, gf0, fi);
  flowed_action = gf_hamilton_node(gf, ga);
  glb_sum_in_place(ln_det);
  glb_sum_in_place(flowed_action);
}

void set_gm_force_propagated_from_flow_step(GaugeMomentum& gm_force_propagated,
                                            const GaugeMomentum& gm_force_pre,
                                            const GaugeField& gf0_ext,
                                            const FlowStepInfo& fsi)
// The gf0_ext must be extended and refreshed and not flowed
// (for this flow step)
{
  TIMER("set_gm_force_propagated_from_flow_step");
  qassert(is_initialized(gm_force_pre));
  qassert(is_initialized(gf0_ext));
  ensure_acc(gm_force_pre);
  ensure_acc(gf0_ext);
  const Coordinate expand_left(fsi.flow_size, fsi.flow_size, fsi.flow_size,
                               fsi.flow_size);
  const Coordinate expand_right(fsi.flow_size, fsi.flow_size, fsi.flow_size,
                                fsi.flow_size);
  const Geometry geo = geo_resize(gf0_ext.geo(), 1);
  const Geometry geo_ext = geo_resize(geo, expand_left, expand_right);
  GaugeMomentum gm_force_pre_ext;
  init_for_compute(gm_force_pre_ext, geo_ext, DIMN);
  gm_force_pre_ext = gm_force_pre;
  refresh_expanded(gm_force_pre_ext);
  // clear the output forces
  gm_force_propagated.init();
  ensure_acc(gm_force_propagated);
  // To propagate force
  FieldM<ColorMatrix, 1> cf;
  set_flow_staple_mask_mu_no_comm(cf, gf0_ext, fsi.mask, fsi.mu, fsi.flow_size);
  FieldT<ColorMatrix> ducf;
  set_d_uc_mat_plaq_mask_mu_no_comm(ducf, cf, gf0_ext, fsi.mask, fsi.mu,
                                    fsi.flow_size);
  FieldT<AdjointColorMatrix> nf;
  set_n_mat_plaq_mask_mu_no_comm(nf, ducf, fsi.mask, fsi.flow_size);
  FieldM<AdjointColorMatrix, 2> f_ad_x_and_j_n_x_ext;
  init_for_compute(f_ad_x_and_j_n_x_ext, geo_ext, 2);
  set_ad_x_and_j_n_x_plaq_mask_mu_no_comm(f_ad_x_and_j_n_x_ext, cf, gf0_ext,
                                          fsi.mask, fsi.mu, fsi.epsilon,
                                          fsi.flow_size);
  refresh_expanded(f_ad_x_and_j_n_x_ext);
  FieldT<AdjointColorMatrix> mf;
  set_m_mat_plaq_mask_mu_no_comm(mf, nf, f_ad_x_and_j_n_x_ext, fsi.mask, fsi.mu,
                                 fsi.epsilon, fsi.flow_size);
  set_gm_force_from_flow_no_comm(gm_force_propagated, gm_force_pre_ext, mf,
                                 fsi.mask, fsi.mu, fsi.flow_size);
}

void set_gm_force_propagated_and_gm_force_det_from_flow_step(
    GaugeMomentum& gm_force_propagated, GaugeMomentum& gm_force_det,
    const GaugeMomentum& gm_force_pre, const GaugeField& gf0_ext,
    const FlowStepInfo& fsi)
//
// The gm_force_propagated and gm_force_det need to be summed together.
//
// The gf0_ext must be extended and refreshed and not flowed
// (for this flow step)
{
  TIMER("set_gm_force_propagated_and_gm_force_det_from_flow_step");
  qassert(is_initialized(gm_force_pre));
  qassert(is_initialized(gf0_ext));
  ensure_acc(gm_force_pre);
  ensure_acc(gf0_ext);
  const Coordinate expand_left(fsi.flow_size, fsi.flow_size, fsi.flow_size,
                               fsi.flow_size);
  const Coordinate expand_right(fsi.flow_size, fsi.flow_size, fsi.flow_size,
                                fsi.flow_size);
  const Geometry geo = geo_resize(gf0_ext.geo(), 1);
  const Geometry geo_ext = geo_resize(geo, expand_left, expand_right);
  GaugeMomentum gm_force_pre_ext;
  init_for_compute(gm_force_pre_ext, geo_ext, DIMN);
  gm_force_pre_ext = gm_force_pre;
  refresh_expanded(gm_force_pre_ext);
  // clear the output forces
  gm_force_det.init();
  ensure_acc(gm_force_det);
  gm_force_propagated.init();
  ensure_acc(gm_force_propagated);
  // To propagate force
  FieldM<ColorMatrix, 1> cf;
  set_flow_staple_mask_mu_no_comm(cf, gf0_ext, fsi.mask, fsi.mu, fsi.flow_size);
  FieldT<ColorMatrix> ducf;
  set_d_uc_mat_plaq_mask_mu_no_comm(ducf, cf, gf0_ext, fsi.mask, fsi.mu,
                                    fsi.flow_size);
  FieldT<AdjointColorMatrix> nf;
  set_n_mat_plaq_mask_mu_no_comm(nf, ducf, fsi.mask, fsi.flow_size);
  FieldM<AdjointColorMatrix, 2> f_ad_x_and_j_n_x_ext;
  init_for_compute(f_ad_x_and_j_n_x_ext, geo_ext, 2);
  set_ad_x_and_j_n_x_plaq_mask_mu_no_comm(f_ad_x_and_j_n_x_ext, cf, gf0_ext,
                                          fsi.mask, fsi.mu, fsi.epsilon,
                                          fsi.flow_size);
  refresh_expanded(f_ad_x_and_j_n_x_ext);
  FieldT<AdjointColorMatrix> mf;
  set_m_mat_plaq_mask_mu_no_comm(mf, nf, f_ad_x_and_j_n_x_ext, fsi.mask, fsi.mu,
                                 fsi.epsilon, fsi.flow_size);
  set_gm_force_from_flow_no_comm(gm_force_propagated, gm_force_pre_ext, mf,
                                 fsi.mask, fsi.mu, fsi.flow_size);
  // To include force from determinants below
  FieldM<AdjointColorMatrix, 1> mpf;
  set_mp_mat_plaq_mask_mu_no_comm(mpf, nf, cf, gf0_ext, fsi.mask, fsi.mu,
                                  fsi.epsilon, fsi.flow_size);
  FieldM<RealD, 8> f_e2_dj_x_n_mp_inv_ext;
  init_for_compute(f_e2_dj_x_n_mp_inv_ext, geo_ext, 8);
  FieldM<AdjointColorMatrix, 1> f_n_e_mp_inv_j_x_ext;
  init_for_compute(f_n_e_mp_inv_j_x_ext, geo_ext, 1);
  set_f_det_util_plaq_mask_mu(f_e2_dj_x_n_mp_inv_ext, f_n_e_mp_inv_j_x_ext, mpf,
                              nf, cf, gf0_ext, fsi.mask, fsi.mu, fsi.epsilon,
                              fsi.flow_size);
  refresh_expanded(f_n_e_mp_inv_j_x_ext);
  refresh_expanded(f_e2_dj_x_n_mp_inv_ext);
  set_gm_force_from_flow_det_no_comm(gm_force_det, f_e2_dj_x_n_mp_inv_ext,
                                     f_n_e_mp_inv_j_x_ext, nf, ducf, fsi.mask,
                                     fsi.mu, fsi.flow_size);
}

void set_flowed_gauge_fields(std::vector<GaugeField>& gf_ext_vec,
                             const GaugeField& gf0, const FlowInfo& fi)
// Fill gf_ext_vec in the flow order (start with gf0)
// Note gf_ext_vec.size() == fi.v.size() + 1
//
// The gf_ext_vec.back() is the flowed (physical) gauge field.
//
// All gauge fields are refreshed except gf_ext_vec.back().
{
  TIMER("set_flowed_gauge_fields");
  ensure_acc(gf0);
  const Int n_steps = fi.v.size();
  clear(gf_ext_vec);
  gf_ext_vec.resize(n_steps + 1);
  const Coordinate expand_left(2, 2, 2, 2);
  const Coordinate expand_right(2, 2, 2, 2);
  const Geometry geo_ext = geo_resize(gf0.geo(), expand_left, expand_right);
  init_for_compute(gf_ext_vec[0], geo_ext, DIMN);
  gf_ext_vec[0] = gf0;
  for (Int i = 0; i < (int)fi.v.size(); ++i) {
    const FlowStepInfo& fsi = fi.v[i];
    refresh_expanded(gf_ext_vec[i]);
    init_for_compute(gf_ext_vec[i + 1], geo_ext, DIMN);
    gf_flow_plaq_mask_mu_no_comm(gf_ext_vec[i + 1], gf_ext_vec[i], fsi.mask,
                                 fsi.mu, fsi.epsilon, fsi.flow_size);
  }
}

void set_gm_force_propagated_det_from_flow(
    GaugeMomentum& gm_force, const GaugeMomentum& gm_force_pre,
    const std::vector<GaugeField>& gf_ext_vec, const FlowInfo& fi)
//
// Propagate the force act on the flowed (physical) gauge field to the unflowed
// gauge field.
//
// Force from the determinant is included.
//
// Call set_flowed_gauge_fields(gf_ext_vec, gf0, fi) to obtain gf_ext_vec.
{
  TIMER("set_gm_force_propagated_det_from_flow");
  ensure_acc(gm_force);
  ensure_acc(gm_force_pre);
  const Geometry geo = geo_resize(gm_force_pre.geo());
  gm_force.init(geo);
  gm_force = gm_force_pre;
  for (Int i = fi.v.size() - 1; i >= 0; --i) {
    GaugeMomentum gm_force_det;
    set_gm_force_propagated_and_gm_force_det_from_flow_step(
        gm_force, gm_force_det, gm_force, gf_ext_vec[i], fi.v[i]);
    gm_force += gm_force_det;
  }
}

void set_gm_force_propagated_no_det_from_flow(
    GaugeMomentum& gm_force, const GaugeMomentum& gm_force_pre,
    const std::vector<GaugeField>& gf_ext_vec, const FlowInfo& fi)
//
// Propagate the force act on the flowed (physical) gauge field to the unflowed
// gauge field.
//
// Force from the determinant is not included (see
// set_gm_force_propagated_det_from_flow for the variant that adds it).
//
// Call set_flowed_gauge_fields(gf_ext_vec, gf0, fi) to obtain gf_ext_vec.
{
  TIMER("set_gm_force_propagated_no_det_from_flow");
  ensure_acc(gm_force);
  ensure_acc(gm_force_pre);
  const Geometry geo = geo_resize(gm_force_pre.geo());
  gm_force.init(geo);
  gm_force = gm_force_pre;
  for (Int i = fi.v.size() - 1; i >= 0; --i) {
    set_gm_force_propagated_from_flow_step(gm_force, gm_force, gf_ext_vec[i],
                                           fi.v[i]);
  }
}

void set_gm_force_flowed(GaugeMomentum& gm_force, const GaugeField& gf0,
                         const GaugeAction& ga, const FlowInfo& fi)
{
  TIMER("set_gm_force_flowed");
  std::vector<GaugeField> gf_ext_vec;
  set_flowed_gauge_fields(gf_ext_vec, gf0, fi);
  gm_force.init();
  ensure_acc(gm_force);
  set_gm_force(gm_force, gf_ext_vec.back(), ga);
  set_gm_force_propagated_det_from_flow(gm_force, gm_force, gf_ext_vec, fi);
}

void set_gm_force_flowed_no_det(GaugeMomentum& gm_force,
                                const GaugeMomentum& gm_force_pre,
                                const GaugeField& gf0, const FlowInfo& fi)
{
  TIMER("set_gm_force_flowed_no_det");
  std::vector<GaugeField> gf_ext_vec;
  set_flowed_gauge_fields(gf_ext_vec, gf0, fi);
  ensure_acc(gm_force);
  set_gm_force_propagated_no_det_from_flow(gm_force, gm_force_pre, gf_ext_vec,
                                           fi);
}

}  // namespace qlat
