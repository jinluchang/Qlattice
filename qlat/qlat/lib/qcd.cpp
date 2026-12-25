#include <qlat/field-ops.h>
#include <qlat/qcd-acc.h>
#include <qlat/qcd-gauge-transformation.h>
#include <qlat/qcd-topology.h>
#include <qlat/qcd.h>

#include "field-raw-io.h"
#include "qlat-utils/coordinate.h"

namespace qlat
{  //

static qacc ColorMatrix gf_clover_leaf_m_n_no_comm(const GaugeField& gf1,
                                                   const Coordinate& xl,
                                                   const Int mu, const Int m,
                                                   const Int nu, const Int n)
{
  ColorMatrix cm;
  set_zero(cm);
  cm +=
      gf_wilson_line_no_comm(gf1, xl, make_array<int>(mu, nu, -mu - 1, -nu - 1),
                             make_array<int>(m, n, m, n));
  cm +=
      gf_wilson_line_no_comm(gf1, xl, make_array<int>(-mu - 1, -nu - 1, mu, nu),
                             make_array<int>(m, n, m, n));
  cm +=
      gf_wilson_line_no_comm(gf1, xl, make_array<int>(nu, -mu - 1, -nu - 1, mu),
                             make_array<int>(n, m, n, m));
  cm +=
      gf_wilson_line_no_comm(gf1, xl, make_array<int>(-nu - 1, mu, nu, -mu - 1),
                             make_array<int>(n, m, n, m));
  return (ComplexD)0.25 * cm;
}

static qacc RealD clf_plaq_action_density(const CloverLeafField& clf,
                                          const Coordinate& xl)
// \sum_P (1 - 1/3 * Re Tr U_P)
//
// 6 plaqs in the above sum (for each site).
//
// Action = beta * total_volume * 6 * (1 - avg_plaq)
// Action = beta * total_volume() * action_density
// Single instanton action = 8 * sqr(PI) / g^2
// beta = 6/g^2
{
  ConstVector<ColorMatrix> v;
  v = clf.get_elems_const(xl);
  RealD sum = 0.0;
  for (Int i = 0; i < 6; ++i) {
    sum += 1.0 - 1.0 / 3.0 * matrix_trace(v[i]).real();
  }
  return sum;
}

static qacc RealD clf_spatial_plaq_action_density(const CloverLeafField& clf,
                                                  const Coordinate& xl)
// \sum_P(spatial only) (1 - 1/3 * Re Tr U_P)
{
  ConstVector<ColorMatrix> v;
  v = clf.get_elems_const(xl);
  RealD sum = 0.0;
  sum += 1.0 - 1.0 / 3.0 * matrix_trace(v[0]).real();
  sum += 1.0 - 1.0 / 3.0 * matrix_trace(v[1]).real();
  sum += 1.0 - 1.0 / 3.0 * matrix_trace(v[3]).real();
  return sum;
}

static qacc RealD clf_topology_density(const CloverLeafField& clf,
                                       const Coordinate& xl)
// sum of the density of the topological charge Q
{
  ConstVector<ColorMatrix> v;
  v = clf.get_elems_const(xl);
  array<ColorMatrix, 6> arr;
  for (Int i = 0; i < 6; ++i) {
    arr[i] = (ComplexD)0.5 * (v[i] - matrix_adjoint(v[i]));
  }
  const RealD fac = -1.0 / (4.0 * PI * PI);
  RealD sum = 0.0;
  sum -= matrix_trace(arr[1] * arr[4]).real();
  sum += matrix_trace(arr[2] * arr[3]).real();
  sum += matrix_trace(arr[5] * arr[0]).real();
  return fac * sum;
}

// ------------------------------------

template <typename T>
static qacc RealD
gf_plaq_no_comm(const ConstVector<ColorMatrixT<T>>& v,
                const array<ConstVector<ColorMatrixT<T>>, DIMN>& vms,
                const Int m1, const Int m2)
{
  ColorMatrixT<T> cm =
      v[m1] * vms[m1][m2] * matrix_adjoint(v[m2] * vms[m2][m1]);
  return matrix_trace(cm).real() / NUM_COLOR;
}

template <typename T>
static RealD gf_avg_plaq_no_comm(const GaugeFieldT<T>& gf)
// assume proper communication is done
{
  TIMER("gf_avg_plaq_no_comm");
  ensure_acc(gf);
  const Geometry geo = geo_resize(gf.geo());
  FieldM<RealD, 1> cf;
  cf.set_mem_type(MemType::Both);
  cf.init(geo);
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = cf.geo();
    Coordinate xl = geo.coordinate_from_index(index);
    ConstVector<ColorMatrixT<T>> v;
    v = gf.get_elems_const(xl);
    array<ConstVector<ColorMatrixT<T>>, DIMN> vms;
    for (Int m = 0; m < DIMN; ++m) {
      xl[m] += 1;
      vms[m] = gf.get_elems_const(xl);
      xl[m] -= 1;
    }
    RealD sum = 0.0;
    sum += gf_plaq_no_comm(v, vms, 0, 1);
    sum += gf_plaq_no_comm(v, vms, 0, 2);
    sum += gf_plaq_no_comm(v, vms, 0, 3);
    sum += gf_plaq_no_comm(v, vms, 1, 2);
    sum += gf_plaq_no_comm(v, vms, 1, 3);
    sum += gf_plaq_no_comm(v, vms, 2, 3);
    sum *= 2.0 / (DIMN * (DIMN - 1));
    if (std::isnan(sum)) {
      qerr(ssprintf("WARNING: isnan in gf_avg_plaq"));
    }
    cf.get_elem(index) = sum;
  });
  cf.sync_to_cpu();
  const std::vector<RealD> sum_vec = field_sum(cf);
  qassert(sum_vec.size() == 1);
  RealD sum = sum_vec[0];
  glb_sum_in_place(sum);
  sum /= geo.total_volume();
  return sum;
}

template <typename T>
static RealD gf_avg_plaq(const GaugeFieldT<T>& gf)
{
  TIMER("gf_avg_plaq");
  ensure_acc(gf);
  GaugeFieldT<T> gf1;
  init_for_compute(
      gf1, geo_resize(gf.geo(), Coordinate(0, 0, 0, 0), Coordinate(1, 1, 1, 1)),
      DIMN);
  gf1 = gf;
  refresh_expanded(gf1);
  return gf_avg_plaq_no_comm(gf1);
}

template <typename T>
static RealD gf_avg_spatial_plaq_no_comm(const GaugeFieldT<T>& gf)
// assume proper communication is done
{
  TIMER("gf_avg_spatial_plaq_no_comm");
  // Host-only reduction: preserve `gf`'s mem type and stage a Cpu view when
  // it is not host-accessible.
  HostFieldRead<GaugeFieldT<T>> gf_read(gf);
  const GaugeFieldT<T>& gf_c = gf_read.get();
  const Geometry& geo = gf_c.geo();
  std::vector<RealD> sums(omp_get_max_threads(), 0.0);
#pragma omp parallel
  {
    RealD sum_avg_plaq = 0.0;
#pragma omp for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate xl = geo.coordinate_from_index(index);
      ConstVector<ColorMatrixT<T>> v;
      v = gf_c.get_elems_const(xl);
      std::vector<ConstVector<ColorMatrixT<T>>> vms(DIMN - 1);
      for (Int m = 0; m < DIMN - 1; ++m) {
        xl[m] += 1;
        vms[m] = gf_c.get_elems_const(xl);
        xl[m] -= 1;
      }
      RealD avg_plaq = 0.0;
      for (Int m1 = 1; m1 < 3; ++m1) {
        for (Int m2 = 0; m2 < m1; ++m2) {
          ColorMatrixT<T> cm =
              v[m1] * vms[m1][m2] * matrix_adjoint(v[m2] * vms[m2][m1]);
          avg_plaq += matrix_trace(cm).real() / NUM_COLOR;
          if (std::isnan(avg_plaq)) {
            fdisplayln(stdout, ssprintf("WARNING: isnan in gf_avg_plaq"));
            qassert(false);
          }
        }
      }
      avg_plaq *= 2.0 / ((DIMN - 1) * (DIMN - 2));
      sum_avg_plaq += avg_plaq;
    }
    sums[omp_get_thread_num()] = sum_avg_plaq;
  }
  RealD sum = 0.0;
  for (size_t i = 0; i < sums.size(); ++i) {
    sum += sums[i];
  }
  glb_sum_in_place(sum);
  sum /= geo.total_volume();
  return sum;
}

template <typename T>
static RealD gf_avg_spatial_plaq(const GaugeFieldT<T>& gf)
{
  TIMER("gf_avg_spatial_plaq(gf)");
  GaugeFieldT<T> gf1;
  gf1.init(
      geo_resize(gf.geo(), Coordinate(0, 0, 0, 0), Coordinate(1, 1, 1, 0)));
  gf1 = gf;
  refresh_expanded(gf1);
  return gf_avg_spatial_plaq_no_comm(gf1);
}

template <typename T>
static RealD gf_avg_link_trace(const GaugeFieldT<T>& gf)
{
  TIMER("gf_avg_link_trace");
  ensure_acc(gf);
  const Geometry& geo = gf.geo();
  FieldM<RealD, 1> cf;
  cf.set_mem_type(MemType::Both);
  cf.init(geo);
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = cf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    ConstVector<ColorMatrixT<T>> v;
    v = gf.get_elems_const(xl);
    RealD sum = 0;
    for (Int m = 0; m < v.size(); ++m) {
      sum += matrix_trace(v[m]).real() / NUM_COLOR;
    }
    sum /= v.size();
    cf.get_elem(index) = sum;
  });
  cf.sync_to_cpu();
  const std::vector<RealD> sum_vec = field_sum(cf);
  qassert(sum_vec.size() == 1);
  RealD sum = sum_vec[0];
  glb_sum_in_place(sum);
  sum /= geo.total_volume();
  return sum;
}

// ------------------------------------

RealD gf_avg_spatial_plaq(const GaugeField& gf)
{
  return gf_avg_spatial_plaq<RealD>(gf);
}

RealD gf_avg_plaq(const GaugeField& gf) { return gf_avg_plaq<RealD>(gf); }

RealD gf_avg_link_trace(const GaugeField& gf)
{
  return gf_avg_link_trace<RealD>(gf);
}

// ------------------------------------

RealD gf_local_avg_plaq(const GaugeField& gf, const Coordinate& block_site)
// Compuate local (no glb_sum) average of plaq for plaq within with each blocks.
// Used for diagnostic in `gt_local_tree_gauge`.
{
  TIMER("gf_local_avg_plaq");
  ensure_acc(gf);
  const Geometry geo = gf.geo();
  Qassert(geo.is_only_local);
  const Coordinate node_site = geo.node_site;
  const Coordinate block_site_ =
      block_site == Coordinate() ? node_site : block_site;
  FieldM<RealD, 2> cf;
  cf.set_mem_type(MemType::Both);
  cf.init(geo);
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = cf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xl_block = xl % block_site_;
    ConstVector<ColorMatrix> v;
    v = gf.get_elems_const(xl);
    array<ConstVector<ColorMatrix>, DIMN> vms;
    for (Int mu = 0; mu < DIMN; ++mu) {
      if (xl_block[mu] == block_site_[mu] - 1) {
        continue;
      }
      vms[mu] = gf.get_elems_const(coordinate_shifts(xl, mu));
    }
    RealD count = 0.0;
    RealD sum = 0.0;
    for (Int mu = 0; mu < 3; ++mu) {
      if (xl_block[mu] == block_site_[mu] - 1) {
        continue;
      }
      for (Int nu = mu + 1; nu < 4; ++nu) {
        if (xl_block[nu] == block_site_[nu] - 1) {
          continue;
        }
        count += 1.0;
        sum += gf_plaq_no_comm(v, vms, mu, nu);
      }
    }
    if (std::isnan(sum)) {
      qerr(ssprintf("WARNING: isnan in gf_avg_plaq"));
    }
    cf.get_elem(index, 0) = count;
    cf.get_elem(index, 1) = sum;
  });
  cf.sync_to_cpu();
  const std::vector<RealD> sum_vec = field_sum(cf);
  Qassert(sum_vec.size() == 2);
  const RealD count = sum_vec[0];
  const RealD sum = sum_vec[1];
  const RealD avg = sum / count;
  return avg;
}

// ------------------------------------

template <typename T>
static void gf_plaq_field_no_comm(FieldT<RealD>& f_plaq,
                                  const GaugeFieldT<T>& gf)
// assume proper communication is done
{
  TIMER("gf_plaq_field_no_comm");
  ensure_acc(f_plaq);
  ensure_acc(gf);
  const Geometry geo = geo_resize(gf.get_geo());
  f_plaq.init(geo, 6);
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = f_plaq.geo();
    Coordinate xl = geo.coordinate_from_index(index);
    ConstVector<ColorMatrixT<T>> v;
    v = gf.get_elems_const(xl);
    array<ConstVector<ColorMatrixT<T>>, DIMN> vms;
    for (Int m = 0; m < DIMN; ++m) {
      xl[m] += 1;
      vms[m] = gf.get_elems_const(xl);
      xl[m] -= 1;
    }
    Vector<RealD> pv = f_plaq.get_elems(index);
    pv[0] = gf_plaq_no_comm(v, vms, 0, 1);
    pv[1] = gf_plaq_no_comm(v, vms, 0, 2);
    pv[2] = gf_plaq_no_comm(v, vms, 0, 3);
    pv[3] = gf_plaq_no_comm(v, vms, 1, 2);
    pv[4] = gf_plaq_no_comm(v, vms, 1, 3);
    pv[5] = gf_plaq_no_comm(v, vms, 2, 3);
  });
}

template <typename T>
static void gf_plaq_field(FieldT<RealD>& f_plaq, const GaugeFieldT<T>& gf)
{
  TIMER("gf_plaq_field");
  ensure_acc(gf);
  GaugeFieldT<T> gf1;
  init_for_compute(
      gf1, geo_resize(gf.geo(), Coordinate(0, 0, 0, 0), Coordinate(1, 1, 1, 1)),
      DIMN);
  gf1 = gf;
  refresh_expanded(gf1);
  gf_plaq_field_no_comm(f_plaq, gf1);
}

void gf_plaq_field(FieldT<RealD>& f_plaq, const GaugeField& gf)
{
  gf_plaq_field<RealD>(f_plaq, gf);
}

// ------------------------------------

// One shared, library-compiled instance of the unitarization math: it is used
// by the non-template overload below and by load_gauge_field<RealD> (and any
// other caller), so results compared bit-for-bit always come from the same
// compiled code.  See the declaration in qcd.h for the full story.
template <typename T>
void unitarize(FieldT<ColorMatrixT<T>>& gf)
{
  TIMER("unitarize(gf)");
  // Run the deterministic host scalar unitarization for every memory type so
  // that load_gauge_field and every caller of this shared function produce
  // bit-identical results on CPU and CUDA builds.  GPU per-element math can
  // contract the FP operations differently in the last bits; the frozen NERSC
  // and CPS round-trip hashes require the host result.  Host staging preserves
  // gf's memory type.
  with_host_field(gf, [&](FieldT<ColorMatrixT<T>>& gf_host) {
    const Geometry& geo = gf_host.geo();
    const Long n_sites = geo.local_volume();
    const Int multiplicity = gf_host.multiplicity;
    for (Long index = 0; index < n_sites; ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      Vector<ColorMatrixT<T>> v = gf_host.get_elems(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        unitarize(v[m]);
      }
    }
  });
}

void unitarize(FieldT<ColorMatrix>& gf) { unitarize<RealD>(gf); }

void make_tr_less_anti_herm_matrix(FieldT<ColorMatrix>& fc)
{
  TIMER("make_tr_less_anti_herm_matrix");
  ensure_acc(fc);
  qacc_for(index, fc.geo().local_volume(), {
    const Geometry& geo = fc.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<ColorMatrix> v = fc.get_elems(xl);
    for (Int m = 0; m < (Int)v.size(); ++m) {
      v[m] = make_tr_less_anti_herm_matrix(v[m]);
    }
  });
}

// ------------------------------------

RealD topology_charge_5(const GaugeField& gf)
// interface function
{
  TIMER("topology_charge_5(gf)");
  FieldM<RealD, 1> topf;
  topf.set_mem_type(MemType::Both);
  clf_topology_field_5(topf, gf);
  topf.sync_to_cpu();
  const Geometry& geo = topf.geo();
  qassert(geo.is_only_local);
  RealD sum = 0.0;
  for (Long index = 0; index < geo.local_volume(); ++index) {
    sum += topf.get_elem(index);
  }
  return sum;
}

void clf_plaq_action_density_field(FieldT<RealD>& paf, const GaugeField& gf)
// interface function
// \sum_P (1 - 1/3 * Re Tr U_P)
//
// Action = beta * total_volume() * action_density
// Single instanton action = 8 * sqr(PI) / g^2
// beta = 6/g^2
{
  TIMER("clf_plaq_action_density_field");
  ensure_acc(paf);
  ensure_acc(gf);
  CloverLeafField clf;
  gf_clover_leaf_field(clf, gf);
  clf_plaq_action_density_field(paf, clf);
}

void clf_spatial_plaq_action_density_field(FieldT<RealD>& paf,
                                           const GaugeField& gf)
// interface function
// \sum_P(spatial only) (1 - 1/3 * Re Tr U_P)
{
  TIMER("clf_spatial_plaq_action_density_field");
  ensure_acc(paf);
  ensure_acc(gf);
  CloverLeafField clf;
  gf_clover_leaf_field(clf, gf);
  clf_spatial_plaq_action_field(paf, clf);
}

void clf_topology_field(FieldT<RealD>& topf, const GaugeField& gf)
// interface function
{
  TIMER("clf_topology_field");
  ensure_acc(topf);
  ensure_acc(gf);
  CloverLeafField clf;
  gf_clover_leaf_field(clf, gf);
  clf_topology_field(topf, clf);
}

void clf_topology_field_5_terms(FieldT<RealD>& topf, const GaugeField& gf)
// interface function
// https://arxiv.org/pdf/hep-lat/9701012v2.pdf
// topf.multiplicity == 5
{
  TIMER("clf_topology_field_5_terms(topf,gf)");
  ensure_acc(topf);
  ensure_acc(gf);
  const Geometry& geo = gf.geo();
  topf.init(geo, 5);
  qassert(is_matching_geo(topf.geo(), geo));
  const RealD c5 = 1.0 / 20.0;
  const RealD c1 = (19.0 - 55.0 * c5) / 9.0;
  const RealD c2 = (1.0 - 64.0 * c5) / 9.0;
  const RealD c3 = (-64.0 + 640.0 * c5) / 45.0;
  const RealD c4 = 1.0 / 5.0 - 2.0 * c5;
  GaugeField gf1;
  init_for_compute(gf1, geo_resize(gf.geo(), 3), DIMN);
  gf1 = gf;
  refresh_expanded(gf1);
  CloverLeafField clf1, clf2, clf3, clf4, clf5;
  gf_clover_leaf_field_m_n_no_comm(clf1, gf1, 1, 1);
  qassert(is_matching_geo(geo, clf1.geo()));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = gf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<RealD> v = topf.get_elems(xl);
    v[0] = c1 * clf_topology_density(clf1, xl);
  });
  clf1.init();
  gf_clover_leaf_field_m_n_no_comm(clf2, gf1, 2, 2);
  qassert(is_matching_geo(geo, clf2.geo()));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = gf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<RealD> v = topf.get_elems(xl);
    v[1] = c2 / 16.0 * clf_topology_density(clf2, xl);
  });
  clf2.init();
  gf_clover_leaf_field_m_n_no_comm(clf3, gf1, 1, 2);
  qassert(is_matching_geo(geo, clf3.geo()));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = gf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<RealD> v = topf.get_elems(xl);
    v[2] = c3 / 4.0 * clf_topology_density(clf3, xl);
  });
  clf3.init();
  gf_clover_leaf_field_m_n_no_comm(clf4, gf1, 1, 3);
  qassert(is_matching_geo(geo, clf4.geo()));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = gf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<RealD> v = topf.get_elems(xl);
    v[3] = c4 / 9.0 * clf_topology_density(clf4, xl);
  });
  clf4.init();
  gf_clover_leaf_field_m_n_no_comm(clf5, gf1, 3, 3);
  qassert(is_matching_geo(geo, clf5.geo()));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = gf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<RealD> v = topf.get_elems(xl);
    v[4] = c5 / 81.0 * clf_topology_density(clf5, xl);
  });
  clf5.init();
}

void clf_topology_field_5(FieldT<RealD>& topf, const GaugeField& gf)
// interface function
// https://arxiv.org/pdf/hep-lat/9701012v2.pdf
// topf.multiplicity == 1
{
  TIMER("clf_topology_field_5(topf,gf)");
  ensure_acc(topf);
  ensure_acc(gf);
  const Geometry& geo = gf.geo();
  topf.init(geo, 1);
  qassert(is_matching_geo(geo, topf.geo()));
  FieldT<RealD> top_terms_f;
  clf_topology_field_5_terms(top_terms_f, gf);
  qassert(is_matching_geo(geo, top_terms_f.geo()));
  qacc_for(index, geo.local_volume(), {
    RealD& s = topf.get_elem(index);
    s = 0;
    Vector<RealD> v = top_terms_f.get_elems(index);
    for (Int m = 0; m < v.size(); ++m) {
      s += v[m];
    }
  });
}

// ------------------------------------

void gf_clover_leaf_field_no_comm(CloverLeafField& clf, const GaugeField& gf1)
// F_01, F_02, F_03, F_12, F_13, F_23
{
  TIMER("gf_clover_leaf_field_no_comm");
  ensure_acc(clf);
  ensure_acc(gf1);
  const Geometry geo = geo_resize(gf1.geo());
  const Int multiplicity = 6;
  clf.init(geo, multiplicity);
  qassert(is_matching_geo(clf.geo(), geo));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = clf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<ColorMatrix> v = clf.get_elems(xl);
    v[0] = gf_clover_leaf_no_comm(gf1, xl, 0, 1);
    v[1] = gf_clover_leaf_no_comm(gf1, xl, 0, 2);
    v[2] = gf_clover_leaf_no_comm(gf1, xl, 0, 3);
    v[3] = gf_clover_leaf_no_comm(gf1, xl, 1, 2);
    v[4] = gf_clover_leaf_no_comm(gf1, xl, 1, 3);
    v[5] = gf_clover_leaf_no_comm(gf1, xl, 2, 3);
  });
}

void gf_clover_leaf_field_m_n_no_comm(CloverLeafField& clf,
                                      const GaugeField& gf1, const Int m,
                                      const Int n)
// F_01, F_02, F_03, F_12, F_13, F_23
{
  TIMER("gf_clover_leaf_field_m_n_no_comm");
  ensure_acc(clf);
  ensure_acc(gf1);
  const Geometry geo = geo_resize(gf1.geo());
  const Int multiplicity = 6;
  clf.init(geo, multiplicity);
  qassert(is_matching_geo(clf.geo(), geo));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = clf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<ColorMatrix> v = clf.get_elems(xl);
    v[0] = gf_clover_leaf_m_n_no_comm(gf1, xl, 0, m, 1, n);
    v[1] = gf_clover_leaf_m_n_no_comm(gf1, xl, 0, m, 2, n);
    v[2] = gf_clover_leaf_m_n_no_comm(gf1, xl, 0, m, 3, n);
    v[3] = gf_clover_leaf_m_n_no_comm(gf1, xl, 1, m, 2, n);
    v[4] = gf_clover_leaf_m_n_no_comm(gf1, xl, 1, m, 3, n);
    v[5] = gf_clover_leaf_m_n_no_comm(gf1, xl, 2, m, 3, n);
    if (m != n) {
      v[0] += gf_clover_leaf_m_n_no_comm(gf1, xl, 0, n, 1, m);
      v[1] += gf_clover_leaf_m_n_no_comm(gf1, xl, 0, n, 2, m);
      v[2] += gf_clover_leaf_m_n_no_comm(gf1, xl, 0, n, 3, m);
      v[3] += gf_clover_leaf_m_n_no_comm(gf1, xl, 1, n, 2, m);
      v[4] += gf_clover_leaf_m_n_no_comm(gf1, xl, 1, n, 3, m);
      v[5] += gf_clover_leaf_m_n_no_comm(gf1, xl, 2, n, 3, m);
      for (Int i = 0; i < 6; ++i) {
        v[i] *= 0.5;
      }
    }
  });
}

void gf_clover_leaf_field(CloverLeafField& clf, const GaugeField& gf)
{
  TIMER("gf_clover_leaf_field");
  ensure_acc(gf);
  GaugeField gf1;
  init_for_compute(gf1, geo_resize(gf.geo(), 1), DIMN);
  gf1 = gf;
  refresh_expanded(gf1);
  gf_clover_leaf_field_no_comm(clf, gf1);
}

void clf_plaq_action_density_field(FieldT<RealD>& paf,
                                   const CloverLeafField& clf)
{
  TIMER("clf_plaq_action_density_field");
  ensure_acc(paf);
  ensure_acc(clf);
  const Geometry& geo = clf.geo();
  paf.init(geo, 1);
  qassert(is_matching_geo(paf.geo(), geo));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = paf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    paf.get_elem(xl) = clf_plaq_action_density(clf, xl);
  });
}

void clf_spatial_plaq_action_field(FieldT<RealD>& spaf,
                                   const CloverLeafField& clf)
{
  TIMER("clf_spatial_plaq_action_field");
  ensure_acc(spaf);
  ensure_acc(clf);
  const Geometry& geo = clf.geo();
  spaf.init(geo, 1);
  qassert(is_matching_geo(spaf.geo(), geo));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = spaf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    spaf.get_elem(xl) = clf_spatial_plaq_action_density(clf, xl);
  });
}

void clf_topology_field(FieldT<RealD>& topf, const CloverLeafField& clf)
{
  TIMER("clf_topology_field");
  ensure_acc(topf);
  ensure_acc(clf);
  const Geometry& geo = clf.geo();
  topf.init(geo, 1);
  qassert(is_matching_geo(topf.geo(), geo));
  qacc_for(index, geo.local_volume(), {
    const Geometry& geo = clf.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    topf.get_elem(xl) = clf_topology_density(clf, xl);
  });
}

// ------------------------------------

void gt_apply_gauge_transformation(GaugeTransform& gt0,
                                   const GaugeTransform& gt1)
// gt0 can be the same as gt1
// gt0 <- gt1 * gt0
{
  TIMER("gt_apply_gauge_transformation");
  ensure_acc(gt0);
  ensure_acc(gt1);
  qassert(is_matching_geo(gt0.geo(), gt1.geo()));
  const Geometry& geo = gt0.geo();
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const ColorMatrix& t1 = gt1.get_elem(xl);
    ColorMatrix& t0 = gt0.get_elem(xl);
    t0 = t1 * t0;
  });
}

void gt_apply_gauge_transformation(GaugeTransform& gt,
                                   const GaugeTransform& gt0,
                                   const GaugeTransform& gt1)
// gt0 can be the same as gt1
// gt <- gt1 * gt0
{
  TIMER("gt_apply_gauge_transformation");
  ensure_acc(gt);
  ensure_acc(gt0);
  ensure_acc(gt1);
  qassert(is_matching_geo(gt0.geo(), gt1.geo()));
  const Geometry& geo = gt0.geo();
  gt.init(geo_resize(geo, 0));
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const ColorMatrix& t1 = gt1.get_elem(xl);
    const ColorMatrix& t0 = gt0.get_elem(xl);
    ColorMatrix& t = gt.get_elem(xl);
    t = t1 * t0;
  });
}

static void gf_apply_gauge_transformation_no_comm(GaugeField& gf,
                                                  const GaugeField& gf0,
                                                  const GaugeTransform& gt,
                                                  const bool is_dagger)
// gf can be the same as gf0
// assuming comm for gt is done
// gf <- gt * gf0
{
  TIMER("gf_apply_gauge_transformation_no_comm");
  ensure_acc(gf);
  ensure_acc(gf0);
  ensure_acc(gt);
  qassert(is_matching_geo(gf0.geo(), gt.geo()));
  const Geometry& geo = gf0.geo();
  gf.init(geo_resize(geo, 0));
  qassert(is_matching_geo(gf.geo(), gf0.geo()));
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<ColorMatrix> v = gf.get_elems(xl);
    ConstVector<ColorMatrix> v0;
    v0 = gf0.get_elems_const(xl);
    const ColorMatrix& t0 = gt.get_elem(xl);
    for (Int m = 0; m < DIMN; ++m) {
      xl[m] += 1;
      const ColorMatrix& t1 = gt.get_elem(xl);
      if (is_dagger) {
        v[m] = matrix_adjoint(t0) * v0[m] * t1;
      } else {
        v[m] = t0 * v0[m] * matrix_adjoint(t1);
      }
      xl[m] -= 1;
    }
  });
}

void gf_apply_gauge_transformation(GaugeField& gf, const GaugeField& gf0,
                                   const GaugeTransform& gt,
                                   const bool is_dagger)
{
  TIMER("gf_apply_gauge_transformation");
  ensure_acc(gf);
  ensure_acc(gf0);
  ensure_acc(gt);
  qassert(is_matching_geo(gf0.geo(), gt.geo()));
  GaugeTransform gt1;
  init_for_compute(gt1, geo_resize(gt.geo(), 1), 1);
  gt1 = gt;
  refresh_expanded(gt1);
  gf_apply_gauge_transformation_no_comm(gf, gf0, gt1, is_dagger);
}

void gt_invert(GaugeTransform& gt, const GaugeTransform& gt0)
{
  TIMER("gt_invert");
  ensure_acc(gt);
  ensure_acc(gt0);
  if (&gt != &gt0) {
    gt.init(geo_resize(gt0.geo()));
  }
  const Geometry& geo = gt.geo();
  qassert(is_matching_geo(gt.geo(), gt0.geo()));
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    gt.get_elem(xl) = matrix_adjoint(gt0.get_elem(xl));
  });
}

void ff_apply_gauge_transformation(FermionField4d& ff,
                                   const FermionField4d& ff0,
                                   const GaugeTransform& gt)
{
  TIMER("ff_apply_gauge_transformation");
  ensure_acc(ff);
  ensure_acc(ff0);
  ensure_acc(gt);
  qassert(is_matching_geo(ff0.geo(), gt.geo()));
  const Geometry& geo = ff0.geo();
  ff.init(geo_resize(geo));
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<WilsonVector> v = ff.get_elems(xl);
    ConstVector<WilsonVector> v0;
    v0 = ff0.get_elems_const(xl);
    const ColorMatrix& t = gt.get_elem(xl);
    for (Int m = 0; m < v0.size(); ++m) {
      v[m] = t * v0[m];
    }
  });
}

void prop_apply_gauge_transformation(Propagator4d& prop,
                                     const Propagator4d& prop0,
                                     const GaugeTransform& gt)
{
  TIMER("prop_apply_gauge_transformation");
  ensure_acc(prop);
  ensure_acc(prop0);
  ensure_acc(gt);
  qassert(is_matching_geo(prop0.geo(), gt.geo()));
  const Geometry& geo = prop0.geo();
  prop.init(geo_resize(geo));
  qassert(is_matching_geo(prop.geo(), prop0.geo()));
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<WilsonMatrix> v = prop.get_elems(xl);
    ConstVector<WilsonMatrix> v0;
    v0 = prop0.get_elems_const(xl);
    const ColorMatrix& t = gt.get_elem(xl);
    for (Int m = 0; m < v0.size(); ++m) {
      v[m] = t * v0[m];
    }
  });
}

void prop_apply_gauge_transformation(SelectedFieldT<WilsonMatrix>& prop,
                                     const SelectedFieldT<WilsonMatrix>& prop0,
                                     const GaugeTransform& gt,
                                     const FieldSelection& fsel)
{
  TIMER("prop_apply_gauge_transformation");
  ensure_acc(prop);
  ensure_acc(prop0);
  ensure_acc(gt);
  qassert(is_matching_geo(prop0.geo(), gt.geo()));
  const Geometry& geo = prop0.geo();
  const Int multiplicity = prop0.multiplicity;
  prop.init(fsel, multiplicity);
  qassert(is_matching_geo(prop.geo(), prop0.geo()));
  qacc_for(idx, fsel.indices.size(), {
    const Long index = fsel.indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<WilsonMatrix> v = prop.get_elems(idx);
    ConstVector<WilsonMatrix> v0;
    v0 = prop0.get_elems_const(idx);
    const ColorMatrix& t = gt.get_elem(xl);
    for (Int m = 0; m < v0.size(); ++m) {
      v[m] = t * v0[m];
    }
  });
}

void prop_apply_gauge_transformation(vector<WilsonMatrix>& prop,
                                     const vector<WilsonMatrix>& prop0,
                                     const GaugeTransform& gt,
                                     const std::vector<Coordinate>& pcs)
{
  TIMER("prop_apply_gauge_transformation");
  const Geometry& geo = gt.geo();
  qassert(gt.multiplicity == 1);
  const Long num_points = pcs.size();
  qassert((Long)prop0.size() == num_points);
  // Host-only scratch: Cpu even when the process default type is Acc.
  vector<WilsonMatrix> tmp;
  tmp.resize(num_points, MemType::Cpu);
  set_zero(tmp);
  // Stage Cpu views of the (possibly Acc) inputs.
  HostFieldRead<GaugeTransform> gt_read(gt);
  const GaugeTransform& gt_c = gt_read.get();
  HostReadView<WilsonMatrix> prop0_read(prop0);
  qthread_for(i, num_points, {
    const Coordinate& xg = pcs[i];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ColorMatrix& t = gt_c.get_elem(xl);
      tmp[i] = t * prop0_read[i];
    }
  });
  glb_sum_in_place(tmp);
  prop = tmp;
}

void prop_apply_gauge_transformation(SelectedPointsT<WilsonMatrix>& prop,
                                     const SelectedPointsT<WilsonMatrix>& prop0,
                                     const GaugeTransform& gt,
                                     const PointsSelection& psel)
{
  TIMER("prop_apply_gauge_transformation");
  const Geometry& geo = gt.geo();
  qassert(gt.multiplicity == 1);
  const Long num_points = psel.size();
  qassert(prop0.initialized == true);
  qassert(prop0.n_points == num_points);
  qassert(prop0.multiplicity == 1);
  SelectedPointsT<WilsonMatrix> tmp;
  // Host-only scratch: Cpu even when the process default type is Acc.
  tmp.points.set_mem_type(MemType::Cpu);
  tmp.init(num_points, 1, prop0.points_dist_type);
  set_zero(tmp.points);
  // Stage Cpu views of the (possibly Acc) inputs.
  HostFieldRead<GaugeTransform> gt_read(gt);
  const GaugeTransform& gt_c = gt_read.get();
  HostReadView<WilsonMatrix> prop0_read(prop0.points);
  qthread_for(i, num_points, {
    const Coordinate& xg = psel[i];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ColorMatrix& t = gt_c.get_elem(xl);
      WilsonMatrix& wm = tmp.get_elem(i);
      const WilsonMatrix& wm0 = prop0_read[i];
      wm = t * wm0;
    }
  });
  glb_sum_in_place(tmp.points);
  prop = tmp;
}

void gf_apply_rand_gauge_transformation(GaugeField& gf, const GaugeField& gf0,
                                        const RngState& rs)
{
  const Geometry geo = geo_resize(gf0.geo());
  GaugeTransform gt;
  gt.init(geo);
  set_g_rand_color_matrix_field(gt, rs, 1.0);
  gf_apply_gauge_transformation(gf, gf0, gt);
}

void make_temporal_gauge_transformation(GaugeTransform& gt,
                                        const GaugeField& gf, const Int tgref,
                                        const Int dir)
// after tranform: ``gf.get_elem(xl, dir) = unit'' is true from ``xg[dir] =
// tgref'' until as far as possible
// ``gt.get_elem(xl) = unit'' if ``xg[dir] = tgref''
{
  TIMER("make_temporal_gauge_transformation");
  const Geometry geo = geo_resize(gf.geo());
  gt.init(geo);
  qassert(is_matching_geo(gt.geo(), gf.geo()));
  Coordinate expension_left, expension_right;
  set_zero(expension_left);
  set_zero(expension_right);
  expension_left[dir] = 1;
  const Geometry geo1 = geo_resize(geo, expension_left, expension_right);
  GaugeField gf1;
  gf1.init(geo1);
  gf1 = gf;
  ensure_cpu(gf1);
  refresh_expanded(gf1);
  HostFieldRead<GaugeField> gf1_read(gf1);
  const GaugeField& gf1_c = gf1_read.get();
  GaugeTransform gt1;
  gt1.init(geo1);
  set_unit(gt1);
  const Coordinate total_site = geo.total_site();
  with_host_field(gt1, [&](GaugeTransform& gt1_host) {
    for (Int tgrel = 1; tgrel < total_site[dir]; ++tgrel) {
      refresh_expanded(gt1_host);
      const Int tg = mod(tgref + tgrel, total_site[dir]);
#pragma omp parallel for
      for (Long index = 0; index < geo.local_volume(); ++index) {
        Coordinate xl = geo.coordinate_from_index(index);
        Coordinate xg = geo.coordinate_g_from_l(xl);
        if (tg == xg[dir]) {
          ColorMatrix& t1 = gt1_host.get_elem(xl);
          xl[dir] -= 1;
          const ColorMatrix& v = gf1_c.get_elem(xl, dir);
          const ColorMatrix& t0 = gt1_host.get_elem(xl);
          t1 = t0 * v;
        }
      }
    }
  });
  gt = gt1;
}

void make_tree_gauge_transformation(GaugeTransform& gt, const GaugeField& gf,
                                    const Coordinate& xgref,
                                    const Coordinate& dirs)
{
  TIMER("make_tree_gauge_transformation");
  const Geometry geo = geo_resize(gf.geo());
  if (false == is_initialized(gt)) {
    gt.init(geo);
  }
  qassert(is_matching_geo(gt.geo(), gf.geo()));
  set_unit(gt);
  GaugeTransform gt_dir;
  gt_dir.init(geo);
  GaugeField gft;
  gft.init(geo);
  gft = gf;
  for (Int m = 0; m < DIMN; ++m) {
    make_temporal_gauge_transformation(gt_dir, gft, xgref[dirs[m]], dirs[m]);
    gf_apply_gauge_transformation(gft, gft, gt_dir);
    gt_apply_gauge_transformation(gt, gt_dir);
  }
}

// -------------------- handle NERSC gauge-field I/O --------------------

Long save_gauge_field(const Field& gf, const std::string& path,
                      const GaugeFieldInfo& gfi_)
{
  TIMER_VERBOSE_FLOPS("save_gauge_field");
  qassert(gf.is_initialized());
  qassert(gf.elem_type == DataType::ColorMatrix);
  qassert(gf.get_multiplicity() == 4);
  const Geometry geo = gf.get_geo();
  Field src_c = field_copy(gf);
  src_c.set_mem_type(MemType::Cpu);
  const DataView sv = src_c.view();
  GaugeField gf_typed;
  gf_typed.set_mem_type(MemType::Cpu);
  gf_typed.init(geo);
  {
    const Long nbytes = (Long)sv.element_count * (Long)sv.itemsize;
    qassert(nbytes == get_data(gf_typed).data_size());
    if (nbytes > 0) {
      std::memcpy(get_data(gf_typed).data(), sv.data, nbytes);
    }
  }
  Field gft(geo, 4 * 6, DataType::ComplexD);
  gft.set_mem_type(MemType::Cpu);
  {
    DataView dv = gft.view();
    const char* sp = (const char*)sv.data;
    char* dp = (char*)dv.data_mut;
    const Long n_sites = geo.local_volume();
    const Long src_site_bytes = 4 * (Long)sizeof(ColorMatrixD);
    const Long dst_site_bytes = 24 * (Long)sizeof(ComplexD);
    for (Long i = 0; i < n_sites; ++i) {
      for (Int m = 0; m < 4; ++m) {
        std::memcpy(dp + i * dst_site_bytes + m * 6 * sizeof(ComplexD),
                    sp + i * src_site_bytes + m * sizeof(ColorMatrixD),
                    6 * sizeof(ComplexD));
      }
    }
  }
  GaugeFieldInfo gfi = gfi_;
  gfi.simple_checksum = raw_field_simple_checksum(gft);
  raw_field_swap_endian(gft, 8, true, true);
  gfi.plaq = gf_avg_plaq(gf_typed);
  gfi.trace = gf_avg_link_trace(gf_typed);
  gfi.crc32 = raw_field_crc32(gft);
  gfi.total_site = geo.total_site();
  qtouch_info(path + ".partial", make_gauge_field_header(gfi));
  const Long file_size = raw_field_serial_write(gft, path + ".partial");
  qrename_info(path + ".partial", path);
  timer.flops += file_size;
  return file_size;
}

Long load_gauge_field(Field& gf, const std::string& path)
{
  TIMER_VERBOSE_FLOPS("load_gauge_field");
  displayln_info(fname + ssprintf(": '%s'.", path.c_str()));
  const MemType gf_mem_type = gf.get_mem_type();
  gf = Field(DataType::ColorMatrix);
  GaugeFieldInfo gfi;
  read_gauge_field_header(gfi, path);
  const bool is_two_row = gfi.datatype == "4D_SU3_GAUGE";
  const bool is_three_row = gfi.datatype == "4D_SU3_GAUGE_3x3";
  const Int n_complex_su3 = is_two_row ? 6 : (is_three_row ? 9 : 0);
  if (n_complex_su3 == 0) {
    displayln_info(fname + ssprintf(": gfi.datatype '%s' id_node=%d.",
                                    gfi.datatype.c_str(), get_id_node()));
    qassert(false);
  }
  Geometry geo;
  geo.init(gfi.total_site);
  const Int multiplicity = 4;
  Field gft(geo, multiplicity * n_complex_su3, DataType::ComplexD);
  gft.set_mem_type(MemType::Cpu);
  const Long local_bytes = (Long)geo.local_volume() * multiplicity *
                           n_complex_su3 * (Long)sizeof(ComplexD);
  const Long global_bytes = local_bytes * (Long)get_num_node();
  const Long file_size =
      raw_field_serial_read(gft, path, Coordinate(), -global_bytes, SEEK_END);
  if (0 == file_size) {
    gf.set_mem_type(gf_mem_type);
    return 0;
  }
  crc32_t crc32 = raw_field_crc32(gft);
  if (crc32 != gfi.crc32) {
    if (get_id_node() == 0) {
      qwarn(fname + ssprintf(": WARNING: fn='%s' CHECKSUM= %08X (calc) %08X "
                             "(read) possibly missing CRC32HASH field",
                             path.c_str(), crc32, gfi.crc32));
    }
  }
  if (gfi.floating_point == "IEEE64BIG") {
    raw_field_swap_endian(gft, 8, true, true);
  } else if (gfi.floating_point == "IEEE64LITTLE") {
    raw_field_swap_endian(gft, 8, false, true);
  } else {
    qassert(false);
  }
  crc32_t simple_checksum = raw_field_simple_checksum(gft);
  if (simple_checksum != gfi.simple_checksum) {
    if (get_id_node() == 0) {
      qwarn(fname +
            ssprintf(": WARNING: fn='%s' CHECKSUM= %08X (calc) %08X (read)",
                     path.c_str(), simple_checksum, gfi.simple_checksum));
    }
  }
  gf = Field(geo, multiplicity, DataType::ColorMatrix);
  gf.set_mem_type(MemType::Cpu);
  DataView gv = gf.view();
  std::memset(gv.data_mut, 0, (size_t)(gv.element_count * gv.itemsize));
  const DataView tv = gft.view();
  {
    const char* sp = (const char*)tv.data;
    char* dp = (char*)gv.data_mut;
    const Long n_sites = geo.local_volume();
    const Long src_site_bytes =
        4 * (Long)n_complex_su3 * (Long)sizeof(ComplexD);
    const Long dst_site_bytes = 4 * (Long)sizeof(ColorMatrixD);
    const Long row_bytes = (Long)n_complex_su3 * (Long)sizeof(ComplexD);
    for (Long i = 0; i < n_sites; ++i) {
      for (Int m = 0; m < 4; ++m) {
        std::memcpy(dp + i * dst_site_bytes + m * sizeof(ColorMatrixD),
                    sp + i * src_site_bytes + m * row_bytes, row_bytes);
      }
    }
  }
  if (not is_three_row) {
    // Use the same library-compiled unitarization function as every other
    // caller (see qcd.h); `gf` is CPU-resident here, so this preserves the
    // frozen NERSC old-byte hash and the CPS 2-row round-trip exactly.
    unitarize(gf.as_typed<ColorMatrix>());
  }
  gf.set_mem_type(gf_mem_type);
  timer.flops += file_size;
  return file_size;
}

Long load_gauge_field_cps3x3(Field& gf, const std::string& path)
// assuming gf already initialized and have correct size;
{
  TIMER_VERBOSE_FLOPS("load_gauge_field_cps3x3");
  displayln_info(fname + ssprintf(": '%s'.", path.c_str()));
  qassert(gf.is_initialized());
  qassert(gf.elem_type == DataType::ColorMatrix);
  qassert(gf.get_multiplicity() == 4);
  const MemType gf_mem_type = gf.get_mem_type();
  const Geometry geo = gf.get_geo();
  Field gft(geo, 4 * 9, DataType::ComplexD);
  gft.set_mem_type(MemType::Cpu);
  const DataView gft_view0 = gft.view();
  const Long local_bytes =
      (Long)gft_view0.element_count * (Long)gft_view0.itemsize;
  const Long global_bytes = local_bytes * (Long)get_num_node();
  const Long file_size =
      raw_field_serial_read(gft, path, Coordinate(), -global_bytes, SEEK_END);
  if (file_size == 0) {
    return 0;
  }
  raw_field_swap_endian(gft, 8, true, true);
  Field out(geo, 4, DataType::ColorMatrix);
  out.set_mem_type(MemType::Cpu);
  DataView gv = out.view();
  const DataView tv = gft.view();
  const char* sp = (const char*)tv.data;
  char* dp = (char*)gv.data_mut;
  const Long n_sites = geo.local_volume();
  const Long src_site_bytes = 4 * 9 * (Long)sizeof(ComplexD);
  const Long dst_site_bytes = 4 * (Long)sizeof(ColorMatrixD);
  for (Long i = 0; i < n_sites; ++i) {
    for (Int m = 0; m < 4; ++m) {
      std::memcpy(dp + i * dst_site_bytes + m * (Long)sizeof(ColorMatrixD),
                  sp + i * src_site_bytes + m * 9 * (Long)sizeof(ComplexD),
                  9 * (Long)sizeof(ComplexD));
    }
  }
  out.set_mem_type(gf_mem_type);
  gf = out;
  return file_size;
}

Long load_gauge_field_milc(Field& gf, const std::string& path,
                           const bool par_read)
// assuming gf already initialized and have correct size;
{
  TIMER_VERBOSE_FLOPS("load_gauge_field_milc");
  displayln_info(fname + ssprintf(": '%s'.", path.c_str()));
  (void)par_read;
  qassert(gf.is_initialized());
  qassert(gf.elem_type == DataType::ColorMatrix);
  qassert(gf.get_multiplicity() == 4);
  const MemType gf_mem_type = gf.get_mem_type();
  const Geometry geo = gf.get_geo();
  Field gft(geo, 4 * 9, DataType::ComplexF);
  gft.set_mem_type(MemType::Cpu);
  const Long file_size =
      raw_field_serial_read(gft, path, Coordinate(), 0x730, SEEK_SET);
  if (0 == file_size) {
    return 0;
  }
  raw_field_swap_endian(gft, 4, true, true);
  Field out(geo, 4, DataType::ColorMatrix);
  out.set_mem_type(MemType::Cpu);
  DataView gv = out.view();
  const DataView tv = gft.view();
  const char* sp = (const char*)tv.data;
  char* dp = (char*)gv.data_mut;
  const Long n_sites = geo.local_volume();
  const Long src_site_bytes = 4 * 9 * (Long)sizeof(ComplexF);
  const Long dst_site_bytes = 4 * (Long)sizeof(ColorMatrixD);
  for (Long i = 0; i < n_sites; ++i) {
    for (Int m = 0; m < 4; ++m) {
      const ComplexF* vt = (const ComplexF*)(sp + i * src_site_bytes +
                                             m * 9 * (Long)sizeof(ComplexF));
      ColorMatrix cm;
      for (Int r = 0; r < 3; ++r) {
        for (Int c = 0; c < 3; ++c) {
          const ComplexF& z = vt[r * 3 + c];
          cm(r, c) = ComplexD((RealD)z.real(), (RealD)z.imag());
        }
      }
      unitarize(cm);
      std::memcpy(dp + i * dst_site_bytes + m * (Long)sizeof(ColorMatrixD),
                  (const void*)&cm, (Long)sizeof(ColorMatrixD));
    }
  }
  out.set_mem_type(gf_mem_type);
  gf = out;
  return file_size;
}

Long save_gauge_transform_cps(const Field& gt, const std::string& path,
                              const GaugeTransformInfo& info_)
{
  TIMER_VERBOSE_FLOPS("save_gauge_transform_cps");
  qassert(gt.is_initialized());
  qassert(gt.elem_type == DataType::ColorMatrix);
  qassert(gt.get_multiplicity() == 1);
  Field gt1 = field_copy(gt);
  gt1.set_mem_type(MemType::Cpu);
  const Geometry& geo = gt1.get_geo();
  GaugeTransformInfo info = info_;
  info.total_site = geo.total_site();
  info.simple_checksum = raw_field_simple_checksum(gt1);
  raw_field_swap_endian(gt1, 8, true, true);
  qtouch_info(path + ".partial", make_gauge_transform_header(info));
  const Long file_size = raw_field_serial_write(gt1, path + ".partial");
  qrename_info(path + ".partial", path);
  timer.flops += file_size;
  return file_size;
}

Long load_gauge_transform_cps(Field& gt, const std::string& path)
{
  TIMER_VERBOSE_FLOPS("load_gauge_transform_cps");
  displayln_info(fname + ssprintf(": '%s'.", path.c_str()));
  const MemType gt_mem_type = gt.get_mem_type();
  GaugeTransformInfo info;
  read_gauge_transform_header(info, path);
  qassert(info.data_per_site == 18);
  const Geometry geo(info.total_site);
  Field tmp(geo, 1, DataType::ColorMatrix);
  tmp.set_mem_type(MemType::Cpu);
  const DataView tv = tmp.view();
  const Long nbytes = (Long)tv.element_count * (Long)tv.itemsize;
  const Long file_size = raw_field_serial_read(
      tmp, path, Coordinate(), -nbytes * get_num_node(), SEEK_END);
  if (0 == file_size) {
    displayln_info(fname + ssprintf(": failed to read any content."));
    gt = Field();
    return 0;
  }
  if (info.floating_point == "IEEE64BIG") {
    raw_field_swap_endian(tmp, 8, true, true);
  } else if (info.floating_point == "IEEE64LITTLE") {
    raw_field_swap_endian(tmp, 8, false, true);
  } else {
    qassert(false);
  }
  const crc32_t simple_checksum = raw_field_simple_checksum(tmp);
  if (simple_checksum != info.simple_checksum) {
    if (get_id_node() == 0) {
      qwarn(fname +
            ssprintf(": WARNING: fn='%s' CHECKSUM= %08X (calc) %08X (read)",
                     path.c_str(), simple_checksum, info.simple_checksum));
    }
  }
  tmp.set_mem_type(gt_mem_type);
  gt = tmp;
  timer.flops += file_size;
  return file_size;
}

}  // namespace qlat
