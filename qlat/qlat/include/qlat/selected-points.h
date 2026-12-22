#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/qar.h>
#include <qlat-utils/type-traits.h>
#include <qlat/field.h>

namespace qlat
{  //

PointsSelection mk_tslice_points_selection(const Coordinate& total_site,
                                           const Int t_dir = 3);

PointsSelection mk_random_points_selection(const Coordinate& total_site,
                                           const Long num, const RngState& rs,
                                           const Long pool_factor = 2);

void set_psel_full(PointsSelection& psel, const Geometry& geo);

void lat_data_from_points_selection(LatDataT<Int>& ld,
                                    const PointsSelection& psel);

void lat_data_from_points_selection(LatData& ld, const PointsSelection& psel);

void points_selection_from_lat_data(
    PointsSelection& psel, const LatDataT<Int>& ld,
    const PointsDistType points_dist_type = PointsDistType::Global);

void points_selection_from_lat_data(
    PointsSelection& psel, const LatData& ld,
    const PointsDistType points_dist_type = PointsDistType::Global);

void save_points_selection(const PointsSelection& psel,
                           const std::string& path);

void save_points_selection_info(const PointsSelection& psel,
                                const std::string& path);

PointsSelection load_points_selection(const std::string& path);

PointsSelection load_points_selection_info(const std::string& path);

crc32_t crc32_par(const PointsSelection& psel);

// -----------------------

template <typename M>
bool is_initialized(const SelectedPointsT<M>& sp)
{
  return sp.initialized;
}

template <typename M>
bool is_consistent(const SelectedPointsT<M>& sp, const PointsSelection& psel)
{
  return sp.initialized and sp.n_points == (Long)psel.size() and
         sp.points_dist_type == psel.points_dist_type;
}

template <typename M>
SelectedPointsT<M>& operator+=(SelectedPointsT<M>& f, const SelectedPointsT<M>& f1)
{
  TIMER("sel_points_operator+=");
  if (not f.initialized) {
    f = f1;
  } else {
    Qassert(f1.initialized);
    Qassert(f.multiplicity == f1.multiplicity);
    Qassert(f.n_points == f1.n_points);
    Qassert(f.points.size() == f1.points.size());
    qacc_for(k, f.points.size(), { f.points[k] += f1.points[k]; });
  }
  return f;
}

template <typename M>
SelectedPointsT<M>& operator-=(SelectedPointsT<M>& f, const SelectedPointsT<M>& f1)
{
  TIMER("sel_points_operator-=");
  if (not f.initialized) {
    f.init(f1.n_points, f1.multiplicity, f1.points_dist_type);
    set_zero(f);
    f -= f1;
  } else {
    Qassert(f1.initialized);
    Qassert(f.multiplicity == f1.multiplicity);
    Qassert(f.n_points == f1.n_points);
    Qassert(f.points.size() == f1.points.size());
    qacc_for(k, f.points.size(), { f.points[k] -= f1.points[k]; });
  }
  return f;
}

template <typename M>
SelectedPointsT<M>& operator*=(SelectedPointsT<M>& f, const double factor)
{
  TIMER("sel_points_operator*=(F,D)");
  Qassert(f.initialized);
  qacc_for(k, f.points.size(), { f.points[k] *= factor; });
  return f;
}

template <typename M>
SelectedPointsT<M>& operator*=(SelectedPointsT<M>& f, const ComplexD factor)
{
  TIMER("sel_points_operator*=(F,C)");
  Qassert(f.initialized);
  qacc_for(k, f.points.size(), { f.points[k] *= factor; });
  return f;
}

template <typename M>
void only_keep_selected_points(FieldT<M>& f, const PointsSelection& psel)
{
  TIMER("only_keep_selected_points");
  const Geometry& geo = f.geo();
  Qassert(geo.is_only_local);
  FieldT<M> f1;
  f1.init(geo, f.multiplicity);
  set_zero(f1);
  const Long n_points = psel.size();
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ConstVector<M> fv = f.get_elems_const(xl);
      Vector<M> f1v = f1.get_elems(xl);
      for (Int m = 0; m < f.multiplicity; ++m) {
        f1v[m] = fv[m];
      }
    }
  });
  qswap(f, f1);
}

template <typename M>
RealD qnorm(const SelectedPointsT<M>& sp)
{
  TIMER("qnorm(sp)");
  return qnorm(sp.points);
}

template <typename M>
void qnorm_field(SelectedPointsT<RealD>& sp, const SelectedPointsT<M>& sp1)
{
  TIMER("qnorm_field(sp,sp1)");
  sp.init(sp1.n_points, 1, sp1.points_dist_type);
  qacc_for(idx, sp.n_points,
           { sp.get_elem(idx) = qnorm(sp1.get_elems_const(idx)); });
}

void set_sqrt_field(SelectedPointsT<RealD>& sp,
                    const SelectedPointsT<RealD>& sp1);

// -------------------------------------------

template <typename M>
void set_selected_points(SelectedPointsT<M>& sp, const FieldT<M>& f,
                         const PointsSelection& psel)
{
  TIMER("set_selected_points(sp,f,psel)");
  const Geometry& geo = f.geo();
  Qassert(geo.is_only_local);
  const PointsDistType points_dist_type = static_cast<PointsDistType>(
      f_bcast(static_cast<Int>(psel.points_dist_type), 0));
  Qassert(psel.points_dist_type == points_dist_type);
  const Long n_points = psel.size();
  const Int multiplicity = f.multiplicity;
  sp.init(psel, multiplicity);
  set_zero(sp);  // has to set_zero for glb_sum
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ConstVector<M> fv = f.get_elems_const(xl);
      Vector<M> spv = sp.get_elems(idx);
      for (Int m = 0; m < multiplicity; ++m) {
        spv[m] = fv[m];
      }
    }
  });
  if (points_dist_type == PointsDistType::Global) {
    glb_sum_in_place(get_data_char(sp.points));
  }
}

template <typename M>
void set_selected_points(SelectedPointsT<M>& sp, const FieldT<M>& f,
                         const PointsSelection& psel, const Int m)
{
  TIMER("set_selected_points(sp,f,psel,m)");
  const Geometry& geo = f.geo();
  Qassert(geo.is_only_local);
  const PointsDistType points_dist_type = static_cast<PointsDistType>(
      f_bcast(static_cast<Int>(psel.points_dist_type), 0));
  Qassert(psel.points_dist_type == points_dist_type);
  const Long n_points = psel.size();
  sp.init(psel, 1);
  set_zero(sp);  // has to set_zero for glb_sum
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ConstVector<M> fv = f.get_elems_const(xl);
      sp.get_elem(idx) = fv[m];
    }
  });
  if (points_dist_type == PointsDistType::Global) {
    glb_sum_in_place(get_data_char(sp.points));
  }
}

template <typename M>
void set_selected_points(SelectedPointsT<M>& sp, const SelectedPointsT<M>& sp0,
                         const PointsSelection& psel,
                         const PointsSelection& psel0,
                         const bool is_keeping_data = true)
// Most efficient if psel and psel0 is the same.
// If not, more efficient if psel and psel0 has the same order.
{
  if (&sp == &sp0) {
    return;
  }
  TIMER("set_selected_points(sp,sp0,psel,psel0)");
  if (&psel == &psel0) {
    sp = sp0;
    return;
  }
  Qassert(psel.points_dist_type == psel0.points_dist_type);
  const Long n_points = psel.size();
  const Long n_points0 = psel0.size();
  const Int multiplicity = sp0.multiplicity;
  Qassert(sp0.n_points == n_points0);
  if (is_keeping_data) {
    sp.init_zero(psel, multiplicity);
  } else {
    sp.init(psel, multiplicity);
    set_zero(sp);
  }
  Qassert(sp.n_points == n_points);
  SelectedPointsT<Long> sp_idx;
  sp_idx.init(psel, 1);
  Qassert(sp_idx.n_points == n_points);
  Long idx_last = -1;
  qfor(idx, n_points, {
    const Coordinate& xg = psel[idx];
    Long idx0 = -1;
    for (Long i = 0; i < n_points0; ++i) {
      idx_last += 1;
      if (idx_last >= n_points0) {
        idx_last = idx_last % n_points0;
      }
      const Coordinate& xg0 = psel0[idx_last];
      if (xg0 == xg) {
        idx0 = idx_last;
        break;
      }
    }
    qassert(idx0 < n_points0);
    sp_idx.get_elem(idx) = idx0;
  });
  qacc_for(idx, n_points, {
    const Long idx0 = sp_idx.get_elem(idx);
    if (idx0 >= 0) {
      qassert(idx0 < n_points0);
      const ConstVector<M> spv0 = sp0.get_elems_const(idx0);
      Vector<M> spv = sp.get_elems(idx);
      for (Int m = 0; m < multiplicity; ++m) {
        spv[m] = spv0[m];
      }
    }
  });
}

template <typename M>
void set_field_selected(FieldT<M>& f, const SelectedPointsT<M>& sp,
                        const Geometry& geo, const PointsSelection& psel,
                        const bool is_keeping_data = true)
{
  TIMER("set_field_selected(f,sp,geo,psel)");
  Qassert(geo.is_only_local);
  const Long n_points = sp.n_points;
  Qassert(n_points == (Long)psel.size());
  if (is_keeping_data) {
    f.init_zero(geo, sp.multiplicity);
  } else {
    f.init(geo, sp.multiplicity);
    set_zero(f);
  }
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ConstVector<M> spv = sp.get_elems_const(idx);
      Vector<M> fv = f.get_elems(xl);
      for (Int m = 0; m < sp.multiplicity; ++m) {
        fv[m] = spv[m];
      }
    }
  });
}

template <typename M>
void set_field_selected(FieldT<M>& f, const SelectedPointsT<M>& sp,
                        const Geometry& geo, const PointsSelection& psel,
                        const Int multiplicity, const Int m,
                        const bool is_keeping_data = true)
{
  TIMER("set_field_selected(f,sp,geo,psel,mult,m)");
  if (is_keeping_data) {
    f.init_zero(geo, multiplicity);
  } else {
    f.init(geo, multiplicity);
    set_zero(f);
  }
  Qassert(0 <= m and m < multiplicity);
  const Long n_points = sp.n_points;
  Qassert(n_points == (Long)psel.size());
  Qassert(sp.multiplicity == 1);
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      Vector<M> fv = f.get_elems(xl);
      fv[m] = sp.get_elem(idx);
    }
  });
}

// -------------------------------------------

template <typename M>
void acc_field(FieldT<M>& f, const SelectedPointsT<M>& sp, const Geometry& geo,
               const PointsSelection& psel)
{
  TIMER("acc_field(f,sp,geo,psel)");
  Qassert(geo.is_only_local);
  const Long n_points = sp.n_points;
  Qassert(n_points == (Long)psel.size());
  const bool is_new = not is_initialized(f);
  f.init(geo, sp.multiplicity);
  if (is_new) {
    set_zero(f);
  }
  qacc_for(idx, n_points, {
    const Coordinate& xg = psel[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const ConstVector<M> spv = sp.get_elems_const(idx);
      Vector<M> fv = f.get_elems(xl);
      for (Int m = 0; m < sp.multiplicity; ++m) {
        fv[m] += spv[m];
      }
    }
  });
}

template <typename M>
void field_glb_sum(SelectedPointsT<M>& sp, const FieldT<M>& f)
{
  TIMER("field_glb_sum(sp,f)");
  sp.init();
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_glb_sum(f);
  sp.init(1, multiplicity, PointsDistType::Global);
  sp.points = vec;
}

template <typename M>
void field_glb_sum_tslice(SelectedPointsT<M>& sp, const FieldT<M>& f,
                          const Int t_dir = 3)
{
  TIMER("field_glb_sum_tslice(sp,f)");
  sp.init();
  const Geometry geo = f.get_geo();
  const Int t_size = geo.total_site()[t_dir];
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_glb_sum_tslice(f, t_dir);
  sp.init(t_size, multiplicity, PointsDistType::Global);
  sp.points = vec;
}

template <typename M>
void field_glb_max(SelectedPointsT<M>& sp, const FieldT<M>& f)
{
  TIMER("field_glb_max(sp,f)");
  sp.init();
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_glb_max(f);
  sp.init(1, multiplicity, PointsDistType::Global);
  sp.points = vec;
}

template <typename M>
void field_glb_min(SelectedPointsT<M>& sp, const FieldT<M>& f)
{
  TIMER("field_glb_min(sp,f)");
  sp.init();
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_glb_min(f);
  sp.init(1, multiplicity, PointsDistType::Global);
  sp.points = vec;
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>())>
void set_u_rand(SelectedPointsT<M>& sp, const PointsSelection& psel,
                const RngState& rs, const RealD lower = -1.0,
                const RealD upper = 1.0)
{
  TIMER("set_u_rand(sp,psel,rs)");
  if (not is_composed_of_real<M>()) {
    Qassert(is_composed_of_real<M>());
    return;
  }
  using Real = typename IsDataValueType<M>::ElementaryType;
  const Long n_points = sp.n_points;
  const Int multiplicity = sp.multiplicity;
  const Coordinate total_site = psel.total_site;
  Qassert(n_points == psel.size());
  Qassert(sp.points.size() == n_points * multiplicity);
  qthread_for(idx, n_points, {
    const Coordinate xg = psel[idx];
    const Long gindex = index_from_coordinate(xg, total_site);
    RngState rsi = rs.newtype(gindex);
    Vector<M> v = sp.get_elems(idx);
    Vector<Real> dv((Real*)v.data(), v.data_size() / sizeof(Real));
    for (Int m = 0; m < dv.size(); ++m) {
      dv[m] = u_rand_gen(rsi, lower, upper);
    }
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>())>
void set_g_rand(SelectedPointsT<M>& sp, const PointsSelection& psel,
                const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(sp,psel,rs,center,sigma)");
  if (not is_composed_of_real<M>()) {
    Qassert(is_composed_of_real<M>());
    return;
  }
  using Real = typename IsDataValueType<M>::ElementaryType;
  const Long n_points = sp.n_points;
  const Int multiplicity = sp.multiplicity;
  const Coordinate total_site = psel.total_site;
  Qassert(n_points == psel.size());
  Qassert(sp.points.size() == n_points * multiplicity);
  qthread_for(idx, n_points, {
    const Coordinate xg = psel[idx];
    const Long gindex = index_from_coordinate(xg, total_site);
    RngState rsi = rs.newtype(gindex);
    Vector<M> v = sp.get_elems(idx);
    Vector<Real> dv((Real*)v.data(), v.data_size() / sizeof(Real));
    for (Int m = 0; m < dv.size(); ++m) {
      dv[m] = g_rand_gen(rsi, center, sigma);
    }
  });
}

// -------------------------------------------

template <typename M>
void lat_data_from_selected_points(LatDataT<ComplexD>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_complex_d<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(ComplexD);
  Qassert(n_v * (Long)sizeof(ComplexD) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<ComplexD>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_complex_d<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(ComplexD));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

template <typename M>
void lat_data_from_selected_points(LatDataT<RealD>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_real_d<M>());
  Qassert(not is_composed_of_complex_d<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(RealD);
  Qassert(n_v * (Long)sizeof(RealD) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<RealD>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_real_d<M>());
  Qassert(not is_composed_of_complex_d<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(RealD));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

template <typename M>
void lat_data_from_selected_points(LatDataT<ComplexF>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_complex_f<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(ComplexF);
  Qassert(n_v * (Long)sizeof(ComplexF) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<ComplexF>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_complex_f<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(ComplexF));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

template <typename M>
void lat_data_from_selected_points(LatDataT<RealF>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_real_f<M>());
  Qassert(not is_composed_of_complex_f<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(RealF);
  Qassert(n_v * (Long)sizeof(RealF) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<RealF>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_real_f<M>());
  Qassert(not is_composed_of_complex_f<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(RealF));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

template <typename M>
void lat_data_from_selected_points(LatDataT<Long>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_long<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(Long);
  Qassert(n_v * (Long)sizeof(Long) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<Long>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_long<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(Long));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

template <typename M>
void lat_data_from_selected_points(LatDataT<Int>& ld,
                                   const SelectedPointsT<M>& sp)
{
  TIMER("lat_data_from_selected_points(sp)");
  Qassert(is_composed_of_int<M>());
  ld.init();
  ld.info.push_back(lat_dim_number("idx", 0, sp.n_points - 1));
  ld.info.push_back(lat_dim_number("m", 0, sp.multiplicity - 1));
  const Long n_v = sizeof(M) / sizeof(Int);
  Qassert(n_v * (Long)sizeof(Int) == (Long)sizeof(M));
  ld.info.push_back(lat_dim_number("v", 0, n_v - 1));
  lat_data_alloc(ld);
  assign(get_data(ld.res), get_data_const(sp.points));
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp,
                                   const LatDataT<Int>& ld)
{
  TIMER("selected_points_from_lat_data(sp,ld)");
  Qassert(is_composed_of_int<M>());
  Qassert(ld.info.size() == 3);
  Qassert(ld.info[0].name == "idx");
  Qassert(ld.info[1].name == "m");
  Qassert(ld.info[2].name == "v");
  const Long n_points = ld.info[0].size;
  const Long multiplicity = ld.info[1].size;
  const Long sizof_M_vs_sizeof_v = ld.info[2].size;
  Qassert(sizeof(M) == sizof_M_vs_sizeof_v * sizeof(Int));
  sp.init(n_points, multiplicity, PointsDistType::Global);
  assign(get_data(sp.points), get_data_const(ld.res));
}

// -------------------------------------------
// Type-erased handle bridges.  The concrete element-typed overloads above
// remain the storage layer; these overloads expose only qlat::LatData.

template <typename M>
void lat_data_from_selected_points(LatData& ld, const SelectedPointsT<M>& sp)
{
  if (is_composed_of_complex_d<M>()) {
    LatDataT<ComplexD> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else if (is_composed_of_real_d<M>()) {
    LatDataT<RealD> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else if (is_composed_of_complex_f<M>()) {
    LatDataT<ComplexF> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else if (is_composed_of_real_f<M>()) {
    LatDataT<RealF> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else if (is_composed_of_long<M>()) {
    LatDataT<Long> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else if (is_composed_of_int<M>()) {
    LatDataT<Int> ld0;
    lat_data_from_selected_points(ld0, sp);
    ld = LatData::from_typed(ld0);
  } else {
    Qassert(false);
  }
}

template <typename M>
void selected_points_from_lat_data(SelectedPointsT<M>& sp, const LatData& ld)
{
  if (is_composed_of_complex_d<M>()) {
    const LatDataT<ComplexD>& view = ld.as_typed<ComplexD>();
    selected_points_from_lat_data(sp, view);
  } else if (is_composed_of_real_d<M>()) {
    const LatDataT<RealD>& view = ld.as_typed<RealD>();
    selected_points_from_lat_data(sp, view);
  } else if (is_composed_of_complex_f<M>()) {
    const LatDataT<ComplexF>& view = ld.as_typed<ComplexF>();
    selected_points_from_lat_data(sp, view);
  } else if (is_composed_of_real_f<M>()) {
    const LatDataT<RealF>& view = ld.as_typed<RealF>();
    selected_points_from_lat_data(sp, view);
  } else if (is_composed_of_long<M>()) {
    const LatDataT<Long>& view = ld.as_typed<Long>();
    selected_points_from_lat_data(sp, view);
  } else if (is_composed_of_int<M>()) {
    const LatDataT<Int>& view = ld.as_typed<Int>();
    selected_points_from_lat_data(sp, view);
  } else {
    Qassert(false);
  }
}

// -------------------------------------------

template <typename M>
void save_selected_points(const SelectedPointsT<M>& sp, QFile& qfile,
                          const bool is_sync_node)
{
  TIMER_VERBOSE("save_selected_points(sp,qfile,is_sync_node)");
  Qassert(sp.points_dist_type == PointsDistType::Global);
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    if (is_composed_of_complex_d<M>()) {
      LatDataT<ComplexD> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else if (is_composed_of_real_d<M>()) {
      LatDataT<RealD> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else if (is_composed_of_complex_f<M>()) {
      LatDataT<ComplexF> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else if (is_composed_of_real_f<M>()) {
      LatDataT<RealF> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else if (is_composed_of_long<M>()) {
      LatDataT<Long> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else if (is_composed_of_int<M>()) {
      LatDataT<Int> ld;
      lat_data_from_selected_points(ld, sp);
      const LatData any = LatData::from_typed(ld);
      qwrite_data(any.save_str(), qfile);
    } else {
      Qassert(false);
    }
  }
  if (is_sync_node) {
    sync_node(fname);
  }
}

template <typename M>
void load_selected_points(SelectedPointsT<M>& sp, QFile& qfile,
                          const bool is_sync_node)
{
  TIMER_VERBOSE("load_selected_points(sp,qfile,is_sync_node)");
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    if (is_composed_of_complex_d<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::ComplexD) {
        throw std::runtime_error(
            ssprintf("load_selected_points: expected dtype '%s', got '%s'.",
                     dtype_name(DataType::ComplexD).c_str(),
                     dtype_name(any.dtype).c_str()));
      }
      const LatDataT<ComplexD>& view = any.as_typed<ComplexD>();
      selected_points_from_lat_data(sp, view);
    } else if (is_composed_of_real_d<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::RealD) {
        throw std::runtime_error(
            ssprintf("load_selected_points: expected dtype '%s', got '%s'.",
                     dtype_name(DataType::RealD).c_str(),
                     dtype_name(any.dtype).c_str()));
      }
      const LatDataT<RealD>& view = any.as_typed<RealD>();
      selected_points_from_lat_data(sp, view);
    } else if (is_composed_of_complex_f<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::ComplexF) {
        throw std::runtime_error(
            ssprintf("load_selected_points: expected dtype '%s', got '%s'.",
                     dtype_name(DataType::ComplexF).c_str(),
                     dtype_name(any.dtype).c_str()));
      }
      const LatDataT<ComplexF>& view = any.as_typed<ComplexF>();
      selected_points_from_lat_data(sp, view);
    } else if (is_composed_of_real_f<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::RealF) {
        throw std::runtime_error(
            ssprintf("load_selected_points: expected dtype '%s', got '%s'.",
                     dtype_name(DataType::RealF).c_str(),
                     dtype_name(any.dtype).c_str()));
      }
      const LatDataT<RealF>& view = any.as_typed<RealF>();
      selected_points_from_lat_data(sp, view);
    } else if (is_composed_of_long<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::Long) {
        throw std::runtime_error(ssprintf(
            "load_selected_points: expected dtype '%s', got '%s'.",
            dtype_name(DataType::Long).c_str(), dtype_name(any.dtype).c_str()));
      }
      const LatDataT<Long>& view = any.as_typed<Long>();
      selected_points_from_lat_data(sp, view);
    } else if (is_composed_of_int<M>()) {
      LatData any;
      any.load(qfile);
      if (any.dtype != DataType::Int) {
        throw std::runtime_error(ssprintf(
            "load_selected_points: expected dtype '%s', got '%s'.",
            dtype_name(DataType::Int).c_str(), dtype_name(any.dtype).c_str()));
      }
      const LatDataT<Int>& view = any.as_typed<Int>();
      selected_points_from_lat_data(sp, view);
    } else {
      Qassert(false);
    }
  }
  if (is_sync_node) {
    bcast(sp, root);
  }
}

template <typename M>
void save_selected_points(const SelectedPointsT<M>& sp, const std::string& fn,
                          const bool is_sync_node)
{
  TIMER("save_selected_points(sp,fn,is_sync_node)");
  QFile qfile;
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    qfile = qfopen(fn + ".partial", "w");
    save_selected_points(sp, qfile, false);
    qfclose(qfile);
    qrename(fn + ".partial", fn);
  }
  if (is_sync_node) {
    sync_node(fname);
  }
}

template <typename M>
void load_selected_points(SelectedPointsT<M>& sp, const std::string& fn,
                          const bool is_sync_node)
{
  TIMER("load_selected_points(sp,fn,is_sync_node)");
  QFile qfile;
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    qfile = qfopen(fn, "r");
    load_selected_points(sp, qfile, false);
    qfclose(qfile);
  }
  if (is_sync_node) {
    bcast(sp, root);
  }
}

template <typename M>
std::string save_selected_points_str(const SelectedPointsT<M>& sp,
                                     const bool is_sync_node)
// Right now only return content at node root.
// Only returns content from node root (root=0) if is_sync_node.
// Otherwise, always returns content.
{
  TIMER("save_selected_points_str(sp,is_sync_node)");
  const Int root = 0;
  QFile qfile;
  std::string ret;
  if (not is_sync_node or get_id_node() == root) {
    qfile =
        qfopen(QFileType::String, "/ save SelectedPointsT /", QFileMode::Write);
    save_selected_points(sp, qfile, false);
    ret = qfile.content();
    qfclose(qfile);
  }
  if (is_sync_node) {
    sync_node(fname);
  }
  return ret;
}

template <typename M>
void load_selected_points_str(SelectedPointsT<M>& sp, std::string& content,
                              const bool is_sync_node)
// Allow to destroy `content` to be more efficient.
// Only need to set the content at node root.
{
  TIMER("load_selected_points(sp,fn,is_sync_node)");
  const Int root = 0;
  QFile qfile;
  if (not is_sync_node or get_id_node() == root) {
    qfile = qfopen(QFileType::String, "/ load SelectedPointsT /",
                   QFileMode::Read, content);
    load_selected_points(sp, qfile, false);
    qfclose(qfile);
  }
  if (is_sync_node) {
    bcast(sp, root);
  }
}

// --------------------

#ifdef QLAT_INSTANTIATE_SELECTED_POINTS
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                        \
                                                                              \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator+= <TYPENAME>(       \
      SelectedPointsT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& f1);      \
                                                                              \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator-= <TYPENAME>(       \
      SelectedPointsT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& f1);      \
                                                                              \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator*=                   \
      <TYPENAME>(SelectedPointsT<TYPENAME> & f, const double factor);          \
                                                                              \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator*=                   \
      <TYPENAME>(SelectedPointsT<TYPENAME> & f, const ComplexD factor);        \
                                                                              \
  QLAT_EXTERN template void only_keep_selected_points<TYPENAME>(              \
      FieldT<TYPENAME> & f, const PointsSelection& psel);                      \
                                                                              \
  QLAT_EXTERN template double qnorm<TYPENAME>(                                \
      const SelectedPointsT<TYPENAME>& sp);                                    \
                                                                              \
  QLAT_EXTERN template void qnorm_field<TYPENAME>(                            \
      SelectedPointsT<double> & sp, const SelectedPointsT<TYPENAME>& sp1);      \
                                                                              \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                    \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,                \
      const PointsSelection& psel);                                           \
                                                                              \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                    \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,                \
      const PointsSelection& psel, const Int m);                              \
                                                                              \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                    \
      SelectedPointsT<TYPENAME> & sp, const SelectedPointsT<TYPENAME>& sp0,     \
      const PointsSelection& psel, const PointsSelection& psel0,              \
      const bool is_keeping_data);                                            \
                                                                              \
  QLAT_EXTERN template void set_field_selected<TYPENAME>(                     \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,                \
      const Geometry& geo_, const PointsSelection& psel,                      \
      const bool is_keeping_data);                                            \
                                                                              \
  QLAT_EXTERN template void set_field_selected<TYPENAME>(                     \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,                \
      const Geometry& geo_, const PointsSelection& psel,                      \
      const Int multiplicity, const Int m, const bool is_keeping_data);       \
                                                                              \
  QLAT_EXTERN template void acc_field<TYPENAME>(                              \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,                \
      const Geometry& geo_, const PointsSelection& psel);                     \
                                                                              \
  QLAT_EXTERN template void field_glb_sum_tslice<TYPENAME>(                   \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,                \
      const Int t_dir);                                                       \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<ComplexD> & ld, const SelectedPointsT<TYPENAME>& sp);           \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<ComplexD>& ld);           \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<RealD> & ld, const SelectedPointsT<TYPENAME>& sp);              \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<RealD>& ld);              \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<ComplexF> & ld, const SelectedPointsT<TYPENAME>& sp);           \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<ComplexF>& ld);           \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<RealF> & ld, const SelectedPointsT<TYPENAME>& sp);              \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<RealF>& ld);              \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<Long> & ld, const SelectedPointsT<TYPENAME>& sp);               \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<Long>& ld);               \
                                                                              \
  QLAT_EXTERN template void lat_data_from_selected_points<TYPENAME>(          \
      LatDataT<Int> & ld, const SelectedPointsT<TYPENAME>& sp);                \
                                                                              \
  QLAT_EXTERN template void selected_points_from_lat_data<TYPENAME>(          \
      SelectedPointsT<TYPENAME> & sp, const LatDataT<Int>& ld);                \
                                                                              \
  QLAT_EXTERN template void save_selected_points<TYPENAME>(                   \
      const SelectedPointsT<TYPENAME>& sp, QFile& qfile,                       \
      const bool is_sync_node);                                               \
                                                                              \
  QLAT_EXTERN template void load_selected_points<TYPENAME>(                   \
      SelectedPointsT<TYPENAME> & sp, QFile & qfile, const bool is_sync_node); \
                                                                              \
  QLAT_EXTERN template void save_selected_points<TYPENAME>(                   \
      const SelectedPointsT<TYPENAME>& sp, const std::string& fn,              \
      const bool is_sync_node);                                               \
                                                                              \
  QLAT_EXTERN template void load_selected_points<TYPENAME>(                   \
      SelectedPointsT<TYPENAME> & sp, const std::string& fn,                   \
      const bool is_sync_node);                                               \
                                                                              \
  QLAT_EXTERN template std::string save_selected_points_str<TYPENAME>(        \
      const SelectedPointsT<TYPENAME>& sp, const bool is_sync_node);           \
                                                                              \
  QLAT_EXTERN template void load_selected_points_str<TYPENAME>(               \
      SelectedPointsT<TYPENAME> & sp, std::string & content,                   \
      const bool is_sync_node);                                               \
                                                                              \
  QLAT_EXTERN template void set_u_rand<TYPENAME>(                             \
      SelectedPointsT<TYPENAME> & sp, const PointsSelection& psel,             \
      const RngState& rs, const RealD lower, const RealD upper);              \
                                                                              \
  QLAT_EXTERN template void set_g_rand<TYPENAME>(                             \
      SelectedPointsT<TYPENAME> & sp, const PointsSelection& psel,             \
      const RngState& rs, const RealD center, const RealD sigma)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#undef QLAT_EXTERN

}  // namespace qlat
