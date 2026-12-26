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

namespace selected_points_detail
{  //

inline bool device_both(const MemType t1, const MemType t2)
// Whether a cheap gather/scatter op can run a device kernel directly on both
// payloads without staging.
{
  return is_device_accessible(t1) and is_device_accessible(t2);
}

inline bool device_psel(const PointsSelection& psel)
// Whether the selection metadata read by a device kernel is
// device-accessible.
{
  return is_device_accessible(psel.xgs.get_mem_type());
}

inline bool device_fsel(const FieldSelection& fsel)
{
  return is_device_accessible(fsel.indices.get_mem_type()) and
         is_device_accessible(fsel.f_local_idx.get_mem_type());
}

}  // namespace selected_points_detail

template <typename M>
SelectedPointsT<M>& operator+=(SelectedPointsT<M>& f,
                               const SelectedPointsT<M>& f1)
{
  TIMER("sel_points_operator+=");
  Qassert(f1.initialized);
  ensure_acc(f1);
  if (not f.initialized) {
    ensure_acc(f);
    if (is_both_dual_mem_type(f1.get_mem_type())) {
      f1.sync_to_acc();
    }
    f.init(f1.n_points, f1.multiplicity, f1.points_dist_type);
    share_points_selection(f.psel, f1.psel);
    qacc_for(k, f.points.size(), { f.points[k] = f1.points[k]; });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.points, MemType::Acc);
    }
  } else {
    Qassert(f.multiplicity == f1.multiplicity);
    Qassert(f.n_points == f1.n_points);
    Qassert(f.points.size() == f1.points.size());
    ensure_acc(f);
    if (is_both_dual_mem_type(f1.get_mem_type())) {
      f1.sync_to_acc();
    }
    qacc_for(k, f.points.size(), { f.points[k] += f1.points[k]; });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.points, MemType::Acc);
    }
  }
  return f;
}

template <typename M>
SelectedPointsT<M>& operator-=(SelectedPointsT<M>& f,
                               const SelectedPointsT<M>& f1)
{
  TIMER("sel_points_operator-=");
  Qassert(f1.initialized);
  ensure_acc(f1);
  if (not f.initialized) {
    ensure_acc(f);
    f.init(f1.n_points, f1.multiplicity, f1.points_dist_type);
    set_zero(f);
  } else {
    Qassert(f.multiplicity == f1.multiplicity);
    Qassert(f.n_points == f1.n_points);
    Qassert(f.points.size() == f1.points.size());
    ensure_acc(f);
  }
  if (is_both_dual_mem_type(f1.get_mem_type())) {
    f1.sync_to_acc();
  }
  qacc_for(k, f.points.size(), { f.points[k] -= f1.points[k]; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.points, MemType::Acc);
  }
  return f;
}

template <typename M>
SelectedPointsT<M>& operator*=(SelectedPointsT<M>& f, const double factor)
{
  TIMER("sel_points_operator*=(F,D)");
  Qassert(f.initialized);
  ensure_acc(f);
  qacc_for(k, f.points.size(), { f.points[k] *= factor; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.points, MemType::Acc);
  }
  return f;
}

template <typename M>
SelectedPointsT<M>& operator*=(SelectedPointsT<M>& f, const ComplexD factor)
{
  TIMER("sel_points_operator*=(F,C)");
  Qassert(f.initialized);
  ensure_acc(f);
  qacc_for(k, f.points.size(), { f.points[k] *= factor; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.points, MemType::Acc);
  }
  return f;
}

template <typename M>
void only_keep_selected_points(FieldT<M>& f, const PointsSelection& psel)
{
  TIMER("only_keep_selected_points");
  const Geometry& geo = f.geo();
  Qassert(geo.is_only_local);
  // Cheap selection: a fresh output adopts the source payload memory type;
  // the in-place result keeps the target's own type.
  const MemType f_type = f.get_mem_type();
  FieldT<M> f1;
  f1.set_mem_type(f_type);
  f1.init(geo, f.multiplicity);
  set_zero(f1);
  const Long n_points = psel.size();
  const bool use_device = is_device_accessible(f_type) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(f_type)) {
      f.sync_to_acc();
    }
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
    if (is_both_dual_mem_type(f1.get_mem_type())) {
      sync_after_write(f1.field, MemType::Acc);
    }
  } else {
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<FieldT<M>> f_view(f);
    const FieldT<M>& f0 = f_view.get();
    with_host_field(f1, [&](FieldT<M>& f1_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const ConstVector<M> fv = f0.get_elems_const(xl);
          Vector<M> f1v = f1_host.get_elems(xl);
          for (Int m = 0; m < f0.multiplicity; ++m) {
            f1v[m] = fv[m];
          }
        }
      });
    });
  }
  qswap(f, f1);
}

template <typename M>
RealD qnorm(const SelectedPointsT<M>& sp)
{
  TIMER("qnorm(sp)");
  HostFieldRead<SelectedPointsT<M>> sp_view(sp);
  return qnorm(sp_view.get().points);
}

template <typename M>
void qnorm_field(SelectedPointsT<RealD>& sp, const SelectedPointsT<M>& sp1)
{
  TIMER("qnorm_field(sp,sp1)");
  // Compute op: convert operands in place to Acc and produce an Acc output.
  ensure_acc(sp1);
  ensure_acc(sp);
  if (is_both_dual_mem_type(sp1.get_mem_type())) {
    sp1.sync_to_acc();
  }
  sp.init(sp1.n_points, 1, sp1.points_dist_type);
  qacc_for(idx, sp.n_points,
           { sp.get_elem(idx) = qnorm(sp1.get_elems_const(idx)); });
  if (is_both_dual_mem_type(sp.get_mem_type())) {
    sync_after_write(sp.points, MemType::Acc);
  }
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
  // Cheap gather: a fresh output adopts the source payload memory type; an
  // existing in-place target keeps its own type.
  if (not sp.initialized) {
    sp.set_mem_type(f.get_mem_type());
  }
  sp.init(psel, multiplicity);
  set_zero(sp);  // has to set_zero for glb_sum
  const bool use_device = selected_points_detail::device_both(
                              sp.get_mem_type(), f.get_mem_type()) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(f.get_mem_type())) {
      f.sync_to_acc();
    }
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
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sync_after_write(sp.points, MemType::Acc);
    }
    if (points_dist_type == PointsDistType::Global) {
      with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
        glb_sum_in_place(sp_host.points);
      });
    }
  } else {
    // Host staging: read-only operands are read through host views; the
    // output preserves its own type.
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<FieldT<M>> f_view(f);
    with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const ConstVector<M> fv = f_view.get().get_elems_const(xl);
          Vector<M> spv = sp_host.get_elems(idx);
          for (Int m = 0; m < multiplicity; ++m) {
            spv[m] = fv[m];
          }
        }
      });
    });
    // Run the collective after with_host_field has synced the filled Cpu side
    // to Acc; otherwise with_collective_bytes() syncs the stale Acc side back
    // over the freshly gathered Cpu values for a dual Both output.
    if (points_dist_type == PointsDistType::Global) {
      glb_sum_in_place(sp.points);
    }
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
  if (not sp.initialized) {
    sp.set_mem_type(f.get_mem_type());
  }
  sp.init(psel, 1);
  set_zero(sp);  // has to set_zero for glb_sum
  const bool use_device = selected_points_detail::device_both(
                              sp.get_mem_type(), f.get_mem_type()) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(f.get_mem_type())) {
      f.sync_to_acc();
    }
    qacc_for(idx, n_points, {
      const Coordinate& xg = psel[idx];
      const Coordinate xl = geo.coordinate_l_from_g(xg);
      if (geo.is_local(xl)) {
        const ConstVector<M> fv = f.get_elems_const(xl);
        sp.get_elem(idx) = fv[m];
      }
    });
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sync_after_write(sp.points, MemType::Acc);
    }
    if (points_dist_type == PointsDistType::Global) {
      with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
        glb_sum_in_place(sp_host.points);
      });
    }
  } else {
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<FieldT<M>> f_view(f);
    with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const ConstVector<M> fv = f_view.get().get_elems_const(xl);
          sp_host.get_elem(idx) = fv[m];
        }
      });
    });
    // Run the collective after with_host_field has synced the filled Cpu side
    // to Acc; otherwise with_collective_bytes() syncs the stale Acc side back
    // over the freshly gathered Cpu values for a dual Both output.
    if (points_dist_type == PointsDistType::Global) {
      glb_sum_in_place(sp.points);
    }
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
    if (not sp.initialized) {
      sp.set_mem_type(sp0.get_mem_type());
    }
    sp = sp0;
    return;
  }
  Qassert(psel.points_dist_type == psel0.points_dist_type);
  const Long n_points = psel.size();
  const Long n_points0 = psel0.size();
  const Int multiplicity = sp0.multiplicity;
  Qassert(sp0.n_points == n_points0);
  // Cheap selection: a fresh output adopts sp0's payload memory type; an
  // existing in-place target keeps its own type.
  const bool was_initialized = sp.initialized;
  if (not was_initialized) {
    sp.set_mem_type(sp0.get_mem_type());
  }
  sp.init(psel, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(sp);
  }
  Qassert(sp.n_points == n_points);
  SelectedPointsT<Long> sp_idx;
  // Local metadata table read by the qacc_for/qthread_for pass: Both on
  // CUDA/HIP (Cpu label on CPU-only) with an explicit host->device sync.
  sp_idx.set_mem_type(selection_metadata_mem_type());
  sp_idx.init(psel, 1);
  Qassert(sp_idx.n_points == n_points);
  Long idx_last = -1;
  psel.sync_to_cpu();
  psel0.sync_to_cpu();
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  HostReadView<Coordinate> psel0_xgs(psel0.xgs);
  qfor(idx, n_points, {
    const Coordinate& xg = psel_xgs[idx];
    Long idx0 = -1;
    for (Long i = 0; i < n_points0; ++i) {
      idx_last += 1;
      if (idx_last >= n_points0) {
        idx_last = idx_last % n_points0;
      }
      const Coordinate& xg0 = psel0_xgs[idx_last];
      if (xg0 == xg) {
        idx0 = idx_last;
        break;
      }
    }
    qassert(idx0 < n_points0);
    sp_idx.get_elem(idx) = idx0;
  });
  sp_idx.sync_to_acc();
  const bool use_device = selected_points_detail::device_both(
                              sp.get_mem_type(), sp0.get_mem_type()) and
                          is_device_accessible(sp_idx.get_mem_type());
  if (use_device) {
    if (is_both_dual_mem_type(sp0.get_mem_type())) {
      sp0.sync_to_acc();
    }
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
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sync_after_write(sp.points, MemType::Acc);
    }
  } else {
    HostFieldRead<SelectedPointsT<M>> sp0_view(sp0);
    with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
      qthread_for(idx, n_points, {
        const Long idx0 = sp_idx.get_elem(idx);
        if (idx0 >= 0) {
          qassert(idx0 < n_points0);
          const ConstVector<M> spv0 = sp0_view.get().get_elems_const(idx0);
          Vector<M> spv = sp_host.get_elems(idx);
          for (Int m = 0; m < multiplicity; ++m) {
            spv[m] = spv0[m];
          }
        }
      });
    });
  }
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
  // Cheap scatter: a fresh output adopts the source payload memory type; an
  // existing in-place target keeps its own type.
  const bool was_initialized = f.initialized;
  if (not was_initialized) {
    f.set_mem_type(sp.get_mem_type());
  }
  f.init(geo, sp.multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(f);
  }
  const bool use_device = selected_points_detail::device_both(
                              f.get_mem_type(), sp.get_mem_type()) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sp.sync_to_acc();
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
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<SelectedPointsT<M>> sp_view(sp);
    with_host_field(f, [&](FieldT<M>& f_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const ConstVector<M> spv = sp_view.get().get_elems_const(idx);
          Vector<M> fv = f_host.get_elems(xl);
          for (Int m = 0; m < sp_view.get().multiplicity; ++m) {
            fv[m] = spv[m];
          }
        }
      });
    });
  }
}

template <typename M>
void set_field_selected(FieldT<M>& f, const SelectedPointsT<M>& sp,
                        const Geometry& geo, const PointsSelection& psel,
                        const Int multiplicity, const Int m,
                        const bool is_keeping_data = true)
{
  TIMER("set_field_selected(f,sp,geo,psel,mult,m)");
  const bool was_initialized = f.initialized;
  if (not was_initialized) {
    f.set_mem_type(sp.get_mem_type());
  }
  f.init(geo, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(f);
  }
  Qassert(0 <= m and m < multiplicity);
  const Long n_points = sp.n_points;
  Qassert(n_points == (Long)psel.size());
  Qassert(sp.multiplicity == 1);
  const bool use_device = selected_points_detail::device_both(
                              f.get_mem_type(), sp.get_mem_type()) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sp.sync_to_acc();
    }
    qacc_for(idx, n_points, {
      const Coordinate& xg = psel[idx];
      const Coordinate xl = geo.coordinate_l_from_g(xg);
      if (geo.is_local(xl)) {
        Vector<M> fv = f.get_elems(xl);
        fv[m] = sp.get_elem(idx);
      }
    });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<SelectedPointsT<M>> sp_view(sp);
    with_host_field(f, [&](FieldT<M>& f_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          Vector<M> fv = f_host.get_elems(xl);
          fv[m] = sp_view.get().get_elem(idx);
        }
      });
    });
  }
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
  if (is_new) {
    f.set_mem_type(sp.get_mem_type());
  }
  f.init(geo, sp.multiplicity);
  if (is_new) {
    set_zero(f);
  }
  const bool use_device = selected_points_detail::device_both(
                              f.get_mem_type(), sp.get_mem_type()) and
                          selected_points_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sp.sync_to_acc();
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
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    psel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<SelectedPointsT<M>> sp_view(sp);
    with_host_field(f, [&](FieldT<M>& f_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const ConstVector<M> spv = sp_view.get().get_elems_const(idx);
          Vector<M> fv = f_host.get_elems(xl);
          for (Int m = 0; m < sp_view.get().multiplicity; ++m) {
            fv[m] += spv[m];
          }
        }
      });
    });
  }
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
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Long n_points = sp.n_points;
  const Int multiplicity = sp.multiplicity;
  const Coordinate total_site = psel.total_site;
  Qassert(n_points == psel.size());
  Qassert(sp.points.size() == n_points * multiplicity);
  // Host-only RNG fill: preserve sp's memory type and stage Cpu.
  psel.sync_to_cpu();
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
    qthread_for(idx, n_points, {
      const Coordinate xg = psel_xgs[idx];
      const Long gindex = index_from_coordinate(xg, total_site);
      RngState rsi = rs.newtype(gindex);
      Vector<M> v = sp_host.get_elems(idx);
      Vector<Elem> dv((Elem*)v.data(), v.data_size() / sizeof(Elem));
      for (Int m = 0; m < dv.size(); ++m) {
        dv[m] = u_rand_gen(rsi, lower, upper);
      }
    });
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
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Long n_points = sp.n_points;
  const Int multiplicity = sp.multiplicity;
  const Coordinate total_site = psel.total_site;
  Qassert(n_points == psel.size());
  Qassert(sp.points.size() == n_points * multiplicity);
  psel.sync_to_cpu();
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
    qthread_for(idx, n_points, {
      const Coordinate xg = psel_xgs[idx];
      const Long gindex = index_from_coordinate(xg, total_site);
      RngState rsi = rs.newtype(gindex);
      Vector<M> v = sp_host.get_elems(idx);
      Vector<Elem> dv((Elem*)v.data(), v.data_size() / sizeof(Elem));
      for (Int m = 0; m < dv.size(); ++m) {
        dv[m] = g_rand_gen(rsi, center, sigma);
      }
    });
  });
}

// -------------------------------------------

// --------------------

#ifdef QLAT_INSTANTIATE_SELECTED_POINTS
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                      \
                                                                            \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator+= <TYPENAME>(    \
      SelectedPointsT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& f1);  \
                                                                            \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator-= <TYPENAME>(    \
      SelectedPointsT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& f1);  \
                                                                            \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator*=                \
      <TYPENAME>(SelectedPointsT<TYPENAME> & f, const double factor);       \
                                                                            \
  QLAT_EXTERN template SelectedPointsT<TYPENAME>& operator*=                \
      <TYPENAME>(SelectedPointsT<TYPENAME> & f, const ComplexD factor);     \
                                                                            \
  QLAT_EXTERN template void only_keep_selected_points<TYPENAME>(            \
      FieldT<TYPENAME> & f, const PointsSelection& psel);                   \
                                                                            \
  QLAT_EXTERN template double qnorm<TYPENAME>(                              \
      const SelectedPointsT<TYPENAME>& sp);                                 \
                                                                            \
  QLAT_EXTERN template void qnorm_field<TYPENAME>(                          \
      SelectedPointsT<double> & sp, const SelectedPointsT<TYPENAME>& sp1);  \
                                                                            \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                  \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,            \
      const PointsSelection& psel);                                         \
                                                                            \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                  \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,            \
      const PointsSelection& psel, const Int m);                            \
                                                                            \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(                  \
      SelectedPointsT<TYPENAME> & sp, const SelectedPointsT<TYPENAME>& sp0, \
      const PointsSelection& psel, const PointsSelection& psel0,            \
      const bool is_keeping_data);                                          \
                                                                            \
  QLAT_EXTERN template void set_field_selected<TYPENAME>(                   \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,            \
      const Geometry& geo_, const PointsSelection& psel,                    \
      const bool is_keeping_data);                                          \
                                                                            \
  QLAT_EXTERN template void set_field_selected<TYPENAME>(                   \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,            \
      const Geometry& geo_, const PointsSelection& psel,                    \
      const Int multiplicity, const Int m, const bool is_keeping_data);     \
                                                                            \
  QLAT_EXTERN template void acc_field<TYPENAME>(                            \
      FieldT<TYPENAME> & f, const SelectedPointsT<TYPENAME>& sp,            \
      const Geometry& geo_, const PointsSelection& psel);                   \
                                                                            \
  QLAT_EXTERN template void field_glb_sum_tslice<TYPENAME>(                 \
      SelectedPointsT<TYPENAME> & sp, const FieldT<TYPENAME>& f,            \
      const Int t_dir);                                                     \
                                                                            \
  QLAT_EXTERN template void set_u_rand<TYPENAME>(                           \
      SelectedPointsT<TYPENAME> & sp, const PointsSelection& psel,          \
      const RngState& rs, const RealD lower, const RealD upper);            \
                                                                            \
  QLAT_EXTERN template void set_g_rand<TYPENAME>(                           \
      SelectedPointsT<TYPENAME> & sp, const PointsSelection& psel,          \
      const RngState& rs, const RealD center, const RealD sigma)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#undef QLAT_EXTERN

}  // namespace qlat
