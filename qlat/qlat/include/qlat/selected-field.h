#pragma once

#include <qlat-utils/type-traits.h>
#include <qlat/field.h>
#include <qlat/selected-points.h>

namespace qlat
{  //

void mk_field_selection(FieldRank& f_rank, const Geometry& geo,
                        const int64_t val = 0);

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const int64_t val = 0);

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const PointsSelection& psel,
                        const Long rank_xgs = 1024L * 1024L * 1024L * 1024L *
                                              1024L);

void set_selected_gindex(SelectedFieldT<Long>& sfgi,
                         const FieldSelection& fsel);

void mk_grid_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                             const Long n_per_tslice_, const RngState& rs);

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const Long n_per_tslice, const RngState& rs);

void add_field_selection(FieldRank& f_rank, const PointsSelection& psel,
                         const Long rank_psel = 1024L * 1024L * 1024L * 1024L *
                                                1024L);

void add_field_selection(FieldRank& f_rank, const FieldSelection& fsel);

void select_rank_range(FieldRank& f_rank, const Long rank_start = 0,
                       const Long rank_stop = -1);

void select_t_range(FieldRank& f_rank, const Long t_start = 0,
                    const Long t_stop = -1);

void set_n_per_tslice(FieldRank& f_rank, const Long n_per_tslice);

void update_field_selection(FieldSelection& fsel);

void set_grid_field_selection(FieldSelection& fsel,
                              const Coordinate& total_site,
                              const Long n_per_tslice, const RngState& rs);

void set_field_selection(FieldSelection& fsel, const FieldRank& f_rank);

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site);

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site,
                         const Long n_per_tslice, const RngState& rs);

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site,
                         const Long n_per_tslice, const RngState& rs,
                         const PointsSelection& psel);

bool is_matching_fsel(const FieldSelection& fsel1, const FieldSelection& fsel2);

bool is_containing(const PointsSelection& psel,
                   const FieldSelection& fsel_small);

bool is_containing(const PointsSelection& psel,
                   const PointsSelection& psel_small);

bool is_containing(const FieldSelection& fsel,
                   const FieldSelection& fsel_small);

bool is_containing(const FieldSelection& fsel,
                   const PointsSelection& psel_small);

void intersect_with(FieldSelection& fsel, const FieldSelection& fsel1);

PointsSelection intersect(const FieldSelection& fsel,
                          const PointsSelection& psel);

PointsSelection psel_from_fsel(const FieldSelection& fsel);

PointsSelection psel_from_fsel_local(const FieldSelection& fsel);

Long write_field_selection(const FieldSelection& fsel, const std::string& path);

Long read_field_selection(FieldSelection& fsel, const std::string& path);

Long idx_from_xg(const Coordinate& xg, const FieldSelection& fsel);

namespace selected_field_detail
{  //

inline bool device_both(const MemType t1, const MemType t2)
// Whether a cheap gather/scatter op can run a device kernel directly on both
// payloads without staging.
{
  return is_device_accessible(t1) and is_device_accessible(t2);
}

inline bool device_fsel(const FieldSelection& fsel)
// Whether the FieldSelection metadata read by a device kernel is
// device-accessible.
{
  return is_device_accessible(fsel.indices.get_mem_type()) and
         is_device_accessible(fsel.f_local_idx.get_mem_type());
}

inline bool device_psel(const PointsSelection& psel)
{
  return is_device_accessible(psel.xgs.get_mem_type());
}

}  // namespace selected_field_detail

// ---------------------------------------

template <typename M>
bool is_initialized(const SelectedFieldT<M>& sf)
{
  return sf.initialized;
}

template <typename M>
bool is_consistent(const SelectedFieldT<M>& sf, const FieldSelection& fsel)
{
  return sf.initialized and sf.n_elems == fsel.n_elems and
         sf.geo() == fsel.f_local_idx.geo() and
         fsel.f_rank.geo() == fsel.f_local_idx.geo() and
         (Long) sf.field.size() == sf.n_elems * (Long)sf.multiplicity and
         fsel.f_local_idx.geo().is_only_local;
}

template <typename M>
SelectedFieldT<M>& operator+=(SelectedFieldT<M>& f, const SelectedFieldT<M>& f1)
{
  TIMER("sel_field_operator+=");
  qassert(f1.initialized);
  if (not f.initialized) {
    ensure_acc(f);
    ensure_acc(f1);
    if (is_both_dual_mem_type(f1.get_mem_type())) {
      f1.sync_to_acc();
    }
    f.init(f1.geo(), f1.n_elems, f1.multiplicity);
    share_field_selection(f.fsel, f1.fsel);
    qacc_for(k, (Long)f.field.size(), { f.field[k] = f1.field[k]; });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    qassert(is_matching_geo(f.geo(), f1.geo()));
    qassert(f.multiplicity == f1.multiplicity);
    qassert(f.field.size() == f1.field.size());
    ensure_acc(f);
    ensure_acc(f1);
    if (is_both_dual_mem_type(f1.get_mem_type())) {
      f1.sync_to_acc();
    }
    qacc_for(k, (Long)f.field.size(), { f.field[k] += f1.field[k]; });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  }
  return f;
}

template <typename M>
SelectedFieldT<M>& operator-=(SelectedFieldT<M>& f, const SelectedFieldT<M>& f1)
{
  TIMER("sel_field_operator-=");
  qassert(f1.initialized);
  if (not f.initialized) {
    ensure_acc(f);
    ensure_acc(f1);
    f.init(f1.geo(), f1.n_elems, f1.multiplicity);
    set_zero(f);
  } else {
    qassert(is_matching_geo(f.geo(), f1.geo()));
    qassert(f.multiplicity == f1.multiplicity);
    qassert(f.field.size() == f1.field.size());
    ensure_acc(f);
    ensure_acc(f1);
  }
  if (is_both_dual_mem_type(f1.get_mem_type())) {
    f1.sync_to_acc();
  }
  qacc_for(k, (Long)f.field.size(), { f.field[k] -= f1.field[k]; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.field, MemType::Acc);
  }
  return f;
}

template <typename M>
SelectedFieldT<M>& operator*=(SelectedFieldT<M>& f, const double factor)
{
  TIMER("sel_field_operator*=(F,D)");
  qassert(f.initialized);
  ensure_acc(f);
  qacc_for(k, (Long)f.field.size(), { f.field[k] *= factor; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.field, MemType::Acc);
  }
  return f;
}

template <typename M>
SelectedFieldT<M>& operator*=(SelectedFieldT<M>& f, const ComplexD factor)
{
  TIMER("sel_field_operator*=(F,C)");
  qassert(f.initialized);
  ensure_acc(f);
  qacc_for(k, (Long)f.field.size(), { f.field[k] *= factor; });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.field, MemType::Acc);
  }
  return f;
}

template <typename M>
void only_keep_selected_points(FieldT<M>& f, const FieldSelection& fsel)
{
  TIMER("only_keep_selected_points");
  qassert(f.geo().is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(f.geo() == fsel.f_local_idx.geo());
  const Geometry& geo = f.geo();
  // Host-only read-modify-write: preserve f's memory type, stage Cpu.
  HostFieldRead<FieldT<Long>> f_local_idx_view(
      static_cast<const FieldT<Long>&>(fsel.f_local_idx));
  const FieldT<Long>& f_local_idx0 = f_local_idx_view.get();
  with_host_field(f, [&](FieldT<M>& f_host) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Long idx = f_local_idx0.get_elems_const(index)[0];
      if (idx < 0) {
        qassert(idx == -1);
        Vector<M> fv = f_host.get_elems(index);
        set_zero(fv);
      }
    }
  });
}

template <typename M>
RealD qnorm(const SelectedFieldT<M>& sf)
{
  TIMER("qnorm(sf)");
  HostFieldRead<SelectedFieldT<M>> sf_read(sf);
  RealD s = qnorm(sf_read.get().field);
  glb_sum_in_place(s);
  return s;
}

template <typename M>
void qnorm_field(SelectedFieldT<RealD>& f, const SelectedFieldT<M>& f1)
{
  TIMER("qnorm_field(f,f1)");
  // Compute op: convert operands in place to Acc and produce an Acc output.
  ensure_acc(f1);
  ensure_acc(f);
  if (is_both_dual_mem_type(f1.get_mem_type())) {
    f1.sync_to_acc();
  }
  const Geometry& geo = f1.geo();
  init_for_compute(f, geo, f1.n_elems, 1);
  qacc_for(idx, f.n_elems, {
    const ConstVector<M> f1v = f1.get_elems_const(idx);
    f.get_elem(idx) = qnorm(f1v);
  });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.field, MemType::Acc);
  }
}

void set_sqrt_field(SelectedFieldT<RealD>& f, const SelectedFieldT<RealD>& f1);

// -------------------------------------------

template <typename M>
void set_selected_field(SelectedFieldT<M>& sf, const FieldT<M>& f,
                        const FieldSelection& fsel)
{
  TIMER("set_selected_field(sf,f,fsel)");
  qassert(f.geo().is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(f.geo() == fsel.f_local_idx.geo());
  // const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  // Cheap gather: a fresh output adopts the source payload memory type; an
  // existing in-place target keeps its own type.
  if (not sf.initialized) {
    sf.set_mem_type(f.get_mem_type());
  }
  sf.init(fsel, multiplicity);
  const bool use_device = selected_field_detail::device_both(
                              sf.get_mem_type(), f.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel);
  if (use_device) {
    fsel.sync_to_acc();
    if (is_both_dual_mem_type(f.get_mem_type())) {
      f.sync_to_acc();
    }
    qacc_for(idx, fsel.n_elems, {
      const Long index = fsel.indices[idx];
      const ConstVector<M> fv = f.get_elems_const(index);
      Vector<M> sfv = sf.get_elems(idx);
      for (Int m = 0; m < multiplicity; ++m) {
        sfv[m] = fv[m];
      }
    });
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sync_after_write(sf.field, MemType::Acc);
    }
  } else {
    // Preserve payload types and stage Cpu.
    fsel.sync_to_cpu();
    HostReadView<Long> indices_view(fsel.indices);
    HostFieldRead<FieldT<M>> f_view(f);
    with_host_field(sf, [&](SelectedFieldT<M>& sf_host) {
      qthread_for(idx, fsel.n_elems, {
        const Long index = indices_view[idx];
        const ConstVector<M> fv = f_view.get().get_elems_const(index);
        Vector<M> sfv = sf_host.get_elems(idx);
        for (Int m = 0; m < multiplicity; ++m) {
          sfv[m] = fv[m];
        }
      });
    });
  }
}

template <typename M>
void set_selected_field(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                        const FieldSelection& fsel, const FieldSelection& fsel0,
                        const bool is_keeping_data = true)
{
  if (&sf == &sf0) {
    return;
  }
  TIMER("set_selected_field(sf,sf0,fsel,fsel0)");
  if (&fsel == &fsel0) {
    if (not sf.initialized) {
      sf.set_mem_type(sf0.get_mem_type());
    }
    sf = sf0;
    return;
  }
  qassert(not sf0.geo.null());
  qassert(not fsel.f_local_idx.geo.null());
  qassert(not fsel0.f_local_idx.geo.null());
  qassert(sf0.geo().is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(fsel0.f_local_idx.geo().is_only_local);
  qassert(sf0.geo() == fsel0.f_local_idx.geo());
  qassert(sf0.geo() == fsel.f_local_idx.geo());
  // const Geometry& geo = sf0.geo();
  const Int multiplicity = sf0.multiplicity;
  const bool was_initialized = sf.initialized;
  if (not was_initialized) {
    sf.set_mem_type(sf0.get_mem_type());
  }
  sf.init(fsel, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(sf);
  }
  const bool use_device = selected_field_detail::device_both(
                              sf.get_mem_type(), sf0.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel) and
                          selected_field_detail::device_fsel(fsel0);
  if (use_device) {
    fsel.sync_to_acc();
    fsel0.sync_to_acc();
    if (is_both_dual_mem_type(sf0.get_mem_type())) {
      sf0.sync_to_acc();
    }
    qacc_for(idx, fsel.n_elems, {
      const Long index = fsel.indices[idx];
      const Long idx0 = fsel0.f_local_idx.get_elem(index);
      if (idx0 >= 0) {
        Vector<M> sfv = sf.get_elems(idx);
        const ConstVector<M> fv = sf0.get_elems_const(idx0);
        for (Int m = 0; m < multiplicity; ++m) {
          sfv[m] = fv[m];
        }
      }
    });
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sync_after_write(sf.field, MemType::Acc);
    }
  } else {
    fsel.sync_to_cpu();
    fsel0.sync_to_cpu();
    HostReadView<Long> indices_view(fsel.indices);
    HostReadView<Long> fsel0_fli_view(fsel0.f_local_idx.field);
    HostFieldRead<SelectedFieldT<M>> sf0_view(sf0);
    with_host_field(sf, [&](SelectedFieldT<M>& sf_host) {
      qthread_for(idx, fsel.n_elems, {
        const Long index = indices_view[idx];
        const Long idx0 = fsel0_fli_view[index];
        if (idx0 >= 0) {
          Vector<M> sfv = sf_host.get_elems(idx);
          const ConstVector<M> fv = sf0_view.get().get_elems_const(idx0);
          for (Int m = 0; m < multiplicity; ++m) {
            sfv[m] = fv[m];
          }
        }
      });
    });
  }
}

template <typename M>
void set_selected_field(SelectedFieldT<M>& sf, const SelectedPointsT<M>& sp,
                        const FieldSelection& fsel, const PointsSelection& psel,
                        const bool is_keeping_data = true)
{
  TIMER("set_selected_field(sf,sp,fsel,psel)");
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(sf.geo() == fsel.f_local_idx.geo());
  const Long n_points = sp.n_points;
  qassert(n_points == (Long)psel.size());
  const Geometry& geo = fsel.f_rank.geo();
  const Int multiplicity = sp.multiplicity;
  const bool was_initialized = sf.initialized;
  if (not was_initialized) {
    sf.set_mem_type(sp.get_mem_type());
  }
  sf.init(fsel, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(sf);
  }
  const Geometry fsel_fli_geo = fsel.f_local_idx.geo();
  const bool use_device = selected_field_detail::device_both(
                              sf.get_mem_type(), sp.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel) and
                          selected_field_detail::device_psel(psel);
  if (use_device) {
    fsel.sync_to_acc();
    psel.sync_to_acc();
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sp.sync_to_acc();
    }
    qacc_for(idx, n_points, {
      const Coordinate& xg = psel[idx];
      const Coordinate xl = geo.coordinate_l_from_g(xg);
      if (geo.is_local(xl)) {
        const Long sf_idx = fsel.f_local_idx.get_elem(
            fsel_fli_geo.offset_from_coordinate(xl, 1));
        if (sf_idx >= 0) {
          qassert(sf_idx < sf.n_elems);
          const ConstVector<M> spv = sp.get_elems_const(idx);
          Vector<M> fv = sf.get_elems(sf_idx);
          for (Int m = 0; m < multiplicity; ++m) {
            fv[m] = spv[m];
          }
        }
      }
    });
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sync_after_write(sf.field, MemType::Acc);
    }
  } else {
    // Host-only gather: preserve payload types and stage Cpu.
    fsel.sync_to_cpu();
    psel.sync_to_cpu();
    HostReadView<Long> fsel_fli_view(fsel.f_local_idx.field);
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostFieldRead<SelectedPointsT<M>> sp_view(sp);
    with_host_field(sf, [&](SelectedFieldT<M>& sf_host) {
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const Long sf_idx =
              fsel_fli_view[fsel_fli_geo.offset_from_coordinate(xl, 1)];
          if (sf_idx >= 0) {
            qassert(sf_idx < sf_host.n_elems);
            const ConstVector<M> spv = sp_view.get().get_elems_const(idx);
            Vector<M> fv = sf_host.get_elems(sf_idx);
            for (Int m = 0; m < multiplicity; ++m) {
              fv[m] = spv[m];
            }
          }
        }
      });
    });
  }
}

template <typename M>
void set_selected_points(SelectedPointsT<M>& sp, const SelectedFieldT<M>& sf,
                         const PointsSelection& psel,
                         const FieldSelection& fsel,
                         const bool is_keeping_data = true)
// only assign available points
{
  TIMER("set_selected_points(sp,sf,psel,fsel)");
  const Geometry& geo = sf.geo();
  qassert(is_consistent(sf, fsel));
  const PointsDistType points_dist_type = static_cast<PointsDistType>(
      f_bcast(static_cast<Int>(psel.points_dist_type), 0));
  Qassert(psel.points_dist_type == points_dist_type);
  const Long n_points = psel.size();
  const Int multiplicity = sf.multiplicity;
  const bool was_initialized = sp.initialized;
  if (not was_initialized) {
    sp.set_mem_type(sf.get_mem_type());
  }
  sp.init(psel, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(sp);
  }
  const Geometry fli_geo = fsel.f_local_idx.geo();
  const bool use_device = points_dist_type != PointsDistType::Global and
                          selected_field_detail::device_both(
                              sp.get_mem_type(), sf.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel) and
                          selected_field_detail::device_psel(psel);
  if (use_device) {
    psel.sync_to_acc();
    fsel.sync_to_acc();
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sf.sync_to_acc();
    }
    qacc_for(idx, n_points, {
      const Coordinate& xg = psel[idx];
      const Coordinate xl = geo.coordinate_l_from_g(xg);
      if (geo.is_local(xl)) {
        const Long sf_idx =
            fsel.f_local_idx.get_elem(fli_geo.offset_from_coordinate(xl, 1));
        if (sf_idx >= 0) {
          qassert(sf_idx < sf.n_elems);
          Vector<M> spv = sp.get_elems(idx);
          const ConstVector<M> fv = sf.get_elems_const(sf_idx);
          for (Int m = 0; m < multiplicity; ++m) {
            spv[m] = fv[m];
          }
        }
      }
    });
    if (is_both_dual_mem_type(sp.get_mem_type())) {
      sync_after_write(sp.points, MemType::Acc);
    }
  } else {
    // Host-only gather: preserve payload types and stage Cpu.
    psel.sync_to_cpu();
    fsel.sync_to_cpu();
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    HostReadView<Long> fli_view(fsel.f_local_idx.field);
    HostFieldRead<SelectedFieldT<M>> sf_view(sf);
    if (points_dist_type == PointsDistType::Global) {
      SelectedPointsT<M> sp_tmp;
      sp_tmp.set_mem_type(MemType::Cpu);
      sp_tmp.init(psel, multiplicity);
      set_zero(sp_tmp);
      SelectedPointsT<int8_t> sp_count;
      sp_count.set_mem_type(MemType::Cpu);
      sp_count.init(psel, 1);
      set_zero(sp_count);
      qthread_for(idx, n_points, {
        const Coordinate& xg = psel_xgs[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const Long sf_idx = fli_view[fli_geo.offset_from_coordinate(xl, 1)];
          if (sf_idx >= 0) {
            qassert(sf_idx < sf_view.get().n_elems);
            sp_count.get_elem(idx) += 1;
            Vector<M> spv = sp_tmp.get_elems(idx);
            const ConstVector<M> fv = sf_view.get().get_elems_const(sf_idx);
            for (Int m = 0; m < multiplicity; ++m) {
              spv[m] = fv[m];
            }
          }
        }
      });
      glb_sum_in_place(sp_tmp.points);
      glb_sum_in_place(sp_count.points);
      with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
        qthread_for(idx, n_points, {
          if (sp_count.get_elem(idx) > 0) {
            Vector<M> spv = sp_host.get_elems(idx);
            const ConstVector<M> spv_tmp = sp_tmp.get_elems_const(idx);
            for (Int m = 0; m < multiplicity; ++m) {
              spv[m] = spv_tmp[m];
            }
          }
        });
      });
    } else {
      with_host_field(sp, [&](SelectedPointsT<M>& sp_host) {
        qthread_for(idx, n_points, {
          const Coordinate& xg = psel_xgs[idx];
          const Coordinate xl = geo.coordinate_l_from_g(xg);
          if (geo.is_local(xl)) {
            const Long sf_idx = fli_view[fli_geo.offset_from_coordinate(xl, 1)];
            if (sf_idx >= 0) {
              qassert(sf_idx < sf_view.get().n_elems);
              Vector<M> spv = sp_host.get_elems(idx);
              const ConstVector<M> fv = sf_view.get().get_elems_const(sf_idx);
              for (Int m = 0; m < multiplicity; ++m) {
                spv[m] = fv[m];
              }
            }
          }
        });
      });
    }
  }
}

template <typename M>
void set_field_selected(FieldT<M>& f, const SelectedFieldT<M>& sf,
                        const FieldSelection& fsel,
                        const bool is_keeping_data = true)
{
  TIMER("set_field_selected(f,sf,fsel)");
  qassert(sf.geo().is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(sf.geo() == fsel.f_local_idx.geo());
  const Geometry& geo = sf.geo();
  const Int multiplicity = sf.multiplicity;
  const bool was_initialized = f.initialized;
  if (not was_initialized) {
    f.set_mem_type(sf.get_mem_type());
  }
  f.init(geo, multiplicity);
  if (not is_keeping_data or not was_initialized) {
    set_zero(f);
  }
  const bool use_device = selected_field_detail::device_both(
                              f.get_mem_type(), sf.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel);
  if (use_device) {
    fsel.sync_to_acc();
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sf.sync_to_acc();
    }
    qacc_for(idx, fsel.n_elems, {
      const Long index = fsel.indices[idx];
      Vector<M> fv = f.get_elems(index);
      const ConstVector<M> sfv = sf.get_elems_const(idx);
      for (Int m = 0; m < multiplicity; ++m) {
        fv[m] = sfv[m];
      }
    });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    fsel.sync_to_cpu();
    HostReadView<Long> indices_view(fsel.indices);
    HostFieldRead<SelectedFieldT<M>> sf_view(sf);
    with_host_field(f, [&](FieldT<M>& f_host) {
      qthread_for(idx, fsel.n_elems, {
        const Long index = indices_view[idx];
        Vector<M> fv = f_host.get_elems(index);
        const ConstVector<M> sfv = sf_view.get().get_elems_const(idx);
        for (Int m = 0; m < multiplicity; ++m) {
          fv[m] = sfv[m];
        }
      });
    });
  }
}

// -------------------------------------------

template <typename M>
bool is_consistent(const SelectedPointsT<M>& sp, const SelectedFieldT<M>& sf,
                   const PointsSelection& psel, const FieldSelection& fsel)
{
  TIMER("is_consistent(sp,sf)");
  qassert(is_consistent(sp, psel));
  qassert(is_consistent(sf, fsel));
  const Geometry& geo = sf.geo();
  const Long n_points = psel.size();
  // Host-only consistency check: stage read-only operands.
  psel.sync_to_cpu();
  fsel.sync_to_cpu();
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  HostReadView<Long> fli_view(fsel.f_local_idx.field);
  const Geometry fli_geo = fsel.f_local_idx.geo();
  HostFieldRead<SelectedFieldT<M>> sf_view(sf);
  HostFieldRead<SelectedPointsT<M>> sp_view(sp);
  double qnorm_diff = 0.0;
  qfor(idx, n_points, {
    const Coordinate& xg = psel_xgs[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      const Long sf_idx = fli_view[fli_geo.offset_from_coordinate(xl, 1)];
      if (sf_idx >= 0) {
        const ConstVector<M> fv = sf_view.get().get_elems_const(sf_idx);
        const ConstVector<M> spv = sp_view.get().get_elems_const(idx);
        for (Int m = 0; m < sf_view.get().multiplicity; ++m) {
          qnorm_diff += qnorm(spv[m] - fv[m]);
        }
      }
    }
  });
  glb_sum_in_place(qnorm_diff);
  return qnorm_diff == 0.0;
}

template <typename M>
void acc_field(FieldT<M>& f, const SelectedFieldT<M>& sf,
               const FieldSelection& fsel)
// f can be empty
{
  TIMER("acc_field(f,sf,fsel)");
  const Geometry& geo = fsel.f_rank.geo();
  const Int multiplicity = sf.multiplicity;
  if (not is_initialized(f)) {
    f.set_mem_type(sf.get_mem_type());
    f.init(geo, multiplicity);
    set_zero(f);
  }
  qassert(multiplicity == f.multiplicity);
  qassert(sf.n_elems == fsel.n_elems);
  const bool use_device = selected_field_detail::device_both(
                              f.get_mem_type(), sf.get_mem_type()) and
                          selected_field_detail::device_fsel(fsel);
  if (use_device) {
    fsel.sync_to_acc();
    if (is_both_dual_mem_type(sf.get_mem_type())) {
      sf.sync_to_acc();
    }
    qacc_for(idx, fsel.n_elems, {
      const Long index = fsel.indices[idx];
      const Coordinate xl = geo.coordinate_from_index(index);
      Vector<M> fv = f.get_elems(xl);
      const ConstVector<M> sfv = sf.get_elems_const(idx);
      for (Int m = 0; m < multiplicity; ++m) {
        fv[m] += sfv[m];
      }
    });
    if (is_both_dual_mem_type(f.get_mem_type())) {
      sync_after_write(f.field, MemType::Acc);
    }
  } else {
    fsel.sync_to_cpu();
    HostReadView<Long> indices_view(fsel.indices);
    HostFieldRead<SelectedFieldT<M>> sf_view(sf);
    with_host_field(f, [&](FieldT<M>& f_host) {
      qthread_for(idx, fsel.n_elems, {
        const Long index = indices_view[idx];
        const Coordinate xl = geo.coordinate_from_index(index);
        Vector<M> fv = f_host.get_elems(xl);
        const ConstVector<M> sfv = sf_view.get().get_elems_const(idx);
        for (Int m = 0; m < multiplicity; ++m) {
          fv[m] += sfv[m];
        }
      });
    });
  }
}

template <typename M>
std::vector<M> field_sum_tslice(const SelectedFieldT<M>& sf,
                                const FieldSelection& fsel, const Int t_dir = 3)
// length = t_size * multiplicity
{
  TIMER("field_sum_tslice");
  qassert(sf.geo().is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(sf.geo() == fsel.f_local_idx.geo());
  const Geometry& geo = sf.geo();
  const Int t_size = geo.total_site()[t_dir];
  const Int multiplicity = sf.multiplicity;
  std::vector<M> vec(t_size * multiplicity);
  set_zero(vec);
  // Host-only reduction: stage read-only metadata and payload.
  fsel.sync_to_cpu();
  HostReadView<Long> indices_view(fsel.indices);
  HostFieldRead<SelectedFieldT<M>> sf_view(sf);
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    const Long index = indices_view[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const ConstVector<M> sfv = sf_view.get().get_elems_const(idx);
    for (Int m = 0; m < multiplicity; ++m) {
      vec[xg[t_dir] * multiplicity + m] += sfv[m];
    }
  }
  return vec;
}

template <typename M>
void field_glb_sum_tslice(SelectedPointsT<M>& sp, const SelectedFieldT<M>& sf,
                          const FieldSelection& fsel, const Int t_dir = 3)
{
  TIMER("field_glb_sum_tslice(sp,sf,fsel)");
  sp.init();
  const Geometry& geo = sf.geo();
  const Int t_size = geo.total_site()[t_dir];
  const Int multiplicity = sf.multiplicity;
  std::vector<M> vec = field_sum_tslice(sf, fsel, t_dir);
  glb_sum_in_place(vec);
  sp.init(t_size, multiplicity, PointsDistType::Global);
  sp.points = vec;
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>())>
void set_u_rand(SelectedFieldT<M>& sf, const FieldSelection& fsel,
                const RngState& rs, const RealD lower = -1.0,
                const RealD upper = 1.0)
{
  TIMER("set_u_rand(sf,fsel,rs,lower,upper)");
  if (not is_composed_of_real<M>()) {
    qassert(is_composed_of_real<M>());
    return;
  }
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Geometry& geo = sf.geo();
  qassert(geo.is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(geo == fsel.f_local_idx.geo());
  // Host-only RNG fill: preserve sf's memory type, stage Cpu.
  fsel.sync_to_cpu();
  HostReadView<Long> indices_view(fsel.indices);
  with_host_field(sf, [&](SelectedFieldT<M>& sf_host) {
    qthread_for(idx, fsel.n_elems, {
      const Long index = indices_view[idx];
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Long gindex = geo.g_index_from_g_coordinate(xg);
      RngState rsi = rs.newtype(gindex);
      Vector<M> v = sf_host.get_elems(idx);
      Vector<Elem> dv((Elem*)v.data(), v.data_size() / sizeof(Elem));
      for (Int m = 0; m < dv.size(); ++m) {
        dv[m] = u_rand_gen(rsi, lower, upper);
      }
    });
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>())>
void set_g_rand(SelectedFieldT<M>& sf, const FieldSelection& fsel,
                const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(sf,fsel,rs,center,sigma)");
  if (not is_composed_of_real<M>()) {
    qassert(is_composed_of_real<M>());
    return;
  }
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Geometry& geo = sf.geo();
  qassert(geo.is_only_local);
  qassert(fsel.f_local_idx.geo().is_only_local);
  qassert(geo == fsel.f_local_idx.geo());
  // Host-only RNG fill: preserve sf's memory type, stage Cpu.
  fsel.sync_to_cpu();
  HostReadView<Long> indices_view(fsel.indices);
  with_host_field(sf, [&](SelectedFieldT<M>& sf_host) {
    qthread_for(idx, fsel.n_elems, {
      const Long index = indices_view[idx];
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Long gindex = geo.g_index_from_g_coordinate(xg);
      RngState rsi = rs.newtype(gindex);
      Vector<M> v = sf_host.get_elems(idx);
      Vector<Elem> dv((Elem*)v.data(), v.data_size() / sizeof(Elem));
      for (Int m = 0; m < dv.size(); ++m) {
        dv[m] = g_rand_gen(rsi, center, sigma);
      }
    });
  });
}

template <typename M, typename N>
void convert_field_float_from_double(SelectedFieldT<N>& ff,
                                     const SelectedFieldT<M>& f)
// interface_function
{
  TIMER("convert_field_float_from_double(sf)");
  qassert(f.geo().is_only_local);
  qassert(sizeof(M) % sizeof(RealD) == 0);
  qassert(sizeof(N) % sizeof(RealF) == 0);
  qassert(f.multiplicity * sizeof(M) / 2 % sizeof(N) == 0);
  const Int multiplicity = f.multiplicity * sizeof(M) / 2 / sizeof(N);
  const Geometry& geo = f.geo();
  const Long n_elems = f.n_elems;
  // Cheap conversion: a fresh output adopts the source payload memory type;
  // an existing target keeps its own type.  Both payloads are staged to the
  // host side for the conversion loop; no input is converted to Acc.
  const bool was_initialized = ff.initialized;
  if (not was_initialized) {
    ff.set_mem_type(f.get_mem_type());
  }
  ff.init(geo, n_elems, multiplicity);
  HostFieldRead<SelectedFieldT<M>> f_view(f);
  with_host_field(ff, [&](SelectedFieldT<N>& ff_host) {
    const ConstVector<M> fdata = get_data_const(f_view.get());
    const ConstVector<double> fd((const double*)fdata.data(),
                                 fdata.data_size() / sizeof(RealD));
    Vector<N> ffdata = get_data(ff_host);
    Vector<RealF> ffd((RealF*)ffdata.data(),
                      ffdata.data_size() / sizeof(RealF));
    qassert(ffd.size() == fd.size());
    const double* src = fd.data();
    RealF* dst = ffd.data();
    const Long n = ffd.size();
    qthread_for(i, n, { dst[i] = src[i]; });
  });
}

template <typename M, typename N>
void convert_field_double_from_float(SelectedFieldT<N>& ff,
                                     const SelectedFieldT<M>& f)
// interface_function
{
  TIMER("convert_field_double_from_float(sf)");
  qassert(f.geo().is_only_local);
  qassert(sizeof(M) % sizeof(RealF) == 0);
  qassert(sizeof(N) % sizeof(RealD) == 0);
  qassert(f.multiplicity * sizeof(M) * 2 % sizeof(N) == 0);
  const Int multiplicity = f.multiplicity * sizeof(M) * 2 / sizeof(N);
  const Geometry& geo = f.geo();
  const Long n_elems = f.n_elems;
  const bool was_initialized = ff.initialized;
  if (not was_initialized) {
    ff.set_mem_type(f.get_mem_type());
  }
  ff.init(geo, n_elems, multiplicity);
  HostFieldRead<SelectedFieldT<M>> f_view(f);
  with_host_field(ff, [&](SelectedFieldT<N>& ff_host) {
    const ConstVector<M> fdata = get_data_const(f_view.get());
    const ConstVector<RealF> fd((const RealF*)fdata.data(),
                                fdata.data_size() / sizeof(RealF));
    Vector<N> ffdata = get_data(ff_host);
    Vector<double> ffd((double*)ffdata.data(),
                       ffdata.data_size() / sizeof(RealD));
    qassert(ffd.size() == fd.size());
    const RealF* src = fd.data();
    double* dst = ffd.data();
    const Long n = ffd.size();
    qthread_for(i, n, { dst[i] = src[i]; });
  });
}

}  // namespace qlat
