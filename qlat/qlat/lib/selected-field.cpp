#include <qlat/field-io-ops.h>
#include <qlat/selected-field-io.h>

namespace qlat
{  //

namespace
{

void mk_grid_field_selection_cpu(FieldRank& f_rank,
                                 const Coordinate& total_site,
                                 const Long n_per_tslice_, const RngState& rs);

}  // namespace

void mk_field_selection(FieldRank& f_rank, const Geometry& geo_,
                        const int64_t val)
// interface function
// select everything with val
// default val = 0 ; means selection everything
// val = -1 deselection everything
{
  TIMER_VERBOSE("mk_field_selection(f_rank,geo,val)");
  const Geometry geo = geo_resize(geo_);
  f_rank.init();
  // Selection metadata is Both on CUDA/HIP (Cpu label on CPU-only builds).
  f_rank.set_mem_type(selection_metadata_mem_type());
  f_rank.init(geo, 1);
  qassert(f_rank.geo().is_only_local);
  const MemType exec_mem_type = f_rank.field.get_mem_type();
  qmem_for(index, geo.local_volume(), exec_mem_type, {
    int64_t& rank = f_rank.get_elem(index);
    rank = val;
  });
  sync_after_write(f_rank.field, exec_mem_type);
}

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const int64_t val)
// interface function
// select everything with val
// default val = 0 ; means selection everything
// val = -1 deselection everything
{
  TIMER_VERBOSE("mk_field_selection(f_rank,total_site,val)");
  Geometry geo;
  geo.init(total_site);
  mk_field_selection(f_rank, geo, val);
}

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const PointsSelection& psel, const Long rank_xgs)
{
  TIMER_VERBOSE("mk_field_selection(psel)");
  mk_field_selection(f_rank, total_site, -1);
  add_field_selection(f_rank, psel, rank_xgs);
}

void set_selected_gindex(SelectedFieldT<Long>& sfgi, const FieldSelection& fsel)
{
  TIMER_VERBOSE("set_selected_gindex");
  HostReadView<Long> indices_view(fsel.indices);
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  sfgi.init(fsel, 1);
  // Host-only payload write: preserve sfgi's memory type (Cpu default, Acc
  // staged through an owned Cpu copy and copied back).
  with_host_field(sfgi, [&](SelectedFieldT<Long>& sfgi_host) {
    qthread_for(idx, fsel.n_elems, {
      const Long index = indices_view[idx];
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Long gindex = index_from_coordinate(xg, total_site);
      sfgi_host.get_elem(idx) = gindex;
    });
  });
  sfgi.sync_to_acc();
}

void mk_grid_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                             const Long n_per_tslice_, const RngState& rs)
// each time slice has "n_per_tslice = spatial_vol / ratio" points been
// selected. not selected points has value = -1; selected points has value from
// 0 to "n_per_tslice - 1" in random order (different per time slice)
{
  TIMER_VERBOSE("mk_grid_field_selection");
  // The grid selection builder is a host-side mixed-phase path (shuffle/FFT
  // helpers read host pointers). Always build in a host-only temporary, then
  // copy into the target through the Memory-aware FieldT assignment and sync.
  FieldRank tmp;
  tmp.set_mem_type(MemType::Cpu);
  mk_grid_field_selection_cpu(tmp, total_site, n_per_tslice_, rs);
  f_rank.init();
  f_rank.set_mem_type(selection_metadata_mem_type());
  f_rank = tmp;
  f_rank.sync_to_cpu();
  return;
}

namespace
{

void mk_grid_field_selection_cpu(FieldRank& f_rank,
                                 const Coordinate& total_site,
                                 const Long n_per_tslice_, const RngState& rs)
{
  TIMER_VERBOSE("mk_grid_field_selection_cpu");
  const Long spatial_vol = total_site[0] * total_site[1] * total_site[2];
  const Long n_per_tslice = n_per_tslice_ == -1 ? spatial_vol : n_per_tslice_;
  qassert(n_per_tslice > 0);
  qassert(spatial_vol % n_per_tslice == 0);
  const Long ratio = spatial_vol / n_per_tslice;
  qassert(ratio >= 0);
  RngState rs_shift(rs, "random_shift");
  const Coordinate random_shift = mod(
      Coordinate(rand_gen(rs_shift), rand_gen(rs_shift), rand_gen(rs_shift), 0),
      total_site);
  Geometry geo;
  geo.init(total_site);
  f_rank.init();
  f_rank.init(geo, 1);
  qassert(f_rank.geo().is_only_local);
  qthread_for(index, geo.local_volume(), { f_rank.get_elem(index) = -1; });
  std::vector<FieldT<int64_t>> fs;
  const Coordinate new_size_node = get_default_serial_new_size_node(geo);
  shuffle_field(fs, f_rank, new_size_node);
  qassert(fs.size() <= 1);
  if (fs.size() == 1) {
    // require each tslice is on one node.
    FieldT<int64_t>& nf = fs[0];
    const Geometry& ngeo = nf.geo();
    qassert(new_size_node == ngeo.geon.size_node);
    const Int t_start = ngeo.node_site[3] * ngeo.geon.coor_node[3];
    const Int t_end = t_start + ngeo.node_site[3];
#pragma omp parallel for
    for (Int t = t_start; t < t_end; ++t) {
      RngState rst = rs.split(t);
      std::vector<Long> ranks(n_per_tslice);
      for (Long i = 0; i < n_per_tslice; ++i) {
        ranks[i] = i;
      }
      random_permute(ranks, rst);
      Long idx = 0;
      for (Long index = 0; index < ngeo.local_volume(); ++index) {
        const Coordinate xl = ngeo.coordinate_from_index(index);
        const Coordinate xg = ngeo.coordinate_g_from_l(xl);
        if (xg[3] != t) {
          continue;
        }
        const Coordinate x = mod(xg + random_shift, total_site);
        bool check = true;
        switch (ratio) {
          case 1:
            check = true;
            break;
          case 2:
            check = check and (x[0] + x[1] + x[2]) % 2 == 0;
            break;
          case 4:
            check = check and (x[0] + x[1]) % 2 == 0;
            check = check and (x[1] + x[2]) % 2 == 0;
            check = check and (x[0] + x[2]) % 2 == 0;
            break;
          case 8:
            check = check and x[0] % 2 == 0;
            check = check and x[1] % 2 == 0;
            check = check and x[2] % 2 == 0;
            break;
          case 16:
            check = check and x[0] % 2 == 0;
            check = check and x[1] % 2 == 0;
            check = check and x[2] % 2 == 0;
            check = check and (x[0] + x[1] + x[2]) % 4 == 0;
            break;
          case 32:
            check = check and x[0] % 2 == 0;
            check = check and x[1] % 2 == 0;
            check = check and x[2] % 2 == 0;
            check = check and (x[0] + x[1]) % 4 == 0;
            check = check and (x[1] + x[2]) % 4 == 0;
            check = check and (x[0] + x[2]) % 4 == 0;
            break;
          case 64:
            check = check and x[0] % 4 == 0;
            check = check and x[1] % 4 == 0;
            check = check and x[2] % 4 == 0;
            break;
          default:
            displayln_info(fname + ssprintf(": ERROR: ratio=%d.", ratio));
            qassert(false);
            break;
        }
        if (check) {
          qassert(idx < n_per_tslice);
          nf.get_elem(index) = ranks[idx];
          idx += 1;
        } else {
          nf.get_elem(index) = -1;
        }
      }
      qassert(idx == n_per_tslice);
    }
  }
  shuffle_field_back(f_rank, fs, new_size_node);
}

}  // namespace

void mk_field_selection(FieldRank& f_rank, const Coordinate& total_site,
                        const Long n_per_tslice, const RngState& rs)
// interface function
// not selected points has value = -1;
// random select n_per_tslice points based on ranks from mk_grid_field_selection
{
  TIMER_VERBOSE("mk_field_selection(n_per_tslice,rs)");
  const Long spatial_vol = total_site[0] * total_site[1] * total_site[2];
  mk_grid_field_selection(f_rank, total_site, spatial_vol, rs);
  if ((n_per_tslice == -1) or (n_per_tslice == spatial_vol)) {
    return;
  }
  set_n_per_tslice(f_rank, n_per_tslice);
}

void add_field_selection(FieldRank& f_rank, const PointsSelection& psel,
                         const Long rank_psel)
// interface function
// f_rank needs to be already initialized
// add psel points to f_rank. (only lower rank if already selected)
{
  TIMER_VERBOSE("add_field_selection(f_rank,psel,rank_psel)");
  const Geometry& geo = f_rank.geo();
  // Metadata update: preserve the target f_rank memory type.  Run a device
  // pass only when both the payload and the selection metadata are
  // device-accessible; otherwise stage host views/with_host_field.
  const bool use_device = is_device_accessible(f_rank.get_mem_type()) and
                          is_device_accessible(psel.xgs.get_mem_type());
  if (use_device) {
    psel.sync_to_acc();
    if (is_both_dual_mem_type(f_rank.get_mem_type())) {
      f_rank.sync_to_acc();
    }
    qacc_for(i, (Long)psel.size(), {
      const Coordinate xl = geo.coordinate_l_from_g(psel[i]);
      if (geo.is_local(xl)) {
        int64_t& rank = f_rank.get_elem(xl);
        if ((rank < 0) or (rank > rank_psel)) {
          rank = rank_psel;
        }
      }
    });
    if (is_both_dual_mem_type(f_rank.get_mem_type())) {
      sync_after_write(f_rank.field, MemType::Acc);
    }
  } else {
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    with_host_field(static_cast<FieldT<int64_t>&>(f_rank),
                    [&](FieldT<int64_t>& f_rank_host) {
                      qthread_for(i, (Long)psel.size(), {
                        const Coordinate xl =
                            geo.coordinate_l_from_g(psel_xgs[i]);
                        if (geo.is_local(xl)) {
                          int64_t& rank = f_rank_host.get_elem(xl);
                          if ((rank < 0) or (rank > rank_psel)) {
                            rank = rank_psel;
                          }
                        }
                      });
                    });
  }
}

void add_field_selection(FieldRank& f_rank, const FieldSelection& fsel)
// interface function
// f_rank needs to be already initialized
// add fsel points to f_rank. (only lower rank if already selected)
{
  TIMER_VERBOSE("add_field_selection(f_rank,fsel)");
  const bool use_device = is_device_accessible(f_rank.get_mem_type()) and
                          is_device_accessible(fsel.indices.get_mem_type()) and
                          is_device_accessible(fsel.ranks.get_mem_type());
  if (use_device) {
    fsel.sync_to_acc();
    if (is_both_dual_mem_type(f_rank.get_mem_type())) {
      f_rank.sync_to_acc();
    }
    qacc_for(idx, fsel.n_elems, {
      const Long index = fsel.indices[idx];
      const int64_t rank_fsel = fsel.ranks[idx];
      int64_t& rank = f_rank.get_elem(index);
      if ((rank < 0) or (rank > rank_fsel)) {
        rank = rank_fsel;
      }
    });
    if (is_both_dual_mem_type(f_rank.get_mem_type())) {
      sync_after_write(f_rank.field, MemType::Acc);
    }
  } else {
    HostReadView<Long> indices_view(fsel.indices);
    HostReadView<int64_t> ranks_view(fsel.ranks);
    with_host_field(static_cast<FieldT<int64_t>&>(f_rank),
                    [&](FieldT<int64_t>& f_rank_host) {
                      qthread_for(idx, fsel.n_elems, {
                        const Long index = indices_view[idx];
                        const int64_t rank_fsel = ranks_view[idx];
                        int64_t& rank = f_rank_host.get_elem(index);
                        if ((rank < 0) or (rank > rank_fsel)) {
                          rank = rank_fsel;
                        }
                      });
                    });
  }
}

void select_rank_range(FieldRank& f_rank, const Long rank_start,
                       const Long rank_stop)
// keep rank info if rank_start <= rank and (rank < rank_stop or rank_stop ==
// -1) otherwise rank = -1 default parameter does not change selection but will
// erase the rank information for points not selected (rank = -1)
{
  TIMER_VERBOSE("select_rank_range");
  const Geometry& geo = f_rank.geo();
  qassert(geo.is_only_local);
  // const Coordinate total_site = geo.total_site();
  f_rank.sync_to_acc();
  const MemType exec_mem_type = f_rank.field.get_mem_type();
  qmem_for(index, geo.local_volume(), exec_mem_type, {
    int64_t& rank = f_rank.get_elem(index);
    if (not((rank_start <= rank) and
            ((rank < rank_stop) or (rank_stop == -1)))) {
      rank = -1;
    }
  });
  sync_after_write(f_rank.field, exec_mem_type);
}

void select_t_range(FieldRank& f_rank, const Long t_start, const Long t_stop)
// keep rank info if t_start <= t and (t < t_stop or t_stop == -1)
// otherwise rank = -1
// default parameter does not change selection
// but will erase the rank information for points not selected (rank = -1)
{
  TIMER_VERBOSE("select_t_range");
  const Geometry& geo = f_rank.geo();
  qassert(geo.is_only_local);
  // const Coordinate total_site = geo.total_site();
  f_rank.sync_to_acc();
  const MemType exec_mem_type = f_rank.field.get_mem_type();
  qmem_for(index, geo.local_volume(), exec_mem_type, {
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Int t = xg[3];
    if (not((t_start <= t) and ((t < t_stop) or (t_stop == -1)))) {
      int64_t& rank = f_rank.get_elem(index);
      rank = -1;
    }
  });
  sync_after_write(f_rank.field, exec_mem_type);
}

void set_n_per_tslice(FieldRank& f_rank, const Long n_per_tslice)
// will erase the rank information for points not selected (rank = -1)
//
// if n_per_tslice == -1 then all points are selected regardless of rank
// (if a point was not selected before (rank < 0), then rank will be set to be
// rank = spatial_vol).
//
// otherwise: n_per_tslice is not enforced but only serve as an limit for f_rank
//
// 0 <= rank < n_per_tslice
//
// if point is not selected, rank = -1
{
  TIMER_VERBOSE("set_n_per_tslice");
  const Geometry& geo = f_rank.geo();
  qassert(geo.is_only_local);
  const Coordinate total_site = geo.total_site();
  const Long spatial_vol = total_site[0] * total_site[1] * total_site[2];
  qassert(n_per_tslice == -1 or
          (0 <= n_per_tslice and n_per_tslice <= spatial_vol));
  f_rank.sync_to_acc();
  const MemType exec_mem_type = f_rank.field.get_mem_type();
  qmem_for(index, geo.local_volume(), exec_mem_type, {
    int64_t& rank = f_rank.get_elem(index);
    if (n_per_tslice == -1 and rank < 0) {
      rank = spatial_vol;
    } else if (not(0 <= rank and rank < n_per_tslice)) {
      rank = -1;
    }
  });
  sync_after_write(f_rank.field, exec_mem_type);
}

void update_field_selection(FieldSelection& fsel)
// interface function
// update fsel based only on f_rank
{
  TIMER("update_field_selection");
  const Geometry& geo = fsel.f_rank.geo();
  qassert(geo.is_only_local);
  // Host-only metadata maintenance: stage the read-only f_rank payload and
  // preserve each metadata container's memory type while writing.
  HostFieldRead<FieldT<int64_t>> f_rank_view(
      static_cast<const FieldT<int64_t>&>(fsel.f_rank));
  const FieldT<int64_t>& f_rank0 = f_rank_view.get();
  const Long local_volume = geo.local_volume();
  std::vector<Long> fli_vec(local_volume);
  Long n_elems = 0;
  for (Long index = 0; index < local_volume; ++index) {
    const int64_t rank = f_rank0.get_elem(index);
    if (0 <= rank) {
      fli_vec[index] = n_elems;
      n_elems += 1;
    } else {
      fli_vec[index] = -1;
    }
  }
  fsel.f_local_idx.init();
  fsel.f_local_idx.init(geo);
  with_host_field(static_cast<FieldT<Long>&>(fsel.f_local_idx),
                  [&](FieldT<Long>& f_local_idx_host) {
                    for (Long index = 0; index < local_volume; ++index) {
                      f_local_idx_host.get_elem(index) = fli_vec[index];
                    }
                  });
  fsel.n_elems = n_elems;
  fsel.ranks.resize(fsel.n_elems);
  fsel.indices.resize(fsel.n_elems);
  with_host_write(fsel.ranks, [&](vectorGeneric<int64_t>& ranks_host) {
    with_host_write(fsel.indices, [&](vectorGeneric<Long>& indices_host) {
      qthread_for(index, local_volume, {
        const Long idx = fli_vec[index];
        if (idx >= 0) {
          ranks_host[idx] = f_rank0.get_elem(index);
          indices_host[idx] = index;
        }
      });
    });
  });
  fsel.sync_to_acc();
}

void set_grid_field_selection(FieldSelection& fsel,
                              const Coordinate& total_site,
                              const Long n_per_tslice, const RngState& rs)
{
  TIMER_VERBOSE("set_grid_field_selection(fsel,total_site,n_per_tslice,rs)");
  fsel.init();
  mk_grid_field_selection(fsel.f_rank, total_site, n_per_tslice, rs);
  update_field_selection(fsel);
}

void set_field_selection(FieldSelection& fsel, const FieldRank& f_rank)
// strictly follow f_rank on selection
{
  TIMER("set_field_selection(fsel,f_rank)");
  Qassert(f_rank.initialized);
  fsel.init();
  FieldRank& dst = fsel.f_rank;
  dst = f_rank;
  dst.set_mem_type(selection_metadata_mem_type());
  dst.sync_to_cpu();
  update_field_selection(fsel);
}

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site)
// select everything with rank = 0
{
  TIMER_VERBOSE("set_field_selection(fsel,total_site)");
  fsel.init();
  mk_field_selection(fsel.f_rank, total_site);
  update_field_selection(fsel);  // select all points
}

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site,
                         const Long n_per_tslice, const RngState& rs)
{
  TIMER_VERBOSE("set_field_selection(fsel,total_site,n_per_tslice,rs)");
  fsel.init();
  mk_field_selection(fsel.f_rank, total_site, n_per_tslice, rs);
  update_field_selection(fsel);
}

void set_field_selection(FieldSelection& fsel, const Coordinate& total_site,
                         const Long n_per_tslice, const RngState& rs,
                         const PointsSelection& psel)
{
  TIMER_VERBOSE("set_field_selection(fsel,total_site,n_per_tslice,rs,psel)");
  fsel.init();
  mk_field_selection(fsel.f_rank, total_site, n_per_tslice, rs);
  add_field_selection(fsel.f_rank, psel);
  update_field_selection(fsel);
}

bool is_matching_fsel(const FieldSelection& fsel1, const FieldSelection& fsel2)
// only check selection, does not check rank or parameter
{
  fsel1.sync_to_cpu();
  fsel2.sync_to_cpu();
  const Long n_elems = fsel1.n_elems;
  if (n_elems != fsel2.n_elems) {
    return false;
  }
  bool is_same = true;
  const vector<Long>& indices1 = fsel1.indices;
  const vector<Long>& indices2 = fsel2.indices;
  qassert(indices1.size() == n_elems);
  qassert(indices2.size() == n_elems);
  HostReadView<Long> indices1_view(indices1);
  HostReadView<Long> indices2_view(indices2);
  qthread_for(idx, n_elems, {
    if (indices1_view[idx] != indices2_view[idx]) {
      is_same = false;
    }
  });
  return is_same;
}

bool is_containing(const PointsSelection& psel,
                   const FieldSelection& fsel_small)
// local checking
{
  TIMER("is_containing(psel,fsel_small)");
  psel.sync_to_cpu();
  fsel_small.sync_to_cpu();
  const Geometry& geo = fsel_small.f_rank.geo();
  const Long n_points0 = psel.size();
  Long n_missing_points = 0;
  Long idx_last = -1;
  HostReadView<Long> indices_view(fsel_small.indices);
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  qfor(idx, fsel_small.indices.size(), {
    const Long index = indices_view[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    bool is_found = false;
    for (Long i = 0; i < n_points0; ++i) {
      idx_last += 1;
      if (idx_last >= n_points0) {
        idx_last = idx_last % n_points0;
      }
      const Coordinate& xg0 = psel_xgs[idx_last];
      if (xg0 == xg) {
        is_found = true;
        break;
      }
    }
    if (not is_found) {
      n_missing_points += 1;
      break;
    }
  });
  glb_sum_in_place(n_missing_points);
  if (n_missing_points == 0) {
    return true;
  } else {
    qassert(n_missing_points > 0);
    return false;
  }
}

bool is_containing(const PointsSelection& psel,
                   const PointsSelection& psel_small)
// local checking
{
  TIMER("is_containing(psel,psel_small)");
  psel.sync_to_cpu();
  psel_small.sync_to_cpu();
  if (psel.points_dist_type != psel_small.points_dist_type) {
    return false;
  }
  const Long n_points = psel_small.size();
  const Long n_points0 = psel.size();
  Long n_missing_points = 0;
  Long idx_last = -1;
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  HostReadView<Coordinate> psel_small_xgs(psel_small.xgs);
  qfor(idx, n_points, {
    const Coordinate& xg = psel_small_xgs[idx];
    bool is_found = false;
    for (Long i = 0; i < n_points0; ++i) {
      idx_last += 1;
      if (idx_last >= n_points0) {
        idx_last = idx_last % n_points0;
      }
      const Coordinate& xg0 = psel_xgs[idx_last];
      if (xg0 == xg) {
        is_found = true;
        break;
      }
    }
    if (not is_found) {
      n_missing_points += 1;
      break;
    }
  });
  glb_sum_in_place(n_missing_points);
  if (n_missing_points == 0) {
    return true;
  } else {
    qassert(n_missing_points > 0);
    return false;
  }
}

bool is_containing(const FieldSelection& fsel, const FieldSelection& fsel_small)
// local checking
{
  TIMER("is_containing(fsel,fsel_small)");
  fsel.sync_to_cpu();
  fsel_small.sync_to_cpu();
  Long n_missing_points = 0;
  HostReadView<Long> indices_view(fsel_small.indices);
  HostFieldRead<FieldT<int64_t>> f_rank_view(
      static_cast<const FieldT<int64_t>&>(fsel.f_rank));
  qthread_for(idx, fsel_small.indices.size(), {
    const Long index = indices_view[idx];
    const int64_t rank = f_rank_view.get().get_elem(index);
    if (rank < 0) {
      // May miscount due to race condition.
      // But we only need to know if it is zero or not.
      // Should be fine.
      n_missing_points += 1;
    }
  });
  return n_missing_points == 0;
}

bool is_containing(const FieldSelection& fsel,
                   const PointsSelection& psel_small)
// local checking
{
  TIMER("is_containing(fsel,psel_small)");
  fsel.sync_to_cpu();
  psel_small.sync_to_cpu();
  const Geometry& geo = fsel.f_rank.geo();
  qassert(geo.is_only_local);
  Long n_missing_points = 0;
  HostReadView<Coordinate> psel_xgs(psel_small.xgs);
  HostFieldRead<FieldT<int64_t>> f_rank_view(
      static_cast<const FieldT<int64_t>&>(fsel.f_rank));
  qthread_for(i, (Long)psel_small.size(), {
    const Coordinate xl = geo.coordinate_l_from_g(psel_xgs[i]);
    if (geo.is_local(xl)) {
      const int64_t rank = f_rank_view.get().get_elem(xl);
      if (rank < 0) {
        // May miscount due to race condition.
        // But we only need to know if it is zero or not.
        // Should be fine.
        n_missing_points += 1;
      }
    }
  });
  return n_missing_points == 0;
}

void intersect_with(FieldSelection& fsel, const FieldSelection& fsel1)
{
  TIMER("intersect_with(fsel,fsel1)");
  fsel.sync_to_cpu();
  fsel1.sync_to_cpu();
  const Geometry& geo = fsel.f_rank.geo();
  Qassert(geo == fsel1.f_rank.geo());
  HostReadView<Long> indices_view(fsel.indices);
  HostFieldRead<FieldT<int64_t>> fsel1_rank_view(
      static_cast<const FieldT<int64_t>&>(fsel1.f_rank));
  with_host_field(static_cast<FieldT<int64_t>&>(fsel.f_rank),
                  [&](FieldT<int64_t>& f_rank_host) {
                    qthread_for(idx, fsel.indices.size(), {
                      const Long index = indices_view[idx];
                      const int64_t rank =
                          fsel1_rank_view.get().get_elem(index);
                      if (rank < 0) {
                        f_rank_host.get_elem(index) = -1;
                      }
                    });
                  });
  fsel.f_rank.sync_to_acc();
  update_field_selection(fsel);
}

PointsSelection intersect(const FieldSelection& fsel,
                          const PointsSelection& psel)
{
  TIMER("intersect(fsel,psel)");
  fsel.sync_to_cpu();
  psel.sync_to_cpu();
  const Geometry& geo = fsel.f_rank.geo();
  qassert(geo.is_only_local);
  qassert(geo.total_site() == psel.total_site);
  qassert(psel.points_dist_type == PointsDistType::Global);
  vector<Int> is_psel_in_fsel(psel.size());
  set_zero(is_psel_in_fsel);
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  HostFieldRead<FieldT<int64_t>> f_rank_view(
      static_cast<const FieldT<int64_t>&>(fsel.f_rank));
  qthread_for(i, (Long)psel.size(), {
    const Coordinate xl = geo.coordinate_l_from_g(psel_xgs[i]);
    if (geo.is_local(xl)) {
      const int64_t rank = f_rank_view.get().get_elem(xl);
      if (rank < 0) {
        is_psel_in_fsel[i] = 1;
      }
    }
  });
  glb_sum_in_place(is_psel_in_fsel);
  Long n_points = 0;
  qfor(i, is_psel_in_fsel.size(), {
    if (is_psel_in_fsel[i] == 0) {
      n_points += 1;
    }
  });
  PointsSelection psel_new(psel.total_site, n_points);
  n_points = 0;
  qfor(i, is_psel_in_fsel.size(), {
    if (is_psel_in_fsel[i] == 0) {
      qassert(n_points < (Long)psel_new.size());
      psel_new[n_points] = psel_xgs[i];
      n_points += 1;
    }
  });
  psel_new.sync_to_acc();
  return psel_new;
}

PointsSelection psel_from_fsel(const FieldSelection& fsel)
{
  TIMER("psel_from_fsel")
  fsel.sync_to_cpu();
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  const Long n_elems = fsel.n_elems;
  Long total_n_elems = n_elems;
  glb_sum_in_place(total_n_elems);
  // const Int num_node = geo.geon.num_node;
  const Int id_node = geo.geon.id_node;
  vector<Long> vec(geo.geon.num_node);
  set_zero(vec);
  all_gather(get_data(vec), get_data_one_elem(n_elems));
  Long idx_offset = 0;
  for (Int i = 0; i < id_node; ++i) {
    idx_offset += vec[i];
  }
  qassert(idx_offset <= total_n_elems);
  HostReadView<Long> indices_view(fsel.indices);
  vector<Long> vec_gindex(total_n_elems);
  set_zero(vec_gindex);
  qthread_for(idx, n_elems, {
    const Long index = indices_view[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Long gindex = index_from_coordinate(xg, total_site);
    vec_gindex[idx_offset + idx] = gindex;
  });
  glb_sum_in_place(vec_gindex);
  PointsSelection psel(total_site, total_n_elems);
  qthread_for(idx, (Long)psel.size(), {
    Long gindex = vec_gindex[idx];
    psel[idx] = coordinate_from_index(gindex, total_site);
  });
  psel.sync_to_acc();
  return psel;
}

PointsSelection psel_from_fsel_local(const FieldSelection& fsel)
{
  TIMER("psel_from_fsel_local")
  fsel.sync_to_cpu();
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  const Long n_elems = fsel.n_elems;
  PointsSelection psel(total_site, n_elems);
  psel.points_dist_type = PointsDistType::Local;
  HostReadView<Long> indices_view(fsel.indices);
  qthread_for(idx, (Long)psel.size(), {
    const Long index = indices_view[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    psel[idx] = xg;
  });
  psel.sync_to_acc();
  return psel;
}

Long write_field_selection(const FieldSelection& fsel, const std::string& path)
{
  TIMER_VERBOSE("write_field_selection");
  Field hf = Field::from_typed(fsel.f_rank);
  return field_save(hf, path, FieldPrecision::Native, FieldEndian::Big,
                    Coordinate());
}

Long read_field_selection(FieldSelection& fsel, const std::string& path)
{
  TIMER_VERBOSE("read_field_selection");
  fsel.init();
  Field hf(DataType::Long);
  const Long total_bytes = field_load(hf, path, FieldPrecision::Native,
                                      FieldEndian::Big, Coordinate());
  if (total_bytes > 0) {
    FieldRank f_rank;
    f_rank.init(hf.as_typed<Long>());
    set_field_selection(fsel, f_rank);
  }
  return total_bytes;
}

Long idx_from_xg(const Coordinate& xg, const FieldSelection& fsel)
// idx for xg for this node.
// idx >= 0 if in the local_volume and selected in fsel.
// idx=-2 if not in the local volume.
// idx=-1 if not selected in fsel.
{
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate xl = geo.coordinate_l_from_g(xg);
  if (not geo.is_local(xl)) {
    return -2;
  }
  const Long index = geo.index_from_coordinate(xl);
  HostFieldRead<FieldT<Long>> f_local_idx_view(
      static_cast<const FieldT<Long>&>(fsel.f_local_idx));
  const Long idx = f_local_idx_view.get().get_elem(index);
  return idx;
}

std::string make_selected_field_header(const Geometry& geo,
                                       const Int multiplicity,
                                       const Int sizeof_M, const crc32_t crc32)
{
  const Coordinate total_site = geo.total_site();
  std::ostringstream out;
  // const std::string todo = "NOT yet implemented";
  out << "BEGIN_SELECTED_FIELD_HEADER" << std::endl;
  out << "selected_field_version = 1.0" << std::endl;
  out << "total_site[0] = " << total_site[0] << std::endl;
  out << "total_site[1] = " << total_site[1] << std::endl;
  out << "total_site[2] = " << total_site[2] << std::endl;
  out << "total_site[3] = " << total_site[3] << std::endl;
  out << "multiplicity = " << multiplicity << std::endl;
  out << "sizeof(M) = " << sizeof_M << std::endl;
  out << ssprintf("selected_field_crc32 = %08X", crc32) << std::endl;
  out << "END_HEADER" << std::endl;
  return out.str();
}

Long read_selected_geo_info(Coordinate& total_site, int& multiplicity,
                            int& sizeof_M, crc32_t& crc,
                            const std::string& path)
{
  TIMER("read_selected_geo_info");
  Long pos = 0;
  if (get_id_node() == 0) {
    QFile fp = qfopen(path, "r");
    if (not fp.null()) {
      const std::string header = "BEGIN_SELECTED_FIELD_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, fp)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          std::vector<std::string> infos;
          infos.push_back(header);
          while (infos.back() != "END_HEADER\n" && infos.back() != "") {
            infos.push_back(qgetline(fp));
          }
          for (Int m = 0; m < 4; ++m) {
            reads(total_site[m],
                  info_get_prop(infos, ssprintf("total_site[%d] = ", m)));
          }
          reads(multiplicity, info_get_prop(infos, "multiplicity = "));
          reads(sizeof_M, info_get_prop(infos, "sizeof(M) = "));
          crc = read_crc32(info_get_prop(infos, "selected_field_crc32 = "));
        }
      }
      pos = qftell(fp);
    }
    qfclose(fp);
  }
  bcast(get_data_one_elem(pos));
  bcast(get_data_one_elem(total_site));
  bcast(get_data_one_elem(multiplicity));
  bcast(get_data_one_elem(sizeof_M));
  bcast(get_data_one_elem(crc));
  return pos;
}

bool is_selected_field(const std::string& path)
{
  TIMER("is_selected_field");
  Long nfile = 0;
  if (get_id_node() == 0) {
    QFile fp = qfopen(path, "r");
    if (not fp.null()) {
      const std::string header = "BEGIN_SELECTED_FIELD_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, fp)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          nfile = 1;
        }
      }
    }
    qfclose(fp);
  }
  bcast(get_data(nfile));
  return nfile > 0;
}

void set_sqrt_field(SelectedFieldT<RealD>& f, const SelectedFieldT<RealD>& f1)
{
  TIMER("set_sqrt_field(f,f1)");
  // Compute op: convert read-only operands/in-place targets to Acc on CUDA/HIP
  // (no-op on CPU-only builds) and produce an Acc output.
  ensure_acc(f1);
  ensure_acc(f);
  if (is_both_dual_mem_type(f1.get_mem_type())) {
    f1.sync_to_acc();
  }
  const Geometry& geo = f1.geo();
  const Int multiplicity = f1.multiplicity;
  f.init(geo, f1.n_elems, multiplicity);
  qacc_for(idx, f.n_elems, {
    const ConstVector<RealD> f1v = f1.get_elems_const(idx);
    Vector<RealD> fv = f.get_elems(idx);
    for (Int m = 0; m < multiplicity; ++m) {
      fv[m] = std::sqrt(f1v[m]);
    }
  });
  if (is_both_dual_mem_type(f.get_mem_type())) {
    sync_after_write(f.field, MemType::Acc);
  }
}

}  // namespace qlat
