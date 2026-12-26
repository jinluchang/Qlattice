#include <qlat/qcd-prop.h>

namespace qlat
{  //

static WilsonVector* get_ff_data_ptr(FermionField4d& ff)
// Raw data pointer for device-side access through a plain pointer table under
// the compute policy (all operands are ensured Acc first on CUDA builds).
{
  if (ff.field.size() == 0) {
    return NULL;
  }
#ifdef QLAT_USE_ACC
  const MemType mem_type = ff.field.get_mem_type();
  if (get_eff_mem_type(mem_type) == MemType::Acc) {
    return (WilsonVector*)ff.field.data_acc();
  }
  if (is_both_dual_mem_type(mem_type)) {
    return (WilsonVector*)ff.field.memory_view.get_p_acc();
  }
#endif
  return (WilsonVector*)ff.field.data();
}

static const WilsonVector* get_ff_data_ptr_const(const FermionField4d& ff)
{
  if (ff.field.size() == 0) {
    return NULL;
  }
#ifdef QLAT_USE_ACC
  const MemType mem_type = ff.field.get_mem_type();
  if (get_eff_mem_type(mem_type) == MemType::Acc) {
    return (const WilsonVector*)ff.field.data_acc();
  }
  if (is_both_dual_mem_type(mem_type)) {
    return (const WilsonVector*)ff.field.memory_view.get_p_acc();
  }
#endif
  return (const WilsonVector*)ff.field.data();
}

void set_ff_vec_from_prop(std::vector<FermionField4d>& ff_vec,
                          const Propagator4d& prop)
{
  TIMER_FLOPS("set_ff_vec_from_prop(ff_vec,prop)");
  timer.flops += prop.field.data_size();
  const Int num_field = 12;
  ff_vec.resize(num_field);
  const Geometry geo = prop.geo.get();
  qassert(geo.is_only_local);
  // Compute policy: convert the caller's input prop to Acc in place on CUDA
  // builds; its values are unchanged ("should not be modified" is value-only).
  ensure_acc(prop);
  std::vector<WilsonVector*> ptrs_host(num_field, (WilsonVector*)NULL);
  for (Int id_field = 0; id_field < num_field; ++id_field) {
    ff_vec[id_field].init();
    ensure_acc(ff_vec[id_field]);
    ff_vec[id_field].init(geo);
    ptrs_host[id_field] = get_ff_data_ptr(ff_vec[id_field]);
  }
  vectorGeneric<WilsonVector*> ff_ptrs(ptrs_host);
  ensure_acc(ff_ptrs);
  qacc_for(index, geo.local_volume(), {
    const WilsonMatrix& wm = prop.get_elem(index);
    for (Int id_field = 0; id_field < num_field; ++id_field) {
      WilsonVector& wv = ff_ptrs[id_field][index];
      set_wilson_vector_from_matrix_col(wv, wm, id_field);
    }
  });
}

void set_prop_from_ff_vec(Propagator4d& prop,
                          const std::vector<FermionField4d>& ff_vec)
{
  TIMER_FLOPS("set_prop_from_ff_vec(prop,ff_vec)");
  const Int num_field = 12;
  qassert(ff_vec.size() == num_field);
  timer.flops += ff_vec[0].field.data_size() * num_field;
  const Geometry geo = ff_vec[0].geo.get();
  qassert(geo.is_only_local);
  prop.init();
  ensure_acc(prop);
  prop.init(geo);
  std::vector<const WilsonVector*> ptrs_host(num_field,
                                             (const WilsonVector*)NULL);
  for (Int id_field = 0; id_field < num_field; ++id_field) {
    qassert(ff_vec[id_field].geo.get() == geo);
    ensure_acc(ff_vec[id_field]);
    ptrs_host[id_field] = get_ff_data_ptr_const(ff_vec[id_field]);
  }
  vectorGeneric<const WilsonVector*> ff_ptrs(ptrs_host);
  ensure_acc(ff_ptrs);
  qacc_for(index, geo.local_volume(), {
    WilsonMatrix& wm = prop.get_elem(index);
    for (Int id_field = 0; id_field < num_field; ++id_field) {
      const WilsonVector& wv = ff_ptrs[id_field][index];
      set_wilson_matrix_col_from_vector(wm, id_field, wv);
    }
  });
}

template <typename T>
static void set_point_src_fermion_field(FermionField4dT<T>& ff,
                                        const Coordinate& xg, const Int cs,
                                        const ComplexD& value = 1.0)
// ff need to be initialized
{
  TIMER("set_point_src_fermion_field");
  // Host-only fill: preserve ff's mem type and stage Cpu.
  with_host_field(ff, [&](FermionField4dT<T>& ff_h) {
    const Geometry& geo = ff_h.geo();
    set_zero(ff_h);
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      ff_h.get_elem(xl)(cs) = value;
    }
  });
}

template <typename T>
static void set_point_src(Propagator4dT<T>& prop, const Geometry& geo_input,
                          const Coordinate& xg, const ComplexD& value = 1.0)
{
  TIMER_VERBOSE("set_point_src");
  const Geometry geo = geo_resize(geo_input);
  prop.init(geo);
  FermionField4dT<T> src;
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_point_src_fermion_field(src, xg, cs, value);
    set_propagator_col_from_fermion_field(prop, cs, src);
  }
}

void set_point_src_fermion_field(FermionField4dT<RealD>& ff,
                                 const Coordinate& xg, const Int cs,
                                 const ComplexD& value)
{
  set_point_src_fermion_field<RealD>(ff, xg, cs, value);
}

void set_point_src_fermion_field(FermionField4dT<RealF>& ff,
                                 const Coordinate& xg, const Int cs,
                                 const ComplexD& value)
{
  set_point_src_fermion_field<RealF>(ff, xg, cs, value);
}

void set_point_src(Propagator4dT<RealD>& prop, const Geometry& geo_input,
                   const Coordinate& xg, const ComplexD& value)
{
  set_point_src<RealD>(prop, geo_input, xg, value);
}

void set_point_src(Propagator4dT<RealF>& prop, const Geometry& geo_input,
                   const Coordinate& xg, const ComplexD& value)
{
  set_point_src<RealF>(prop, geo_input, xg, value);
}

void set_wall_src_fermion_field(FermionField4d& ff, const Int tslice,
                                const CoordinateD& lmom, const Int cs)
// ff need to be initialized beforehand
{
  qassert(lmom[3] == 0);
  // Host-only fill: preserve ff's mem type and stage Cpu.
  with_host_field(ff, [&](FermionField4d& ff_h) {
    const Geometry& geo = ff_h.geo();
    const CoordinateD mom = lmom * lattice_mom_mult(geo);
    set_zero(ff_h);
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      if (xg[3] == tslice) {
        double phase = 0.0;
        for (Int i = 0; i < DIMN; ++i) {
          phase += mom[i] * xg[i];
        }
        ff_h.get_elem(xl)(cs) = qpolar(1.0, phase);
      }
    }
  });
}

void set_wall_src(Propagator4d& prop, const Geometry& geo_input,
                  const Int tslice, const CoordinateD& lmom)
{
  TIMER_VERBOSE("set_wall_src");
  const Geometry geo = geo_resize(geo_input);
  prop.init(geo);
  FermionField4d src;
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_wall_src_fermion_field(src, tslice, lmom, cs);
    set_propagator_col_from_fermion_field(prop, cs, src);
  }
}

void set_rand_u1_src_psel(Propagator4d& prop, FieldM<ComplexD, 1>& fu1,
                          const PointsSelection& psel, const Geometry& geo_,
                          const RngState& rs)
{
  TIMER_VERBOSE("set_rand_u1_src_psel");
  const Geometry geo = geo_resize(geo_);
  const Coordinate total_site = geo.total_site();
  // Host-only fill: preserve types and stage Cpu.
  HostReadView<Coordinate> xgs_read(psel.xgs);
  with_host_field(prop, [&](Propagator4d& prop_h) {
    with_host_field(fu1, [&](FieldM<ComplexD, 1>& fu1_h) {
      prop_h.init(geo);
      fu1_h.init(geo);
      set_zero(prop_h);
      set_zero(fu1_h);
      qthread_for(idx, (Long)psel.size(), {
        const Coordinate xg = xgs_read[idx];
        const Coordinate xl = geo.coordinate_l_from_g(xg);
        if (geo.is_local(xl)) {
          const Long gindex = index_from_coordinate(xg, total_site);
          RngState rst = rs.newtype(gindex);
          const double phase = u_rand_gen(rst, -PI, PI);
          const ComplexD u1 = qpolar(1.0, phase);
          set_unit(prop_h.get_elem(xl), u1);
          fu1_h.get_elem(xl) = u1;
        }
      });
    });
  });
}

void set_rand_u1_sol_psel(SelectedPointsT<WilsonMatrix>& sp_prop,
                          const Propagator4d& prop,
                          const FieldM<ComplexD, 1>& fu1,
                          const PointsSelection& psel)
// calculate self loop at psel locations
{
  TIMER_VERBOSE("set_rand_u1_sol_psel");
  SelectedPointsT<ComplexD> sp_fu1;
  set_selected_points(sp_prop, prop, psel);
  set_selected_points(sp_fu1, fu1, psel);
  ensure_acc(sp_prop);
  ensure_acc(sp_fu1);
  if (is_both_dual_mem_type(sp_prop.get_mem_type())) {
    sp_prop.sync_to_acc();
  }
  if (is_both_dual_mem_type(sp_fu1.get_mem_type())) {
    sp_fu1.sync_to_acc();
  }
  qacc_for(idx, (Long)psel.size(), {
    const ComplexD u1 = sp_fu1.get_elem(idx);
    WilsonMatrix& wm = sp_prop.get_elem(idx);
    wm *= qlat::qconj(u1);
  });
  if (is_both_dual_mem_type(sp_prop.get_mem_type())) {
    sync_after_write(sp_prop.points, MemType::Acc);
  }
}

void set_rand_u1_src_fsel(Propagator4d& prop, FieldM<ComplexD, 1>& fu1,
                          const FieldSelection& fsel, const RngState& rs)
{
  TIMER_VERBOSE("set_rand_u1_src_fsel");
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  // Host-only fill: preserve types and stage Cpu.
  HostReadView<Long> indices_read(fsel.indices);
  with_host_field(prop, [&](Propagator4d& prop_h) {
    with_host_field(fu1, [&](FieldM<ComplexD, 1>& fu1_h) {
      prop_h.init(geo);
      fu1_h.init(geo);
      set_zero(prop_h);
      set_zero(fu1_h);
      qthread_for(idx, fsel.n_elems, {
        const Long index = indices_read[idx];
        const Coordinate xl = geo.coordinate_from_index(index);
        const Coordinate xg = geo.coordinate_g_from_l(xl);
        qassert(geo.is_local(xl));
        const Long gindex = index_from_coordinate(xg, total_site);
        RngState rst = rs.newtype(gindex);
        const double phase = u_rand_gen(rst, -PI, PI);
        const ComplexD u1 = qpolar(1.0, phase);
        set_unit(prop_h.get_elem(xl), u1);
        fu1_h.get_elem(xl) = u1;
      });
    });
  });
}

void set_rand_u1_sol_fsel(SelectedFieldT<WilsonMatrix>& sf_prop,
                          const Propagator4d& prop,
                          const FieldM<ComplexD, 1>& fu1,
                          const FieldSelection& fsel)
// calculate self loop at fsel locations
{
  TIMER_VERBOSE("set_rand_u1_sol_fsel");
  SelectedFieldT<ComplexD> sf_fu1;
  set_selected_field(sf_prop, prop, fsel);
  set_selected_field(sf_fu1, fu1, fsel);
  ensure_acc(sf_prop);
  ensure_acc(sf_fu1);
  if (is_both_dual_mem_type(sf_prop.get_mem_type())) {
    sf_prop.sync_to_acc();
  }
  if (is_both_dual_mem_type(sf_fu1.get_mem_type())) {
    sf_fu1.sync_to_acc();
  }
  qacc_for(idx, fsel.n_elems, {
    const ComplexD u1 = sf_fu1.get_elem(idx);
    WilsonMatrix& wm = sf_prop.get_elem(idx);
    wm *= qlat::qconj(u1);
  });
  if (is_both_dual_mem_type(sf_prop.get_mem_type())) {
    sync_after_write(sf_prop.field, MemType::Acc);
  }
}

void set_rand_vol_u1(FieldT<ComplexD>& fu1, const Geometry& geo_input,
                     const Int multiplicity, const RngState& rs)
// Typically, multiplicity == 12 or multiplicity == 1
{
  TIMER_VERBOSE("set_rand_vol_u1");
  const Geometry geo = geo_resize(geo_input);
  const Coordinate total_site = geo.total_site();
  // Host-only fill: preserve fu1's mem type and stage Cpu.
  with_host_field(fu1, [&](FieldT<ComplexD>& fu1_h) {
    fu1_h.init(geo, multiplicity);
    set_zero(fu1_h);
    qthread_for(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      qassert(geo.is_local(xl));
      const Long gindex = index_from_coordinate(xg, total_site);
      RngState rst = rs.newtype(gindex);
      Vector<ComplexD> fv = fu1_h.get_elems(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        const RealD phase = u_rand_gen(rst, -PI, PI);
        const ComplexD u1 = qpolar(1.0, phase);
        fv[m] = u1;
      }
    });
  });
}

void set_rand_vol_u1_src(Propagator4d& prop, const FieldT<ComplexD>& fu1)
// fu1.multiplicity == 1
{
  TIMER_VERBOSE("set_rand_vol_u1_src");
  const Geometry geo = geo_resize(fu1.geo());
  qassert(fu1.multiplicity == 1);
  ensure_acc(prop);
  ensure_acc(fu1);
  if (is_both_dual_mem_type(fu1.get_mem_type())) {
    fu1.sync_to_acc();
  }
  prop.init(geo);
  set_zero(prop);
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const ComplexD u1 = fu1.get_elem(xl);
    set_unit(prop.get_elem(xl), u1);
  });
  if (is_both_dual_mem_type(prop.get_mem_type())) {
    sync_after_write(prop.field, MemType::Acc);
  }
}

void set_mom_src_fermion_field(FermionField4d& ff, const CoordinateD& lmom,
                               const Int cs)
// ff need to be initialized beforehand
{
  // Host-only fill: preserve ff's mem type and stage Cpu.
  with_host_field(ff, [&](FermionField4d& ff_h) {
    const Geometry& geo = ff_h.geo();
    const CoordinateD mom = lmom * lattice_mom_mult(geo);
    set_zero(ff_h);
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      double phase = 0.0;
      for (Int i = 0; i < DIMN; ++i) {
        phase += mom[i] * xg[i];
      }
      ff_h.get_elem(xl)(cs) = qpolar(1.0, phase);
    }
  });
}

void set_mom_src(Propagator4d& prop, const Geometry& geo_input,
                 const CoordinateD& lmom)
{
  TIMER_VERBOSE("set_mom_src");
  const Geometry geo = geo_resize(geo_input);
  prop.init(geo);
  qassert(prop.geo() == geo);
  FermionField4d src;
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_mom_src_fermion_field(src, lmom, cs);
    set_propagator_col_from_fermion_field(prop, cs, src);
  }
}

void free_invert(Prop& p_sol, const Prop& p_src, const RealD mass,
                 const RealD m5, const CoordinateD& momtwist)
{
  TIMER("free_invert");
  free_invert<RealD>(p_sol, p_src, mass, m5, momtwist);
}

void free_mom_invert(Prop& p_sol, const Prop& p_src, const RealD mass,
                     const RealD m5, const CoordinateD& momtwist)
{
  TIMER("free_mom_invert");
  free_mom_invert<RealD>(p_sol, p_src, mass, m5, momtwist);
}

void convert_wm_from_mspincolor(Propagator4d& prop_wm,
                                const Propagator4d& prop_msc)
{
  TIMER("convert_wm_from_mspincolor");
  ensure_acc(prop_wm);
  ensure_acc(prop_msc);
  const Geometry& geo = prop_msc.geo();
  prop_wm.init(geo);
  qassert(geo.is_only_local);
  qassert(prop_wm.geo().is_only_local);
  qacc_for(index, geo.local_volume(), {
    WilsonMatrix& wm = prop_wm.get_elem(index);
    const WilsonMatrix& msc = prop_msc.get_elem(index);
    convert_wm_from_mspincolor(wm, msc);
  });
}

void convert_mspincolor_from_wm(Propagator4d& prop_msc,
                                const Propagator4d& prop_wm)
{
  TIMER("convert_mspincolor_from_wm");
  ensure_acc(prop_msc);
  ensure_acc(prop_wm);
  const Geometry& geo = prop_wm.geo();
  prop_msc.init(geo);
  qassert(geo.is_only_local);
  qassert(prop_wm.geo().is_only_local);
  qacc_for(index, geo.local_volume(), {
    WilsonMatrix& msc = prop_msc.get_elem(index);
    const WilsonMatrix& wm = prop_wm.get_elem(index);
    convert_mspincolor_from_wm(msc, wm);
  });
}

void convert_wm_from_mspincolor(SelectedFieldT<WilsonMatrix>& prop_wm,
                                const SelectedFieldT<WilsonMatrix>& prop_msc)
{
  TIMER("convert_wm_from_mspincolor(s_prop)");
  qassert(prop_msc.multiplicity == 1);
  ensure_acc(prop_wm);
  ensure_acc(prop_msc);
  prop_wm.init(prop_msc.geo(), prop_msc.n_elems, 1);
  qacc_for(idx, prop_msc.n_elems, {
    WilsonMatrix& wm = prop_wm.get_elem(idx);
    const WilsonMatrix& msc = prop_msc.get_elem(idx);
    convert_wm_from_mspincolor(wm, msc);
  });
}

void convert_mspincolor_from_wm(SelectedFieldT<WilsonMatrix>& prop_msc,
                                const SelectedFieldT<WilsonMatrix>& prop_wm)
{
  TIMER("convert_mspincolor_from_wm(s_prop)");
  qassert(prop_wm.multiplicity == 1);
  ensure_acc(prop_msc);
  ensure_acc(prop_wm);
  prop_msc.init(prop_wm.geo(), prop_wm.n_elems, 1);
  qacc_for(idx, prop_wm.n_elems, {
    WilsonMatrix& msc = prop_msc.get_elem(idx);
    const WilsonMatrix& wm = prop_wm.get_elem(idx);
    convert_mspincolor_from_wm(msc, wm);
  });
}

void convert_wm_from_mspincolor(SelectedPointsT<WilsonMatrix>& prop_wm,
                                const SelectedPointsT<WilsonMatrix>& prop_msc)
{
  TIMER("convert_wm_from_mspincolor(sp_prop)");
  qassert(prop_msc.multiplicity == 1);
  ensure_acc(prop_wm);
  ensure_acc(prop_msc);
  prop_wm.init(prop_msc.n_points, 1, prop_msc.points_dist_type);
  qacc_for(idx, prop_msc.n_points, {
    WilsonMatrix& wm = prop_wm.get_elem(idx);
    const WilsonMatrix& msc = prop_msc.get_elem(idx);
    convert_wm_from_mspincolor(wm, msc);
  });
}

void convert_mspincolor_from_wm(SelectedPointsT<WilsonMatrix>& prop_msc,
                                const SelectedPointsT<WilsonMatrix>& prop_wm)
{
  TIMER("convert_mspincolor_from_wm(sp_prop)");
  qassert(prop_wm.multiplicity == 1);
  ensure_acc(prop_msc);
  ensure_acc(prop_wm);
  prop_msc.init(prop_wm.n_points, 1, prop_wm.points_dist_type);
  qacc_for(idx, prop_wm.n_points, {
    WilsonMatrix& msc = prop_msc.get_elem(idx);
    const WilsonMatrix& wm = prop_wm.get_elem(idx);
    convert_mspincolor_from_wm(msc, wm);
  });
}

void set_t_range_flip_tpbc_with_tslice(int& t_start, int& t_stop,
                                       const Int tslice_flip_tpbc,
                                       const Int t_size)
// flip range t_start <= t < t_stop
// tslice_flip_tpbc - t_size_half ... tslice_flip_tpbc ... tslice_flip_tpbc +
// t_size_half - 1
{
  const Int t_size_half = t_size / 2;
  qassert(t_size == t_size_half * 2);
  if (tslice_flip_tpbc + t_size_half < t_size) {
    t_start = tslice_flip_tpbc + t_size_half;
    t_stop = t_size;
  } else if (tslice_flip_tpbc - t_size_half >= 0) {
    t_start = 0;
    t_stop = tslice_flip_tpbc - t_size_half;
  } else {
    qassert(false);
  }
}

void flip_tpbc_with_tslice(SelectedPointsT<WilsonMatrix>& ps_prop,
                           const PointsSelection& psel,
                           const Int tslice_flip_tpbc, const Int t_size)
{
  if (tslice_flip_tpbc < 0) {
    return;
  }
  TIMER_VERBOSE("flip_tpbc_with_tslice(psel)");
  qassert(t_size > 0);
  qassert(t_size > tslice_flip_tpbc);
  qassert(ps_prop.n_points == (Long)psel.size());
  Int t_start, t_stop;
  set_t_range_flip_tpbc_with_tslice(t_start, t_stop, tslice_flip_tpbc, t_size);
  if (is_device_accessible(psel.xgs.get_mem_type())) {
    ensure_acc(ps_prop);
    psel.sync_to_acc();
    qacc_for(idx, ps_prop.n_points, {
      const Coordinate& xg = psel[idx];
      const Int t = xg[3];
      if (t_start <= t and t < t_stop) {
        ps_prop.get_elem(idx) *= -1;
      }
    });
    if (is_both_dual_mem_type(ps_prop.get_mem_type())) {
      sync_after_write(ps_prop.points, MemType::Acc);
    }
  } else {
    // Host fallback: explicit host-only metadata (and CPU-only builds).
    HostReadView<Coordinate> xgs_read(psel.xgs);
    with_host_field(ps_prop, [&](SelectedPointsT<WilsonMatrix>& ps_prop_h) {
      qthread_for(idx, ps_prop_h.n_points, {
        const Coordinate xg = xgs_read[idx];
        const Int t = xg[3];
        qassert(t_size > t);
        if (t_start <= t and t < t_stop) {
          ps_prop_h.get_elem(idx) *= -1;
        }
      });
    });
  }
}

void flip_tpbc_with_tslice(SelectedFieldT<WilsonMatrix>& s_prop,
                           const FieldSelection& fsel,
                           const Int tslice_flip_tpbc)
{
  if (tslice_flip_tpbc < 0) {
    return;
  }
  TIMER_VERBOSE("flip_tpbc_with_tslice(fsel)");
  qassert(s_prop.n_elems == (Long)fsel.n_elems);
  ensure_acc(s_prop);
  const Geometry& geo = fsel.f_rank.geo();
  const Int t_size = geo.total_site()[3];
  Int t_start, t_stop;
  set_t_range_flip_tpbc_with_tslice(t_start, t_stop, tslice_flip_tpbc, t_size);
  qacc_for(idx, fsel.n_elems, {
    const Long index = fsel.indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Int t = xg[3];
    if (t_start <= t and t < t_stop) {
      s_prop.get_elem(idx) *= -1;
    }
  });
}

void set_tslice_mom_src_fermion_field(FermionField4d& ff, const Int tslice,
                                      const CoordinateD& lmom, const Int cs)
// ff need to be initialized beforehand
{
  qassert(lmom[3] == 0);
  // Host-only fill: preserve ff's mem type and stage Cpu.
  with_host_field(ff, [&](FermionField4d& ff_h) {
    const Geometry& geo = ff_h.geo();
    const CoordinateD mom = lmom * lattice_mom_mult(geo);
    set_zero(ff_h);
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      if (xg[3] == tslice) {
        double phase = 0.0;
        for (Int i = 0; i < DIMN; ++i) {
          phase += mom[i] * xg[i];
        }
        ff_h.get_elem(xl)(cs) = qpolar(1.0, phase);
      }
    }
  });
}

void set_tslice_mom_src(Propagator4d& prop, const Geometry& geo_input,
                        const Int tslice, const CoordinateD& lmom)
{
  TIMER_VERBOSE("set_tslice_mom_src");
  const Geometry geo = geo_resize(geo_input);
  prop.init(geo);
  FermionField4d src;
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_tslice_mom_src_fermion_field(src, tslice, lmom, cs);
    set_propagator_col_from_fermion_field(prop, cs, src);
  }
}

void set_volume_src_fermion_field(FermionField4d& ff, const CoordinateD& lmom,
                                  const Int cs)
// ff need to be initialized beforehand
{
  qassert(lmom[3] == 0);
  // Host-only fill: preserve ff's mem type and stage Cpu.
  with_host_field(ff, [&](FermionField4d& ff_h) {
    const Geometry& geo = ff_h.geo();
    const CoordinateD mom = lmom * lattice_mom_mult(geo);
    set_zero(ff_h);
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      double phase = 0.0;
      for (Int i = 0; i < DIMN; ++i) {
        phase += mom[i] * xg[i];
      }
      ff_h.get_elem(xl)(cs) = qpolar(1.0, phase);
    }
  });
}

void set_volume_src(Propagator4d& prop, const Geometry& geo_input,
                    const CoordinateD& lmom)
{
  TIMER_VERBOSE("set_volume_src");
  const Geometry geo = geo_resize(geo_input);
  prop.init(geo);
  FermionField4d src;
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_volume_src_fermion_field(src, lmom, cs);
    set_propagator_col_from_fermion_field(prop, cs, src);
  }
}

}  // namespace qlat
