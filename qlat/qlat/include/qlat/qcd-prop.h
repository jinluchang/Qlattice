#pragma once

#include <qlat/field-fft.h>
#include <qlat/qcd.h>
#include <qlat/qed.h>
#include <qlat/selected-field.h>
#include <qlat/selected-points.h>

namespace qlat
{  //

template <typename T>
WilsonMatrixT<T> make_wilson_matrix_from_vectors(
    const array<ConstHandle<WilsonVectorT<T>>, 4 * NUM_COLOR>& cols)
{
  WilsonMatrixT<T> ret;
  for (Int i = 0; i < 4 * NUM_COLOR; ++i) {
    for (Int j = 0; j < 4 * NUM_COLOR; ++j) {
      ret(j, i) = cols[i]()(j);
    }
  }
  return ret;
}

template <typename T>
void set_propagator_from_fermion_fields(
    Propagator4dT<T>& prop,
    const ArrayGeneric<FermionField4dT<T>, 4 * NUM_COLOR> ffs)
{
  TIMER_VERBOSE("set_propagator_from_fermion_fields");
  const Geometry& geo = ffs[0].geo();
  for (Int i = 0; i < 4 * NUM_COLOR; ++i) {
    qassert(geo == ffs[i].geo());
  }
  // Host-only conversion: preserve the output type and stage Cpu.
  array<HostFieldRead<FermionField4dT<T>>, 4 * NUM_COLOR> ffs_read;
  for (Int k = 0; k < 4 * NUM_COLOR; ++k) {
    ffs_read[k].init(ffs[k]);
  }
  with_host_field(prop, [&](Propagator4dT<T>& prop_h) {
    prop_h.init(geo_resize(geo));
    qassert(prop_h.geo() == geo);
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      array<ConstHandle<WilsonVectorT<T>>, 4 * NUM_COLOR> cols;
      for (Int k = 0; k < 4 * NUM_COLOR; ++k) {
        cols[k].init(ffs_read[k].get().get_elem(xl));
      }
      prop_h.get_elem(xl) = make_wilson_matrix_from_vectors(cols);
    }
  });
}

template <typename T>
qacc void set_wilson_matrix_col_from_vector(WilsonMatrixT<T>& wm, const Int idx,
                                            const WilsonVectorT<T>& col)
{
  for (Int j = 0; j < 4 * NUM_COLOR; ++j) {
    wm(j, idx) = col(j);
  }
}

template <typename T>
void set_propagator_col_from_fermion_field(Propagator4dT<T>& prop,
                                           const Int idx,
                                           const FermionField4dT<T>& ff)
{
  TIMER("set_propagator_col_from_fermion_field");
  const Geometry& geo = ff.geo();
  qassert(geo == prop.geo());
  // Host-only conversion: preserve the output type and stage Cpu.
  HostFieldRead<FermionField4dT<T>> ff_read(ff);
  const FermionField4dT<T>& ff_c = ff_read.get();
  with_host_field(prop, [&](Propagator4dT<T>& prop_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      set_wilson_matrix_col_from_vector(prop_h.get_elem(xl), idx,
                                        ff_c.get_elem(xl));
    }
  });
}

template <typename T>
qacc void set_wilson_vector_from_matrix_col(WilsonVectorT<T>& col,
                                            const WilsonMatrixT<T>& wm,
                                            const Int idx)
{
  for (Int j = 0; j < 4 * NUM_COLOR; ++j) {
    col(j) = wm(j, idx);
  }
}

template <typename T>
void set_fermion_field_from_propagator_col(FermionField4dT<T>& ff,
                                           const Propagator4dT<T>& prop,
                                           const Int idx)
{
  TIMER("set_fermion_field_from_propagator_col");
  const Geometry& geo = prop.geo();
  // Host-only conversion: preserve the output type and stage Cpu.
  HostFieldRead<Propagator4dT<T>> prop_read(prop);
  const Propagator4dT<T>& prop_c = prop_read.get();
  with_host_field(ff, [&](FermionField4dT<T>& ff_h) {
    ff_h.init(geo_resize(geo));
    qassert(geo == ff_h.geo());
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      set_wilson_vector_from_matrix_col(ff_h.get_elem(xl), prop_c.get_elem(xl),
                                        idx);
    }
  });
}

template <typename T>
void fermion_field_5d_from_4d(FermionField5dT<T>& ff5d,
                              const FermionField4dT<T>& ff4d, const Int upper,
                              const Int lower)
// ff5d need to be initialized
// upper componets are right handed
// lower componets are left handed
{
  TIMER("fermion_field_5d_from_4d");
  // Host-only conversion: preserve the output type and stage Cpu.
  HostFieldRead<FermionField4dT<T>> ff4d_read(ff4d);
  const FermionField4dT<T>& ff4d_c = ff4d_read.get();
  with_host_field(ff5d, [&](FermionField5dT<T>& ff5d_h) {
    const Geometry& geo = ff5d_h.geo();
    set_zero(ff5d_h);
    const Int sizewvh = sizeof(WilsonVectorT<T>) / 2;
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate x = geo.coordinate_from_index(index);
      memcpy((char*)&(ff5d_h.get_elem(x, upper)),
             (const char*)&(ff4d_c.get_elem(x)), sizewvh);
      memcpy((char*)&(ff5d_h.get_elem(x, lower)) + sizewvh,
             (const char*)&(ff4d_c.get_elem(x)) + sizewvh, sizewvh);
    }
  });
}

template <typename T>
void fermion_field_4d_from_5d(FermionField4dT<T>& ff4d,
                              const FermionField5dT<T>& ff5d, const Int upper,
                              const Int lower)
// upper componets are right handed
// lower componets are left handed
{
  TIMER("fermion_field_4d_from_5d");
  // Host-only conversion: preserve the output type and stage Cpu.
  HostFieldRead<FermionField5dT<T>> ff5d_read(ff5d);
  const FermionField5dT<T>& ff5d_c = ff5d_read.get();
  const Geometry& geo = ff5d_c.geo();
  with_host_field(ff4d, [&](FermionField4dT<T>& ff4d_h) {
    ff4d_h.init(geo_resize(geo));
    set_zero(ff4d_h);
    const Int sizewvh = sizeof(WilsonVectorT<T>) / 2;
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate x = geo.coordinate_from_index(index);
      memcpy((char*)&(ff4d_h.get_elem(x)),
             (const char*)&(ff5d_c.get_elem(x, upper)), sizewvh);
      memcpy((char*)&(ff4d_h.get_elem(x)) + sizewvh,
             (const char*)&(ff5d_c.get_elem(x, lower)) + sizewvh, sizewvh);
    }
  });
}

void set_ff_vec_from_prop(std::vector<FermionField4d>& ff_vec,
                          const Propagator4d& prop);

void set_prop_from_ff_vec(Propagator4d& prop,
                          const std::vector<FermionField4d>& ff_vec);

template <typename Inverter, typename T>
Long invert_dwf(FermionField4dT<T>& sol, const FermionField4dT<T>& src,
                const Inverter& inv, const Int ls_ = 0)
// sol do not need to be initialized
// inv.geo() must be the geometry of the fermion field
// invert(sol5d, src5d, inv) perform the inversion
{
  TIMER_VERBOSE("invert_dwf(4d,4d,inv)");
  const Geometry& geo = src.geo();
  qassert(check_matching_geo(geo, inv.geo()));
  const Int ls = ls_ != 0 ? ls_ : inv.fa.ls;
  const Geometry geo_ls = geo_resize(inv.geo());
  FermionField5dT<T> sol5d, src5d;
  sol5d.init(geo_ls, ls);
  src5d.init(geo_ls, ls);
  fermion_field_5d_from_4d(src5d, src, 0, ls - 1);
  set_zero(sol5d);
  const Long iter = invert(sol5d, src5d, inv);
  sol.init(geo, src.multiplicity);
  fermion_field_4d_from_5d(sol, sol5d, ls - 1, 0);
  return iter;
}

template <typename Inverter, typename T>
void invert(Propagator4dT<T>& sol, const Propagator4dT<T>& src,
            const Inverter& inv)
// sol do not need to be initialized
// inv.geo() must be the geometry of the fermion field
// invert(4d, 4d, inv) perform the inversion
{
  TIMER_VERBOSE("invert(p4d,p4d,inv)");
  qassert(&sol != &src);
  const Geometry geo = geo_resize(src.geo());
  sol.init(geo);
  FermionField4dT<T> ff_sol, ff_src;
  for (Int j = 0; j < 4 * NUM_COLOR; ++j) {
    set_fermion_field_from_propagator_col(ff_src, src, j);
    invert(ff_sol, ff_src, inv);
    set_propagator_col_from_fermion_field(sol, j, ff_sol);
  }
}

void set_point_src_fermion_field(FermionField4dT<RealD>& ff,
                                 const Coordinate& xg, const Int cs,
                                 const ComplexD& value = 1.0);

void set_point_src_fermion_field(FermionField4dT<RealF>& ff,
                                 const Coordinate& xg, const Int cs,
                                 const ComplexD& value = 1.0);

void set_point_src(Propagator4dT<RealD>& prop, const Geometry& geo_input,
                   const Coordinate& xg, const ComplexD& value = 1.0);

void set_point_src(Propagator4dT<RealF>& prop, const Geometry& geo_input,
                   const Coordinate& xg, const ComplexD& value = 1.0);

template <typename Inverter, typename T>
void set_point_src_propagator(Propagator4dT<T>& prop, const Inverter& inv,
                              const Coordinate& xg, const ComplexD& value = 1.0)
{
  TIMER_VERBOSE("set_point_src_propagator");
  const Geometry geo = geo_resize(inv.geo());
  prop.init(geo);
  FermionField4dT<T> sol, src;
  sol.init(geo);
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_point_src_fermion_field(src, xg, cs, value);
    set_zero(sol);
    invert(sol, src, inv);
    set_propagator_col_from_fermion_field(prop, cs, sol);
  }
}

void set_wall_src_fermion_field(FermionField4d& ff, const Int tslice,
                                const CoordinateD& lmom, const Int cs);

void set_wall_src(Propagator4d& prop, const Geometry& geo_input,
                  const Int tslice, const CoordinateD& lmom = CoordinateD());

template <typename Inverter>
void set_wall_src_propagator(Propagator4d& prop, const Inverter& inv,
                             const Int tslice,
                             const CoordinateD& lmom = CoordinateD())
{
  TIMER_VERBOSE("set_wall_src_propagator");
  const Geometry geo = geo_resize(inv.geo());
  prop.init(geo);
  FermionField4d sol, src;
  sol.init(geo);
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_wall_src_fermion_field(src, tslice, lmom, cs);
    set_zero(sol);
    invert(sol, src, inv);
    set_propagator_col_from_fermion_field(prop, cs, sol);
  }
}

void set_rand_u1_src_psel(Propagator4d& prop, FieldM<ComplexD, 1>& fu1,
                          const PointsSelection& psel, const Geometry& geo_,
                          const RngState& rs);

void set_rand_u1_sol_psel(SelectedPointsT<WilsonMatrix>& sp_prop,
                          const Propagator4d& prop,
                          const FieldM<ComplexD, 1>& fu1,
                          const PointsSelection& psel);

void set_rand_u1_src_fsel(Propagator4d& prop, FieldM<ComplexD, 1>& fu1,
                          const FieldSelection& fsel, const RngState& rs);

void set_rand_u1_sol_fsel(SelectedFieldT<WilsonMatrix>& sf_prop,
                          const Propagator4d& prop,
                          const FieldM<ComplexD, 1>& fu1,
                          const FieldSelection& fsel);

void set_rand_vol_u1(FieldT<ComplexD>& fu1, const Geometry& geo_input,
                     const Int multiplicity, const RngState& rs);

void set_rand_vol_u1_src(Propagator4d& prop, const FieldT<ComplexD>& fu1);

void set_mom_src_fermion_field(FermionField4d& ff, const CoordinateD& lmom,
                               const Int cs);

void set_mom_src(Propagator4d& prop, const Geometry& geo_input,
                 const CoordinateD& lmom);

template <typename Inverter>
void set_mom_src_propagator(Propagator4d& prop, Inverter& inv,
                            const CoordinateD& lmom)
{
  TIMER_VERBOSE("set_mom_src_propagator");
  const Geometry& geo = geo_remult(inv.geo());
  prop.init(geo);
  qassert(prop.geo() == geo);
  FermionField4d src, sol;
  src.init(geo);
  sol.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_mom_src_fermion_field(src, lmom, cs);
    set_zero(sol);
    invert(sol, src, inv);
    set_propagator_col_from_fermion_field(prop, cs, sol);
  }
}

template <typename T>
void free_mom_invert(Propagator4dT<T>& sol, const Propagator4dT<T>& src,
                     const RealD mass, const RealD m5 = 1.0,
                     const CoordinateD& momtwist = CoordinateD())
// DWF infinite L_s
// M_5 <= 1.0
{
  TIMER("free_mom_invert");
  sol.init(src);
  // Host-only per-momentum kernel (no GPU work): preserve sol's memory type
  // and stage Cpu for the host loop.  `src` may alias `sol` (free_invert),
  // so the read-only view is staged before the read-modify-write.
  HostFieldRead<Propagator4dT<T>> src_read(src);
  const Propagator4dT<T>& src_c = src_read.get();
  const Geometry& geo = src_c.geo();
  with_host_field(sol, [&](Propagator4dT<T>& sol_h) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      Coordinate kl = geo.coordinate_from_index(index);
      Coordinate kg = geo.coordinate_g_from_l(kl);
      array<double, DIMN> kk, ks;
      double p2 = 0.0;
      double wp = 1.0 - m5;
      SpinMatrixT<T> pg;
      set_zero(pg);
      for (Int i = 0; i < DIMN; ++i) {
        Coordinate total_site = geo.total_site();
        kg[i] = smod(kg[i], total_site[i]);
        kk[i] = 2.0 * PI * (kg[i] + momtwist[i]) / (double)total_site[i];
        ks[i] = sin(kk[i]);
        pg += SpinMatrixConstantsT<T>::get_cps_gammas()[i] * (ComplexT<T>)ks[i];
        p2 += sqr(ks[i]);
        wp += 2.0 * sqr(sin(kk[i] / 2.0));
      }
      const double calpha = (1.0 + sqr(wp) + p2) / 2.0 / wp;
      const double alpha = acosh(calpha);
      const double lwa = 1.0 - wp * exp(-alpha);
      SpinMatrixT<T> m;
      set_unit(m, mass * lwa);
      SpinMatrixT<T> ipgm = pg;
      ipgm *= (ComplexT<T>)(-ii);
      ipgm += m;
      ipgm *= lwa / (p2 + sqr(mass * lwa));
      WilsonMatrixT<T>& wm_sol = sol_h.get_elem(kl);
      if (1.0e-10 > p2 && 1.0e-10 > lwa) {
        // if (0.0 != qnorm(ipgm)) {
        //   Display(cname, fname, "kg = %s\n", show(kg).c_str());
        //   Display(cname, fname, "p2         = %13.5E\n", p2);
        //   Display(cname, fname, "wp         = %13.5E\n", wp);
        //   Display(cname, fname, "alpha      = %13.5E\n", alpha);
        //   Display(cname, fname, "lwa        = %13.5E\n", lwa);
        //   Display(cname, fname, "qnorm(ipgm) = %13.5E\n", qnorm(ipgm));
        // }
        set_zero(wm_sol);
      } else {
        const WilsonMatrixT<T>& wm_src = src_c.get_elem(kl);
        wm_sol = ipgm * wm_src;
      }
    }
  });
}

template <typename T>
void free_invert(Propagator4dT<T>& sol, const Propagator4dT<T>& src,
                 const RealD mass, const RealD m5 = 1.0,
                 const CoordinateD& momtwist = CoordinateD())
{
  TIMER_VERBOSE("free_invert");
  const Geometry& geo = src.geo();
  sol.init(src);
  // Hybrid: the FFTs are device compute (Acc); the host momentum kernel
  // (free_mom_invert) stages Cpu internally and preserves sol's Acc type, so
  // no explicit Cpu conversion is needed between the phases and the final
  // result stays Acc.
  fft_complex_field(sol, true);
  free_mom_invert(sol, sol, mass, m5, momtwist);
  fft_complex_field(sol, false);
  sol *= 1.0 / geo.total_volume();
}

void free_invert(Prop& p_sol, const Prop& p_src, const RealD mass,
                 const RealD m5 = 1.0,
                 const CoordinateD& momtwist = CoordinateD());

// Apply the free DWF inverse in momentum space (no Fourier transform is
// performed; `p_src` is assumed to already be in momentum space, as produced
// by a forward FFT).  This is the per-momentum kernel used by `free_invert`.
void free_mom_invert(Prop& p_sol, const Prop& p_src, const RealD mass,
                     const RealD m5 = 1.0,
                     const CoordinateD& momtwist = CoordinateD());

void convert_wm_from_mspincolor(Propagator4d& prop_wm,
                                const Propagator4d& prop_msc);

void convert_mspincolor_from_wm(Propagator4d& prop_msc,
                                const Propagator4d& prop_wm);

void convert_wm_from_mspincolor(SelectedFieldT<WilsonMatrix>& prop_wm,
                                const SelectedFieldT<WilsonMatrix>& prop_msc);

void convert_mspincolor_from_wm(SelectedFieldT<WilsonMatrix>& prop_msc,
                                const SelectedFieldT<WilsonMatrix>& prop_wm);

void convert_wm_from_mspincolor(SelectedPointsT<WilsonMatrix>& prop_wm,
                                const SelectedPointsT<WilsonMatrix>& prop_msc);

void convert_mspincolor_from_wm(SelectedPointsT<WilsonMatrix>& prop_msc,
                                const SelectedPointsT<WilsonMatrix>& prop_wm);

void set_t_range_flip_tpbc_with_tslice(int& t_start, Int& t_stop,
                                       const Int tslice_flip_tpbc,
                                       const Int t_size);

void flip_tpbc_with_tslice(SelectedPointsT<WilsonMatrix>& ps_prop,
                           const PointsSelection& psel,
                           const Int tslice_flip_tpbc, const Int t_size);

void flip_tpbc_with_tslice(SelectedFieldT<WilsonMatrix>& s_prop,
                           const FieldSelection& fsel,
                           const Int tslice_flip_tpbc);

// -------------------------------------------------------------------------

void set_tslice_mom_src_fermion_field(FermionField4d& ff, const Int tslice,
                                      const CoordinateD& lmom, const Int cs);

void set_tslice_mom_src(Propagator4d& prop, const Geometry& geo_input,
                        const Int tslice, const CoordinateD& lmom);

template <typename Inverter>
void set_tslice_mom_src_propagator(Propagator4d& prop, const Int tslice,
                                   const CoordinateD& lmom, Inverter& inverter)
{
  TIMER_VERBOSE("set_tslice_mom_src_propagator");
  const Geometry& geo = geo_remult(inverter.geo());
  prop.init(geo);
  qassert(prop.geo() == geo);
  FermionField4d src, sol;
  src.init(geo);
  sol.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_tslice_mom_src_fermion_field(src, tslice, lmom, cs);
    set_zero(sol);
    invert(sol, src, inverter);
    set_propagator_col_from_fermion_field(prop, cs, sol);
  }
}

void set_volume_src_fermion_field(FermionField4d& ff, const CoordinateD& lmom,
                                  const Int cs);

void set_volume_src(Propagator4d& prop, const Geometry& geo_input,
                    const CoordinateD& lmom = CoordinateD());

template <typename Inverter>
void set_volume_src_propagator(Propagator4d& prop, const Inverter& inv,
                               const CoordinateD& lmom = CoordinateD())
{
  TIMER_VERBOSE("set_volume_src_propagator");
  const Geometry geo = geo_resize(inv.geo());
  prop.init(geo);
  FermionField4d sol, src;
  sol.init(geo);
  src.init(geo);
  for (Int cs = 0; cs < 4 * NUM_COLOR; ++cs) {
    set_volume_src_fermion_field(src, lmom, cs);
    set_zero(sol);
    invert(sol, src, inv);
    set_propagator_col_from_fermion_field(prop, cs, sol);
  }
}

// Erased handle overloads.
inline void set_wall_src(Field& prop, const Geometry& geo_input,
                         const Int tslice, const CoordinateD& lmom)
{
  set_wall_src(reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>()),
               geo_input, tslice, lmom);
}

inline void set_point_src(Field& prop, const Geometry& geo_input,
                          const Coordinate& xg, const ComplexD& value)
{
  set_point_src(reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>()),
                geo_input, xg, value);
}

inline void set_rand_vol_u1(Field& fu1, const Geometry& geo_input,
                            const Int multiplicity, const RngState& rs)
{
  set_rand_vol_u1(fu1.as_typed<ComplexD>(), geo_input, multiplicity, rs);
}

inline void set_rand_vol_u1_src(Field& prop, const Field& fu1)
{
  set_rand_vol_u1_src(reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>()),
                      fu1.as_typed<ComplexD>());
}

inline void free_invert(Field& p_sol, const Field& p_src, const RealD mass,
                        const RealD m5, const CoordinateD& momtwist)
{
  if (p_sol.elem_type == DataType::WilsonMatrix) {
    free_invert(reinterpret_cast<Prop&>(p_sol.as_typed<WilsonMatrix>()),
                reinterpret_cast<const Prop&>(p_src.as_typed<WilsonMatrix>()),
                mass, m5, momtwist);
    return;
  }
  if (p_sol.elem_type == DataType::SpinMatrix) {
    free_invert(reinterpret_cast<SpinProp&>(p_sol.as_typed<SpinMatrix>()),
                const_cast<SpinProp&>(reinterpret_cast<const SpinProp&>(
                    p_src.as_typed<SpinMatrix>())),
                mass, m5, momtwist);
    return;
  }
  qerr("free_invert: unsupported element type");
}

inline void free_mom_invert(Field& p_sol, const Field& p_src, const RealD mass,
                            const RealD m5, const CoordinateD& momtwist)
{
  if (p_sol.elem_type == DataType::WilsonMatrix) {
    free_mom_invert(
        reinterpret_cast<Prop&>(p_sol.as_typed<WilsonMatrix>()),
        reinterpret_cast<const Prop&>(p_src.as_typed<WilsonMatrix>()), mass, m5,
        momtwist);
    return;
  }
  if (p_sol.elem_type == DataType::SpinMatrix) {
    free_mom_invert(reinterpret_cast<SpinProp&>(p_sol.as_typed<SpinMatrix>()),
                    const_cast<SpinProp&>(reinterpret_cast<const SpinProp&>(
                        p_src.as_typed<SpinMatrix>())),
                    mass, m5, momtwist);
    return;
  }
  qerr("free_mom_invert: unsupported element type");
}

inline void convert_wm_from_mspincolor(Field& prop_wm, const Field& prop_msc)
{
  convert_wm_from_mspincolor(
      reinterpret_cast<Prop&>(prop_wm.as_typed<WilsonMatrix>()),
      reinterpret_cast<const Prop&>(prop_msc.as_typed<WilsonMatrix>()));
}

inline void convert_mspincolor_from_wm(Field& prop_msc, const Field& prop_wm)
{
  convert_mspincolor_from_wm(
      reinterpret_cast<Prop&>(prop_msc.as_typed<WilsonMatrix>()),
      reinterpret_cast<const Prop&>(prop_wm.as_typed<WilsonMatrix>()));
}

inline void convert_wm_from_mspincolor(SelectedField& prop_wm,
                                       const SelectedField& prop_msc)
{
  convert_wm_from_mspincolor(prop_wm.as_typed<WilsonMatrix>(),
                             prop_msc.as_typed<WilsonMatrix>());
}

inline void convert_mspincolor_from_wm(SelectedField& prop_msc,
                                       const SelectedField& prop_wm)
{
  convert_mspincolor_from_wm(prop_msc.as_typed<WilsonMatrix>(),
                             prop_wm.as_typed<WilsonMatrix>());
}

inline void convert_wm_from_mspincolor(SelectedPoints& prop_wm,
                                       const SelectedPoints& prop_msc)
{
  convert_wm_from_mspincolor(prop_wm.as_typed<WilsonMatrix>(),
                             prop_msc.as_typed<WilsonMatrix>());
}

inline void convert_mspincolor_from_wm(SelectedPoints& prop_msc,
                                       const SelectedPoints& prop_wm)
{
  convert_mspincolor_from_wm(prop_msc.as_typed<WilsonMatrix>(),
                             prop_wm.as_typed<WilsonMatrix>());
}

inline void flip_tpbc_with_tslice(SelectedPoints& ps_prop,
                                  const PointsSelection& psel,
                                  const Int tslice_flip_tpbc, const Int t_size)
{
  flip_tpbc_with_tslice(ps_prop.as_typed<WilsonMatrix>(), psel,
                        tslice_flip_tpbc, t_size);
}

inline void flip_tpbc_with_tslice(SelectedField& s_prop,
                                  const FieldSelection& fsel,
                                  const Int tslice_flip_tpbc)
{
  flip_tpbc_with_tslice(s_prop.as_typed<WilsonMatrix>(), fsel,
                        tslice_flip_tpbc);
}

inline void free_scalar_mom_invert(Field& f, const RealD mass,
                                   const CoordinateD& momtwist)
{
  free_scalar_mom_invert(f.as_typed<ComplexD>(), mass, momtwist);
}

inline void free_scalar_deriv_mom(Field& f, const vector<Int>& deriv_order,
                                  const CoordinateD& momtwist,
                                  const bool is_even_deriv_central)
{
  free_scalar_deriv_mom(f.as_typed<ComplexD>(), deriv_order, momtwist,
                        is_even_deriv_central);
}

inline void invert_qed(Field& sp_sol, const Field& sp_src, const Field& gf1,
                       const RealD mass, const RealD m5, const Int ls,
                       const vector<ComplexD>& t_wick_phase_factor_vec,
                       const bool is_dagger, const RealD stop_rsd,
                       const Long max_num_iter)
{
  invert_qed(reinterpret_cast<SpinProp&>(sp_sol.as_typed<SpinMatrix>()),
             const_cast<SpinProp&>(reinterpret_cast<const SpinProp&>(
                 sp_src.as_typed<SpinMatrix>())),
             gf1.as_typed<ComplexD>(), mass, m5, ls, t_wick_phase_factor_vec,
             is_dagger, stop_rsd, max_num_iter);
}

}  // namespace qlat
