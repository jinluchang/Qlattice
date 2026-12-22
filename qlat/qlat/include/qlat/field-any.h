#pragma once

#include <qlat/contract-field.h>
#include <qlat/contract-hvp.h>
#include <qlat/dslash.h>
#include <qlat/fermion-action.h>
#include <qlat/field-double.h>
#include <qlat/field-expand.h>
#include <qlat/field-fft.h>
#include <qlat/flowed-hmc.h>
#include <qlat/gauge-fixing.h>
#include <qlat/hlbl-contract.h>
#include <qlat/qcd-prop.h>
#include <qlat/qcd.h>
#include <qlat/qlat.h>
#include <qlat/selected-shuffle.h>
#include <qlat/vector_utils/utils_check_fun.h>
#include <qlat/vector_utils/utils_construction.h>
#include <qlat/vector_utils/utils_io_vec.h>
#include <qlat/vector_utils/utils_read_txt.h>
#include <qlat/wilson-flow.h>

#include <cstdint>
#include <string>
#include <vector>

namespace qlat
{  //

namespace field_any_detail
{  //

template <typename Alias, typename M>
inline Alias& field_as(Field& f)
{
  return reinterpret_cast<Alias&>(f.as_typed<M>());
}

template <typename Alias, typename M>
inline const Alias& field_as(const Field& f)
{
  return reinterpret_cast<const Alias&>(f.as_typed<M>());
}

template <typename Alias, typename M>
inline Alias& sfield_as(SelectedField& sf)
{
  return reinterpret_cast<Alias&>(sf.as_typed<M>());
}

template <typename Alias, typename M>
inline const Alias& sfield_as(const SelectedField& sf)
{
  return reinterpret_cast<const Alias&>(sf.as_typed<M>());
}

template <typename Alias, typename M>
inline Alias& spoints_as(SelectedPoints& sp)
{
  return reinterpret_cast<Alias&>(sp.as_typed<M>());
}

template <typename Alias, typename M>
inline const Alias& spoints_as(const SelectedPoints& sp)
{
  return reinterpret_cast<const Alias&>(sp.as_typed<M>());
}

}  // namespace field_any_detail

template <typename M>
inline void py_refresh_expanded_field(qlat::FieldT<M>& f)
{
  qlat::refresh_expanded(f);
}
inline qlat::CommPlan py_make_comm_plan(const qlat::FieldT<int8_t>& marks)
{
  return qlat::make_comm_plan(*(const qlat::CommMarks*)&marks);
}
inline void py_set_rand_u1_src_psel(qlat::Propagator4d& prop,
                                    qlat::FieldT<qlat::ComplexD>& fu1,
                                    const qlat::PointsSelection& psel,
                                    const qlat::Geometry& geo,
                                    const qlat::RngState& rs)
{
  prop.init();
  fu1.init();
  qlat::set_rand_u1_src_psel(prop, *(qlat::FieldM<qlat::ComplexD, 1>*)&fu1,
                             psel, geo, rs);
}
inline void py_set_rand_u1_sol_psel(
    qlat::SelectedPointsT<qlat::WilsonMatrix>& sp_prop,
    const qlat::Propagator4d& prop, const qlat::FieldT<qlat::ComplexD>& fu1,
    const qlat::PointsSelection& psel)
{
  qlat::set_rand_u1_sol_psel(
      sp_prop, prop, *(const qlat::FieldM<qlat::ComplexD, 1>*)&fu1, psel);
}
inline void py_set_rand_u1_src_fsel(qlat::Propagator4d& prop,
                                    qlat::FieldT<qlat::ComplexD>& fu1,
                                    const qlat::FieldSelection& fsel,
                                    const qlat::RngState& rs)
{
  prop.init();
  fu1.init();
  qlat::set_rand_u1_src_fsel(prop, *(qlat::FieldM<qlat::ComplexD, 1>*)&fu1,
                             fsel, rs);
}
inline void py_set_rand_u1_sol_fsel(
    qlat::SelectedFieldT<qlat::WilsonMatrix>& sf_prop,
    const qlat::Propagator4d& prop, const qlat::FieldT<qlat::ComplexD>& fu1,
    const qlat::FieldSelection& fsel)
{
  qlat::set_rand_u1_sol_fsel(
      sf_prop, prop, *(const qlat::FieldM<qlat::ComplexD, 1>*)&fu1, fsel);
}
inline void py_twist_boundary_at_boundary(qlat::GaugeField& gf,
                                          const double lmom, const qlat::Int mu)
{
  qlat::twist_boundary_at_boundary(gf, lmom, mu);
}
inline std::vector<double> py_get_omega_fermion_action_re(
    const qlat::FermionAction& fa)
{
  std::vector<double> re(fa.bs.size());
  for (std::size_t i = 0; i < re.size(); ++i) {
    re[i] = (1.0 / (fa.bs[i] + fa.cs[i])).real();
  }
  return re;
}
inline std::vector<double> py_get_omega_fermion_action_im(
    const qlat::FermionAction& fa)
{
  std::vector<double> im(fa.bs.size());
  for (std::size_t i = 0; i < im.size(); ++i) {
    im[i] = (1.0 / (fa.bs[i] + fa.cs[i])).imag();
  }
  return im;
}
inline void py_set_stop_rsd_inverter_domain_wall(qlat::InverterDomainWall& inv,
                                                 const qlat::RealD stop_rsd)
{
  inv.stop_rsd() = stop_rsd;
}
inline void py_set_max_num_iter_inverter_domain_wall(
    qlat::InverterDomainWall& inv, const qlat::Long max_num_iter)
{
  inv.max_num_iter() = max_num_iter;
}
inline void py_set_max_mixed_precision_cycle_inverter_domain_wall(
    qlat::InverterDomainWall& inv, const qlat::Long max_mixed_precision_cycle)
{
  inv.max_mixed_precision_cycle() = max_mixed_precision_cycle;
}
inline void py_contract_chvp_16(qlat::FieldT<qlat::ComplexD>& chvp,
                                const qlat::Prop& prop1,
                                const qlat::Prop& prop2)
{
  qlat::contract_chvp_16(*(qlat::FieldM<qlat::ComplexD, 16>*)&chvp, prop1,
                         prop2);
}
inline double py_diff_gauge(qlat::GaugeField& g0, qlat::GaugeField& g1)
{
  return qlat::diff_gauge(g0, g1);
}
inline void py_diff_prop(qlat::Propagator4d& p0, qlat::Propagator4d& p1)
{
  qlat::diff_prop(p0, p1);
}
inline void py_load_gwu_link(const char* filename, qlat::GaugeField& gf,
                             const bool read)
{
  qlat::load_gwu_link(filename, gf, read);
}
inline void py_save_gwu_prop(const char* filename, qlat::Propagator4d& prop)
{
  qlat::save_gwu_prop(filename, prop);
}
inline void py_load_gwu_prop(const char* filename, qlat::Propagator4d& prop)
{
  qlat::load_gwu_prop(filename, prop);
}
inline void py_save_gwu_noiP(const char* filename, qlat::Propagator4d& prop)
{
  qlat::save_gwu_noiP(filename, prop);
}
inline void py_load_gwu_noiP(const char* filename, qlat::Propagator4d& prop)
{
  qlat::load_gwu_noiP(filename, prop);
}
inline void py_load_qlat_link(const std::string& filename, qlat::GaugeField& gf)
{
  qlat::load_qlat_link(filename, gf);
}
inline void py_save_qlat_link(const std::string& filename, qlat::GaugeField& gf)
{
  qlat::save_qlat_link(filename, gf);
}
inline void py_random_point_src(qlat::Propagator4d& prop, const qlat::Int seed)
{
  qlat::random_point_src(prop, seed);
}
inline void py_make_point_prop(qlat::Propagator4d& prop,
                               const qlat::Coordinate& sp)
{
  qlat::make_point_prop(prop, sp);
}
inline void py_make_volume_src(qlat::Propagator4d& src, const qlat::Int seed,
                               const qlat::Int mix_color,
                               const qlat::Int mix_spin, const qlat::Int tini)
{
  qlat::make_volume_src(src, seed, mix_color, mix_spin, tini);
}
inline void py_local_sequential_source(qlat::Propagator4d& res,
                                       qlat::Propagator4d& src,
                                       const qlat::vector<qlat::Int>& tseq,
                                       const qlat::Int gammai)
{
  qlat::local_sequential_source(res, src, tseq, gammai);
}
inline void py_meson_corrE(qlat::Propagator4d& p1, qlat::Propagator4d& p2,
                           const qlat::Int ga, const qlat::Int gb,
                           const std::string& filename,
                           const qlat::Coordinate& mom, const qlat::Int invmode,
                           const qlat::Int tini, const std::string& info,
                           const qlat::Int shift_end)
{
  qlat::meson_corrE(p1, p2, ga, gb, filename, mom, invmode, tini, info,
                    shift_end);
}
inline void py_prop4d_conj(qlat::Propagator4d& prop, const qlat::Int rotate)
{
  qlat::prop4d_conj(prop, rotate);
}
inline void py_prop4d_src_gamma(qlat::Propagator4d& src, const qlat::Int g0,
                                const qlat::Int Conj)
{
  qlat::ga_matrices_cps ga_cps;
  std::vector<qlat::ga_M> gL;
  gL.resize(16);
  {
    qlat::Int o = 0;
    for (qlat::Int i = 0; i < 6; i++) {
      gL[o] = ga_cps.ga[0][i];
      o += 1;
    }
    for (qlat::Int i = 2; i < 6; i++) {
      gL[o] = ga_cps.ga[1][i];
      o += 1;
    }
    for (qlat::Int i = 3; i < 6; i++) {
      gL[o] = ga_cps.ga[2][i];
      o += 1;
    }
    for (qlat::Int i = 4; i < 6; i++) {
      gL[o] = ga_cps.ga[3][i];
      o += 1;
    }
    for (qlat::Int i = 5; i < 6; i++) {
      gL[o] = ga_cps.ga[4][i];
      o += 1;
    }
  }
  qlat::prop4d_src_gamma(src, gL[g0], Conj);
}
inline void py_prop4d_sink_gamma(qlat::Propagator4d& src, const qlat::Int g0,
                                 const qlat::Int Conj)
{
  qlat::ga_matrices_cps ga_cps;
  std::vector<qlat::ga_M> gL;
  gL.resize(16);
  {
    qlat::Int o = 0;
    for (qlat::Int i = 0; i < 6; i++) {
      gL[o] = ga_cps.ga[0][i];
      o += 1;
    }
    for (qlat::Int i = 2; i < 6; i++) {
      gL[o] = ga_cps.ga[1][i];
      o += 1;
    }
    for (qlat::Int i = 3; i < 6; i++) {
      gL[o] = ga_cps.ga[2][i];
      o += 1;
    }
    for (qlat::Int i = 4; i < 6; i++) {
      gL[o] = ga_cps.ga[3][i];
      o += 1;
    }
    for (qlat::Int i = 5; i < 6; i++) {
      gL[o] = ga_cps.ga[4][i];
      o += 1;
    }
  }
  qlat::prop4d_sink_gamma(src, gL[g0], Conj);
}
inline void py_set_marks_field_all(qlat::FieldT<int8_t>& marks,
                                   const qlat::Geometry& geo,
                                   const qlat::Int multiplicity,
                                   const std::string& tag)
{
  qlat::set_marks_field_all(*(qlat::CommMarks*)&marks, geo, multiplicity, tag);
}
template <typename M>
inline void py_fft_complex_fields(
    std::vector<qlat::HandleGeneric<qlat::FieldT<M>>>& vec,
    const std::vector<int>& fft_dirs, const std::vector<int>& fft_is_forwards,
    const qlat::Int mode_fft)
{
  std::vector<bool> forwards(fft_is_forwards.size());
  for (std::size_t i = 0; i < fft_is_forwards.size(); ++i) {
    forwards[i] = (fft_is_forwards[i] != 0);
  }
  qlat::fft_complex_fields(vec, fft_dirs, forwards, mode_fft);
}
template <typename M>
inline void py_field_iadd(qlat::FieldT<M>& f0, const qlat::FieldT<M>& f1)
{
  f0 += f1;
}
template <typename M>
inline void py_field_isub(qlat::FieldT<M>& f0, const qlat::FieldT<M>& f1)
{
  f0 -= f1;
}
template <typename M>
inline void py_field_imul_double(qlat::FieldT<M>& f, const qlat::RealD factor)
{
  f *= factor;
}
template <typename M>
inline void py_field_imul_complex(qlat::FieldT<M>& f,
                                  const qlat::ComplexD& factor)
{
  f *= factor;
}
template <typename M>
inline void py_field_imul_real_field(qlat::FieldT<M>& f,
                                     const qlat::FieldT<qlat::RealD>& f1)
{
  f *= f1;
}
template <typename M>
inline void py_field_imul_complex_field(qlat::FieldT<M>& f,
                                        const qlat::FieldT<qlat::ComplexD>& f1)
{
  f *= f1;
}
template <typename M>
inline void py_sfield_isub(qlat::SelectedFieldT<M>& f0,
                           const qlat::SelectedFieldT<M>& f1)
{
  f0 -= f1;
}
template <typename M>
inline void py_sfield_iadd(qlat::SelectedFieldT<M>& f0,
                           const qlat::SelectedFieldT<M>& f1)
{
  f0 += f1;
}
template <typename M>
inline void py_sfield_imul_double(qlat::SelectedFieldT<M>& f,
                                  const qlat::RealD factor)
{
  f *= factor;
}
template <typename M>
inline void py_set_phase_field(qlat::FieldT<M>& f,
                               const qlat::CoordinateD& lmom)
{
  qlat::set_phase_field(*(qlat::FieldM<M, 1>*)&f, lmom);
}

inline void set_field_m(Field& f, const Field& f1, const Int m, const Int m1,
                        const Int sizeof_m)
{
  set_field_m(f.as_typed<Char>(), f1.as_typed<Char>(), m, m1, sizeof_m);
}

inline void set_xg_field(Field& f, const Geometry& geo)
{
  set_xg_field(f.as_typed<Int>(), geo);
}

inline void set_sqrt_field(Field& f, const Field& f1)
{
  set_sqrt_field(f.as_typed<RealD>(), f1.as_typed<RealD>());
}

inline CommPlan py_make_comm_plan(const Field& marks)
{
  return py_make_comm_plan(marks.as_typed<Char>());
}

inline void mk_field_selection(Field& f_rank, const Geometry& geo,
                               const int64_t val)
{
  mk_field_selection(field_any_detail::field_as<FieldRank, Long>(f_rank), geo,
                     val);
}

inline void mk_field_selection(Field& f_rank, const Coordinate& total_site,
                               const Long n_per_tslice, const RngState& rs)
{
  mk_field_selection(field_any_detail::field_as<FieldRank, Long>(f_rank),
                     total_site, n_per_tslice, rs);
}

inline void add_field_selection(Field& f_rank, const PointsSelection& psel,
                                const Long rank_psel)
{
  add_field_selection(field_any_detail::field_as<FieldRank, Long>(f_rank), psel,
                      rank_psel);
}

inline void add_field_selection(Field& f_rank, const FieldSelection& fsel)
{
  add_field_selection(field_any_detail::field_as<FieldRank, Long>(f_rank),
                      fsel);
}

inline void shuffle_selected_points_char(SelectedPoints& spc,
                                         const SelectedPoints& spc0,
                                         const SelectedShufflePlan& ssp)
{
  shuffle_selected_points_char(spc.as_typed<Char>(), spc0.as_typed<Char>(),
                               ssp);
}

inline void shuffle_selected_points_back_char(SelectedPoints& spc,
                                              const SelectedPoints& spc0,
                                              const SelectedShufflePlan& ssp)
{
  shuffle_selected_points_back_char(spc.as_typed<Char>(), spc0.as_typed<Char>(),
                                    ssp);
}

inline void set_sqrt_field(SelectedPoints& sp, const SelectedPoints& sp1)
{
  set_sqrt_field(sp.as_typed<RealD>(), sp1.as_typed<RealD>());
}

inline void set_sqrt_field(SelectedField& f, const SelectedField& f1)
{
  set_sqrt_field(f.as_typed<RealD>(), f1.as_typed<RealD>());
}

inline void set_wall_src(Field& prop, const Geometry& geo_input,
                         const Int tslice, const CoordinateD& lmom)
{
  set_wall_src(field_any_detail::field_as<Prop, WilsonMatrix>(prop), geo_input,
               tslice, lmom);
}

inline void set_point_src(Field& prop, const Geometry& geo_input,
                          const Coordinate& xg, const ComplexD& value)
{
  set_point_src(field_any_detail::field_as<Prop, WilsonMatrix>(prop), geo_input,
                xg, value);
}

inline void set_rand_vol_u1(Field& fu1, const Geometry& geo_input,
                            const Int multiplicity, const RngState& rs)
{
  set_rand_vol_u1(fu1.as_typed<ComplexD>(), geo_input, multiplicity, rs);
}

inline void set_rand_vol_u1_src(Field& prop, const Field& fu1)
{
  set_rand_vol_u1_src(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                      fu1.as_typed<ComplexD>());
}

inline void free_invert(Field& p_sol, const Field& p_src, const RealD mass,
                        const RealD m5, const CoordinateD& momtwist)
{
  if (p_sol.elem_type == DataType::WilsonMatrix) {
    free_invert(field_any_detail::field_as<Prop, WilsonMatrix>(p_sol),
                field_any_detail::field_as<Prop, WilsonMatrix>(p_src), mass, m5,
                momtwist);
    return;
  }
  if (p_sol.elem_type == DataType::SpinMatrix) {
    free_invert(field_any_detail::field_as<SpinProp, SpinMatrix>(p_sol),
                const_cast<SpinProp&>(
                    field_any_detail::field_as<SpinProp, SpinMatrix>(p_src)),
                mass, m5, momtwist);
    return;
  }
  qerr("free_invert: unsupported element type");
}

inline void free_mom_invert(Field& p_sol, const Field& p_src, const RealD mass,
                            const RealD m5, const CoordinateD& momtwist)
{
  if (p_sol.elem_type == DataType::WilsonMatrix) {
    free_mom_invert(field_any_detail::field_as<Prop, WilsonMatrix>(p_sol),
                    field_any_detail::field_as<Prop, WilsonMatrix>(p_src), mass,
                    m5, momtwist);
    return;
  }
  if (p_sol.elem_type == DataType::SpinMatrix) {
    free_mom_invert(
        field_any_detail::field_as<SpinProp, SpinMatrix>(p_sol),
        const_cast<SpinProp&>(
            field_any_detail::field_as<SpinProp, SpinMatrix>(p_src)),
        mass, m5, momtwist);
    return;
  }
  qerr("free_mom_invert: unsupported element type");
}

inline void convert_wm_from_mspincolor(Field& prop_wm, const Field& prop_msc)
{
  convert_wm_from_mspincolor(
      field_any_detail::field_as<Prop, WilsonMatrix>(prop_wm),
      field_any_detail::field_as<Prop, WilsonMatrix>(prop_msc));
}

inline void convert_mspincolor_from_wm(Field& prop_msc, const Field& prop_wm)
{
  convert_mspincolor_from_wm(
      field_any_detail::field_as<Prop, WilsonMatrix>(prop_msc),
      field_any_detail::field_as<Prop, WilsonMatrix>(prop_wm));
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

inline void py_set_rand_u1_src_psel(Field& prop, Field& fu1,
                                    const PointsSelection& psel,
                                    const Geometry& geo, const RngState& rs)
{
  py_set_rand_u1_src_psel(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                          fu1.as_typed<ComplexD>(), psel, geo, rs);
}

inline void py_set_rand_u1_sol_psel(SelectedPoints& sp_prop, const Field& prop,
                                    const Field& fu1,
                                    const PointsSelection& psel)
{
  py_set_rand_u1_sol_psel(
      field_any_detail::spoints_as<PselProp, WilsonMatrix>(sp_prop),
      field_any_detail::field_as<Prop, WilsonMatrix>(prop),
      fu1.as_typed<ComplexD>(), psel);
}

inline void py_set_rand_u1_src_fsel(Field& prop, Field& fu1,
                                    const FieldSelection& fsel,
                                    const RngState& rs)
{
  py_set_rand_u1_src_fsel(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                          fu1.as_typed<ComplexD>(), fsel, rs);
}

inline void py_set_rand_u1_sol_fsel(SelectedField& sf_prop, const Field& prop,
                                    const Field& fu1,
                                    const FieldSelection& fsel)
{
  py_set_rand_u1_sol_fsel(
      field_any_detail::sfield_as<SelProp, WilsonMatrix>(sf_prop),
      field_any_detail::field_as<Prop, WilsonMatrix>(prop),
      fu1.as_typed<ComplexD>(), fsel);
}

inline void gf_ape_smear(Field& gf, const Field& gf0, const RealD alpha,
                         const Long num_step)
{
  gf_ape_smear(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
               field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), alpha,
               num_step);
}

inline void gf_su_projection(Field& gf, const RealD tolerance)
{
  gf_su_projection(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                   tolerance);
}

inline void gf_ape_smear_no_proj_rescaling(Field& gf, const Field& gf0,
                                           const RealD alpha,
                                           const Long num_step)
{
  gf_ape_smear_no_proj_rescaling(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), alpha,
      num_step);
}

inline void gf_ape_smear_no_proj(Field& gf, const Field& gf0, const RealD alpha,
                                 const Long num_step,
                                 const RealD& accumulated_alpha)
{
  gf_ape_smear_no_proj(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                       alpha, num_step, accumulated_alpha);
}

inline void gf_ape_smear_spatial(Field& gf, const Field& gf0, const RealD alpha,
                                 const Long num_step)
{
  gf_ape_smear_spatial(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                       alpha, num_step);
}

inline void gf_hyp_smear(Field& gf, const Field& gf0, const RealD alpha1,
                         const RealD alpha2, const RealD alpha3,
                         const Long num_step)
{
  gf_hyp_smear(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
               field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), alpha1,
               alpha2, alpha3, num_step);
}

inline void prop_smear(Field& prop, const Field& gf, const RealD coef,
                       const Int num_step, const CoordinateD& mom,
                       const bool smear_in_time_dir)
{
  prop_smear(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
             field_any_detail::field_as<GaugeField, ColorMatrix>(gf), coef,
             num_step, mom, smear_in_time_dir);
}

inline void gf_reduce_half(Field& hgf, const Field& gf)
{
  gf_reduce_half(field_any_detail::field_as<GaugeField, ColorMatrix>(hgf),
                 field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void prop_smear_qlat_convention(Field& prop, const Field& gf,
                                       const RealD coef, const Int num_step,
                                       const CoordinateD& mom,
                                       const bool smear_in_time_dir,
                                       const Int mode)
{
  prop_smear_qlat_convention(
      field_any_detail::field_as<Prop, WilsonMatrix>(prop),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), coef, num_step,
      mom, smear_in_time_dir, mode);
}

inline RealD gf_avg_plaq(const Field& gf)
{
  return gf_avg_plaq(field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline RealD gf_avg_spatial_plaq(const Field& gf)
{
  return gf_avg_spatial_plaq(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline RealD gf_avg_link_trace(const Field& gf)
{
  return gf_avg_link_trace(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void gf_plaq_field(Field& f_plaq, const Field& gf)
{
  gf_plaq_field(f_plaq.as_typed<RealD>(),
                field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline RealD gf_local_avg_plaq(const Field& gf, const Coordinate& block_site)
{
  return gf_local_avg_plaq(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), block_site);
}

inline void unitarize(Field& gf) { unitarize(gf.as_typed<ColorMatrix>()); }

inline void make_tr_less_anti_herm_matrix(Field& fc)
{
  make_tr_less_anti_herm_matrix(fc.as_typed<ColorMatrix>());
}

inline Long save_gauge_transform_cps(const Field& gt, const std::string& path)
{
  return save_gauge_transform_cps(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), path);
}

inline Long load_gauge_transform_cps(Field& gt, const std::string& path)
{
  return load_gauge_transform_cps(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), path);
}

inline void twist_boundary_at_boundary(Field& gf, const RealD lmom,
                                       const Int mu)
{
  twist_boundary_at_boundary(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), lmom, mu);
}

inline void py_twist_boundary_at_boundary(Field& gf, const RealD lmom,
                                          const Int mu)
{
  py_twist_boundary_at_boundary(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), lmom, mu);
}

inline void set_left_expanded_gauge_field(Field& gf1, const Field& gf)
{
  set_left_expanded_gauge_field(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf1),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline ColorMatrix gf_avg_wilson_loop(const Field& gf, const Int l, const Int t)
{
  return gf_avg_wilson_loop(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), l, t);
}

inline void set_g_rand_color_matrix_field(Field& fc, const RngState& rs,
                                          const RealD sigma, const Int n_step)
{
  set_g_rand_color_matrix_field(fc.as_typed<ColorMatrix>(), rs, sigma, n_step);
}

inline void gf_wilson_line_no_comm(Field& wilson_line_field,
                                   const Int wilson_line_field_m,
                                   const Field& gf_ext,
                                   const std::vector<Int>& path)
{
  gf_wilson_line_no_comm(
      wilson_line_field.as_typed<ColorMatrix>(), wilson_line_field_m,
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf_ext), path);
}

inline void gf_wilson_line_no_comm(Field& wilson_line_field,
                                   const Int wilson_line_field_m,
                                   const Field& gf_ext,
                                   const std::vector<Int>& path,
                                   const std::vector<Int>& path_n)
{
  gf_wilson_line_no_comm(
      wilson_line_field.as_typed<ColorMatrix>(), wilson_line_field_m,
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf_ext), path,
      path_n);
}

inline void gt_apply_gauge_transformation(Field& gt0, const Field& gt1)
{
  gt_apply_gauge_transformation(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt1));
}

inline void gt_apply_gauge_transformation(Field& gt, const Field& gt0,
                                          const Field& gt1)
{
  gt_apply_gauge_transformation(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt1));
}

inline void gf_apply_gauge_transformation(Field& gf, const Field& gf0,
                                          const Field& gt, const bool is_dagger)
{
  gf_apply_gauge_transformation(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), is_dagger);
}

inline void gt_invert(Field& gt, const Field& gt0)
{
  gt_invert(field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt),
            field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt0));
}

inline void ff_apply_gauge_transformation(Field& ff, const Field& ff0,
                                          const Field& gt)
{
  ff_apply_gauge_transformation(
      field_any_detail::field_as<FermionField4d, WilsonVector>(ff),
      field_any_detail::field_as<FermionField4d, WilsonVector>(ff0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt));
}

inline void prop_apply_gauge_transformation(Field& prop, const Field& prop0,
                                            const Field& gt)
{
  prop_apply_gauge_transformation(
      field_any_detail::field_as<Prop, WilsonMatrix>(prop),
      field_any_detail::field_as<Prop, WilsonMatrix>(prop0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt));
}

inline void prop_apply_gauge_transformation(SelectedField& prop,
                                            const SelectedField& prop0,
                                            const Field& gt,
                                            const FieldSelection& fsel)
{
  prop_apply_gauge_transformation(
      prop.as_typed<WilsonMatrix>(), prop0.as_typed<WilsonMatrix>(),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), fsel);
}

inline void prop_apply_gauge_transformation(SelectedPoints& prop,
                                            const SelectedPoints& prop0,
                                            const Field& gt,
                                            const PointsSelection& psel)
{
  prop_apply_gauge_transformation(
      prop.as_typed<WilsonMatrix>(), prop0.as_typed<WilsonMatrix>(),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), psel);
}

inline void set_rand_gauge_momentum(Field& gm, const RealD sigma,
                                    const RngState& rs)
{
  set_rand_gauge_momentum(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm), sigma, rs);
}

inline void set_rand_gauge_momentum(Field& gm, const Field& mf,
                                    const RngState& rs)
{
  set_rand_gauge_momentum(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
      mf.as_typed<RealD>(), rs);
}

inline RealD gm_hamilton_node(const Field& gm)
{
  return gm_hamilton_node(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm));
}

inline RealD gm_hamilton_node(const Field& gm, const Field& mf)
{
  return gm_hamilton_node(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
      mf.as_typed<RealD>());
}

inline RealD gf_hamilton_node(const Field& gf, const GaugeAction& ga)
{
  return gf_hamilton_node(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), ga);
}

inline RealD gf_hamilton(const Field& gf, const GaugeAction& ga)
{
  return gf_hamilton(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                     ga);
}

inline void gf_evolve(Field& gf, const Field& gm, const RealD step_size)
{
  gf_evolve(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
            field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
            step_size);
}

inline void gf_evolve_dual(Field& gf, const Field& gm_dual,
                           const RealD step_size)
{
  gf_evolve_dual(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_dual),
      step_size);
}

inline void gf_evolve(Field& gf, const Field& gm, const Field& mf,
                      const RealD step_size)
{
  gf_evolve(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
            field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
            mf.as_typed<RealD>(), step_size);
}

inline void gf_evolve_dual(Field& gf, const Field& gm_dual,
                           const Field& mf_dual, const RealD step_size)
{
  gf_evolve_dual(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_dual),
      mf_dual.as_typed<RealD>(), step_size);
}

inline void field_color_matrix_exp(Field& fc, const Field& fc1,
                                   const ComplexD coef)
{
  field_color_matrix_exp(fc.as_typed<ColorMatrix>(),
                         fc1.as_typed<ColorMatrix>(), coef);
}

inline void field_color_matrix_mul(Field& fc, const Field& fc1,
                                   const Field& fc2)
{
  field_color_matrix_mul(fc.as_typed<ColorMatrix>(),
                         fc1.as_typed<ColorMatrix>(),
                         fc2.as_typed<ColorMatrix>());
}

inline void set_gm_force(Field& gm_force, const Field& gf,
                         const GaugeAction& ga)
{
  set_gm_force(field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force),
               field_any_detail::field_as<GaugeField, ColorMatrix>(gf), ga);
}

inline void gm_apply_gauge_transformation(Field& gm, const Field& gm0,
                                          const Field& gt, const bool is_dagger)
{
  gm_apply_gauge_transformation(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm0),
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt), is_dagger);
}

inline void set_gm_force_dual(Field& gm_force_dual, const Field& gf,
                              const Field& gm_force)
{
  set_gm_force_dual(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force_dual),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force));
}

inline RealD project_gauge_transform(Field& gm, Field& gm_dual, const Field& mf,
                                     const Field& mf_dual)
{
  return project_gauge_transform(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_dual),
      mf.as_typed<RealD>(), mf_dual.as_typed<RealD>());
}

inline void set_gauge_transform_momentum(Field& gm, Field& gm_dual,
                                         const Field& gtm)
{
  set_gauge_transform_momentum(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_dual),
      gtm.as_typed<ColorMatrix>());
}

inline void dot_gauge_momentum(Field& f, const Field& gm1, const Field& gm2)
{
  dot_gauge_momentum(
      f.as_typed<RealD>(),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm1),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm2));
}

inline void set_anti_hermitian_matrix_from_basis(Field& fc, const Field& basis)
{
  set_anti_hermitian_matrix_from_basis(fc.as_typed<ColorMatrix>(),
                                       basis.as_typed<RealD>());
}

inline void set_basis_from_anti_hermitian_matrix(Field& basis, const Field& fc)
{
  set_basis_from_anti_hermitian_matrix(basis.as_typed<RealD>(),
                                       fc.as_typed<ColorMatrix>());
}

inline ShuffledBitSet mk_shuffled_bitset(const Field& f_rank,
                                         const Coordinate& new_size_node)
{
  return mk_shuffled_bitset(field_any_detail::field_as<FieldRank, Long>(f_rank),
                            new_size_node);
}

inline ShuffledBitSet mk_shuffled_bitset(const Field& f_rank,
                                         const PointsSelection& xgs,
                                         const Coordinate& new_size_node)
{
  return mk_shuffled_bitset(field_any_detail::field_as<FieldRank, Long>(f_rank),
                            xgs, new_size_node);
}

inline void set_wilson_flow_z(Field& z, const Field& gf, const RealD c1)
{
  set_wilson_flow_z(field_any_detail::field_as<GaugeMomentum, ColorMatrix>(z),
                    field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                    c1);
}

inline void gf_wilson_flow_step_euler(Field& gf, const Field& gf0,
                                      const RealD epsilon, const RealD c1)
{
  gf_wilson_flow_step_euler(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), epsilon, c1);
}

inline void gf_wilson_flow_step(Field& gf, const Field& gf0,
                                const RealD epsilon, const RealD c1)
{
  gf_wilson_flow_step(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                      epsilon, c1);
}

inline void gf_energy_density_dir_field(Field& fd, const Field& gf)
{
  gf_energy_density_dir_field(
      fd.as_typed<RealD>(),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void gf_energy_density_field(Field& fd, const Field& gf)
{
  gf_energy_density_field(
      fd.as_typed<RealD>(),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline RealD gf_energy_density(const Field& gf)
{
  return gf_energy_density(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void set_plaq_flow_z(Field& z, const Field& gf, const Field& plaq_factor)
{
  set_plaq_flow_z(field_any_detail::field_as<GaugeMomentum, ColorMatrix>(z),
                  field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                  plaq_factor.as_typed<RealD>());
}

inline void gf_stout_smear(Field& gf, const Field& gf0, const RealD step_size,
                           const Long num_step)
{
  gf_stout_smear(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                 field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                 step_size, num_step);
}

inline void gf_stout_smear_block(Field& gf, const Field& gf0,
                                 const Coordinate& block_site,
                                 const RealD step_size, const Long num_step)
{
  gf_stout_smear_block(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                       block_site, step_size, num_step);
}

inline void gf_stout_smear_local(Field& gf, const Field& gf0,
                                 const Coordinate& block_site,
                                 const RealD step_size, const Long num_step)
{
  gf_stout_smear_local(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(gf0),
                       block_site, step_size, num_step);
}

inline void set_local_tree_gauge_f_dir(Field& f_dir, const Geometry& geo,
                                       const Coordinate& block_site,
                                       const bool is_uniform,
                                       const RngState& rs)
{
  set_local_tree_gauge_f_dir(f_dir.as_typed<Int>(), geo, block_site, is_uniform,
                             rs);
}

inline void gt_local_tree_gauge(Field& gt_inv, const Field& gf,
                                const Field& f_dir, const Int num_step)
{
  gt_local_tree_gauge(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt_inv),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
      f_dir.as_typed<Int>(), num_step);
}

inline RealD topology_charge_5(const Field& gf)
{
  return topology_charge_5(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void clf_plaq_action_density_field(Field& topf, const Field& gf)
{
  clf_plaq_action_density_field(
      topf.as_typed<RealD>(),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void clf_spatial_plaq_action_density_field(Field& topf, const Field& gf)
{
  clf_spatial_plaq_action_density_field(
      topf.as_typed<RealD>(),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void clf_topology_field(Field& topf, const Field& gf)
{
  clf_topology_field(topf.as_typed<RealD>(),
                     field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void clf_topology_field_5(Field& topf, const Field& gf)
{
  clf_topology_field_5(topf.as_typed<RealD>(),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void clf_topology_field_5_terms(Field& topf, const Field& gf)
{
  clf_topology_field_5_terms(
      topf.as_typed<RealD>(),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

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
  invert_qed(field_any_detail::field_as<SpinProp, SpinMatrix>(sp_sol),
             const_cast<SpinProp&>(
                 field_any_detail::field_as<SpinProp, SpinMatrix>(sp_src)),
             gf1.as_typed<ComplexD>(), mass, m5, ls, t_wick_phase_factor_vec,
             is_dagger, stop_rsd, max_num_iter);
}

inline Long invert_dwf_qed(Field& f_out4d, const Field& f_in4d,
                           const Field& gf1, const RealD mass, const RealD m5,
                           const Int ls,
                           const vector<ComplexD>& t_wick_phase_factor_vec,
                           const bool is_dagger, const RealD stop_rsd,
                           const Long max_num_iter)
{
  return invert_dwf_qed(f_out4d.as_typed<ComplexD>(),
                        f_in4d.as_typed<ComplexD>(), gf1.as_typed<ComplexD>(),
                        mass, m5, ls, t_wick_phase_factor_vec, is_dagger,
                        stop_rsd, max_num_iter);
}

inline Long cg_with_m_dwf_qed(Field& f_out5d, const Field& f_in5d,
                              const Field& gf1, const RealD mass,
                              const RealD m5, const Int ls,
                              const vector<ComplexD>& t_wick_phase_factor_vec,
                              const bool is_dagger, const RealD stop_rsd,
                              const Long max_num_iter)
{
  return cg_with_m_dwf_qed(
      f_out5d.as_typed<ComplexD>(), f_in5d.as_typed<ComplexD>(),
      gf1.as_typed<ComplexD>(), mass, m5, ls, t_wick_phase_factor_vec,
      is_dagger, stop_rsd, max_num_iter);
}

inline void multiply_m_dwf_qed(Field& f_out, const Field& f_in,
                               const Field& gf1, const RealD mass,
                               const RealD m5, const Int ls,
                               const vector<ComplexD>& t_wick_phase_factor_vec,
                               const bool is_dagger)
{
  multiply_m_dwf_qed(f_out.as_typed<ComplexD>(), f_in.as_typed<ComplexD>(),
                     gf1.as_typed<ComplexD>(), mass, m5, ls,
                     t_wick_phase_factor_vec, is_dagger);
}

inline void gf_flow(Field& gf, const Field& gf0, const FlowInfo& fi)
{
  gf_flow(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
          field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), fi);
}

inline void gf_flow_inv(Field& gf, const Field& gf1, const FlowInfo& fi)
{
  gf_flow_inv(field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
              field_any_detail::field_as<GaugeField, ColorMatrix>(gf1), fi);
}

inline RealD gf_hamilton_flowed_node(const Field& gf0, const GaugeAction& ga,
                                     const FlowInfo& fi)
{
  return gf_hamilton_flowed_node(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), ga, fi);
}

inline void set_gm_force_flowed(Field& gm_force, const Field& gf0,
                                const GaugeAction& ga, const FlowInfo& fi)
{
  set_gm_force_flowed(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), ga, fi);
}

inline void set_gm_force_flowed_no_det(Field& gm_force,
                                       const Field& gm_force_pre,
                                       const Field& gf0, const FlowInfo& fi)
{
  set_gm_force_flowed_no_det(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force),
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force_pre),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf0), fi);
}

inline void setup_inverter(InverterDomainWall& inv, const Field& gf,
                           const FermionAction& fa)
{
  setup_inverter(inv, field_any_detail::field_as<GaugeField, ColorMatrix>(gf),
                 fa);
}

inline void display_gm_force_magnitudes(const Field& gm_force,
                                        const Int n_elems)
{
  display_gm_force_magnitudes(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force),
      n_elems);
}

inline std::vector<RealD> get_gm_force_magnitudes(const Field& gm_force,
                                                  const Int n_elems)
{
  return get_gm_force_magnitudes(
      field_any_detail::field_as<GaugeMomentum, ColorMatrix>(gm_force),
      n_elems);
}

inline void display_gauge_field_info_table_with_wilson_flow(
    const std::string& fn_gf_info, const std::string& fn_wilson_flow_energy,
    const Field& gf, const RealD flow_time, const Int flow_steps,
    const Int steps, const RealD c1)
{
  display_gauge_field_info_table_with_wilson_flow(
      fn_gf_info, fn_wilson_flow_energy,
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), flow_time,
      flow_steps, steps, c1);
}

inline void contract_pion(LatData& ld, const Field& prop, const Int tslice_src)
{
  contract_pion(ld, field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                tslice_src);
}

inline void contract_pion(LatData& ld, const SelectedField& prop,
                          const Int tslice_src, const FieldSelection& fsel)
{
  contract_pion(ld, field_any_detail::sfield_as<SelProp, WilsonMatrix>(prop),
                tslice_src, fsel);
}

inline void contract_chvp3(LatData& ld, const SelectedField& prop1,
                           const SelectedField& prop2, const Int tslice_src,
                           const FieldSelection& fsel)
{
  contract_chvp3(ld, field_any_detail::sfield_as<SelProp, WilsonMatrix>(prop1),
                 field_any_detail::sfield_as<SelProp, WilsonMatrix>(prop2),
                 tslice_src, fsel);
}

inline void py_contract_chvp_16(Field& chvp, const Field& prop1,
                                const Field& prop2)
{
  py_contract_chvp_16(chvp.as_typed<ComplexD>(),
                      field_any_detail::field_as<Prop, WilsonMatrix>(prop1),
                      field_any_detail::field_as<Prop, WilsonMatrix>(prop2));
}

inline RealD py_diff_gauge(Field& g0, Field& g1)
{
  return py_diff_gauge(field_any_detail::field_as<GaugeField, ColorMatrix>(g0),
                       field_any_detail::field_as<GaugeField, ColorMatrix>(g1));
}

inline void py_diff_prop(Field& p0, Field& p1)
{
  py_diff_prop(field_any_detail::field_as<Prop, WilsonMatrix>(p0),
               field_any_detail::field_as<Prop, WilsonMatrix>(p1));
}

inline void py_load_gwu_link(const char* filename, Field& gf, const bool read)
{
  py_load_gwu_link(
      filename, field_any_detail::field_as<GaugeField, ColorMatrix>(gf), read);
}

inline void py_save_gwu_prop(const char* filename, Field& prop)
{
  py_save_gwu_prop(filename,
                   field_any_detail::field_as<Prop, WilsonMatrix>(prop));
}

inline void py_load_gwu_prop(const char* filename, Field& prop)
{
  py_load_gwu_prop(filename,
                   field_any_detail::field_as<Prop, WilsonMatrix>(prop));
}

inline void py_save_gwu_noiP(const char* filename, Field& prop)
{
  py_save_gwu_noiP(filename,
                   field_any_detail::field_as<Prop, WilsonMatrix>(prop));
}

inline void py_load_gwu_noiP(const char* filename, Field& prop)
{
  py_load_gwu_noiP(filename,
                   field_any_detail::field_as<Prop, WilsonMatrix>(prop));
}

inline void py_load_qlat_link(const std::string& filename, Field& gf)
{
  py_load_qlat_link(filename,
                    field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void py_save_qlat_link(const std::string& filename, Field& gf)
{
  py_save_qlat_link(filename,
                    field_any_detail::field_as<GaugeField, ColorMatrix>(gf));
}

inline void py_random_point_src(Field& prop, const Int seed)
{
  py_random_point_src(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                      seed);
}

inline void py_make_point_prop(Field& prop, const Coordinate& sp)
{
  py_make_point_prop(field_any_detail::field_as<Prop, WilsonMatrix>(prop), sp);
}

inline void py_make_volume_src(Field& src, const Int seed, const Int mix_color,
                               const Int mix_spin, const Int tini)
{
  py_make_volume_src(field_any_detail::field_as<Prop, WilsonMatrix>(src), seed,
                     mix_color, mix_spin, tini);
}

inline void py_local_sequential_source(Field& res, Field& src,
                                       const vector<Int>& tseq,
                                       const Int gammai)
{
  py_local_sequential_source(
      field_any_detail::field_as<Prop, WilsonMatrix>(res),
      field_any_detail::field_as<Prop, WilsonMatrix>(src), tseq, gammai);
}

inline void py_meson_corrE(Field& p1, Field& p2, const Int ga, const Int gb,
                           const std::string& filename, const Coordinate& mom,
                           const Int invmode, const Int tini,
                           const std::string& info, const Int shift_end)
{
  py_meson_corrE(field_any_detail::field_as<Prop, WilsonMatrix>(p1),
                 field_any_detail::field_as<Prop, WilsonMatrix>(p2), ga, gb,
                 filename, mom, invmode, tini, info, shift_end);
}

inline void py_prop4d_conj(Field& prop, const Int rotate)
{
  py_prop4d_conj(field_any_detail::field_as<Prop, WilsonMatrix>(prop), rotate);
}

inline void py_prop4d_src_gamma(Field& src, const Int g0, const Int Conj)
{
  py_prop4d_src_gamma(field_any_detail::field_as<Prop, WilsonMatrix>(src), g0,
                      Conj);
}

inline void py_prop4d_sink_gamma(Field& src, const Int g0, const Int Conj)
{
  py_prop4d_sink_gamma(field_any_detail::field_as<Prop, WilsonMatrix>(src), g0,
                       Conj);
}

inline void py_set_marks_field_all(Field& marks, const Geometry& geo,
                                   const Int multiplicity,
                                   const std::string& tag)
{
  py_set_marks_field_all(marks.as_typed<Char>(), geo, multiplicity, tag);
}

inline Int bcast(SelectedPoints& sp, const Int root)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::RealD: {
      using M = RealD;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::RealF: {
      using M = RealF;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::Long: {
      using M = Long;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::Int: {
      using M = Int;
      return bcast(sp.as_typed<M>(), root);
    }
    case DataType::Char: {
      using M = Char;
      return bcast(sp.as_typed<M>(), root);
    }
    default:
      qerr("bcast: unsupported Field element type");
      return Int();
  }
}

inline void set_zero(Field& x)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_zero(x.as_typed<M>());
      break;
    }
    default:
      qerr("set_zero: unsupported Field element type");
      break;
  }
}

inline void set_unit(Field& f, const ComplexD& coef)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_unit(f.as_typed<M>(), coef);
      break;
    }
    default:
      qerr("set_unit: unsupported Field element type");
      break;
  }
}

inline void assign_field(Field& x, const Field& y)
{
  if (x.elem_type != y.elem_type) {
    qerr("assign_field: mismatched Field element types");
  }
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      x.as_typed<ColorMatrix>() = y.as_typed<ColorMatrix>();
      break;
    }
    case DataType::WilsonMatrix: {
      x.as_typed<WilsonMatrix>() = y.as_typed<WilsonMatrix>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      x.as_typed<NonRelWilsonMatrix>() = y.as_typed<NonRelWilsonMatrix>();
      break;
    }
    case DataType::IsospinMatrix: {
      x.as_typed<IsospinMatrix>() = y.as_typed<IsospinMatrix>();
      break;
    }
    case DataType::SpinMatrix: {
      x.as_typed<SpinMatrix>() = y.as_typed<SpinMatrix>();
      break;
    }
    case DataType::WilsonVector: {
      x.as_typed<WilsonVector>() = y.as_typed<WilsonVector>();
      break;
    }
    case DataType::ComplexD: {
      x.as_typed<ComplexD>() = y.as_typed<ComplexD>();
      break;
    }
    case DataType::ComplexF: {
      x.as_typed<ComplexF>() = y.as_typed<ComplexF>();
      break;
    }
    case DataType::RealD: {
      x.as_typed<RealD>() = y.as_typed<RealD>();
      break;
    }
    case DataType::RealF: {
      x.as_typed<RealF>() = y.as_typed<RealF>();
      break;
    }
    case DataType::Long: {
      x.as_typed<Long>() = y.as_typed<Long>();
      break;
    }
    case DataType::Int: {
      x.as_typed<Int>() = y.as_typed<Int>();
      break;
    }
    case DataType::Char: {
      x.as_typed<Char>() = y.as_typed<Char>();
      break;
    }
    case DataType::Coordinate: {
      x.as_typed<Coordinate>() = y.as_typed<Coordinate>();
      break;
    }
    case DataType::CoordinateD: {
      x.as_typed<CoordinateD>() = y.as_typed<CoordinateD>();
      break;
    }
    default:
      qerr("assign_field: unsupported Field element type");
      break;
  }
}

inline void qswap(Field& x, Field& y)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    default:
      qerr("qswap: unsupported Field element type");
      break;
  }
}

inline void set_zero(SelectedField& x)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_zero(x.as_typed<M>());
      break;
    }
    default:
      qerr("set_zero: unsupported Field element type");
      break;
  }
}

inline void qswap(SelectedField& x, SelectedField& y)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    default:
      qerr("qswap: unsupported Field element type");
      break;
  }
}

inline void set_zero(SelectedPoints& x)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_zero(x.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_zero(x.as_typed<M>());
      break;
    }
    default:
      qerr("set_zero: unsupported Field element type");
      break;
  }
}

inline void qswap(SelectedPoints& x, SelectedPoints& y)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    default:
      qerr("qswap: unsupported Field element type");
      break;
  }
}

inline RealD qnorm(const Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qnorm(f.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qnorm(f.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qnorm(f.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qnorm(f.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qnorm(f.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qnorm(f.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qnorm(f.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qnorm(f.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return qnorm(f.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return qnorm(f.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return qnorm(f.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return qnorm(f.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return qnorm(f.as_typed<M>());
    }
    default:
      qerr("qnorm: unsupported Field element type");
      return RealD();
  }
}

inline void qnorm_field(Field& f, const Field& f1)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("qnorm_field: unsupported Field element type");
      break;
  }
}

inline void set_u_rand(Field& sp, const RngState& rs, const RealD lower,
                       const RealD upper)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_u_rand(sp.as_typed<M>(), rs, lower, upper);
      break;
    }
    default:
      qerr("set_u_rand: unsupported Field element type");
      break;
  }
}

inline void set_g_rand(Field& sp, const RngState& rs, const RealD center,
                       const RealD sigma)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_g_rand(sp.as_typed<M>(), rs, center, sigma);
      break;
    }
    default:
      qerr("set_g_rand: unsupported Field element type");
      break;
  }
}

inline void field_shift(Field& f, const Field& f1, const Coordinate& shift)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    case DataType::Char: {
      using M = Char;
      field_shift(f.as_typed<M>(), f1.as_typed<M>(), shift);
      break;
    }
    default:
      qerr("field_shift: unsupported Field element type");
      break;
  }
}

inline void reflect_field(Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      reflect_field(f.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      reflect_field(f.as_typed<M>());
      break;
    }
    default:
      qerr("reflect_field: unsupported Field element type");
      break;
  }
}

inline void refresh_expanded(Field& f, const CommPlan& plan)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::Long: {
      using M = Long;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::Int: {
      using M = Int;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    case DataType::Char: {
      using M = Char;
      refresh_expanded(f.as_typed<M>(), plan);
      break;
    }
    default:
      qerr("refresh_expanded: unsupported Field element type");
      break;
  }
}

inline void refresh_expanded_1(Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      refresh_expanded_1(f.as_typed<M>());
      break;
    }
    default:
      qerr("refresh_expanded_1: unsupported Field element type");
      break;
  }
}

inline void py_refresh_expanded_field(Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_refresh_expanded_field(f.as_typed<M>());
      break;
    }
    default:
      qerr("py_refresh_expanded_field: unsupported Field element type");
      break;
  }
}

inline crc32_t field_crc32(const Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return field_crc32(f.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return field_crc32(f.as_typed<M>());
    }
    default:
      qerr("field_crc32: unsupported Field element type");
      return crc32_t();
  }
}

inline Long write_field(const Field& f, const std::string& path,
                        const Coordinate& new_size_node)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::RealD: {
      using M = RealD;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::RealF: {
      using M = RealF;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Long: {
      using M = Long;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Int: {
      using M = Int;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Char: {
      using M = Char;
      return write_field(f.as_typed<M>(), path, new_size_node);
    }
    default:
      qerr("write_field: unsupported Field element type");
      return Long();
  }
}

inline Long read_field(Field& f, const std::string& path,
                       const Coordinate& new_size_node)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::RealD: {
      using M = RealD;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::RealF: {
      using M = RealF;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Long: {
      using M = Long;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Int: {
      using M = Int;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    case DataType::Char: {
      using M = Char;
      return read_field(f.as_typed<M>(), path, new_size_node);
    }
    default:
      qerr("read_field: unsupported Field element type");
      return Long();
  }
}

inline void shuffle_selected_points(SelectedPoints& sp,
                                    const SelectedPoints& sp0,
                                    const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Long: {
      using M = Long;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Int: {
      using M = Int;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Char: {
      using M = Char;
      shuffle_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    default:
      qerr("shuffle_selected_points: unsupported Field element type");
      break;
  }
}

inline void shuffle_selected_points_back(SelectedPoints& sp,
                                         const SelectedPoints& sp0,
                                         const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Long: {
      using M = Long;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Int: {
      using M = Int;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    case DataType::Char: {
      using M = Char;
      shuffle_selected_points_back(sp.as_typed<M>(), sp0.as_typed<M>(), ssp);
      break;
    }
    default:
      qerr("shuffle_selected_points_back: unsupported Field element type");
      break;
  }
}

inline void shuffle_selected_field(SelectedPoints& sp, const SelectedField& sf,
                                   const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::Long: {
      using M = Long;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::Int: {
      using M = Int;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    case DataType::Char: {
      using M = Char;
      shuffle_selected_field(sp.as_typed<M>(), sf.as_typed<M>(), ssp);
      break;
    }
    default:
      qerr("shuffle_selected_field: unsupported Field element type");
      break;
  }
}

inline RealD qnorm(const SelectedPoints& sp)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return qnorm(sp.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return qnorm(sp.as_typed<M>());
    }
    default:
      qerr("qnorm: unsupported Field element type");
      return RealD();
  }
}

inline void qnorm_field(SelectedPoints& sp, const SelectedPoints& sp1)
{
  switch (sp1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qnorm_field(sp.as_typed<RealD>(), sp1.as_typed<M>());
      break;
    }
    default:
      qerr("qnorm_field: unsupported Field element type");
      break;
  }
}

inline void set_u_rand(SelectedPoints& sp, const PointsSelection& psel,
                       const RngState& rs, const RealD lower, const RealD upper)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_u_rand(sp.as_typed<M>(), psel, rs, lower, upper);
      break;
    }
    default:
      qerr("set_u_rand: unsupported Field element type");
      break;
  }
}

inline void set_g_rand(SelectedPoints& sp, const PointsSelection& psel,
                       const RngState& rs, const RealD center,
                       const RealD sigma)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_g_rand(sp.as_typed<M>(), psel, rs, center, sigma);
      break;
    }
    default:
      qerr("set_g_rand: unsupported Field element type");
      break;
  }
}

inline void lat_data_from_selected_points(LatData& ld, const SelectedPoints& sp)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      lat_data_from_selected_points(ld, sp.as_typed<M>());
      break;
    }
    default:
      qerr("lat_data_from_selected_points: unsupported Field element type");
      break;
  }
}

inline void selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::Long: {
      using M = Long;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::Int: {
      using M = Int;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    case DataType::Char: {
      using M = Char;
      selected_points_from_lat_data(sp.as_typed<M>(), ld);
      break;
    }
    default:
      qerr("selected_points_from_lat_data: unsupported Field element type");
      break;
  }
}

inline void save_selected_points(const SelectedPoints& sp, QFile& qfile,
                                 const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      save_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    default:
      qerr("save_selected_points: unsupported Field element type");
      break;
  }
}

inline void load_selected_points(SelectedPoints& sp, QFile& qfile,
                                 const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      load_selected_points(sp.as_typed<M>(), qfile, is_sync_node);
      break;
    }
    default:
      qerr("load_selected_points: unsupported Field element type");
      break;
  }
}

inline void save_selected_points(const SelectedPoints& sp,
                                 const std::string& fn, const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      save_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    default:
      qerr("save_selected_points: unsupported Field element type");
      break;
  }
}

inline void load_selected_points(SelectedPoints& sp, const std::string& fn,
                                 const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      load_selected_points(sp.as_typed<M>(), fn, is_sync_node);
      break;
    }
    default:
      qerr("load_selected_points: unsupported Field element type");
      break;
  }
}

inline std::string save_selected_points_str(const SelectedPoints& sp,
                                            const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::RealD: {
      using M = RealD;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::RealF: {
      using M = RealF;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::Long: {
      using M = Long;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::Int: {
      using M = Int;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    case DataType::Char: {
      using M = Char;
      return save_selected_points_str(sp.as_typed<M>(), is_sync_node);
    }
    default:
      qerr("save_selected_points_str: unsupported Field element type");
      return std::string();
  }
}

inline void load_selected_points_str(SelectedPoints& sp, std::string& content,
                                     const bool is_sync_node)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      load_selected_points_str(sp.as_typed<M>(), content, is_sync_node);
      break;
    }
    default:
      qerr("load_selected_points_str: unsupported Field element type");
      break;
  }
}

inline void field_glb_sum(SelectedPoints& sp, const Field& f)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      field_glb_sum(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    default:
      qerr("field_glb_sum: unsupported Field element type");
      break;
  }
}

inline void field_glb_sum_tslice(SelectedPoints& sp, const Field& f,
                                 const Int t_dir)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    case DataType::Char: {
      using M = Char;
      field_glb_sum_tslice(sp.as_typed<M>(), f.as_typed<M>(), t_dir);
      break;
    }
    default:
      qerr("field_glb_sum_tslice: unsupported Field element type");
      break;
  }
}

inline void field_glb_max(SelectedPoints& sp, const Field& f)
{
  switch (sp.elem_type) {
    case DataType::RealD: {
      using M = RealD;
      field_glb_max(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_glb_max(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_glb_max(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_glb_max(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    default:
      qerr("field_glb_max: unsupported Field element type");
      break;
  }
}

inline void field_glb_min(SelectedPoints& sp, const Field& f)
{
  switch (sp.elem_type) {
    case DataType::RealD: {
      using M = RealD;
      field_glb_min(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_glb_min(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_glb_min(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_glb_min(sp.as_typed<M>(), f.as_typed<M>());
      break;
    }
    default:
      qerr("field_glb_min: unsupported Field element type");
      break;
  }
}

inline void acc_field(Field& f, const SelectedPoints& sp, const Geometry& geo,
                      const PointsSelection& psel)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      acc_field(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    default:
      qerr("acc_field: unsupported Field element type");
      break;
  }
}

inline void field_glb_sum_tslice(SelectedPoints& sp, const SelectedField& sf,
                                 const FieldSelection& fsel, const Int t_dir)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    case DataType::Char: {
      using M = Char;
      field_glb_sum_tslice(sp.as_typed<M>(), sf.as_typed<M>(), fsel, t_dir);
      break;
    }
    default:
      qerr("field_glb_sum_tslice: unsupported Field element type");
      break;
  }
}

inline void acc_field(Field& f, const SelectedField& sf,
                      const FieldSelection& fsel)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      acc_field(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    default:
      qerr("acc_field: unsupported Field element type");
      break;
  }
}

inline RealD qnorm(const SelectedField& sf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return qnorm(sf.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return qnorm(sf.as_typed<M>());
    }
    default:
      qerr("qnorm: unsupported Field element type");
      return RealD();
  }
}

inline void qnorm_field(SelectedField& f, const SelectedField& f1)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qnorm_field(f.as_typed<RealD>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("qnorm_field: unsupported Field element type");
      break;
  }
}

inline void set_u_rand(SelectedField& sp, const FieldSelection& fsel,
                       const RngState& rs, const RealD lower, const RealD upper)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_u_rand(sp.as_typed<M>(), fsel, rs, lower, upper);
      break;
    }
    default:
      qerr("set_u_rand: unsupported Field element type");
      break;
  }
}

inline void set_g_rand(SelectedField& sp, const FieldSelection& fsel,
                       const RngState& rs, const RealD center,
                       const RealD sigma)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_g_rand(sp.as_typed<M>(), fsel, rs, center, sigma);
      break;
    }
    default:
      qerr("set_g_rand: unsupported Field element type");
      break;
  }
}

inline void set_selected_field(SelectedField& sf, const Field& f,
                               const FieldSelection& fsel)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_field(sf.as_typed<M>(), f.as_typed<M>(), fsel);
      break;
    }
    default:
      qerr("set_selected_field: unsupported Field element type");
      break;
  }
}

inline void set_selected_field(SelectedField& sf, const SelectedField& sf0,
                               const FieldSelection& fsel,
                               const FieldSelection& fsel0)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_field(sf.as_typed<M>(), sf0.as_typed<M>(), fsel, fsel0);
      break;
    }
    default:
      qerr("set_selected_field: unsupported Field element type");
      break;
  }
}

inline void set_selected_field(SelectedField& sf, const SelectedPoints& sp,
                               const FieldSelection& fsel,
                               const PointsSelection& psel)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_field(sf.as_typed<M>(), sp.as_typed<M>(), fsel, psel);
      break;
    }
    default:
      qerr("set_selected_field: unsupported Field element type");
      break;
  }
}

inline void set_selected_points(SelectedPoints& sp, const Field& f,
                                const PointsSelection& psel)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel);
      break;
    }
    default:
      qerr("set_selected_points: unsupported Field element type");
      break;
  }
}

inline void set_selected_points(SelectedPoints& sp, const SelectedField& sf,
                                const PointsSelection& psel,
                                const FieldSelection& fsel)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_points(sp.as_typed<M>(), sf.as_typed<M>(), psel, fsel);
      break;
    }
    default:
      qerr("set_selected_points: unsupported Field element type");
      break;
  }
}

inline void set_selected_points(SelectedPoints& sp, const SelectedPoints& sp0,
                                const PointsSelection& psel,
                                const PointsSelection& psel0)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_points(sp.as_typed<M>(), sp0.as_typed<M>(), psel, psel0);
      break;
    }
    default:
      qerr("set_selected_points: unsupported Field element type");
      break;
  }
}

inline void set_field_selected(Field& f, const SelectedField& sf,
                               const FieldSelection& fsel)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_field_selected(f.as_typed<M>(), sf.as_typed<M>(), fsel);
      break;
    }
    default:
      qerr("set_field_selected: unsupported Field element type");
      break;
  }
}

inline void set_field_selected(Field& f, const SelectedPoints& sp,
                               const Geometry& geo, const PointsSelection& psel)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel);
      break;
    }
    default:
      qerr("set_field_selected: unsupported Field element type");
      break;
  }
}

inline void set_selected_points(SelectedPoints& sp, const Field& f,
                                const PointsSelection& psel, const Int m)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      set_selected_points(sp.as_typed<M>(), f.as_typed<M>(), psel, m);
      break;
    }
    default:
      qerr("set_selected_points: unsupported Field element type");
      break;
  }
}

inline void set_field_selected(Field& f, const SelectedPoints& sp,
                               const Geometry& geo, const PointsSelection& psel,
                               const Int multiplicity, const Int m)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_field_selected(f.as_typed<M>(), sp.as_typed<M>(), geo, psel,
                         multiplicity, m);
      break;
    }
    default:
      qerr("set_field_selected: unsupported Field element type");
      break;
  }
}

inline Long write_selected_field(const SelectedField& sf,
                                 const std::string& path,
                                 const FieldSelection& fsel)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::RealD: {
      using M = RealD;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::RealF: {
      using M = RealF;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Long: {
      using M = Long;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Int: {
      using M = Int;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Char: {
      using M = Char;
      return write_selected_field(sf.as_typed<M>(), path, fsel);
    }
    default:
      qerr("write_selected_field: unsupported Field element type");
      return Long();
  }
}

inline Long read_selected_field(SelectedField& sf, const std::string& path,
                                const FieldSelection& fsel)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::RealD: {
      using M = RealD;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::RealF: {
      using M = RealF;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Long: {
      using M = Long;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Int: {
      using M = Int;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    case DataType::Char: {
      using M = Char;
      return read_selected_field(sf.as_typed<M>(), path, fsel);
    }
    default:
      qerr("read_selected_field: unsupported Field element type");
      return Long();
  }
}

inline void field_shift(SelectedField& sf, FieldSelection& fsel,
                        const SelectedField& sf0, const FieldSelection& fsel0,
                        const Coordinate& shift, const bool is_reflect)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::Long: {
      using M = Long;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::Int: {
      using M = Int;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    case DataType::Char: {
      using M = Char;
      field_shift(sf.as_typed<M>(), fsel, sf0.as_typed<M>(), fsel0, shift,
                  is_reflect);
      break;
    }
    default:
      qerr("field_shift: unsupported Field element type");
      break;
  }
}

inline Long write(ShuffledFieldsWriter& sfw, const std::string& fn,
                  const Field& field)
{
  switch (field.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return write(sfw, fn, field.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return write(sfw, fn, field.as_typed<M>());
    }
    default:
      qerr("write: unsupported Field element type");
      return Long();
  }
}

inline Long write(ShuffledFieldsWriter& sfw, const std::string& fn,
                  const ShuffledBitSet& sbs, const SelectedField& sf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return write(sfw, fn, sbs, sf.as_typed<M>());
    }
    default:
      qerr("write: unsupported Field element type");
      return Long();
  }
}

inline Long read(ShuffledFieldsReader& sfr, const std::string& fn, Field& field)
{
  switch (field.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return read(sfr, fn, field.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return read(sfr, fn, field.as_typed<M>());
    }
    default:
      qerr("read: unsupported Field element type");
      return Long();
  }
}

inline Long read(ShuffledFieldsReader& sfr, const std::string& fn,
                 SelectedField& sf, FieldSelection& fsel)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::RealD: {
      using M = RealD;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::RealF: {
      using M = RealF;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::Long: {
      using M = Long;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::Int: {
      using M = Int;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    case DataType::Char: {
      using M = Char;
      return read(sfr, fn, sf.as_typed<M>(), fsel);
    }
    default:
      qerr("read: unsupported Field element type");
      return Long();
  }
}

inline Long read(ShuffledFieldsReader& sfr, const std::string& fn,
                 const ShuffledBitSet& sbs, SelectedField& sf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::RealD: {
      using M = RealD;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::RealF: {
      using M = RealF;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Long: {
      using M = Long;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Int: {
      using M = Int;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    case DataType::Char: {
      using M = Char;
      return read(sfr, fn, sbs, sf.as_typed<M>());
    }
    default:
      qerr("read: unsupported Field element type");
      return Long();
  }
}

inline void set_complex_from_double(Field& cf, const Field& sf)
{
  switch (cf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_complex_from_double(cf.as_typed<M>(), sf.as_typed<RealD>());
      break;
    }
    default:
      qerr("set_complex_from_double: unsupported Field element type");
      break;
  }
}

inline void set_double_from_complex(Field& sf, const Field& cf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_double_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    default:
      qerr("set_double_from_complex: unsupported Field element type");
      break;
  }
}

inline void set_abs_from_complex(Field& sf, const Field& cf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_abs_from_complex(sf.as_typed<M>(), cf.as_typed<ComplexD>());
      break;
    }
    default:
      qerr("set_abs_from_complex: unsupported Field element type");
      break;
  }
}

inline void set_ratio_double(Field& sf, const Field& sf1, const Field& sf2)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      set_ratio_double(sf.as_typed<M>(), sf1.as_typed<RealD>(),
                       sf2.as_typed<RealD>());
      break;
    }
    default:
      qerr("set_ratio_double: unsupported Field element type");
      break;
  }
}

inline void less_than_double(Field& sf1, const Field& sf2, const Field& mask)
{
  switch (sf1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::Long: {
      using M = Long;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::Int: {
      using M = Int;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    case DataType::Char: {
      using M = Char;
      less_than_double(sf1.as_typed<M>(), sf2.as_typed<RealD>(),
                       const_cast<FieldT<RealD>&>(mask.as_typed<RealD>()));
      break;
    }
    default:
      qerr("less_than_double: unsupported Field element type");
      break;
  }
}

inline void invert_double(Field& sf)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      invert_double(sf.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      invert_double(sf.as_typed<M>());
      break;
    }
    default:
      qerr("invert_double: unsupported Field element type");
      break;
  }
}

inline void multiply_double(Field& sf, const Field& factor)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      multiply_double(sf.as_typed<M>(), factor.as_typed<RealD>());
      break;
    }
    default:
      qerr("multiply_double: unsupported Field element type");
      break;
  }
}

inline void py_field_iadd(Field& f0, const Field& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("py_field_iadd: unsupported Field element type");
      break;
  }
}

inline void py_field_isub(Field& f0, const Field& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("py_field_isub: unsupported Field element type");
      break;
  }
}

inline void py_field_imul_double(Field& f, const RealD factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_imul_double(f.as_typed<M>(), factor);
      break;
    }
    default:
      qerr("py_field_imul_double: unsupported Field element type");
      break;
  }
}

inline void py_field_imul_complex(Field& f, const ComplexD& factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_imul_complex(f.as_typed<M>(), factor);
      break;
    }
    default:
      qerr("py_field_imul_complex: unsupported Field element type");
      break;
  }
}

inline void py_field_imul_real_field(Field& f, const Field& f1)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_imul_real_field(f.as_typed<M>(), f1.as_typed<RealD>());
      break;
    }
    default:
      qerr("py_field_imul_real_field: unsupported Field element type");
      break;
  }
}

inline void py_field_imul_complex_field(Field& f, const Field& f1)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_field_imul_complex_field(f.as_typed<M>(), f1.as_typed<ComplexD>());
      break;
    }
    default:
      qerr("py_field_imul_complex_field: unsupported Field element type");
      break;
  }
}

inline void py_sfield_isub(SelectedField& f0, const SelectedField& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_sfield_isub(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("py_sfield_isub: unsupported Field element type");
      break;
  }
}

inline void py_sfield_iadd(SelectedField& f0, const SelectedField& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_sfield_iadd(f0.as_typed<M>(), f1.as_typed<M>());
      break;
    }
    default:
      qerr("py_sfield_iadd: unsupported Field element type");
      break;
  }
}

inline void py_sfield_imul_double(SelectedField& f, const RealD factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Long: {
      using M = Long;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Int: {
      using M = Int;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    case DataType::Char: {
      using M = Char;
      py_sfield_imul_double(f.as_typed<M>(), factor);
      break;
    }
    default:
      qerr("py_sfield_imul_double: unsupported Field element type");
      break;
  }
}

inline void py_set_phase_field(Field& f, const CoordinateD& lmom)
{
  if (f.elem_type == DataType::ComplexD) {
    py_set_phase_field(f.as_typed<ComplexD>(), lmom);
    return;
  }
  qerr("py_set_phase_field: unsupported Field element type");
}

inline Long field_n_sites(const Field& f)
{
  return std::visit(
      [](const auto& x) -> Long {
        if (x.multiplicity > 0) {
          return (Long)x.field.size() / x.multiplicity;
        }
        return 0;
      },
      f.data);
}

inline PointsDistType spoints_points_dist_type(const SelectedPoints& sp)
{
  return sp.get_points_dist_type();
}

inline void spoints_set_points_dist_type(SelectedPoints& sp,
                                         const PointsDistType points_dist_type)
{
  switch (sp.elem_type) {
    case DataType::ColorMatrix: {
      sp.as_typed<ColorMatrix>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::WilsonMatrix: {
      sp.as_typed<WilsonMatrix>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      sp.as_typed<NonRelWilsonMatrix>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::IsospinMatrix: {
      sp.as_typed<IsospinMatrix>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::SpinMatrix: {
      sp.as_typed<SpinMatrix>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::WilsonVector: {
      sp.as_typed<WilsonVector>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::ComplexD: {
      sp.as_typed<ComplexD>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::ComplexF: {
      sp.as_typed<ComplexF>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::RealD: {
      sp.as_typed<RealD>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::RealF: {
      sp.as_typed<RealF>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::Long: {
      sp.as_typed<Long>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::Int: {
      sp.as_typed<Int>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::Char: {
      sp.as_typed<Char>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::Coordinate: {
      sp.as_typed<Coordinate>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::CoordinateD: {
      sp.as_typed<CoordinateD>().points_dist_type = points_dist_type;
      return;
    }
    case DataType::None:
      break;
  }
  qerr("spoints_set_points_dist_type: unsupported element type");
}

inline void field_to_from_endianness(Field& f, const bool is_big)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      auto v = get_data(f.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::None:
      break;
  }
}
inline void sfield_to_from_endianness(SelectedField& sf, const bool is_big)
{
  switch (sf.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      auto v = get_data(sf.as_typed<M>());
      if (is_big) {
        to_from_big_endian(v, false);
      } else {
        to_from_little_endian(v, false);
      }
      break;
    }
    case DataType::None:
      break;
  }
}
inline void spoints_iadd_direct(SelectedPoints& x, const SelectedPoints& y)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      iadd_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    default:
      break;
  }
}
inline void spoints_isub_direct(SelectedPoints& x, const SelectedPoints& y)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      isub_direct(x.as_typed<M>(), y.as_typed<M>());
      break;
    }
    default:
      break;
  }
}
inline void spoints_imul_direct(SelectedPoints& x, const RealD factor)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      imul_direct(x.as_typed<ColorMatrix>(), factor);
      break;
    }
    case DataType::WilsonMatrix: {
      imul_direct(x.as_typed<WilsonMatrix>(), factor);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      imul_direct(x.as_typed<NonRelWilsonMatrix>(), factor);
      break;
    }
    case DataType::IsospinMatrix: {
      imul_direct(x.as_typed<IsospinMatrix>(), factor);
      break;
    }
    case DataType::SpinMatrix: {
      imul_direct(x.as_typed<SpinMatrix>(), factor);
      break;
    }
    case DataType::WilsonVector: {
      imul_direct(x.as_typed<WilsonVector>(), factor);
      break;
    }
    case DataType::ComplexD: {
      imul_direct(x.as_typed<ComplexD>(), factor);
      break;
    }
    case DataType::ComplexF: {
      imul_direct(x.as_typed<ComplexF>(), factor);
      break;
    }
    case DataType::RealD: {
      imul_direct(x.as_typed<RealD>(), factor);
      break;
    }
    case DataType::RealF: {
      imul_direct(x.as_typed<RealF>(), factor);
      break;
    }
    case DataType::Long: {
      imul_direct(x.as_typed<Long>(), factor);
      break;
    }
    case DataType::Int: {
      imul_direct(x.as_typed<Int>(), factor);
      break;
    }
    case DataType::Char: {
      imul_direct(x.as_typed<Char>(), factor);
      break;
    }
    default:
      break;
  }
}

inline void spoints_imul_direct(SelectedPoints& x, const ComplexD& factor)
{
  switch (x.elem_type) {
    case DataType::ColorMatrix: {
      imul_direct(x.as_typed<ColorMatrix>(), factor);
      break;
    }
    case DataType::WilsonMatrix: {
      imul_direct(x.as_typed<WilsonMatrix>(), factor);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      imul_direct(x.as_typed<NonRelWilsonMatrix>(), factor);
      break;
    }
    case DataType::IsospinMatrix: {
      imul_direct(x.as_typed<IsospinMatrix>(), factor);
      break;
    }
    case DataType::SpinMatrix: {
      imul_direct(x.as_typed<SpinMatrix>(), factor);
      break;
    }
    case DataType::WilsonVector: {
      imul_direct(x.as_typed<WilsonVector>(), factor);
      break;
    }
    case DataType::ComplexD: {
      imul_direct(x.as_typed<ComplexD>(), factor);
      break;
    }
    case DataType::ComplexF: {
      imul_direct(x.as_typed<ComplexF>(), factor);
      break;
    }
    case DataType::RealD: {
      imul_direct(x.as_typed<RealD>(), factor);
      break;
    }
    case DataType::RealF: {
      imul_direct(x.as_typed<RealF>(), factor);
      break;
    }
    case DataType::Long: {
      imul_direct(x.as_typed<Long>(), factor);
      break;
    }
    case DataType::Int: {
      imul_direct(x.as_typed<Int>(), factor);
      break;
    }
    case DataType::Char: {
      imul_direct(x.as_typed<Char>(), factor);
      break;
    }
    default:
      break;
  }
}

inline void shuffle_selected_points_vec(
    std::vector<SelectedPoints>& sp_vec,
    const std::vector<SelectedPoints>& sp0_vec, const SelectedShufflePlan& ssp)
{
  const FieldElemType elem_type =
      !sp0_vec.empty()
          ? sp0_vec[0].elem_type
          : (!sp_vec.empty() ? sp_vec[0].elem_type : DataType::Char);
  switch (elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    default:
      qerr("shuffle_selected_points_vec: unsupported element type");
  }
}

inline void shuffle_selected_points_back_vec(
    std::vector<SelectedPoints>& sp_vec,
    const std::vector<SelectedPoints>& sp0_vec, const SelectedShufflePlan& ssp)
{
  const FieldElemType elem_type =
      !sp0_vec.empty()
          ? sp0_vec[0].elem_type
          : (!sp_vec.empty() ? sp_vec[0].elem_type : DataType::Char);
  switch (elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<SelectedPointsT<M>> tv0(sp0_vec.size());
      for (std::size_t i = 0; i < sp0_vec.size(); ++i) {
        tv0[i] = sp0_vec[i].as_typed<M>();
      }
      std::vector<SelectedPointsT<M>> tv;
      shuffle_selected_points_back(tv, tv0, ssp);
      sp_vec.resize(tv.size());
      for (std::size_t i = 0; i < sp_vec.size(); ++i) {
        sp_vec[i] = SelectedPoints::from_typed(tv[i]);
      }
      break;
    }
    default:
      qerr("shuffle_selected_points_back_vec: unsupported element type");
  }
}

inline void shuffle_field_vec(std::vector<Field>& fs, const Field& f,
                              const Coordinate& new_size_node)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<FieldT<M>> fsv;
      shuffle_field(fsv, f.as_typed<M>(), new_size_node);
      fs.resize(fsv.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fs[i] = Field::from_typed(fsv[i]);
      }
      break;
    }
    default:
      qerr("shuffle_field_vec: unsupported element type");
  }
}
inline void shuffle_field_back_vec(Field& f, const std::vector<Field>& fs,
                                   const Coordinate& new_size_node)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<FieldT<M>> fsv(fs.size());
      for (std::size_t i = 0; i < fs.size(); ++i) {
        fsv[i] = fs[i].as_typed<M>();
      }
      shuffle_field_back(f.as_typed<M>(), fsv, new_size_node);
      break;
    }
    case DataType::None:
      break;
  }
}
inline void split_fields_vec(std::vector<Field>& vec, const Field& f)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<HandleGeneric<FieldT<M>>> tvec(vec.size());
      std::vector<FieldT<M>> tmp(vec.size());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        tvec[i].init(tmp[i]);
      }
      split_fields(tvec, f.as_typed<M>());
      for (std::size_t i = 0; i < vec.size(); ++i) {
        vec[i] = Field::from_typed(tmp[i]);
      }
      break;
    }
    case DataType::None:
      break;
  }
}

inline void merge_fields_vec(Field& f, const std::vector<Field>& vec)
{
  if (vec.empty()) {
    qerr("merge_fields_vec: empty vector");
  }
  switch (vec[0].elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields(f.as_typed<M>(), tvec);
      break;
    }
    case DataType::None:
      break;
  }
}

inline void merge_fields_ms_vec(Field& f, const std::vector<Field>& vec,
                                const std::vector<Int>& m_vec)
{
  if (vec.empty()) {
    qerr("merge_fields_ms_vec: empty vector");
  }
  switch (vec[0].elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      std::vector<ConstHandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (const auto& x : vec) {
        tvec.push_back(ConstHandleGeneric<FieldT<M>>(x.as_typed<M>()));
      }
      merge_fields_ms(f.as_typed<M>(), tvec, m_vec);
      break;
    }
    case DataType::None:
      break;
  }
}

inline void py_fft_complex_fields_vec(std::vector<Field>& vec,
                                      const std::vector<int>& fft_dirs,
                                      const std::vector<int>& fft_is_forwards,
                                      const Int mode_fft)
{
  if (vec.empty()) {
    return;
  }
  switch (vec[0].elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::Long: {
      using M = Long;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::Int: {
      using M = Int;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    case DataType::Char: {
      using M = Char;
      std::vector<HandleGeneric<FieldT<M>>> tvec;
      tvec.reserve(vec.size());
      for (auto& x : vec) {
        tvec.emplace_back(x.as_typed<M>());
      }
      qlat::fft_complex_fields(
          tvec, fft_dirs,
          [&]() {
            std::vector<bool> f(fft_is_forwards.size());
            for (std::size_t i = 0; i < f.size(); ++i) {
              f[i] = fft_is_forwards[i] != 0;
            }
            return f;
          }(),
          mode_fft);
      break;
    }
    default:
      qerr("py_fft_complex_fields_vec: unsupported element type");
  }
}

inline void convert_field_float_from_double(Field& ff, const Field& f)
{
  switch (ff.elem_type) {
    case DataType::ColorMatrix: {
      using N = ColorMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonMatrix: {
      using N = WilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      using N = NonRelWilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::IsospinMatrix: {
      using N = IsospinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::SpinMatrix: {
      using N = SpinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonVector: {
      using N = WilsonVector;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexD: {
      using N = ComplexD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexF: {
      using N = ComplexF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealD: {
      using N = RealD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealF: {
      using N = RealF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Long: {
      using N = Long;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Int: {
      using N = Int;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Char: {
      using N = Char;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    default:
      break;
  }
  qerr("convert_field_float_from_double: unsupported element type");
}
inline void convert_field_float_from_double(SelectedField& ff,
                                            const SelectedField& f)
{
  switch (ff.elem_type) {
    case DataType::ColorMatrix: {
      using N = ColorMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonMatrix: {
      using N = WilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      using N = NonRelWilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::IsospinMatrix: {
      using N = IsospinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::SpinMatrix: {
      using N = SpinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonVector: {
      using N = WilsonVector;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexD: {
      using N = ComplexD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexF: {
      using N = ComplexF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealD: {
      using N = RealD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealF: {
      using N = RealF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Long: {
      using N = Long;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Int: {
      using N = Int;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Char: {
      using N = Char;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_float_from_double(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    default:
      break;
  }
  qerr("convert_field_float_from_double: unsupported element type");
}
inline void convert_field_double_from_float(Field& ff, const Field& f)
{
  switch (ff.elem_type) {
    case DataType::ColorMatrix: {
      using N = ColorMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonMatrix: {
      using N = WilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      using N = NonRelWilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::IsospinMatrix: {
      using N = IsospinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::SpinMatrix: {
      using N = SpinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonVector: {
      using N = WilsonVector;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexD: {
      using N = ComplexD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexF: {
      using N = ComplexF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealD: {
      using N = RealD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealF: {
      using N = RealF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Long: {
      using N = Long;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Int: {
      using N = Int;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Char: {
      using N = Char;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    default:
      break;
  }
  qerr("convert_field_double_from_float: unsupported element type");
}
inline void convert_field_double_from_float(SelectedField& ff,
                                            const SelectedField& f)
{
  switch (ff.elem_type) {
    case DataType::ColorMatrix: {
      using N = ColorMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonMatrix: {
      using N = WilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      using N = NonRelWilsonMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::IsospinMatrix: {
      using N = IsospinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::SpinMatrix: {
      using N = SpinMatrix;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::WilsonVector: {
      using N = WilsonVector;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexD: {
      using N = ComplexD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::ComplexF: {
      using N = ComplexF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealD: {
      using N = RealD;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::RealF: {
      using N = RealF;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Long: {
      using N = Long;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Int: {
      using N = Int;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    case DataType::Char: {
      using N = Char;
      switch (f.elem_type) {
        case DataType::ColorMatrix: {
          using M = ColorMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonMatrix: {
          using M = WilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::NonRelWilsonMatrix: {
          using M = NonRelWilsonMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::IsospinMatrix: {
          using M = IsospinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::SpinMatrix: {
          using M = SpinMatrix;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::WilsonVector: {
          using M = WilsonVector;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexD: {
          using M = ComplexD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::ComplexF: {
          using M = ComplexF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealD: {
          using M = RealD;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::RealF: {
          using M = RealF;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Long: {
          using M = Long;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Int: {
          using M = Int;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        case DataType::Char: {
          using M = Char;
          convert_field_double_from_float(ff.as_typed<N>(), f.as_typed<M>());
          break;
        }
        default:
          break;
      }
      return;
    }
    default:
      break;
  }
  qerr("convert_field_double_from_float: unsupported element type");
}
inline void qswap_cast(Field& f1, Field& f2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    default:
      qerr("qswap_cast: unsupported element type");
      break;
  }
}
inline void qswap_cast(SelectedField& f1, SelectedField& f2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    default:
      qerr("qswap_cast: unsupported element type");
      break;
  }
}
inline void qswap_cast(SelectedPoints& f1, SelectedPoints& f2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Long: {
      using M = Long;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Int: {
      using M = Int;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Char: {
      using M = Char;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
      break;
    }
    default:
      qerr("qswap_cast: unsupported element type");
      break;
  }
}
inline Geometry qswap_cast(Field& f1, SelectedPoints& f2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::RealD: {
      using M = RealD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::RealF: {
      using M = RealF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Long: {
      using M = Long;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Int: {
      using M = Int;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Char: {
      using M = Char;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    default:
      break;
  }
  qerr("qswap_cast: unsupported element type");
  return Geometry();
}
inline Geometry qswap_cast(Field& f1, SelectedPoints& f2, const Geometry& geo2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::RealD: {
      using M = RealD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::RealF: {
      using M = RealF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Long: {
      using M = Long;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Int: {
      using M = Int;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Char: {
      using M = Char;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    default:
      break;
  }
  qerr("qswap_cast: unsupported element type");
  return Geometry();
}
inline Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::RealD: {
      using M = RealD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::RealF: {
      using M = RealF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Long: {
      using M = Long;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Int: {
      using M = Int;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Char: {
      using M = Char;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>());
    }
    default:
      break;
  }
  qerr("qswap_cast: unsupported element type");
  return Geometry();
}

inline Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2,
                           const Geometry& geo2)
{
  switch (f1.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::RealD: {
      using M = RealD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::RealF: {
      using M = RealF;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Long: {
      using M = Long;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Int: {
      using M = Int;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Char: {
      using M = Char;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::Coordinate: {
      using M = Coordinate;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    case DataType::CoordinateD: {
      using M = CoordinateD;
      return qswap_cast(f1.as_typed<M>(), f2.as_typed<Char>(), geo2);
    }
    default:
      break;
  }
  qerr("qswap_cast: unsupported element type");
  return Geometry();
}
inline void qswap_cast(PointsSelection& f1, SelectedPoints& f2,
                       Coordinate& total_site2)
{
  switch (f2.elem_type) {
    case DataType::ColorMatrix: {
      qswap_cast(f1, f2.as_typed<ColorMatrix>(), total_site2);
      return;
    }
    case DataType::WilsonMatrix: {
      qswap_cast(f1, f2.as_typed<WilsonMatrix>(), total_site2);
      return;
    }
    case DataType::NonRelWilsonMatrix: {
      qswap_cast(f1, f2.as_typed<NonRelWilsonMatrix>(), total_site2);
      return;
    }
    case DataType::IsospinMatrix: {
      qswap_cast(f1, f2.as_typed<IsospinMatrix>(), total_site2);
      return;
    }
    case DataType::SpinMatrix: {
      qswap_cast(f1, f2.as_typed<SpinMatrix>(), total_site2);
      return;
    }
    case DataType::WilsonVector: {
      qswap_cast(f1, f2.as_typed<WilsonVector>(), total_site2);
      return;
    }
    case DataType::ComplexD: {
      qswap_cast(f1, f2.as_typed<ComplexD>(), total_site2);
      return;
    }
    case DataType::ComplexF: {
      qswap_cast(f1, f2.as_typed<ComplexF>(), total_site2);
      return;
    }
    case DataType::RealD: {
      qswap_cast(f1, f2.as_typed<RealD>(), total_site2);
      return;
    }
    case DataType::RealF: {
      qswap_cast(f1, f2.as_typed<RealF>(), total_site2);
      return;
    }
    case DataType::Long: {
      qswap_cast(f1, f2.as_typed<Long>(), total_site2);
      return;
    }
    case DataType::Int: {
      qswap_cast(f1, f2.as_typed<Int>(), total_site2);
      return;
    }
    case DataType::Char: {
      qswap_cast(f1, f2.as_typed<Char>(), total_site2);
      return;
    }
    case DataType::Coordinate: {
      qswap_cast(f1, f2.as_typed<Coordinate>(), total_site2);
      return;
    }
    case DataType::CoordinateD: {
      qswap_cast(f1, f2.as_typed<CoordinateD>(), total_site2);
      return;
    }
    default:
      break;
  }
  qerr("qswap_cast(PointsSelection, SelectedPoints): unsupported element type");
}

inline void set_ff_vec_from_prop_vec(std::vector<Field>& ff_vec,
                                     const Field& prop)
{
  std::vector<FermionField4d> tvec;
  set_ff_vec_from_prop(tvec,
                       field_any_detail::field_as<Prop, WilsonMatrix>(prop));
  ff_vec.clear();
  ff_vec.reserve(tvec.size());
  for (const auto& x : tvec) {
    ff_vec.push_back(Field::from_typed(FieldT<WilsonVector>(x)));
  }
}

inline void set_prop_from_ff_vec_vec(Field& prop,
                                     const std::vector<Field>& ff_vec)
{
  std::vector<FermionField4d> tvec;
  tvec.reserve(ff_vec.size());
  for (const auto& x : ff_vec) {
    tvec.push_back(*(const FermionField4d*)&x.as_typed<WilsonVector>());
  }
  set_prop_from_ff_vec(field_any_detail::field_as<Prop, WilsonMatrix>(prop),
                       tvec);
}

inline void prop_spatial_smear_no_comm_vec(std::vector<Field>& ff_vec,
                                           const Field& gf, const RealD coef,
                                           const Long step,
                                           const CoordinateD& mom)
{
  std::vector<FermionField4d> tvec;
  tvec.reserve(ff_vec.size());
  for (const auto& x : ff_vec) {
    tvec.push_back(*(const FermionField4d*)&x.as_typed<WilsonVector>());
  }
  prop_spatial_smear_no_comm(
      tvec, field_any_detail::field_as<GaugeField, ColorMatrix>(gf), coef, step,
      mom);
  ff_vec.clear();
  ff_vec.reserve(tvec.size());
  for (const auto& x : tvec) {
    ff_vec.push_back(Field::from_typed(FieldT<WilsonVector>(x)));
  }
}

inline Long save_gauge_field(const Field& gf, const std::string& path)
{
  return qlat::save_gauge_field<RealD>(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), path);
}
inline Long load_gauge_field(Field& gf, const std::string& path)
{
  return qlat::load_gauge_field<RealD>(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), path);
}
inline void invert_prop_dw(Field& sol, const Field& src,
                           const InverterDomainWall& inv)
{
  qlat::invert<InverterDomainWall, RealD>(
      field_any_detail::field_as<Prop, WilsonMatrix>(sol),
      field_any_detail::field_as<Prop, WilsonMatrix>(src), inv);
}

inline Int fsel_f_rank_multiplicity(const FieldSelection& fsel)
{
  return fsel.f_rank.multiplicity;
}
inline Long fsel_f_local_idx_get_elem(const FieldSelection& fsel,
                                      const Coordinate& xl)
{
  return fsel.f_local_idx.get_elem(xl);
}
inline void mk_field_selection(FieldSelection& fsel, const Geometry& geo,
                               const int64_t val)
{
  mk_field_selection(fsel.f_rank, geo, val);
}
inline void mk_field_selection(FieldSelection& fsel,
                               const Coordinate& total_site,
                               const Long n_per_tslice, const RngState& rs)
{
  mk_field_selection(fsel.f_rank, total_site, n_per_tslice, rs);
}
inline void add_field_selection(FieldSelection& fsel,
                                const PointsSelection& psel,
                                const Long rank_psel)
{
  add_field_selection(fsel.f_rank, psel, rank_psel);
}
inline void add_field_selection(FieldSelection& fsel,
                                const FieldSelection& fsel1)
{
  add_field_selection(fsel.f_rank, fsel1);
}

inline RealD scalar_action_action_node(ScalarAction& a, const Field& f)
{
  return a.action_node(f.as_typed<RealD>());
}
inline RealD scalar_action_hmc_m_hamilton_node(ScalarAction& a,
                                               const Field& sm_complex,
                                               const Field& masses)
{
  return a.hmc_m_hamilton_node(sm_complex.as_typed<ComplexD>(),
                               masses.as_typed<RealD>());
}
inline void scalar_action_hmc_set_force(ScalarAction& a, Field& sm_force,
                                        const Field& sf)
{
  a.hmc_set_force(sm_force.as_typed<RealD>(), sf.as_typed<RealD>());
}
inline void scalar_action_hmc_field_evolve(ScalarAction& a, Field& sf_complex,
                                           const Field& sm_complex,
                                           const Field& masses,
                                           const RealD step_size)
{
  a.hmc_field_evolve(sf_complex.as_typed<ComplexD>(),
                     sm_complex.as_typed<ComplexD>(), masses.as_typed<RealD>(),
                     step_size);
}
inline RealD scalar_action_sum_sq(ScalarAction& a, const Field& f)
{
  return a.sum_sq(f.as_typed<RealD>());
}
inline void scalar_action_axial_current_node(ScalarAction& a,
                                             Field& axial_current,
                                             const Field& sf)
{
  a.axial_current_node(axial_current.as_typed<RealD>(), sf.as_typed<RealD>());
}
inline void scalar_action_hmc_set_rand_momentum(ScalarAction& a,
                                                Field& sm_complex,
                                                const Field& masses,
                                                const RngState& rs)
{
  a.hmc_set_rand_momentum(sm_complex.as_typed<ComplexD>(),
                          masses.as_typed<RealD>(), rs);
}
inline void scalar_action_hmc_predict_field(ScalarAction& a, Field& field_ft,
                                            const Field& momentum_ft,
                                            const Field& masses,
                                            const RealD vev_sigma)
{
  a.hmc_predict_field(field_ft.as_typed<ComplexD>(),
                      momentum_ft.as_typed<ComplexD>(),
                      masses.as_typed<RealD>(), vev_sigma);
}
inline void scalar_action_get_polar_field(ScalarAction& a, Field& polar_fields,
                                          const Field& sf)
{
  a.get_polar_field(polar_fields.as_typed<RealD>(), sf.as_typed<RealD>());
}
inline void scalar_action_hmc_estimate_mass(ScalarAction& a, Field& masses,
                                            const Field& field_ft,
                                            const Field& force_ft,
                                            const RealD phi0)
{
  a.hmc_estimate_mass(masses.as_typed<RealD>(), field_ft.as_typed<ComplexD>(),
                      force_ft.as_typed<ComplexD>(), phi0);
}
inline void scalar_action_to_mass_factor(ScalarAction& a, Field& sin_domega)
{
  a.to_mass_factor(sin_domega.as_typed<RealD>());
}
inline RealD qm_action_action_node(QMAction& a, Field& f)
{
  return a.action_node(f.as_typed<RealD>());
}
inline RealD qm_action_hmc_m_hamilton_node(QMAction& a, const Field& mf)
{
  return a.hmc_m_hamilton_node(mf.as_typed<RealD>());
}
inline RealD qm_action_sum_sq(QMAction& a, const Field& f)
{
  return a.sum_sq(f.as_typed<RealD>());
}
inline void qm_action_hmc_set_force(QMAction& a, Field& force, Field& f)
{
  a.hmc_set_force(force.as_typed<RealD>(), f.as_typed<RealD>());
}
inline void qm_action_hmc_field_evolve(QMAction& a, Field& f, const Field& mf,
                                       const RealD step_size)
{
  a.hmc_field_evolve(f.as_typed<RealD>(), mf.as_typed<RealD>(), step_size);
}
inline void qm_action_hmc_set_rand_momentum(QMAction& a, Field& mf,
                                            const RngState& rs)
{
  a.hmc_set_rand_momentum(mf.as_typed<RealD>(), rs);
}

inline void fsel_mk_field_selection(FieldSelection& fsel, const Geometry& geo,
                                    const int64_t val)
{
  mk_field_selection(fsel.f_rank, geo, val);
}

inline void fsel_mk_field_selection_rand(FieldSelection& fsel,
                                         const Coordinate& total_site,
                                         const Long n_per_tslice,
                                         const RngState& rs)
{
  mk_field_selection(fsel.f_rank, total_site, n_per_tslice, rs);
}

inline void fsel_add_field_selection_psel(FieldSelection& fsel,
                                          const PointsSelection& psel,
                                          const Long rank_psel)
{
  add_field_selection(fsel.f_rank, psel, rank_psel);
}

inline void fsel_add_field_selection_fsel(FieldSelection& fsel,
                                          const FieldSelection& fsel0)
{
  add_field_selection(fsel.f_rank, fsel0);
}

inline RealD gf_gauge_functional(const Field& gf, const std::vector<Int>& dirs)
{
  return gf_gauge_functional(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), dirs);
}

inline RealD gf_gauge_divergence(const Field& gf, const std::vector<Int>& dirs)
{
  return gf_gauge_divergence(
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), dirs);
}

inline RealD gf_gauge_unitarity_error(const Field& f)
{
  return gf_gauge_unitarity_error(f.as_typed<ColorMatrix>());
}

inline GaugeFixingInfo gf_fix_gauge(Field& gt, const Field& gf,
                                    const std::vector<Int>& dirs,
                                    const Int max_iter, const RealD eps,
                                    const RealD alpha, const bool verbose,
                                    const Int check_every)
{
  return gf_fix_gauge(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), dirs, max_iter,
      eps, alpha, verbose, check_every);
}

inline GaugeFixingInfo gf_fix_landau_gauge(Field& gt, const Field& gf,
                                           const Int max_iter, const RealD eps,
                                           const RealD alpha,
                                           const bool verbose,
                                           const Int check_every)
{
  return gf_fix_landau_gauge(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), max_iter, eps,
      alpha, verbose, check_every);
}

inline GaugeFixingInfo gf_fix_coulomb_gauge(Field& gt, const Field& gf,
                                            const Int max_iter, const RealD eps,
                                            const RealD alpha,
                                            const bool verbose,
                                            const Int check_every)
{
  return gf_fix_coulomb_gauge(
      field_any_detail::field_as<GaugeTransform, ColorMatrix>(gt),
      field_any_detail::field_as<GaugeField, ColorMatrix>(gf), max_iter, eps,
      alpha, verbose, check_every);
}

}  // namespace qlat
