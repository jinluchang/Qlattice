#include <qlat/contract-field.h>
#include <qlat/contract-hvp.h>
#include <qlat/contract-pion.h>
#include <qlat/dslash.h>
#include <qlat/fermion-action.h>
#include <qlat/field-double.h>
#include <qlat/field-expand.h>
#include <qlat/field-fft.h>
#include <qlat/field-ops.h>
#include <qlat/field-shuffle.h>
#include <qlat/field.h>
#include <qlat/qcd-prop.h>
#include <qlat/qcd-smear.h>
#include <qlat/qcd-topology.h>
#include <qlat/qlat.h>
#include <qlat/selected-field.h>
#include <qlat/selected-points.h>
#include <qlat/vector_utils/utils_check_fun.h>
#include <qlat/vector_utils/utils_construction.h>
#include <qlat/vector_utils/utils_io_vec.h>
#include <qlat/vector_utils/utils_read_txt.h>
#include <qlat/wilson-flow.h>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "field-dispatch.h"

namespace qlat
{  //

namespace
{  //

[[noreturn]] void throw_value_error(const std::string& message)
{
  throw std::invalid_argument("ValueError: " + message);
}

void check_valid_dtype(const DataType dtype, const char* op)
{
  if (!is_valid_field_elem_type(dtype)) {
    const std::string name =
        is_valid_dtype(dtype) ? dtype_name(dtype) : std::string("invalid");
    throw std::invalid_argument(std::string("ValueError: ") + op +
                                ": invalid field element type '" + name + "'");
  }
}

void require_same_dtype(const DataType dst, const DataType src, const char* op)
{
  if (dst != src) {
    throw_value_error(std::string(op) + ": dtype mismatch (" +
                      field_elem_type_name(dst) + " vs " +
                      field_elem_type_name(src) + ")");
  }
}

void require_geometry_included(const Geometry& src_geo, const Geometry& dst_geo,
                               const char* op)
{
  if (!is_matching_geo_included(src_geo, dst_geo) || src_geo.eo != dst_geo.eo) {
    throw_value_error(std::string(op) +
                      ": source geometry is not included in the destination "
                      "geometry");
  }
}

void require_matching_geometry(const Geometry& geo1, const Geometry& geo2,
                               const char* op)
{
  if (!is_matching_geo(geo1, geo2) || geo1.eo != geo2.eo) {
    throw_value_error(std::string(op) + ": geometry mismatch");
  }
}

bool fsel_initialized(const FieldSelection& fsel)
{
  return fsel.f_rank.initialized;
}

void require_field_selection_initialized(const FieldSelection& fsel,
                                         const char* op)
{
  if (!fsel_initialized(fsel)) {
    throw_value_error(std::string(op) + ": field selection is not initialized");
  }
}

void require_points_selection_initialized(const PointsSelection& psel,
                                          const char* op)
{
  if (!psel.initialized) {
    throw_value_error(std::string(op) +
                      ": points selection is not initialized");
  }
}

Geometry geometry_from_psel(const PointsSelection& psel)
{
  Geometry geo;
  if (psel.initialized && volume(psel.total_site) != 0) {
    geo = Geometry(psel.total_site);
  }
  return geo;
}

template <typename Alias, typename M>
Alias& field_as(Field& f)
{
  return reinterpret_cast<Alias&>(f.as_typed<M>());
}

template <typename Alias, typename M>
const Alias& field_as(const Field& f)
{
  return reinterpret_cast<const Alias&>(f.as_typed<M>());
}

template <typename Alias, typename M>
Alias& sfield_as(SelectedField& sf)
{
  return reinterpret_cast<Alias&>(sf.as_typed<M>());
}

template <typename Alias, typename M>
const Alias& sfield_as(const SelectedField& sf)
{
  return reinterpret_cast<const Alias&>(sf.as_typed<M>());
}

template <typename Alias, typename M>
Alias& spoints_as(SelectedPoints& sp)
{
  return reinterpret_cast<Alias&>(sp.as_typed<M>());
}

template <typename Alias, typename M>
const Alias& spoints_as(const SelectedPoints& sp)
{
  return reinterpret_cast<const Alias&>(sp.as_typed<M>());
}

template <typename M, typename N>
constexpr bool astype_pair_allowed()
{
  if constexpr (std::is_same_v<M, N>) {
    return true;
  } else if constexpr ((is_real<M>() || is_complex<M>()) &&
                       (is_real<N>() || is_complex<N>())) {
    return !(is_complex<M>() && is_real<N>());
  } else {
    return false;
  }
}

template <typename N, typename M>
qacc N astype_convert_elem(const M& x)
{
  if constexpr (std::is_same_v<M, N>) {
    return x;
  } else if constexpr (is_real<M>() && is_real<N>()) {
    return static_cast<N>(x);
  } else if constexpr (is_real<M>() && is_complex<N>()) {
    using RealN = typename IsBasicDataType<N>::ElementaryType;
    return N(static_cast<RealN>(x), static_cast<RealN>(0));
  } else if constexpr (is_complex<M>() && is_complex<N>()) {
    using RealN = typename IsBasicDataType<N>::ElementaryType;
    return N(static_cast<RealN>(x.real()), static_cast<RealN>(x.imag()));
  } else {
    return N();
  }
}

template <typename M, typename N>
void require_astype_pair(const char* op)
{
  if constexpr (!astype_pair_allowed<M, N>()) {
    throw_value_error(std::string(op) + ": invalid conversion from " +
                      field_elem_type_name(FieldElemTypeOf<M>::elem_type) +
                      " to " +
                      field_elem_type_name(FieldElemTypeOf<N>::elem_type));
  }
}

}  // namespace

CommPlan make_comm_plan(const Field& marks)
{
  field_detail::check_handle_metadata(marks, "make_comm_plan");
  if (marks.elem_type != DataType::Char) {
    throw_value_error("make_comm_plan: marks must be a Char Field");
  }
  const FieldT<Char>& m = marks.as_typed<Char>();
  return qlat::make_comm_plan(*(const CommMarks*)&m);
}

void refresh_expanded(Field& f, const CommPlan& plan)
{
  field_detail::check_handle_metadata(f, "refresh_expanded");
  field_detail::visit_payload(
      f.data, [&](auto& x, auto) { refresh_expanded(x, plan); });
}

void refresh_expanded(Field& f)
{
  field_detail::check_handle_metadata(f, "refresh_expanded");
  field_detail::visit_payload(f.data,
                              [&](auto& x, auto) { refresh_expanded(x); });
}

void refresh_expanded_1(Field& f)
{
  field_detail::check_handle_metadata(f, "refresh_expanded_1");
  field_detail::visit_payload(f.data,
                              [&](auto& x, auto) { refresh_expanded_1(x); });
}

namespace
{  //
//
ga_M cps_gamma(const Int g0)
{
  ga_matrices_cps ga_cps;
  std::vector<ga_M> gL;
  gL.resize(16);
  Int o = 0;
  for (Int i = 0; i < 6; i++) {
    gL[o] = ga_cps.ga[0][i];
    o += 1;
  }
  for (Int i = 2; i < 6; i++) {
    gL[o] = ga_cps.ga[1][i];
    o += 1;
  }
  for (Int i = 3; i < 6; i++) {
    gL[o] = ga_cps.ga[2][i];
    o += 1;
  }
  for (Int i = 4; i < 6; i++) {
    gL[o] = ga_cps.ga[3][i];
    o += 1;
  }
  for (Int i = 5; i < 6; i++) {
    gL[o] = ga_cps.ga[4][i];
    o += 1;
  }
  return gL[g0];
}
//
}  // namespace

void gf_ape_smear(Field& gf, const Field& gf0, const RealD alpha,
                  const Long num_step)
{
  gf_ape_smear(field_as<GaugeField, ColorMatrix>(gf),
               field_as<GaugeField, ColorMatrix>(gf0), alpha, num_step);
}

void gf_su_projection(Field& gf, const RealD tolerance)
{
  gf_su_projection(field_as<GaugeField, ColorMatrix>(gf), tolerance);
}

void gf_ape_smear_no_proj_rescaling(Field& gf, const Field& gf0,
                                    const RealD alpha, const Long num_step)
{
  gf_ape_smear_no_proj_rescaling(field_as<GaugeField, ColorMatrix>(gf),
                                 field_as<GaugeField, ColorMatrix>(gf0), alpha,
                                 num_step);
}

void gf_ape_smear_no_proj(Field& gf, const Field& gf0, const RealD alpha,
                          const Long num_step, const RealD& accumulated_alpha)
{
  gf_ape_smear_no_proj(field_as<GaugeField, ColorMatrix>(gf),
                       field_as<GaugeField, ColorMatrix>(gf0), alpha, num_step,
                       accumulated_alpha);
}

void gf_ape_smear_spatial(Field& gf, const Field& gf0, const RealD alpha,
                          const Long num_step)
{
  gf_ape_smear_spatial(field_as<GaugeField, ColorMatrix>(gf),
                       field_as<GaugeField, ColorMatrix>(gf0), alpha, num_step);
}

void gf_hyp_smear(Field& gf, const Field& gf0, const RealD alpha1,
                  const RealD alpha2, const RealD alpha3, const Long num_step)
{
  gf_hyp_smear(field_as<GaugeField, ColorMatrix>(gf),
               field_as<GaugeField, ColorMatrix>(gf0), alpha1, alpha2, alpha3,
               num_step);
}

void prop_smear(Field& prop, const Field& gf, const RealD coef,
                const Int num_step, const CoordinateD& mom,
                const bool smear_in_time_dir)
{
  prop_smear(field_as<Prop, WilsonMatrix>(prop),
             field_as<GaugeField, ColorMatrix>(gf), coef, num_step, mom,
             smear_in_time_dir);
}

void prop_smear_qlat_convention(Field& prop, const Field& gf, const RealD coef,
                                const Int num_step, const CoordinateD& mom,
                                const bool smear_in_time_dir, const Int mode)
{
  prop_smear_qlat_convention(field_as<Prop, WilsonMatrix>(prop),
                             field_as<GaugeField, ColorMatrix>(gf), coef,
                             num_step, mom, smear_in_time_dir, mode);
}

void prop_spatial_smear_no_comm_vec(std::vector<Field>& ff_vec, const Field& gf,
                                    const RealD coef, const Long step,
                                    const CoordinateD& mom)
{
  std::vector<FermionField4d> tvec;
  tvec.reserve(ff_vec.size());
  for (const auto& x : ff_vec) {
    tvec.push_back(*(const FermionField4d*)&x.as_typed<WilsonVector>());
  }
  prop_spatial_smear_no_comm(tvec, field_as<GaugeField, ColorMatrix>(gf), coef,
                             step, mom);
  ff_vec.clear();
  ff_vec.reserve(tvec.size());
  for (const auto& x : tvec) {
    ff_vec.push_back(Field::from_typed(FieldT<WilsonVector>(x)));
  }
}

RealD gf_local_avg_plaq(const Field& gf, const Coordinate& block_site)
{
  return gf_local_avg_plaq(field_as<GaugeField, ColorMatrix>(gf), block_site);
}

void gf_stout_smear(Field& gf, const Field& gf0, const RealD step_size,
                    const Long num_step)
{
  gf_stout_smear(field_as<GaugeField, ColorMatrix>(gf),
                 field_as<GaugeField, ColorMatrix>(gf0), step_size, num_step);
}

void gf_stout_smear_block(Field& gf, const Field& gf0,
                          const Coordinate& block_site, const RealD step_size,
                          const Long num_step)
{
  gf_stout_smear_block(field_as<GaugeField, ColorMatrix>(gf),
                       field_as<GaugeField, ColorMatrix>(gf0), block_site,
                       step_size, num_step);
}

void gf_stout_smear_local(Field& gf, const Field& gf0,
                          const Coordinate& block_site, const RealD step_size,
                          const Long num_step)
{
  gf_stout_smear_local(field_as<GaugeField, ColorMatrix>(gf),
                       field_as<GaugeField, ColorMatrix>(gf0), block_site,
                       step_size, num_step);
}

RealD gf_energy_density(const Field& gf)
{
  return gf_energy_density(field_as<GaugeField, ColorMatrix>(gf));
}

void gf_energy_density_field(Field& fd, const Field& gf)
{
  gf_energy_density_field(fd.as_typed<RealD>(),
                          field_as<GaugeField, ColorMatrix>(gf));
}

void gf_energy_density_dir_field(Field& fd, const Field& gf)
{
  gf_energy_density_dir_field(fd.as_typed<RealD>(),
                              field_as<GaugeField, ColorMatrix>(gf));
}

void set_plaq_flow_z(Field& z, const Field& gf, const Field& plaq_factor)
{
  set_plaq_flow_z(field_as<GaugeMomentum, ColorMatrix>(z),
                  field_as<GaugeField, ColorMatrix>(gf),
                  plaq_factor.as_typed<RealD>());
}

void set_wilson_flow_z(Field& z, const Field& gf, const RealD c1)
{
  set_wilson_flow_z(field_as<GaugeMomentum, ColorMatrix>(z),
                    field_as<GaugeField, ColorMatrix>(gf), c1);
}

void gf_wilson_flow_step(Field& gf, const Field& gf0, const RealD epsilon,
                         const RealD c1)
{
  gf_wilson_flow_step(field_as<GaugeField, ColorMatrix>(gf),
                      field_as<GaugeField, ColorMatrix>(gf0), epsilon, c1);
}

void gf_wilson_flow_step_euler(Field& gf, const Field& gf0, const RealD epsilon,
                               const RealD c1)
{
  gf_wilson_flow_step_euler(field_as<GaugeField, ColorMatrix>(gf),
                            field_as<GaugeField, ColorMatrix>(gf0), epsilon,
                            c1);
}

void set_local_tree_gauge_f_dir(Field& f_dir, const Geometry& geo,
                                const Coordinate& block_site,
                                const bool is_uniform, const RngState& rs)
{
  set_local_tree_gauge_f_dir(f_dir.as_typed<Int>(), geo, block_site, is_uniform,
                             rs);
}

void gt_local_tree_gauge(Field& gt_inv, const Field& gf, const Field& f_dir,
                         const Int num_step)
{
  gt_local_tree_gauge(field_as<GaugeTransform, ColorMatrix>(gt_inv),
                      field_as<GaugeField, ColorMatrix>(gf),
                      f_dir.as_typed<Int>(), num_step);
}

void clf_plaq_action_density_field(Field& topf, const Field& gf)
{
  clf_plaq_action_density_field(topf.as_typed<RealD>(),
                                field_as<GaugeField, ColorMatrix>(gf));
}

void clf_spatial_plaq_action_density_field(Field& topf, const Field& gf)
{
  clf_spatial_plaq_action_density_field(topf.as_typed<RealD>(),
                                        field_as<GaugeField, ColorMatrix>(gf));
}

void clf_topology_field(Field& topf, const Field& gf)
{
  clf_topology_field(topf.as_typed<RealD>(),
                     field_as<GaugeField, ColorMatrix>(gf));
}

void clf_topology_field_5(Field& topf, const Field& gf)
{
  clf_topology_field_5(topf.as_typed<RealD>(),
                       field_as<GaugeField, ColorMatrix>(gf));
}

void clf_topology_field_5_terms(Field& topf, const Field& gf)
{
  clf_topology_field_5_terms(topf.as_typed<RealD>(),
                             field_as<GaugeField, ColorMatrix>(gf));
}

RealD topology_charge_5(const Field& gf)
{
  return topology_charge_5(field_as<GaugeField, ColorMatrix>(gf));
}

RealD gf_gauge_functional(const Field& gf, const std::vector<Int>& dirs)
{
  return gf_gauge_functional(field_as<GaugeField, ColorMatrix>(gf), dirs);
}

RealD gf_gauge_divergence(const Field& gf, const std::vector<Int>& dirs)
{
  return gf_gauge_divergence(field_as<GaugeField, ColorMatrix>(gf), dirs);
}

RealD gf_gauge_unitarity_error(const Field& f)
{
  return gf_gauge_unitarity_error(f.as_typed<ColorMatrix>());
}

GaugeFixingInfo gf_fix_gauge(Field& gt, const Field& gf,
                             const std::vector<Int>& dirs, const Int max_iter,
                             const RealD eps, const RealD alpha,
                             const bool verbose, const Int check_every)
{
  return gf_fix_gauge(field_as<GaugeTransform, ColorMatrix>(gt),
                      field_as<GaugeField, ColorMatrix>(gf), dirs, max_iter,
                      eps, alpha, verbose, check_every);
}

GaugeFixingInfo gf_fix_landau_gauge(Field& gt, const Field& gf,
                                    const Int max_iter, const RealD eps,
                                    const RealD alpha, const bool verbose,
                                    const Int check_every)
{
  return gf_fix_landau_gauge(field_as<GaugeTransform, ColorMatrix>(gt),
                             field_as<GaugeField, ColorMatrix>(gf), max_iter,
                             eps, alpha, verbose, check_every);
}

GaugeFixingInfo gf_fix_coulomb_gauge(Field& gt, const Field& gf,
                                     const Int max_iter, const RealD eps,
                                     const RealD alpha, const bool verbose,
                                     const Int check_every)
{
  return gf_fix_coulomb_gauge(field_as<GaugeTransform, ColorMatrix>(gt),
                              field_as<GaugeField, ColorMatrix>(gf), max_iter,
                              eps, alpha, verbose, check_every);
}

void contract_pion(LatData& ld, const Field& prop, const Int tslice_src)
{
  contract_pion(ld, field_as<Prop, WilsonMatrix>(prop), tslice_src);
}

void contract_pion(LatData& ld, const SelectedField& prop, const Int tslice_src,
                   const FieldSelection& fsel)
{
  contract_pion(ld, sfield_as<SelProp, WilsonMatrix>(prop), tslice_src, fsel);
}

void contract_chvp3(LatData& ld, const SelectedField& prop1,
                    const SelectedField& prop2, const Int tslice_src,
                    const FieldSelection& fsel)
{
  contract_chvp3(ld, sfield_as<SelProp, WilsonMatrix>(prop1),
                 sfield_as<SelProp, WilsonMatrix>(prop2), tslice_src, fsel);
}

void py_contract_chvp_16(Field& chvp, const Field& prop1, const Field& prop2)
{
  contract_chvp_16(field_as<FieldM<ComplexD, 16>, ComplexD>(chvp),
                   field_as<Prop, WilsonMatrix>(prop1),
                   field_as<Prop, WilsonMatrix>(prop2));
}

RealD py_diff_gauge(Field& g0, Field& g1)
{
  return diff_gauge(field_as<GaugeField, ColorMatrix>(g0),
                    field_as<GaugeField, ColorMatrix>(g1));
}

void py_diff_prop(Field& p0, Field& p1)
{
  diff_prop(field_as<Prop, WilsonMatrix>(p0), field_as<Prop, WilsonMatrix>(p1));
}

void ff_apply_gauge_transformation(Field& ff, const Field& ff0, const Field& gt)
{
  ff_apply_gauge_transformation(field_as<FermionField4d, WilsonVector>(ff),
                                field_as<FermionField4d, WilsonVector>(ff0),
                                field_as<GaugeTransform, ColorMatrix>(gt));
}

void prop_apply_gauge_transformation(Field& prop, const Field& prop0,
                                     const Field& gt)
{
  prop_apply_gauge_transformation(field_as<Prop, WilsonMatrix>(prop),
                                  field_as<Prop, WilsonMatrix>(prop0),
                                  field_as<GaugeTransform, ColorMatrix>(gt));
}

void prop_apply_gauge_transformation(SelectedField& prop,
                                     const SelectedField& prop0,
                                     const Field& gt,
                                     const FieldSelection& fsel)
{
  prop_apply_gauge_transformation(
      prop.as_typed<WilsonMatrix>(), prop0.as_typed<WilsonMatrix>(),
      field_as<GaugeTransform, ColorMatrix>(gt), fsel);
}

void prop_apply_gauge_transformation(SelectedPoints& prop,
                                     const SelectedPoints& prop0,
                                     const Field& gt,
                                     const PointsSelection& psel)
{
  prop_apply_gauge_transformation(
      prop.as_typed<WilsonMatrix>(), prop0.as_typed<WilsonMatrix>(),
      field_as<GaugeTransform, ColorMatrix>(gt), psel);
}

void py_load_gwu_link(const char* filename, Field& gf, const bool read)
{
  load_gwu_link(filename, field_as<GaugeField, ColorMatrix>(gf), read);
}

void py_save_gwu_prop(const char* filename, Field& prop)
{
  save_gwu_prop(filename, field_as<Prop, WilsonMatrix>(prop));
}

void py_load_gwu_prop(const char* filename, Field& prop)
{
  load_gwu_prop(filename, field_as<Prop, WilsonMatrix>(prop));
}

void py_save_gwu_noiP(const char* filename, Field& prop)
{
  save_gwu_noiP(filename, field_as<Prop, WilsonMatrix>(prop));
}

void py_load_gwu_noiP(const char* filename, Field& prop)
{
  load_gwu_noiP(filename, field_as<Prop, WilsonMatrix>(prop));
}

void py_load_qlat_link(const std::string& filename, Field& gf)
{
  load_qlat_link(filename, field_as<GaugeField, ColorMatrix>(gf));
}

void py_save_qlat_link(const std::string& filename, Field& gf)
{
  save_qlat_link(filename, field_as<GaugeField, ColorMatrix>(gf));
}

void py_random_point_src(Field& prop, const Int seed)
{
  random_point_src(field_as<Prop, WilsonMatrix>(prop), seed);
}

void py_make_point_prop(Field& prop, const Coordinate& sp)
{
  make_point_prop(field_as<Prop, WilsonMatrix>(prop), sp);
}

void py_make_volume_src(Field& src, const Int seed, const Int mix_color,
                        const Int mix_spin, const Int tini)
{
  make_volume_src(field_as<Prop, WilsonMatrix>(src), seed, mix_color, mix_spin,
                  tini);
}

void py_local_sequential_source(Field& res, Field& src,
                                const std::vector<Int>& tseq, const Int gammai)
{
  qlat::vector<Int> tseq_v(tseq);
  local_sequential_source(field_as<Prop, WilsonMatrix>(res),
                          field_as<Prop, WilsonMatrix>(src), tseq_v, gammai);
}

void py_meson_corrE(Field& p1, Field& p2, const Int ga, const Int gb,
                    const std::string& filename, const Coordinate& mom,
                    const Int invmode, const Int tini, const std::string& info,
                    const Int shift_end)
{
  meson_corrE(field_as<Prop, WilsonMatrix>(p1),
              field_as<Prop, WilsonMatrix>(p2), ga, gb, filename, mom, invmode,
              tini, info, shift_end);
}

void py_prop4d_conj(Field& prop, const Int rotate)
{
  prop4d_conj(field_as<Prop, WilsonMatrix>(prop), rotate);
}

void py_prop4d_src_gamma(Field& src, const Int g0, const Int Conj)
{
  ga_M ga = cps_gamma(g0);
  prop4d_src_gamma(field_as<Prop, WilsonMatrix>(src), ga, Conj);
}

void py_prop4d_sink_gamma(Field& src, const Int g0, const Int Conj)
{
  ga_M ga = cps_gamma(g0);
  prop4d_sink_gamma(field_as<Prop, WilsonMatrix>(src), ga, Conj);
}

void field_shift(Field& f, const Field& f1, const Coordinate& shift)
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
void field_shift(SelectedField& sf, FieldSelection& fsel,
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
void qswap_cast(Field& f1, Field& f2)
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
void qswap_cast(SelectedField& f1, SelectedField& f2)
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
void qswap_cast(SelectedPoints& f1, SelectedPoints& f2)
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
Geometry qswap_cast(Field& f1, SelectedPoints& f2)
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
Geometry qswap_cast(Field& f1, SelectedPoints& f2, const Geometry& geo2)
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
Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2)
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
Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2, const Geometry& geo2)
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
void qswap_cast(PointsSelection& f1, SelectedPoints& f2,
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
RealD scalar_action_action_node(ScalarAction& a, const Field& f)
{
  return a.action_node(f.as_typed<RealD>());
}
RealD scalar_action_hmc_m_hamilton_node(ScalarAction& a,
                                        const Field& sm_complex,
                                        const Field& masses)
{
  return a.hmc_m_hamilton_node(sm_complex.as_typed<ComplexD>(),
                               masses.as_typed<RealD>());
}
void scalar_action_hmc_set_force(ScalarAction& a, Field& sm_force,
                                 const Field& sf)
{
  a.hmc_set_force(sm_force.as_typed<RealD>(), sf.as_typed<RealD>());
}
void scalar_action_hmc_field_evolve(ScalarAction& a, Field& sf_complex,
                                    const Field& sm_complex,
                                    const Field& masses, const RealD step_size)
{
  a.hmc_field_evolve(sf_complex.as_typed<ComplexD>(),
                     sm_complex.as_typed<ComplexD>(), masses.as_typed<RealD>(),
                     step_size);
}
RealD scalar_action_sum_sq(ScalarAction& a, const Field& f)
{
  return a.sum_sq(f.as_typed<RealD>());
}
void scalar_action_axial_current_node(ScalarAction& a, Field& axial_current,
                                      const Field& sf)
{
  a.axial_current_node(axial_current.as_typed<RealD>(), sf.as_typed<RealD>());
}
void scalar_action_hmc_set_rand_momentum(ScalarAction& a, Field& sm_complex,
                                         const Field& masses,
                                         const RngState& rs)
{
  a.hmc_set_rand_momentum(sm_complex.as_typed<ComplexD>(),
                          masses.as_typed<RealD>(), rs);
}
void scalar_action_hmc_predict_field(ScalarAction& a, Field& field_ft,
                                     const Field& momentum_ft,
                                     const Field& masses, const RealD vev_sigma)
{
  a.hmc_predict_field(field_ft.as_typed<ComplexD>(),
                      momentum_ft.as_typed<ComplexD>(),
                      masses.as_typed<RealD>(), vev_sigma);
}
void scalar_action_get_polar_field(ScalarAction& a, Field& polar_fields,
                                   const Field& sf)
{
  a.get_polar_field(polar_fields.as_typed<RealD>(), sf.as_typed<RealD>());
}
void scalar_action_hmc_estimate_mass(ScalarAction& a, Field& masses,
                                     const Field& field_ft,
                                     const Field& force_ft, const RealD phi0)
{
  a.hmc_estimate_mass(masses.as_typed<RealD>(), field_ft.as_typed<ComplexD>(),
                      force_ft.as_typed<ComplexD>(), phi0);
}
void scalar_action_to_mass_factor(ScalarAction& a, Field& sin_domega)
{
  a.to_mass_factor(sin_domega.as_typed<RealD>());
}
RealD qm_action_action_node(QMAction& a, Field& f)
{
  return a.action_node(f.as_typed<RealD>());
}
RealD qm_action_hmc_m_hamilton_node(QMAction& a, const Field& mf)
{
  return a.hmc_m_hamilton_node(mf.as_typed<RealD>());
}
RealD qm_action_sum_sq(QMAction& a, const Field& f)
{
  return a.sum_sq(f.as_typed<RealD>());
}
void qm_action_hmc_set_force(QMAction& a, Field& force, Field& f)
{
  a.hmc_set_force(force.as_typed<RealD>(), f.as_typed<RealD>());
}
void qm_action_hmc_field_evolve(QMAction& a, Field& f, const Field& mf,
                                const RealD step_size)
{
  a.hmc_field_evolve(f.as_typed<RealD>(), mf.as_typed<RealD>(), step_size);
}
void qm_action_hmc_set_rand_momentum(QMAction& a, Field& mf, const RngState& rs)
{
  a.hmc_set_rand_momentum(mf.as_typed<RealD>(), rs);
}

void py_set_marks_field_all(Field& marks, const Geometry& geo,
                            const Int multiplicity, const std::string& tag)
{
  set_marks_field_all(*(CommMarks*)&marks.as_typed<Char>(), geo, multiplicity,
                      tag);
}
void reflect_field(Field& f)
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
void py_set_phase_field(Field& f, const CoordinateD& lmom)
{
  if (f.elem_type == DataType::ComplexD) {
    set_phase_field(*(FieldM<ComplexD, 1>*)&f.as_typed<ComplexD>(), lmom);
    return;
  }
  qerr("py_set_phase_field: unsupported Field element type");
}
void shuffle_field_vec(std::vector<Field>& fs, const Field& f,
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
void shuffle_field_back_vec(Field& f, const std::vector<Field>& fs,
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
void split_fields_vec(std::vector<Field>& vec, const Field& f)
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
void merge_fields_vec(Field& f, const std::vector<Field>& vec)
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
void merge_fields_ms_vec(Field& f, const std::vector<Field>& vec,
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

void py_fft_complex_fields_vec(std::vector<Field>& vec,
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

void gf_reduce_half(Field& hgf, const Field& gf)
{
  gf_reduce_half(field_as<GaugeField, ColorMatrix>(hgf),
                 field_as<GaugeField, ColorMatrix>(gf));
}
RealD gf_avg_plaq(const Field& gf)
{
  return gf_avg_plaq(field_as<GaugeField, ColorMatrix>(gf));
}
RealD gf_avg_spatial_plaq(const Field& gf)
{
  return gf_avg_spatial_plaq(field_as<GaugeField, ColorMatrix>(gf));
}
RealD gf_avg_link_trace(const Field& gf)
{
  return gf_avg_link_trace(field_as<GaugeField, ColorMatrix>(gf));
}
void gf_plaq_field(Field& f_plaq, const Field& gf)
{
  gf_plaq_field(f_plaq.as_typed<RealD>(),
                field_as<GaugeField, ColorMatrix>(gf));
}
void unitarize(Field& gf) { unitarize(gf.as_typed<ColorMatrix>()); }
void make_tr_less_anti_herm_matrix(Field& fc)
{
  make_tr_less_anti_herm_matrix(fc.as_typed<ColorMatrix>());
}
void twist_boundary_at_boundary(Field& gf, const RealD lmom, const Int mu)
{
  twist_boundary_at_boundary(field_as<GaugeField, ColorMatrix>(gf), lmom, mu);
}
ColorMatrix gf_avg_wilson_loop(const Field& gf, const Int l, const Int t)
{
  return gf_avg_wilson_loop(field_as<GaugeField, ColorMatrix>(gf), l, t);
}
void set_g_rand_color_matrix_field(Field& fc, const RngState& rs,
                                   const RealD sigma, const Int n_step)
{
  set_g_rand_color_matrix_field(fc.as_typed<ColorMatrix>(), rs, sigma, n_step);
}
void gf_wilson_line_no_comm(Field& wilson_line_field,
                            const Int wilson_line_field_m, const Field& gf_ext,
                            const std::vector<Int>& path)
{
  gf_wilson_line_no_comm(wilson_line_field.as_typed<ColorMatrix>(),
                         wilson_line_field_m,
                         field_as<GaugeField, ColorMatrix>(gf_ext), path);
}
void gf_wilson_line_no_comm(Field& wilson_line_field,
                            const Int wilson_line_field_m, const Field& gf_ext,
                            const std::vector<Int>& path,
                            const std::vector<Int>& path_n)
{
  gf_wilson_line_no_comm(
      wilson_line_field.as_typed<ColorMatrix>(), wilson_line_field_m,
      field_as<GaugeField, ColorMatrix>(gf_ext), path, path_n);
}
void gt_apply_gauge_transformation(Field& gt0, const Field& gt1)
{
  gt_apply_gauge_transformation(field_as<GaugeTransform, ColorMatrix>(gt0),
                                field_as<GaugeTransform, ColorMatrix>(gt1));
}
void gt_apply_gauge_transformation(Field& gt, const Field& gt0,
                                   const Field& gt1)
{
  gt_apply_gauge_transformation(field_as<GaugeTransform, ColorMatrix>(gt),
                                field_as<GaugeTransform, ColorMatrix>(gt0),
                                field_as<GaugeTransform, ColorMatrix>(gt1));
}
void gf_apply_gauge_transformation(Field& gf, const Field& gf0, const Field& gt,
                                   const bool is_dagger)
{
  gf_apply_gauge_transformation(field_as<GaugeField, ColorMatrix>(gf),
                                field_as<GaugeField, ColorMatrix>(gf0),
                                field_as<GaugeTransform, ColorMatrix>(gt),
                                is_dagger);
}
void gt_invert(Field& gt, const Field& gt0)
{
  gt_invert(field_as<GaugeTransform, ColorMatrix>(gt),
            field_as<GaugeTransform, ColorMatrix>(gt0));
}
Long invert_dwf_qed(Field& f_out4d, const Field& f_in4d, const Field& gf1,
                    const RealD mass, const RealD m5, const Int ls,
                    const vector<ComplexD>& t_wick_phase_factor_vec,
                    const bool is_dagger, const RealD stop_rsd,
                    const Long max_num_iter)
{
  return invert_dwf_qed(f_out4d.as_typed<ComplexD>(),
                        f_in4d.as_typed<ComplexD>(), gf1.as_typed<ComplexD>(),
                        mass, m5, ls, t_wick_phase_factor_vec, is_dagger,
                        stop_rsd, max_num_iter);
}
Long cg_with_m_dwf_qed(Field& f_out5d, const Field& f_in5d, const Field& gf1,
                       const RealD mass, const RealD m5, const Int ls,
                       const vector<ComplexD>& t_wick_phase_factor_vec,
                       const bool is_dagger, const RealD stop_rsd,
                       const Long max_num_iter)
{
  return cg_with_m_dwf_qed(
      f_out5d.as_typed<ComplexD>(), f_in5d.as_typed<ComplexD>(),
      gf1.as_typed<ComplexD>(), mass, m5, ls, t_wick_phase_factor_vec,
      is_dagger, stop_rsd, max_num_iter);
}
void multiply_m_dwf_qed(Field& f_out, const Field& f_in, const Field& gf1,
                        const RealD mass, const RealD m5, const Int ls,
                        const vector<ComplexD>& t_wick_phase_factor_vec,
                        const bool is_dagger)
{
  multiply_m_dwf_qed(f_out.as_typed<ComplexD>(), f_in.as_typed<ComplexD>(),
                     gf1.as_typed<ComplexD>(), mass, m5, ls,
                     t_wick_phase_factor_vec, is_dagger);
}
void set_unit(Field& f, const ComplexD& coef)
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
void qnorm_field(Field& f, const Field& f1)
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
void set_u_rand(Field& sp, const RngState& rs, const RealD lower,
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
void set_g_rand(Field& sp, const RngState& rs, const RealD center,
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
void qnorm_field(SelectedPoints& sp, const SelectedPoints& sp1)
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
void set_u_rand(SelectedPoints& sp, const PointsSelection& psel,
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
void set_g_rand(SelectedPoints& sp, const PointsSelection& psel,
                const RngState& rs, const RealD center, const RealD sigma)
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
void field_glb_sum(SelectedPoints& sp, const Field& f)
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
void field_glb_sum_tslice(SelectedPoints& sp, const Field& f, const Int t_dir)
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
void field_glb_max(SelectedPoints& sp, const Field& f)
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
void field_glb_min(SelectedPoints& sp, const Field& f)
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
void acc_field(Field& f, const SelectedPoints& sp, const Geometry& geo,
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
void field_glb_sum_tslice(SelectedPoints& sp, const SelectedField& sf,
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
void acc_field(Field& f, const SelectedField& sf, const FieldSelection& fsel)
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
void qnorm_field(SelectedField& f, const SelectedField& f1)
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
void set_u_rand(SelectedField& sp, const FieldSelection& fsel,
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
void set_g_rand(SelectedField& sp, const FieldSelection& fsel,
                const RngState& rs, const RealD center, const RealD sigma)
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
void set_selected_points(SelectedPoints& sp, const Field& f,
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
void set_selected_points(SelectedPoints& sp, const SelectedField& sf,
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
void set_selected_points(SelectedPoints& sp, const SelectedPoints& sp0,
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
void set_field_selected(Field& f, const SelectedField& sf,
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
void set_field_selected(Field& f, const SelectedPoints& sp, const Geometry& geo,
                        const PointsSelection& psel)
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
void set_selected_points(SelectedPoints& sp, const Field& f,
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
void set_field_selected(Field& f, const SelectedPoints& sp, const Geometry& geo,
                        const PointsSelection& psel, const Int multiplicity,
                        const Int m)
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
void set_complex_from_double(Field& cf, const Field& sf)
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
void set_double_from_complex(Field& sf, const Field& cf)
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
void set_abs_from_complex(Field& sf, const Field& cf)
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
void set_ratio_double(Field& sf, const Field& sf1, const Field& sf2)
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
void less_than_double(Field& sf1, const Field& sf2, const Field& mask)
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
void invert_double(Field& sf)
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
void multiply_double(Field& sf, const Field& factor)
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
void py_field_iadd(Field& f0, const Field& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    default:
      qerr("py_field_iadd: unsupported Field element type");
      break;
  }
}
void py_field_isub(Field& f0, const Field& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    default:
      qerr("py_field_isub: unsupported Field element type");
      break;
  }
}
void py_field_imul_double(Field& f, const RealD factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Long: {
      using M = Long;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Int: {
      using M = Int;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Char: {
      using M = Char;
      f.as_typed<M>() *= factor;
      break;
    }
    default:
      qerr("py_field_imul_double: unsupported Field element type");
      break;
  }
}
void py_field_imul_complex(Field& f, const ComplexD& factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Long: {
      using M = Long;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Int: {
      using M = Int;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Char: {
      using M = Char;
      f.as_typed<M>() *= factor;
      break;
    }
    default:
      qerr("py_field_imul_complex: unsupported Field element type");
      break;
  }
}
void py_field_imul_real_field(Field& f, const Field& f1)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f.as_typed<M>() *= f1.as_typed<RealD>();
      break;
    }
    default:
      qerr("py_field_imul_real_field: unsupported Field element type");
      break;
  }
}
void py_field_imul_complex_field(Field& f, const Field& f1)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f.as_typed<M>() *= f1.as_typed<ComplexD>();
      break;
    }
    default:
      qerr("py_field_imul_complex_field: unsupported Field element type");
      break;
  }
}
void py_sfield_isub(SelectedField& f0, const SelectedField& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f0.as_typed<M>() -= f1.as_typed<M>();
      break;
    }
    default:
      qerr("py_sfield_isub: unsupported Field element type");
      break;
  }
}
void py_sfield_iadd(SelectedField& f0, const SelectedField& f1)
{
  switch (f0.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Long: {
      using M = Long;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Int: {
      using M = Int;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    case DataType::Char: {
      using M = Char;
      f0.as_typed<M>() += f1.as_typed<M>();
      break;
    }
    default:
      qerr("py_sfield_iadd: unsupported Field element type");
      break;
  }
}
void py_sfield_imul_double(SelectedField& f, const RealD factor)
{
  switch (f.elem_type) {
    case DataType::ColorMatrix: {
      using M = ColorMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonMatrix: {
      using M = WilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::NonRelWilsonMatrix: {
      using M = NonRelWilsonMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::IsospinMatrix: {
      using M = IsospinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::SpinMatrix: {
      using M = SpinMatrix;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::WilsonVector: {
      using M = WilsonVector;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexD: {
      using M = ComplexD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::ComplexF: {
      using M = ComplexF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealD: {
      using M = RealD;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::RealF: {
      using M = RealF;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Long: {
      using M = Long;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Int: {
      using M = Int;
      f.as_typed<M>() *= factor;
      break;
    }
    case DataType::Char: {
      using M = Char;
      f.as_typed<M>() *= factor;
      break;
    }
    default:
      qerr("py_sfield_imul_double: unsupported Field element type");
      break;
  }
}
void spoints_iadd_direct(SelectedPoints& x, const SelectedPoints& y)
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
void spoints_isub_direct(SelectedPoints& x, const SelectedPoints& y)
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
void spoints_imul_direct(SelectedPoints& x, const RealD factor)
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
void spoints_imul_direct(SelectedPoints& x, const ComplexD& factor)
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

Field field_copy(const Field& src)
{
  field_detail::check_handle_metadata(src, "field_copy");
  Field dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T copied;
    copied.init(s);
    dst.data = std::move(copied);
  });
  return dst;
}

SelectedField selected_field_copy(const SelectedField& src)
{
  field_detail::check_handle_metadata(src, "selected_field_copy");
  SelectedField dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T copied;
    copied = s;
    dst.data = std::move(copied);
  });
  return dst;
}

SelectedPoints selected_points_copy(const SelectedPoints& src)
{
  field_detail::check_handle_metadata(src, "selected_points_copy");
  SelectedPoints dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T copied;
    copied = s;
    dst.data = std::move(copied);
  });
  return dst;
}

Field field_zeros_like(const Field& src)
{
  field_detail::check_handle_metadata(src, "field_zeros_like");
  Field dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T out;
    if (s.initialized) {
      out.init_zero(s.get_geo(), s.multiplicity);
    } else {
      out.init(s);
    }
    dst.data = std::move(out);
  });
  return dst;
}

SelectedField selected_field_zeros_like(const SelectedField& src)
{
  field_detail::check_handle_metadata(src, "selected_field_zeros_like");
  SelectedField dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T out;
    if (s.initialized) {
      out.init_zero(s.get_geo(), s.n_elems, s.multiplicity);
      share_field_selection(out.fsel, s.fsel);
    } else {
      out = s;
    }
    dst.data = std::move(out);
  });
  return dst;
}

SelectedPoints selected_points_zeros_like(const SelectedPoints& src)
{
  field_detail::check_handle_metadata(src, "selected_points_zeros_like");
  SelectedPoints dst(src.elem_type);
  field_detail::visit_payload(src.data, [&](const auto& s, auto) {
    using T = std::decay_t<decltype(s)>;
    T out;
    if (s.initialized) {
      out.init_zero(s.n_points, s.multiplicity, s.points_dist_type);
      share_points_selection(out.psel, s.psel);
    } else {
      out = s;
    }
    dst.data = std::move(out);
  });
  return dst;
}

Field field_reinterpret(const Field& src, const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_reinterpret");
  check_valid_dtype(dtype, "field_reinterpret");
  Field dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      FieldT<N> out;
      if (!s.initialized) {
        const Long total_bytes =
            static_cast<Long>(s.multiplicity) * static_cast<Long>(sizeof(M));
        if (s.multiplicity < 0 ||
            total_bytes % static_cast<Long>(sizeof(N)) != 0) {
          throw_value_error(
              "field_reinterpret: byte size is not divisible by the "
              "target element size");
        }
        out.multiplicity =
            static_cast<Int>(total_bytes / static_cast<Long>(sizeof(N)));
        out.initialized = false;
        out.mem_order = s.mem_order;
        if (!s.geo.null()) {
          set_geo_box(out.geo, s.get_geo(), MemType::Both);
        }
      } else {
        const Long total_bytes =
            static_cast<Long>(s.multiplicity) * static_cast<Long>(sizeof(M));
        if (s.multiplicity < 0 ||
            total_bytes % static_cast<Long>(sizeof(N)) != 0) {
          throw_value_error(
              "field_reinterpret: byte size is not divisible by the "
              "target element size");
        }
        const FieldT<N> shared = s.template as_type<N>();
        out.init(shared);
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

SelectedField field_reinterpret(const SelectedField& src, const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_reinterpret");
  check_valid_dtype(dtype, "field_reinterpret");
  SelectedField dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      SelectedFieldT<N> out;
      if (!s.initialized) {
        out.init();
        out.initialized = false;
        share_field_selection(out.fsel, s.fsel);
        if (!s.geo.null()) {
          set_geo_box(out.geo, s.get_geo(), MemType::Both);
        }
      } else {
        const Long total_bytes =
            static_cast<Long>(s.multiplicity) * static_cast<Long>(sizeof(M));
        if (s.multiplicity < 0 ||
            total_bytes % static_cast<Long>(sizeof(N)) != 0) {
          throw_value_error(
              "field_reinterpret: byte size is not divisible by the "
              "target element size");
        }
        const SelectedFieldT<N> shared = s.template as_type<N>();
        out = shared;
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

SelectedPoints field_reinterpret(const SelectedPoints& src,
                                 const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_reinterpret");
  check_valid_dtype(dtype, "field_reinterpret");
  SelectedPoints dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      SelectedPointsT<N> out;
      if (!s.initialized) {
        out.init();
        out.initialized = false;
        out.points_dist_type = s.points_dist_type;
        share_points_selection(out.psel, s.psel);
      } else {
        const Long total_bytes =
            static_cast<Long>(s.multiplicity) * static_cast<Long>(sizeof(M));
        if (s.multiplicity < 0 ||
            total_bytes % static_cast<Long>(sizeof(N)) != 0) {
          throw_value_error(
              "field_reinterpret: byte size is not divisible by the "
              "target element size");
        }
        const SelectedPointsT<N> shared = s.template as_type<N>();
        out = shared;
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

namespace
{  //

template <typename M, typename N>
void field_astype_copy(FieldT<N>& out, const FieldT<M>& s,
                       const MemType exec_mem_type)
{
  qmem_for(index, s.field.size(), exec_mem_type,
           { out.field[index] = astype_convert_elem<N>(s.field[index]); });
}

template <typename M, typename N>
void selected_field_astype_copy(SelectedFieldT<N>& out,
                                const SelectedFieldT<M>& s,
                                const MemType exec_mem_type)
{
  qmem_for(index, s.field.size(), exec_mem_type,
           { out.field[index] = astype_convert_elem<N>(s.field[index]); });
}

template <typename M, typename N>
void selected_points_astype_copy(SelectedPointsT<N>& out,
                                 const SelectedPointsT<M>& s,
                                 const MemType exec_mem_type)
{
  qmem_for(index, s.points.size(), exec_mem_type,
           { out.points[index] = astype_convert_elem<N>(s.points[index]); });
}

template <typename M>
void field_assign_copy(FieldT<M>& d, const FieldT<M>& s, const Geometry& sgeo,
                       const Geometry& dgeo, const MemType exec_mem_type)
{
  qmem_for(index, s.field.size(), exec_mem_type, {
    const Coordinate xl = sgeo.coordinate_from_offset(index, s.multiplicity);
    const Int m = static_cast<Int>(index % s.multiplicity);
    if (dgeo.is_on_node(xl)) {
      d.get_elem(xl, m) = s.field[index];
    }
  });
}

}  // namespace

Field field_astype(const Field& src, const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_astype");
  check_valid_dtype(dtype, "field_astype");
  Field dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      require_astype_pair<M, N>("field_astype");
      FieldT<N> out;
      if (!s.initialized) {
        out.init();
        out.initialized = false;
        out.multiplicity = s.multiplicity;
        out.mem_order = s.mem_order;
        if (!s.geo.null()) {
          set_geo_box(out.geo, s.get_geo(), MemType::Both);
        }
      } else {
        out.init(s.get_geo(), s.multiplicity);
        const MemType exec_mem_type =
            get_copy_exec_mem_type(out.field, s.field);
        field_astype_copy(out, s, exec_mem_type);
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

SelectedField field_astype(const SelectedField& src, const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_astype");
  check_valid_dtype(dtype, "field_astype");
  SelectedField dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      require_astype_pair<M, N>("field_astype");
      SelectedFieldT<N> out;
      if (!s.initialized) {
        out.init();
        out.initialized = false;
        out.n_elems = s.n_elems;
        out.multiplicity = s.multiplicity;
        share_field_selection(out.fsel, s.fsel);
        if (!s.geo.null()) {
          set_geo_box(out.geo, s.get_geo(), MemType::Both);
        }
      } else {
        out.init(s.get_geo(), s.n_elems, s.multiplicity);
        share_field_selection(out.fsel, s.fsel);
        const MemType exec_mem_type =
            get_copy_exec_mem_type(out.field, s.field);
        selected_field_astype_copy(out, s, exec_mem_type);
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

SelectedPoints field_astype(const SelectedPoints& src, const DataType dtype)
{
  field_detail::check_handle_metadata(src, "field_astype");
  check_valid_dtype(dtype, "field_astype");
  SelectedPoints dst(dtype);
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    field_detail::visit_field_elem_type(dtype, [&](auto dtag) {
      using N = typename decltype(dtag)::type;
      require_astype_pair<M, N>("field_astype");
      SelectedPointsT<N> out;
      if (!s.initialized) {
        out.init();
        out.initialized = false;
        out.points_dist_type = s.points_dist_type;
        out.n_points = s.n_points;
        out.multiplicity = s.multiplicity;
        share_points_selection(out.psel, s.psel);
      } else {
        out.init(s.n_points, s.multiplicity, s.points_dist_type);
        share_points_selection(out.psel, s.psel);
        const MemType exec_mem_type =
            get_copy_exec_mem_type(out.points, s.points);
        selected_points_astype_copy(out, s, exec_mem_type);
      }
      dst.data = std::move(out);
    });
  });
  return dst;
}

Field field_sqrt(const Field& src)
{
  field_detail::check_handle_metadata(src, "field_sqrt");
  if (src.elem_type != DataType::RealD) {
    throw_value_error("field_sqrt: sqrt is supported only for RealD fields");
  }
  Field dst(DataType::RealD);
  const FieldT<RealD>& s = std::get<FieldT<RealD>>(src.data);
  FieldT<RealD> out;
  if (!s.initialized) {
    out.init(s);
  } else {
    set_sqrt_field(out, s);
  }
  dst.data = std::move(out);
  return dst;
}

SelectedField field_sqrt(const SelectedField& src)
{
  field_detail::check_handle_metadata(src, "field_sqrt");
  if (src.elem_type != DataType::RealD) {
    throw_value_error("field_sqrt: sqrt is supported only for RealD fields");
  }
  SelectedField dst(DataType::RealD);
  const SelectedFieldT<RealD>& s = std::get<SelectedFieldT<RealD>>(src.data);
  SelectedFieldT<RealD> out;
  if (!s.initialized) {
    out.init();
    out.initialized = false;
    out.n_elems = s.n_elems;
    out.multiplicity = s.multiplicity;
    share_field_selection(out.fsel, s.fsel);
  } else {
    set_sqrt_field(out, s);
    share_field_selection(out.fsel, s.fsel);
  }
  dst.data = std::move(out);
  return dst;
}

SelectedPoints field_sqrt(const SelectedPoints& src)
{
  field_detail::check_handle_metadata(src, "field_sqrt");
  if (src.elem_type != DataType::RealD) {
    throw_value_error("field_sqrt: sqrt is supported only for RealD fields");
  }
  SelectedPoints dst(DataType::RealD);
  const SelectedPointsT<RealD>& s = std::get<SelectedPointsT<RealD>>(src.data);
  SelectedPointsT<RealD> out;
  if (!s.initialized) {
    out.init();
    out.initialized = false;
    out.points_dist_type = s.points_dist_type;
    out.n_points = s.n_points;
    out.multiplicity = s.multiplicity;
    share_points_selection(out.psel, s.psel);
  } else {
    set_sqrt_field(out, s);
    share_points_selection(out.psel, s.psel);
  }
  dst.data = std::move(out);
  return dst;
}

void field_assign(Field& dst, const Field& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    FieldT<M>& d = std::get<FieldT<M>>(dst.data);
    if (!s.initialized) {
      if (!d.initialized) {
        d.init(s);
      }
      return;
    }
    if (!d.initialized) {
      d.init(s);
      return;
    }
    if (d.multiplicity != s.multiplicity) {
      throw_value_error("field_assign: multiplicity mismatch");
    }
    const Geometry sgeo = s.get_geo();
    const Geometry dgeo = d.get_geo();
    require_geometry_included(sgeo, dgeo, "field_assign");
    if (s.multiplicity == 0) {
      return;
    }
    const MemType exec_mem_type = get_copy_exec_mem_type(d.field, s.field);
    field_assign_copy(d, s, sgeo, dgeo, exec_mem_type);
  });
}

void field_assign(Field& dst, const SelectedField& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    FieldT<M>& d = std::get<FieldT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_field_selection_initialized(s.fsel, "field_assign");
    if (!s.get_geo().is_only_local) {
      throw_value_error(
          "field_assign: selected-field source geometry must be local");
    }
    if (d.initialized) {
      if (d.multiplicity != s.multiplicity) {
        throw_value_error("field_assign: multiplicity mismatch");
      }
      require_geometry_included(s.get_geo(), d.get_geo(), "field_assign");
    }
    set_field_selected(d, s, s.fsel);
  });
}

void field_assign(Field& dst, const SelectedPoints& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    FieldT<M>& d = std::get<FieldT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_points_selection_initialized(s.psel, "field_assign");
    if (s.n_points != s.psel.size()) {
      throw_value_error(
          "field_assign: selected-points count does not match selection");
    }
    const Geometry sgeo = geometry_from_psel(s.psel);
    if (!sgeo.initialized || !sgeo.is_only_local) {
      throw_value_error(
          "field_assign: selected-points geometry must be initialized and "
          "local");
    }
    if (d.initialized) {
      if (d.multiplicity != s.multiplicity) {
        throw_value_error("field_assign: multiplicity mismatch");
      }
      require_geometry_included(sgeo, d.get_geo(), "field_assign");
    }
    set_field_selected(d, s, sgeo, s.psel);
  });
}

void field_assign(SelectedField& dst, const Field& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedFieldT<M>& d = std::get<SelectedFieldT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_field_selection_initialized(d.fsel, "field_assign");
    const Geometry dgeo = d.fsel.get_geo();
    if (!s.get_geo().is_only_local) {
      throw_value_error("field_assign: field source geometry must be local");
    }
    require_matching_geometry(s.get_geo(), dgeo, "field_assign");
    if (d.initialized && d.multiplicity != s.multiplicity) {
      throw_value_error("field_assign: multiplicity mismatch");
    }
    set_selected_field(d, s, d.fsel);
  });
}

void field_assign(SelectedField& dst, const SelectedField& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedFieldT<M>& d = std::get<SelectedFieldT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_field_selection_initialized(s.fsel, "field_assign");
    require_matching_geometry(s.get_geo(), s.fsel.get_geo(), "field_assign");
    if (!fsel_initialized(d.fsel)) {
      if (d.initialized) {
        throw_value_error(
            "field_assign: initialized SelectedField has no selection");
      }
      d.init_zero(s.fsel, s.multiplicity);
      set_selected_field(d, s, s.fsel, s.fsel, true);
      return;
    }
    require_matching_geometry(d.fsel.get_geo(), s.fsel.get_geo(),
                              "field_assign");
    if (d.initialized) {
      require_matching_geometry(d.get_geo(), d.fsel.get_geo(), "field_assign");
      if (d.multiplicity != s.multiplicity) {
        throw_value_error("field_assign: multiplicity mismatch");
      }
    }
    set_selected_field(d, s, d.fsel, s.fsel, true);
  });
}

void field_assign(SelectedField& dst, const SelectedPoints& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedFieldT<M>& d = std::get<SelectedFieldT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_points_selection_initialized(s.psel, "field_assign");
    require_field_selection_initialized(d.fsel, "field_assign");
    if (s.n_points != s.psel.size()) {
      throw_value_error(
          "field_assign: selected-points count does not match selection");
    }
    const Geometry fgeo = d.fsel.get_geo();
    if (!fgeo.initialized) {
      throw_value_error("field_assign: receiver field selection geometry");
    }
    if (fgeo.total_site() != s.psel.total_site) {
      throw_value_error("field_assign: total-site mismatch");
    }
    if (d.initialized) {
      require_matching_geometry(d.get_geo(), fgeo, "field_assign");
      if (d.multiplicity != s.multiplicity) {
        throw_value_error("field_assign: multiplicity mismatch");
      }
    } else {
      d.init_zero(d.fsel, s.multiplicity);
    }
    set_selected_field(d, s, d.fsel, s.psel, true);
  });
}

void field_assign(SelectedPoints& dst, const Field& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedPointsT<M>& d = std::get<SelectedPointsT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_points_selection_initialized(d.psel, "field_assign");
    if (d.psel.total_site != s.get_geo().total_site()) {
      throw_value_error("field_assign: total-site mismatch");
    }
    if (d.initialized && d.multiplicity != s.multiplicity) {
      throw_value_error("field_assign: multiplicity mismatch");
    }
    set_selected_points(d, s, d.psel);
  });
}

void field_assign(SelectedPoints& dst, const SelectedField& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedPointsT<M>& d = std::get<SelectedPointsT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_field_selection_initialized(s.fsel, "field_assign");
    require_points_selection_initialized(d.psel, "field_assign");
    require_matching_geometry(s.get_geo(), s.fsel.get_geo(), "field_assign");
    if (d.psel.total_site != s.get_geo().total_site()) {
      throw_value_error("field_assign: total-site mismatch");
    }
    if (d.initialized && d.multiplicity != s.multiplicity) {
      throw_value_error("field_assign: multiplicity mismatch");
    }
    set_selected_points(d, s, d.psel, s.fsel, true);
  });
}

void field_assign(SelectedPoints& dst, const SelectedPoints& src)
{
  field_detail::check_handle_metadata(dst, "field_assign");
  field_detail::check_handle_metadata(src, "field_assign");
  require_same_dtype(dst.elem_type, src.elem_type, "field_assign");
  field_detail::visit_payload(src.data, [&](const auto& s, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedPointsT<M>& d = std::get<SelectedPointsT<M>>(dst.data);
    if (!s.initialized) {
      return;
    }
    require_points_selection_initialized(s.psel, "field_assign");
    if (!d.psel.initialized) {
      if (d.initialized) {
        throw_value_error(
            "field_assign: initialized SelectedPoints has no selection");
      }
      share_points_selection(d.psel, s.psel);
      set_selected_points(d, s, d.psel, s.psel, true);
      return;
    }
    require_points_selection_initialized(d.psel, "field_assign");
    if (d.psel.total_site != s.psel.total_site) {
      throw_value_error("field_assign: total-site mismatch");
    }
    if (d.psel.points_dist_type != s.psel.points_dist_type) {
      throw_value_error("field_assign: points-dist-type mismatch");
    }
    if (d.initialized && d.multiplicity != s.multiplicity) {
      throw_value_error("field_assign: multiplicity mismatch");
    }
    set_selected_points(d, s, d.psel, s.psel, true);
  });
}

void set_zero(Field& f)
{
  field_detail::check_handle_metadata(f, "set_zero");
  field_detail::visit_payload(f.data, [&](auto& x, auto) { set_zero(x); });
}

void set_zero(SelectedField& sf)
{
  field_detail::check_handle_metadata(sf, "set_zero");
  field_detail::visit_payload(sf.data, [&](auto& x, auto) { set_zero(x); });
}

void set_zero(SelectedPoints& sp)
{
  field_detail::check_handle_metadata(sp, "set_zero");
  field_detail::visit_payload(sp.data, [&](auto& x, auto) { set_zero(x); });
}

void qswap(Field& f1, Field& f2)
{
  field_detail::check_handle_metadata(f1, "qswap");
  field_detail::check_handle_metadata(f2, "qswap");
  require_same_dtype(f1.elem_type, f2.elem_type, "qswap");
  if (&f1 == &f2) {
    return;
  }
  field_detail::visit_payload(f1.data, [&](auto& x1, auto tag) {
    using M = typename decltype(tag)::type;
    FieldT<M>& x2 = std::get<FieldT<M>>(f2.data);
    qswap(x1, x2);
  });
}

void qswap(SelectedField& sf1, SelectedField& sf2)
{
  field_detail::check_handle_metadata(sf1, "qswap");
  field_detail::check_handle_metadata(sf2, "qswap");
  require_same_dtype(sf1.elem_type, sf2.elem_type, "qswap");
  if (&sf1 == &sf2) {
    return;
  }
  field_detail::visit_payload(sf1.data, [&](auto& x1, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedFieldT<M>& x2 = std::get<SelectedFieldT<M>>(sf2.data);
    qswap(x1, x2);
  });
}

void qswap(SelectedPoints& sp1, SelectedPoints& sp2)
{
  field_detail::check_handle_metadata(sp1, "qswap");
  field_detail::check_handle_metadata(sp2, "qswap");
  require_same_dtype(sp1.elem_type, sp2.elem_type, "qswap");
  if (&sp1 == &sp2) {
    return;
  }
  field_detail::visit_payload(sp1.data, [&](auto& x1, auto tag) {
    using M = typename decltype(tag)::type;
    SelectedPointsT<M>& x2 = std::get<SelectedPointsT<M>>(sp2.data);
    qswap(x1, x2);
  });
}

std::vector<double> py_get_omega_fermion_action_re(const FermionAction& fa)
{
  std::vector<double> re(fa.bs.size());
  for (std::size_t i = 0; i < re.size(); ++i) {
    re[i] = (1.0 / (fa.bs[i] + fa.cs[i])).real();
  }
  return re;
}

std::vector<double> py_get_omega_fermion_action_im(const FermionAction& fa)
{
  std::vector<double> im(fa.bs.size());
  for (std::size_t i = 0; i < im.size(); ++i) {
    im[i] = (1.0 / (fa.bs[i] + fa.cs[i])).imag();
  }
  return im;
}

void py_set_stop_rsd_inverter_domain_wall(InverterDomainWall& inv,
                                          const RealD stop_rsd)
{
  inv.stop_rsd() = stop_rsd;
}

void py_set_max_num_iter_inverter_domain_wall(InverterDomainWall& inv,
                                              const Long max_num_iter)
{
  inv.max_num_iter() = max_num_iter;
}

void py_set_max_mixed_precision_cycle_inverter_domain_wall(
    InverterDomainWall& inv, const Long max_mixed_precision_cycle)
{
  inv.max_mixed_precision_cycle() = max_mixed_precision_cycle;
}

void invert_prop_dw(Field& sol, const Field& src, const InverterDomainWall& inv)
{
  qlat::invert<InverterDomainWall, RealD>(
      reinterpret_cast<Prop&>(sol.as_typed<WilsonMatrix>()),
      reinterpret_cast<const Prop&>(src.as_typed<WilsonMatrix>()), inv);
}

void py_set_rand_u1_src_psel(Field& prop, Field& fu1,
                             const PointsSelection& psel, const Geometry& geo,
                             const RngState& rs)
{
  Prop& prop_typed = reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>());
  FieldT<ComplexD>& fu1_typed = fu1.as_typed<ComplexD>();
  prop_typed.init();
  fu1_typed.init();
  qlat::set_rand_u1_src_psel(
      prop_typed, *reinterpret_cast<FieldM<ComplexD, 1>*>(&fu1_typed), psel,
      geo, rs);
}

void py_set_rand_u1_sol_psel(SelectedPoints& sp_prop, const Field& prop,
                             const Field& fu1, const PointsSelection& psel)
{
  qlat::set_rand_u1_sol_psel(
      sp_prop.as_typed<WilsonMatrix>(),
      reinterpret_cast<const Prop&>(prop.as_typed<WilsonMatrix>()),
      *reinterpret_cast<const FieldM<ComplexD, 1>*>(&fu1.as_typed<ComplexD>()),
      psel);
}

void py_set_rand_u1_src_fsel(Field& prop, Field& fu1,
                             const FieldSelection& fsel, const RngState& rs)
{
  Prop& prop_typed = reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>());
  FieldT<ComplexD>& fu1_typed = fu1.as_typed<ComplexD>();
  prop_typed.init();
  fu1_typed.init();
  qlat::set_rand_u1_src_fsel(
      prop_typed, *reinterpret_cast<FieldM<ComplexD, 1>*>(&fu1_typed), fsel,
      rs);
}

void py_set_rand_u1_sol_fsel(SelectedField& sf_prop, const Field& prop,
                             const Field& fu1, const FieldSelection& fsel)
{
  qlat::set_rand_u1_sol_fsel(
      sf_prop.as_typed<WilsonMatrix>(),
      reinterpret_cast<const Prop&>(prop.as_typed<WilsonMatrix>()),
      *reinterpret_cast<const FieldM<ComplexD, 1>*>(&fu1.as_typed<ComplexD>()),
      fsel);
}

void set_ff_vec_from_prop_vec(std::vector<Field>& ff_vec, const Field& prop)
{
  std::vector<FermionField4d> tvec;
  set_ff_vec_from_prop(
      tvec, reinterpret_cast<const Prop&>(prop.as_typed<WilsonMatrix>()));
  ff_vec.clear();
  ff_vec.reserve(tvec.size());
  for (const auto& x : tvec) {
    ff_vec.push_back(Field::from_typed(FieldT<WilsonVector>(x)));
  }
}

void set_prop_from_ff_vec_vec(Field& prop, const std::vector<Field>& ff_vec)
{
  std::vector<FermionField4d> tvec;
  tvec.reserve(ff_vec.size());
  for (const auto& x : ff_vec) {
    tvec.push_back(
        *reinterpret_cast<const FermionField4d*>(&x.as_typed<WilsonVector>()));
  }
  set_prop_from_ff_vec(reinterpret_cast<Prop&>(prop.as_typed<WilsonMatrix>()),
                       tvec);
}

}  // namespace qlat
