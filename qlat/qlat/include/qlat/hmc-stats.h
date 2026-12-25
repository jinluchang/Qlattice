#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat/hmc.h>
#include <qlat/wilson-flow.h>

namespace qlat
{  //

inline RealD get_field_max(const FieldM<RealD, 1>& fd)
{
  TIMER("get_field_max");
  HostFieldRead<FieldM<RealD, 1>> fd_read(fd);
  const FieldM<RealD, 1>& fd_c = fd_read.get();
  const Geometry& geo = fd_c.geo();
  qassert(fd_c.geo().is_only_local);
  RealD m = fd_c.get_elem(0);
  for (Long index = 1; index < geo.local_volume(); ++index) {
    m = std::max(m, fd_c.get_elem(index));
  }
  std::vector<RealD> ms(get_num_node(), 0.0);
  ms[get_id_node()] = m;
  glb_sum_in_place(get_data(ms));
  for (Int i = 0; i < (int)ms.size(); ++i) {
    m = std::max(m, ms[i]);
  }
  return m;
}

inline std::vector<RealD> get_gm_force_magnitudes(const GaugeMomentum& gm_force,
                                                  const Int n_elems)
// return the l1, l2, ..., linf norm of the gm_force magnitudes
// n_elems == mag_vec.size();
// n_elems >= 3 (mag_vec[0] = mean, mag_vec[1] = l2, ..., mag_vec[n_elems-1] =
// linf)
{
  TIMER("get_gm_force_magnitudes");
  qassert(n_elems >= 3);
  ensure_acc(gm_force);
  const Geometry geo = geo_resize(gm_force.geo());
  FieldT<RealD> fd;
  fd.set_mem_type(MemType::Both);
  fd.init(geo, n_elems - 1);
  set_zero(fd);
  FieldM<RealD, 1> fd_max;
  fd_max.set_mem_type(MemType::Both);
  fd_max.init(geo);
  set_zero(fd_max);
  qacc_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const ConstVector<ColorMatrix> gm_force_v = gm_force.get_elems_const(xl);
    qassert(gm_force_v.size() == 4);
    Vector<RealD> fdv = fd.get_elems(index);
    RealD linf = 0.0;
    for (Int mu = 0; mu < 4; ++mu) {
      // multiply by additional small factor, will be compensated below
      const RealD l2 =
          sqr(1.0 / 15.0) * 2.0 * neg_half_tr_square(gm_force_v[mu]);
      const RealD l1 = std::sqrt(l2);
      fdv[0] += l1;
      fdv[1] += l2;
      RealD ln = l2;
      for (Int m = 2; m < n_elems - 1; ++m) {
        ln = sqr(ln);
        fdv[m] += ln;
      }
      linf = std::max(linf, l1);
    }
    fd_max.get_elem(index) = 15.0 * linf;
  });
  fd.sync_to_cpu();
  fd_max.sync_to_cpu();
  std::vector<RealD> mag_vec(n_elems, 0.0);
  for (Long index = 0; index < geo.local_volume(); ++index) {
    const ConstVector<RealD> fdv = fd.get_elems_const(index);
    for (Int m = 0; m < n_elems - 1; ++m) {
      mag_vec[m] += fdv[m];
    }
  }
  glb_sum_in_place(get_data(mag_vec));
  for (Int m = 0; m < n_elems; ++m) {
    mag_vec[m] *= (1.0 / 4.0) / (RealD)geo.total_volume();
    for (Int i = 0; i < m; ++i) {
      mag_vec[m] = std::sqrt(mag_vec[m]);
    }
    // The compensate the additional factor introduced above
    mag_vec[m] *= 15.0;
  }
  mag_vec[n_elems - 1] = get_field_max(fd_max);
  return mag_vec;
}

inline std::string show_gm_force_magnitudes(const std::vector<RealD>& mag_vec)
{
  std::ostringstream out;
  out << "# norm_idx gm_force_magnitude" << std::endl;
  for (Int i = 0; i < (int)mag_vec.size(); ++i) {
    out << ssprintf("%5d %24.17E", i, mag_vec[i]) << std::endl;
  }
  return out.str();
}

API std::vector<std::vector<RealD>>& get_gm_force_magnitudes_list();

inline void display_gm_force_magnitudes(const GaugeMomentum& gm_force,
                                        const Int n_elems)
// e.g. n_elems = 10
// Need to call: clear(get_gm_force_magnitudes_list()) to free memory
{
  TIMER_VERBOSE("display_gm_force_magnitudes");
  const std::vector<RealD> mag_vec = get_gm_force_magnitudes(gm_force, n_elems);
  display_info(show_gm_force_magnitudes(mag_vec));
  get_gm_force_magnitudes_list().push_back(mag_vec);
}

inline void save_gm_force_magnitudes_list(const std::string& fn = "")
{
  TIMER_VERBOSE("save_gm_force_magnitudes_list");
  std::vector<std::vector<RealD>>& db = get_gm_force_magnitudes_list();
  if (db.size() > 0 and fn != "") {
    const Long idx_size = db.size();
    const Long ln_size = db[0].size();
    LatDataT<RealD> ld;
    ld.info.push_back(lat_dim_number("idx", 0, idx_size - 1));
    ld.info.push_back(lat_dim_number("ln", 0, ln_size - 1));
    lat_data_alloc(ld);
    for (Long i = 0; i < idx_size; ++i) {
      for (Long j = 0; j < ln_size; ++j) {
        lat_data_get(ld, make_array<Long>(i, j))[0] = db[i][j];
      }
    }
    lat_data_save_info(fn, LatData::from_typed(ld));
  }
  clear(get_gm_force_magnitudes_list());
}

inline std::vector<RealD> get_gauge_field_infos(const GaugeField& gf)
// Values:
// 0: avg(plaq_action)
// 1: avg(plaq_action^2)
// 2: tot(topo_density)
// 3: avg(topo_density^2)
{
  TIMER("get_gauge_field_infos");
  const Int info_vec_size = 4;
  const Geometry geo = geo_resize(gf.geo());
  FieldM<RealD, 1> paf;
  paf.set_mem_type(MemType::Both);
  clf_plaq_action_density_field(paf, gf);
  FieldM<RealD, 1> topf;
  topf.set_mem_type(MemType::Both);
  clf_topology_field_5(topf, gf);
  paf.sync_to_cpu();
  topf.sync_to_cpu();
  std::vector<RealD> info_vec(info_vec_size, 0.0);
  for (Long index = 0; index < geo.local_volume(); ++index) {
    const RealD pa = paf.get_elem(index);
    const RealD top = topf.get_elem(index);
    info_vec[0] += pa;
    info_vec[1] += sqr(pa);
    info_vec[2] += top;
    info_vec[3] += sqr(top);
  }
  glb_sum_in_place(get_data(info_vec));
  info_vec[0] *= 1.0 / (RealD)geo.total_volume();
  info_vec[1] *= 1.0 / (RealD)geo.total_volume();
  info_vec[3] *= 1.0 / (RealD)geo.total_volume();
  return info_vec;
}

inline std::string show_gauge_field_info_line(const Int i,
                                              const std::vector<RealD>& v)
{
  qassert(v.size() == 4);
  return ssprintf("%5d %24.17E %24.17E %24.17E %24.17E", i, v[0], v[1], v[2],
                  v[3]);
}

inline LatDataT<RealD> convert_gauge_field_info_table(
    const std::vector<std::vector<RealD>>& dt)
{
  TIMER("convert_gauge_field_info_table");
  LatDataT<RealD> ld;
  ld.info.push_back(lat_dim_number("smear_step", 0, dt.size() - 1));
  ld.info.push_back(lat_dim_string(
      "type",
      make_array<std::string>("avg(plaq_action)", "avg(plaq_action^2)",
                              "tot(topo_density)", "avg(topo_density^2)")));
  lat_data_alloc(ld);
  for (Int i = 0; i < (int)dt.size(); ++i) {
    const std::vector<RealD>& v = dt[i];
    Vector<RealD> ldv = lat_data_get(ld, make_array<int>(i));
    for (Int j = 0; j < (int)v.size(); ++j) {
      ldv[j] = v[j];
    }
  }
  return ld;
}

inline LatDataT<RealD> convert_energy_list(
    const std::vector<RealD>& energy_density_list, const RealD wilson_flow_step)
{
  TIMER("convert_energy_list");
  LatDataT<RealD> ld;
  ld.info.push_back(
      lat_dim_number("flow_steps", 1, energy_density_list.size()));
  ld.info.push_back(lat_dim_string(
      "name", make_array<std::string>("flow_time", "energy_density")));
  lat_data_alloc(ld);
  for (Long i = 0; i < (Long)energy_density_list.size(); ++i) {
    Vector<RealD> ldv = lat_data_get(ld, make_array<Long>(i));
    ldv[0] = (i + 1) * wilson_flow_step;
    ldv[1] = energy_density_list[i];
  }
  return ld;
}

inline LatDataT<RealD> get_gauge_field_info_table_with_ape_smear(
    const GaugeField& gf, const RealD alpha, const Int ape_steps,
    const Int steps)
// DataTable.size() == steps + 1
//
{
  TIMER("get_gauge_field_info_table_with_ape_smear");
  std::vector<std::vector<RealD>> dt;
  std::vector<RealD> v = get_gauge_field_infos(gf);
  displayln_info(show_gauge_field_info_line(0, v));
  dt.push_back(v);
  GaugeField gf1;
  gf1 = gf;
  for (Int i = 0; i < steps; ++i) {
    gf_ape_smear(gf1, gf1, alpha, ape_steps);
    v = get_gauge_field_infos(gf1);
    displayln_info(show_gauge_field_info_line(i + 1, v));
    dt.push_back(v);
  }
  return convert_gauge_field_info_table(dt);
}

inline void display_gauge_field_info_table_with_ape_smear(const std::string& fn,
                                                          const GaugeField& gf,
                                                          const RealD alpha,
                                                          const Int ape_steps,
                                                          const Int steps)
// e.g. alpha = 0.5; steps = 50;
{
  TIMER_VERBOSE("display_gauge_field_info_table_with_ape_smear");
  const LatDataT<RealD> ld =
      get_gauge_field_info_table_with_ape_smear(gf, alpha, ape_steps, steps);
  display_info(show(ld));
  if (fn != "") {
    lat_data_save_info(fn, LatData::from_typed(ld));
  }
}

inline void get_gauge_field_info_table_with_wilson_flow(
    LatDataT<RealD>& ld_gf_info, LatDataT<RealD>& ld_wilson_flow_energy,
    const GaugeField& gf, const RealD flow_time, const Int flow_steps,
    const Int steps, const RealD c1 = 0.0)
// DataTable.size() == steps + 1
//
{
  TIMER("get_gauge_field_info_table_with_wilson_flow");
  std::vector<std::vector<RealD>> dt;
  std::vector<RealD> energy_density_list;
  std::vector<RealD> v = get_gauge_field_infos(gf);
  displayln_info(show_gauge_field_info_line(0, v));
  dt.push_back(v);
  GaugeField gf1;
  gf1 = gf;
  RealD existing_flow_time = 0.0;
  for (Int i = 0; i < steps; ++i) {
    const std::vector<RealD> edl =
        gf_wilson_flow(gf1, existing_flow_time, flow_time, flow_steps, c1);
    existing_flow_time += flow_time;
    v = get_gauge_field_infos(gf1);
    displayln_info(show_gauge_field_info_line(i + 1, v));
    dt.push_back(v);
    vector_append(energy_density_list, edl);
  }
  ld_gf_info = convert_gauge_field_info_table(dt);
  ld_wilson_flow_energy =
      convert_energy_list(energy_density_list, flow_time / (RealD)flow_steps);
}

inline void display_gauge_field_info_table_with_wilson_flow(
    const std::string& fn_gf_info, const std::string& fn_wilson_flow_energy,
    const GaugeField& gf, const RealD flow_time, const Int flow_steps,
    const Int steps, const RealD c1 = 0.0)
// e.g. alpha = 0.5; steps = 50;
{
  TIMER_VERBOSE("display_gauge_field_info_table_with_wilson_flow");
  LatDataT<RealD> ld_gf_info, ld_wilson_flow_energy;
  get_gauge_field_info_table_with_wilson_flow(
      ld_gf_info, ld_wilson_flow_energy, gf, flow_time, flow_steps, steps, c1);
  display_info(show(ld_wilson_flow_energy));
  display_info(show(ld_gf_info));
  if (fn_gf_info != "") {
    lat_data_save_info(fn_gf_info, LatData::from_typed(ld_gf_info));
  }
  if (fn_wilson_flow_energy != "") {
    lat_data_save_info(fn_wilson_flow_energy,
                       LatData::from_typed(ld_wilson_flow_energy));
  }
}

// Erased handle overloads.
inline void display_gm_force_magnitudes(const Field& gm_force,
                                        const Int n_elems)
{
  display_gm_force_magnitudes(
      reinterpret_cast<const GaugeMomentum&>(gm_force.as_typed<ColorMatrix>()),
      n_elems);
}

inline std::vector<RealD> get_gm_force_magnitudes(const Field& gm_force,
                                                  const Int n_elems)
{
  return get_gm_force_magnitudes(
      reinterpret_cast<const GaugeMomentum&>(gm_force.as_typed<ColorMatrix>()),
      n_elems);
}

inline void display_gauge_field_info_table_with_wilson_flow(
    const std::string& fn_gf_info, const std::string& fn_wilson_flow_energy,
    const Field& gf, const RealD flow_time, const Int flow_steps,
    const Int steps, const RealD c1)
{
  display_gauge_field_info_table_with_wilson_flow(
      fn_gf_info, fn_wilson_flow_energy,
      reinterpret_cast<const GaugeField&>(gf.as_typed<ColorMatrix>()),
      flow_time, flow_steps, steps, c1);
}

}  // namespace qlat
