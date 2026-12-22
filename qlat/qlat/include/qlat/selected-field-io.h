#pragma once

#include <qlat/field-io.h>
#include <qlat/selected-field.h>

namespace qlat
{  //

std::string make_selected_field_header(const Geometry& geo, Int multiplicity,
                                       const Int sizeof_M, const crc32_t crc32);

Long read_selected_geo_info(Coordinate& total_site, Int& multiplicity,
                            Int& sizeof_M, crc32_t& crc,
                            const std::string& path);

bool is_selected_field(const std::string& path);

// ---------------------------------------

template <typename M>
crc32_t field_crc32(const SelectedFieldT<M>& sf, const FieldSelection& fsel,
                    const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("field_crc32(sf)");
  const Geometry& geo = sf.geo();
  qassert(geo.is_only_local);
  qassert(fsel.f_rank.geo() == geo);
  // const Coordinate total_site = geo.total_site();
  const Coordinate new_size_node = new_size_node_ != Coordinate()
                                       ? new_size_node_
                                       : get_default_serial_new_size_node(geo);
  qassert(new_size_node[0] == 1);
  qassert(new_size_node[1] == 1);
  qassert(new_size_node[2] == 1);
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  std::vector<SelectedFieldT<M>> sfs;
  shuffle_field(sfs, sf, sp);
  qassert(fsels.size() == sfs.size());
  const Int new_num_node = volume(new_size_node);
  crc32_t crc = 0;
  for (Int i = 0; i < (int)sfs.size(); ++i) {
    const Int new_id_node = sfs[i].geo().geon.id_node;
    qassert(sfs[i].geo().geon.num_node == new_num_node);
    const ConstVector<M> v = get_data_const(sfs[i].field);
    crc ^= crc32_shift(crc32_par(v),
                       (new_num_node - new_id_node - 1) * v.data_size());
  }
  glb_sum_in_place(get_data_char(crc));
  return crc;
}

template <typename M>
Long write_selected_field(const SelectedFieldT<M>& sf, const std::string& path,
                          const FieldSelection& fsel,
                          const Coordinate& new_size_node_ = Coordinate())
// interface function
{
  TIMER_VERBOSE_FLOPS("write_selected_field");
  displayln_info(fname + ssprintf(": fn='%s'.", path.c_str()));
  const Geometry& geo = sf.geo();
  const Int multiplicity = sf.multiplicity;
  qassert(geo.is_only_local);
  qassert(fsel.f_rank.geo() == geo);
  const Coordinate new_size_node =
      new_size_node_ != Coordinate()
          ? new_size_node_
          : get_default_serial_new_size_node(geo, dist_write_par_limit());
  qassert(new_size_node[0] == 1);
  qassert(new_size_node[1] == 1);
  qassert(new_size_node[2] == 1);
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  std::vector<SelectedFieldT<M>> sfs;
  shuffle_field(sfs, sf, sp);
  qassert(fsels.size() == sfs.size());
  const Int new_num_node = volume(new_size_node);
  std::vector<Long> n_elems_vec(new_num_node, 0);
  for (size_t i = 0; i < sfs.size(); ++i) {
    const Int id_node = fsels[i].f_rank.geo().geon.id_node;
    n_elems_vec[id_node] = fsels[i].n_elems;
    sfs[i].init(fsels[i], multiplicity);
  }
  glb_sum_in_place(n_elems_vec);
  std::vector<Long> data_offset_vec(new_num_node + 1, 0);
  Long total_bytes = 0;
  for (Int i = 0; i < new_num_node; ++i) {
    data_offset_vec[i] = total_bytes;
    total_bytes += n_elems_vec[i] * multiplicity * sizeof(M);
  }
  data_offset_vec[new_num_node] = total_bytes;
  crc32_t crc = 0;
  for (Int i = 0; i < (int)sfs.size(); ++i) {
    const Int new_id_node = sfs[i].geo().geon.id_node;
    qassert(sfs[i].geo().geon.num_node == new_num_node);
    const ConstVector<M> v = get_data_const(sfs[i].field);
    crc ^= crc32_shift(crc32_par(v),
                       (total_bytes - data_offset_vec[new_id_node + 1]));
  }
  glb_sum_in_place(get_data_char(crc));
  if (get_force_field_write_sizeof_M() == 0) {
    qtouch_info(path + ".partial",
                make_selected_field_header(geo, multiplicity, sizeof(M), crc));
  } else {
    const Int sizeof_M = get_force_field_write_sizeof_M();
    qassert((multiplicity * sizeof(M)) % sizeof_M == 0);
    const Int multiplicity_new = (multiplicity * sizeof(M)) / sizeof_M;
    qtouch_info(path + ".partial", make_selected_field_header(
                                       geo, multiplicity_new, sizeof_M, crc));
    get_force_field_write_sizeof_M() = 0;
  }
  const Int mpi_tag = 8;
  if (get_id_node() == 0) {
    qassert(sfs.size() > 0);
    QFile fp = qfopen(path + ".partial", "a");
    qassert(not fp.null());
    const Int num_node = get_num_node();
    for (Int new_id_node = 0; new_id_node < new_num_node; ++new_id_node) {
      vector<M> vec(n_elems_vec[new_id_node] * multiplicity);
      Vector<M> v = get_data(vec);
      const Int id_node =
          get_id_node_from_new_id_node(new_id_node, new_num_node, num_node);
      if (0 == id_node) {
        assign(v, get_data_const(sfs[new_id_node].field));
      } else {
        mpi_recv(v.data(), v.data_size(), MPI_BYTE, id_node, mpi_tag,
                 get_comm());
      }
      qwrite_data(v, fp);
    }
    qfclose(fp);
  } else {
    for (size_t i = 0; i < sfs.size(); ++i) {
      const ConstVector<M> v = get_data_const(sfs[i].field);
      mpi_send(v.data(), v.data_size(), MPI_BYTE, 0, mpi_tag, get_comm());
    }
  }
  qrename_info(path + ".partial", path);
  timer.flops += total_bytes;
  return total_bytes;
}

template <typename M>
Long read_selected_field(SelectedFieldT<M>& sf, const std::string& path,
                         const FieldSelection& fsel,
                         const Coordinate& new_size_node_ = Coordinate())
// interface function
{
  TIMER_VERBOSE_FLOPS("read_selected_field");
  displayln_info(fname + ssprintf(": fn='%s'.", path.c_str()));
  sf.init();
  Coordinate total_site;
  Int multiplicity = 0;
  Int sizeof_M = 0;
  crc32_t crc_info = 0;
  const Long pos = read_selected_geo_info(total_site, multiplicity, sizeof_M,
                                          crc_info, path);
  if (total_site == Coordinate() or multiplicity == 0) {
    displayln_info(fname +
                   ssprintf(": fn='%s' can not be parsed.", path.c_str()));
    return 0;
  }
  get_incorrect_field_read_sizeof_M() = 0;
  if (sizeof_M != sizeof(M)) {
    get_incorrect_field_read_sizeof_M() = sizeof_M;
    displayln(fname + ssprintf(": WARNING: sizeof(M) do not match. "
                               "Expected %d, Actual file %d",
                               sizeof(M), sizeof_M));
    qassert((multiplicity * sizeof_M) % sizeof(M) == 0);
    multiplicity = (multiplicity * sizeof_M) / sizeof(M);
  }
  Geometry geo;
  geo.init(total_site);
  qassert(fsel.f_rank.geo() == geo);
  const Coordinate new_size_node =
      new_size_node_ != Coordinate()
          ? new_size_node_
          : get_default_serial_new_size_node(geo, dist_read_par_limit());
  qassert(new_size_node[0] == 1);
  qassert(new_size_node[1] == 1);
  qassert(new_size_node[2] == 1);
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  if (not is_no_shuffle(sp)) {
    qassert(fsels.size() == sp.geos_recv.size());
  }
  std::vector<SelectedFieldT<M>> sfs;
  sfs.resize(fsels.size());
  const Int new_num_node = volume(new_size_node);
  std::vector<Long> n_elems_vec(new_num_node, 0);
  for (size_t i = 0; i < sfs.size(); ++i) {
    const Int id_node = fsels[i].f_rank.geo().geon.id_node;
    n_elems_vec[id_node] = fsels[i].n_elems;
    sfs[i].init(fsels[i], multiplicity);
  }
  glb_sum_in_place(n_elems_vec);
  std::vector<Long> data_offset_vec(new_num_node + 1, 0);
  Long total_bytes = 0;
  for (Int i = 0; i < new_num_node; ++i) {
    data_offset_vec[i] = total_bytes;
    total_bytes += n_elems_vec[i] * multiplicity * sizeof(M);
  }
  data_offset_vec[new_num_node] = total_bytes;
  crc32_t crc = 0;
  if (sfs.size() > 0) {
    QFile fp = qfopen(path, "r");
    qassert(not fp.null());
    qfseek(fp, pos + data_offset_vec[sfs[0].geo().geon.id_node], SEEK_SET);
    for (Int i = 0; i < (int)sfs.size(); ++i) {
      const Int new_id_node = sfs[i].geo().geon.id_node;
      qassert(sfs[i].geo().geon.num_node == new_num_node);
      const Vector<M> v = get_data(sfs[i].field);
      qread_data(v, fp);
      crc ^= crc32_shift(crc32_par(v),
                         (total_bytes - data_offset_vec[new_id_node + 1]));
    }
    qfclose(fp);
  }
  glb_sum_in_place(get_data_char(crc));
  if (crc != crc_info) {
    displayln_info(
        fname +
        ssprintf(": crc of data = %08X ; crc of header = %08X", crc, crc_info));
    qassert(false);
  }
  sf.init(fsel, multiplicity);
  shuffle_field_back(sf, sfs, sp);
  timer.flops += total_bytes;
  return total_bytes;
}

template <typename M>
Long write_selected_field_64(const SelectedFieldT<M>& f, const std::string& path,
                             const FieldSelection& fsel,
                             const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_64");
  SelectedFieldT<M> ff;
  ff = f;
  to_from_big_endian(get_data(ff));
  const Long total_bytes = write_selected_field(ff, path, fsel, new_size_node_);
  timer.flops += total_bytes;
  return total_bytes;
}

template <typename M>
Long read_selected_field_64(SelectedFieldT<M>& sf, const std::string& path,
                            const FieldSelection& fsel,
                            const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_64");
  const Long total_bytes = read_selected_field(sf, path, fsel, new_size_node_);
  if (total_bytes == 0) {
    return 0;
  } else {
    to_from_big_endian(get_data(sf));
    timer.flops += total_bytes;
    return total_bytes;
  }
}

template <typename M>
Long write_selected_field_double(
    const SelectedFieldT<M>& f, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_double");
  SelectedFieldT<M> ff;
  ff = f;
  to_from_big_endian(get_data(ff));
  const Long total_bytes = write_selected_field(ff, path, fsel, new_size_node_);
  timer.flops += total_bytes;
  return total_bytes;
}

template <typename M>
Long read_selected_field_double(SelectedFieldT<M>& sf, const std::string& path,
                                const FieldSelection& fsel,
                                const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_double");
  const Long total_bytes = read_selected_field(sf, path, fsel, new_size_node_);
  if (total_bytes == 0) {
    return 0;
  } else {
    to_from_big_endian(get_data(sf));
    timer.flops += total_bytes;
    return total_bytes;
  }
}

template <typename M>
Long write_selected_field_float_from_double(
    const SelectedFieldT<M>& f, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_float_from_double");
  SelectedFieldT<float> ff;
  convert_field_float_from_double(ff, f);
  to_from_big_endian(get_data(ff));
  const Long total_bytes = write_selected_field(ff, path, fsel, new_size_node_);
  timer.flops += total_bytes;
  return total_bytes;
}

template <typename M>
Long read_selected_field_double_from_float(
    SelectedFieldT<M>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_double_from_float");
  SelectedFieldT<float> ff;
  const Long total_bytes = read_selected_field(ff, path, fsel, new_size_node_);
  if (total_bytes == 0) {
    return 0;
  } else {
    to_from_big_endian(get_data(ff));
    convert_field_double_from_float(f, ff);
    timer.flops += total_bytes;
    return total_bytes;
  }
}

template <typename M>
Long write_selected_field(const FieldT<M>& f, const std::string& path,
                          const FieldSelection& fsel,
                          const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field(f)");
  SelectedFieldT<M> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field(sf, path, fsel, new_size_node_);
}

template <typename M>
Long write_selected_field_64(const FieldT<M>& f, const std::string& path,
                             const FieldSelection& fsel,
                             const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_64(f)");
  SelectedFieldT<M> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_64(sf, path, fsel, new_size_node_);
}

template <typename M>
Long write_selected_field_double(
    const FieldT<M>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_64(f)");
  SelectedFieldT<M> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_double(sf, path, fsel, new_size_node_);
}

template <typename M>
Long write_selected_field_float_from_double(
    const FieldT<M>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("write_selected_field_64(f)");
  SelectedFieldT<M> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_float_from_double(sf, path, fsel, new_size_node_);
}

template <typename M>
Long read_selected_field(FieldT<M>& f, const std::string& path,
                         const FieldSelection& fsel,
                         const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field(f)");
  SelectedFieldT<M> sf;
  const Long total_bytes = read_selected_field(sf, path, fsel, new_size_node_);
  if (total_bytes > 0) {
    set_field_selected(f, sf, fsel);
  }
  return total_bytes;
}

template <typename M>
Long read_selected_field_64(FieldT<M>& f, const std::string& path,
                            const FieldSelection& fsel,
                            const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_64(f)");
  SelectedFieldT<M> sf;
  const Long total_bytes =
      read_selected_field_64(sf, path, fsel, new_size_node_);
  if (total_bytes > 0) {
    set_field_selected(f, sf, fsel);
  }
  return total_bytes;
}

template <typename M>
Long read_selected_field_double(FieldT<M>& f, const std::string& path,
                                const FieldSelection& fsel,
                                const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_double(f)");
  SelectedFieldT<M> sf;
  const Long total_bytes =
      read_selected_field_double(sf, path, fsel, new_size_node_);
  if (total_bytes > 0) {
    set_field_selected(f, sf, fsel);
  }
  return total_bytes;
}

template <typename M>
Long read_selected_field_double_from_float(
    FieldT<M>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node_ = Coordinate())
{
  TIMER_VERBOSE_FLOPS("read_selected_field_double_from_float(f)");
  SelectedFieldT<M> sf;
  const Long total_bytes =
      read_selected_field_double_from_float(sf, path, fsel, new_size_node_);
  if (total_bytes > 0) {
    set_field_selected(f, sf, fsel);
  }
  return total_bytes;
}

// --------------------

#ifdef QLAT_INSTANTIATE_SELECTED_FIELD
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                  \
                                                                        \
  QLAT_EXTERN template SelectedFieldT<TYPENAME>& operator+= <TYPENAME>(  \
      SelectedFieldT<TYPENAME> & f, const SelectedFieldT<TYPENAME>& f1);  \
                                                                        \
  QLAT_EXTERN template SelectedFieldT<TYPENAME>& operator-= <TYPENAME>(  \
      SelectedFieldT<TYPENAME> & f, const SelectedFieldT<TYPENAME>& f1);  \
                                                                        \
  QLAT_EXTERN template SelectedFieldT<TYPENAME>& operator*=              \
      <TYPENAME>(SelectedFieldT<TYPENAME> & f, const double factor);     \
                                                                        \
  QLAT_EXTERN template SelectedFieldT<TYPENAME>& operator*=              \
      <TYPENAME>(SelectedFieldT<TYPENAME> & f, const ComplexD factor);   \
                                                                        \
  QLAT_EXTERN template void only_keep_selected_points<TYPENAME>(        \
      FieldT<TYPENAME> & f, const FieldSelection& fsel);                 \
                                                                        \
  QLAT_EXTERN template double qnorm<TYPENAME>(                          \
      const SelectedFieldT<TYPENAME>& sp);                               \
                                                                        \
  QLAT_EXTERN template void qnorm_field<TYPENAME>(                      \
      SelectedFieldT<double> & sp, const SelectedFieldT<TYPENAME>& sp1);  \
                                                                        \
  QLAT_EXTERN template void set_selected_field<TYPENAME>(               \
      SelectedFieldT<TYPENAME> & sf, const FieldT<TYPENAME>& f,           \
      const FieldSelection& fsel);                                      \
                                                                        \
  QLAT_EXTERN template void set_selected_field<TYPENAME>(               \
      SelectedFieldT<TYPENAME> & sf, const SelectedFieldT<TYPENAME>& sf0, \
      const FieldSelection& fsel, const FieldSelection& fsel0,          \
      const bool is_keeping_data);                                      \
                                                                        \
  QLAT_EXTERN template void set_selected_field<TYPENAME>(               \
      SelectedFieldT<TYPENAME> & sf, const SelectedPointsT<TYPENAME>& sp, \
      const FieldSelection& fsel, const PointsSelection& psel,          \
      const bool is_keeping_data);                                      \
                                                                        \
  QLAT_EXTERN template void set_selected_points<TYPENAME>(              \
      SelectedPointsT<TYPENAME> & sp, const SelectedFieldT<TYPENAME>& sf, \
      const PointsSelection& psel, const FieldSelection& fsel,          \
      const bool is_keeping_data);                                      \
                                                                        \
  QLAT_EXTERN template void set_field_selected<TYPENAME>(               \
      FieldT<TYPENAME> & f, const SelectedFieldT<TYPENAME>& sf,           \
      const FieldSelection& fsel, const bool is_keeping_data);          \
                                                                        \
  QLAT_EXTERN template void acc_field<TYPENAME>(                        \
      FieldT<TYPENAME> & f, const SelectedFieldT<TYPENAME>& sf,           \
      const FieldSelection& fsel);                                      \
                                                                        \
  QLAT_EXTERN template void field_glb_sum_tslice<TYPENAME>(             \
      SelectedPointsT<TYPENAME> & sp, const SelectedFieldT<TYPENAME>& sf, \
      const FieldSelection& fsel, const Int t_dir);                     \
                                                                        \
  QLAT_EXTERN template crc32_t field_crc32<TYPENAME>(                   \
      const SelectedFieldT<TYPENAME>& sf, const FieldSelection& fsel,    \
      const Coordinate& new_size_node_);                                \
                                                                        \
  QLAT_EXTERN template Long write_selected_field<TYPENAME>(             \
      const SelectedFieldT<TYPENAME>& sf, const std::string& path,       \
      const FieldSelection& fsel, const Coordinate& new_size_node_);    \
                                                                        \
  QLAT_EXTERN template Long read_selected_field<TYPENAME>(              \
      SelectedFieldT<TYPENAME> & sf, const std::string& path,            \
      const FieldSelection& fsel, const Coordinate& new_size_node_);    \
                                                                        \
  QLAT_EXTERN template void set_u_rand<TYPENAME>(                       \
      SelectedFieldT<TYPENAME> & sf, const FieldSelection& fsel,         \
      const RngState& rs, const RealD lower, const RealD upper);        \
                                                                        \
  QLAT_EXTERN template void set_g_rand<TYPENAME>(                       \
      SelectedFieldT<TYPENAME> & sf, const FieldSelection& fsel,         \
      const RngState& rs, const RealD center, const RealD sigma)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#undef QLAT_EXTERN

}  // namespace qlat
