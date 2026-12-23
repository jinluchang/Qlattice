#include <qlat/qlat.h>

using namespace qlat;

namespace
{

inline crc32_t field_crc32(const FieldT<ComplexD>& f)
{
  return qlat::field_crc32(Field::from_typed(f));
}

inline Long field_save_local_impl(
    const FieldT<ComplexD>& f, const std::string& path,
    const FieldPrecision precision, const FieldEndian endian,
    const Coordinate& new_size_node = Coordinate())
{
  return qlat::field_save(Field::from_typed(f), path, precision, endian,
                          new_size_node);
}

inline Long field_load_local_impl(
    FieldT<ComplexD>& f, const std::string& path,
    const FieldPrecision precision, const FieldEndian endian,
    const Coordinate& new_size_node = Coordinate())
{
  Field h(DataType::ComplexD);
  const Long n = qlat::field_load(h, path, precision, endian, new_size_node);
  if (n > 0) {
    f.init(h.as_typed<ComplexD>());
  }
  return n;
}

inline Long sfield_save_impl(const SelectedFieldT<ComplexD>& sf,
                             const std::string& path,
                             const FieldPrecision precision,
                             const FieldEndian endian,
                             const Coordinate& new_size_node = Coordinate())
{
  return qlat::field_save(SelectedField::from_typed(sf), path, precision,
                          endian, new_size_node);
}

inline Long sfield_load_impl(SelectedFieldT<ComplexD>& sf,
                             const std::string& path,
                             const FieldSelection& fsel,
                             const FieldPrecision precision,
                             const FieldEndian endian,
                             const Coordinate& new_size_node = Coordinate())
{
  SelectedField h(fsel, 1, DataType::ComplexD);
  const Long n = qlat::field_load(h, path, precision, endian, new_size_node);
  if (n > 0) {
    sf = h.as_typed<ComplexD>();
  }
  return n;
}

inline Long write_field(const FieldT<ComplexD>& f, const std::string& path,
                        const Coordinate& new_size_node = Coordinate())
{
  return field_save_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Native, new_size_node);
}

inline Long read_field(FieldT<ComplexD>& f, const std::string& path,
                       const Coordinate& new_size_node = Coordinate())
{
  return field_load_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Native, new_size_node);
}

inline Long write_field_64(const FieldT<ComplexD>& f, const std::string& path,
                           const Coordinate& new_size_node = Coordinate())
{
  return field_save_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Big, new_size_node);
}

inline Long read_field_64(FieldT<ComplexD>& f, const std::string& path,
                          const Coordinate& new_size_node = Coordinate())
{
  return field_load_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Big, new_size_node);
}

inline Long write_field_double(const FieldT<ComplexD>& f,
                               const std::string& path,
                               const Coordinate& new_size_node = Coordinate())
{
  return field_save_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Big, new_size_node);
}

inline Long read_field_double(FieldT<ComplexD>& f, const std::string& path,
                              const Coordinate& new_size_node = Coordinate())
{
  return field_load_local_impl(f, path, FieldPrecision::Native,
                               FieldEndian::Big, new_size_node);
}

inline Long write_field_float_from_double(
    const FieldT<ComplexD>& f, const std::string& path,
    const Coordinate& new_size_node = Coordinate())
{
  return field_save_local_impl(f, path, FieldPrecision::Float, FieldEndian::Big,
                               new_size_node);
}

inline Long read_field_double_from_float(
    FieldT<ComplexD>& f, const std::string& path,
    const Coordinate& new_size_node = Coordinate())
{
  return field_load_local_impl(f, path, FieldPrecision::Float, FieldEndian::Big,
                               new_size_node);
}

inline Long write_selected_field(const SelectedFieldT<ComplexD>& sf,
                                 const std::string& path,
                                 const FieldSelection& fsel,
                                 const Coordinate& new_size_node = Coordinate())
{
  (void)fsel;
  return sfield_save_impl(sf, path, FieldPrecision::Native, FieldEndian::Native,
                          new_size_node);
}

inline Long read_selected_field(SelectedFieldT<ComplexD>& sf,
                                const std::string& path,
                                const FieldSelection& fsel,
                                const Coordinate& new_size_node = Coordinate())
{
  return sfield_load_impl(sf, path, fsel, FieldPrecision::Native,
                          FieldEndian::Native, new_size_node);
}

inline Long write_selected_field(const FieldT<ComplexD>& f,
                                 const std::string& path,
                                 const FieldSelection& fsel,
                                 const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field(sf, path, fsel, new_size_node);
}

inline Long read_selected_field(FieldT<ComplexD>& f, const std::string& path,
                                const FieldSelection& fsel,
                                const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  const Long n = read_selected_field(sf, path, fsel, new_size_node);
  if (n > 0) {
    set_field_selected(f, sf, fsel);
  }
  return n;
}

inline Long write_selected_field_64(
    const SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  (void)fsel;
  return sfield_save_impl(sf, path, FieldPrecision::Native, FieldEndian::Big,
                          new_size_node);
}

inline Long read_selected_field_64(
    SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  return sfield_load_impl(sf, path, fsel, FieldPrecision::Native,
                          FieldEndian::Big, new_size_node);
}

inline Long write_selected_field_64(
    const FieldT<ComplexD>& f, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_64(sf, path, fsel, new_size_node);
}

inline Long read_selected_field_64(
    FieldT<ComplexD>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  const Long n = read_selected_field_64(sf, path, fsel, new_size_node);
  if (n > 0) {
    set_field_selected(f, sf, fsel);
  }
  return n;
}

inline Long write_selected_field_double(
    const SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  (void)fsel;
  return sfield_save_impl(sf, path, FieldPrecision::Native, FieldEndian::Big,
                          new_size_node);
}

inline Long read_selected_field_double(
    SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  return sfield_load_impl(sf, path, fsel, FieldPrecision::Native,
                          FieldEndian::Big, new_size_node);
}

inline Long write_selected_field_double(
    const FieldT<ComplexD>& f, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_double(sf, path, fsel, new_size_node);
}

inline Long read_selected_field_double(
    FieldT<ComplexD>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  const Long n = read_selected_field_double(sf, path, fsel, new_size_node);
  if (n > 0) {
    set_field_selected(f, sf, fsel);
  }
  return n;
}

inline Long write_selected_field_float_from_double(
    const SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  (void)fsel;
  return sfield_save_impl(sf, path, FieldPrecision::Float, FieldEndian::Big,
                          new_size_node);
}

inline Long read_selected_field_double_from_float(
    SelectedFieldT<ComplexD>& sf, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  return sfield_load_impl(sf, path, fsel, FieldPrecision::Float,
                          FieldEndian::Big, new_size_node);
}

inline Long write_selected_field_float_from_double(
    const FieldT<ComplexD>& f, const std::string& path,
    const FieldSelection& fsel, const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  return write_selected_field_float_from_double(sf, path, fsel, new_size_node);
}

inline Long read_selected_field_double_from_float(
    FieldT<ComplexD>& f, const std::string& path, const FieldSelection& fsel,
    const Coordinate& new_size_node = Coordinate())
{
  SelectedFieldT<ComplexD> sf;
  const Long n =
      read_selected_field_double_from_float(sf, path, fsel, new_size_node);
  if (n > 0) {
    set_field_selected(f, sf, fsel);
  }
  return n;
}

inline void save_selected_points(const SelectedPointsT<ComplexD>& sp,
                                 const std::string& fn,
                                 const bool is_sync_node = true)
{
  qlat::save_selected_points(SelectedPoints::from_typed(sp), fn, is_sync_node);
}

inline void load_selected_points(SelectedPointsT<ComplexD>& sp,
                                 const std::string& fn,
                                 const bool is_sync_node = true)
{
  SelectedPoints h(DataType::ComplexD);
  qlat::load_selected_points(h, fn, is_sync_node);
  sp = h.as_typed<ComplexD>();
}

}  // namespace

inline void demo()
{
  TIMER_VERBOSE("demo");
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  qmkdir_info("huge-data");
  //
  displayln_info(fname +
                 ssprintf(": create splittable random number generator 'rs'"));
  RngState rs = RngState("selected-field");
  //
  displayln_info(fname + ssprintf(": init field 'f'"));
  FieldT<ComplexD> f;
  f.init(geo, 2);
  set_zero(f);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(fname + ssprintf(": fill with random numbers"));
  set_u_rand(f, rs.split("f-init"));
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(fname + ssprintf(": save to disk"));
  write_field(f, "huge-data/f.field");
  //
  displayln_info(fname + ssprintf(": clear field 'f' in memory"));
  set_zero(f);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(fname + ssprintf(": read from disk"));
  read_field(f, "huge-data/f.field");
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  const Long n_per_tslice = 16;
  displayln_info(fname + ssprintf(": random select points on each time slice"));
  displayln_info(fname +
                 ssprintf(": select %d points per time slice", n_per_tslice));
  displayln_info(
      fname +
      ssprintf(": selection is stored in 'fsel' of type 'FieldSelection'"));
  FieldSelection fsel;
  set_field_selection(fsel, total_site, n_per_tslice,
                      rs.split("free-4nt8").split(0));
  //
  displayln_info(fname +
                 ssprintf(": save selection 'fsel' to disk as a field"));
  write_field_selection(fsel, "huge-data/fsel.field");
  //
  fsel.init();
  displayln_info(fname +
                 ssprintf(": read selection 'fsel' from disk as a field"));
  read_field_selection(fsel, "huge-data/fsel.field");
  //
  displayln_info(
      fname +
      ssprintf(
          ": possible to only keep selected points non-zero for field 'f'."));
  displayln_info(fname + ssprintf(": (DOES NOT CHANGE THE SIZE IN MOMEORY)"));
  only_keep_selected_points(f, fsel);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(fname +
                 ssprintf(": declare 'sf' or type 'SelectedFieldT<ComplexD>'"));
  SelectedFieldT<ComplexD> sf;
  //
  displayln_info(
      fname + ssprintf(": 'sf' only store the selected points' data of 'f'"));
  set_selected_field(sf, f, fsel);
  //
  displayln_info(fname + ssprintf(": clear field 'f' in memory"));
  set_zero(f);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(
      fname + ssprintf(": restore the selected points data to 'f' from 'sf'"));
  set_field_selected(f, sf, fsel);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(
      fname + ssprintf(": only save the selected points data of 'f' to disk"));
  write_selected_field(sf, "huge-data/f.sfield", fsel);
  //
  displayln_info(fname + ssprintf(": clear field 'f' in memory"));
  set_zero(f);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(
      fname +
      ssprintf(": only read the selected points data of 'f' from disk"));
  read_selected_field(sf, "huge-data/f.sfield", fsel);
  set_field_selected(f, sf, fsel);
  //
  displayln_info(fname + ssprintf(": compute crc32=%06X.", field_crc32(f)));
  //
  displayln_info(
      fname + ssprintf(": compute the sum of all the selected points in 'f'"));
  {
    ComplexD sum = 0.0;
    for (Long index = 0; index < f.geo().local_volume(); ++index) {
      const Long idx = fsel.f_local_idx.get_elems_const(index)[0];
      if (idx < 0) {
        continue;
      }
      const Coordinate xl = f.geo().coordinate_from_index(index);
      const ConstVector<ComplexD> fv = f.get_elems_const(xl);
      // f.geto.multiplicity = 2 is the number of elements per site
      for (int m = 0; m < f.multiplicity; ++m) {
        sum += fv[m];
      }
    }
    displayln_info(fname + ssprintf(": v1 sum is %s", show(sum).c_str()));
  }
  {
    ComplexD sum = 0.0;
    for (Long index = 0; index < f.geo().local_volume(); ++index) {
      const Long idx = fsel.f_local_idx.get_elems_const(index)[0];
      if (idx < 0) {
        continue;
      }
      const ConstVector<ComplexD> fv = sf.get_elems_const(idx);
      // f.geto.multiplicity = 2 is the number of elements per site
      for (int m = 0; m < f.multiplicity; ++m) {
        sum += fv[m];
      }
    }
    displayln_info(fname + ssprintf(": v2 sum is %s", show(sum).c_str()));
  }
  {
    ComplexD sum = 0.0;
    for (Long idx = 0; idx < sf.n_elems; ++idx) {
      // const Long index = fsel.indices[idx];
      const ConstVector<ComplexD> fv = sf.get_elems_const(idx);
      // f.geto.multiplicity = 2 is the number of elements per site
      for (int m = 0; m < f.multiplicity; ++m) {
        sum += fv[m];
      }
    }
    displayln_info(fname + ssprintf(": v3 sum is %s", show(sum).c_str()));
  }
}

inline void test(const std::string& tag, const Long n_per_tslice)
{
  TIMER_VERBOSE("test");
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  RngState rs("selected-field");
  qmkdir_info("huge-data");
  qmkdir_info("huge-data/" + tag);
  // init f
  FieldT<ComplexD> f;
  f.init(geo, 2);
  set_zero(f);
  // init fsel
  FieldSelection fsel;
  set_field_selection(fsel, total_site, n_per_tslice,
                      rs.split("free-4nt8").split(0));
  // test of partial f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  only_keep_selected_points(f, fsel);
  displayln_info(ssprintf("%06X <- only_keep_selected_points", field_crc32(f)));
  // test save and load fsel
  write_field_selection(fsel, "huge-data/" + tag + "/fsel.field");
  fsel.init();
  read_field_selection(fsel, "huge-data/" + tag + "/fsel.field");
  // test of partial f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  only_keep_selected_points(f, fsel);
  displayln_info(ssprintf("%06X <- only_keep_selected_points", field_crc32(f)));
  // test of reconstructed f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  set_zero(f);
  set_u_rand(f, rs.split("f-init-1"));
  displayln_info(ssprintf(": %06X <- f-init-1", field_crc32(f)));
  set_field_selected(f, sf, fsel);
  displayln_info(ssprintf("%06X <- set_field_selected", field_crc32(f)));
  // write and read field only selected
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  write_field(f, "huge-data/" + tag + "/free-4nt8-init.field");
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  write_selected_field(f, "huge-data/" + tag + "/free-4nt8-init.sfield", fsel);
  set_zero(f);
  set_u_rand(f, rs.split("f-init-3"));
  displayln_info(ssprintf(": %06X <- f-init-3", field_crc32(f)));
  read_selected_field(f, "huge-data/" + tag + "/free-4nt8-init.sfield", fsel,
                      Coordinate(1, 1, 1, 8));
  displayln_info(ssprintf("%06X <- write and read back", field_crc32(f)));
  // write and read field only selected different format
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  const crc32_t crc_0 = field_crc32(f);
  displayln_info(ssprintf("%06X full", crc_0));
  //
  set_u_rand(f, rs.split("f-init"));
  write_field_64(f, "huge-data/" + tag + "/f-init.64.field");
  write_field_double(f, "huge-data/" + tag + "/f-init.double.field");
  write_field_float_from_double(f, "huge-data/" + tag + "/f-init.float.field");
  //
  only_keep_selected_points(f, fsel);
  const crc32_t crc_1 = field_crc32(f);
  displayln_info(ssprintf("%06X selected", crc_1));
  //
  set_u_rand(f, rs.split("f-init"));
  write_selected_field_64(f, "huge-data/" + tag + "/sf-init.64.field", fsel);
  write_selected_field_double(f, "huge-data/" + tag + "/sf-init.double.field",
                              fsel);
  write_selected_field_float_from_double(
      f, "huge-data/" + tag + "/sf-init.float.field", fsel);
  //
  set_zero(f);
  read_field_64(f, "huge-data/" + tag + "/f-init.64.field");
  const crc32_t crc_0_0 = field_crc32(f);
  displayln_info(ssprintf("%06X full read 64", crc_0_0));
  qassert(crc_0_0 == crc_0);
  set_zero(f);
  read_field_double(f, "huge-data/" + tag + "/f-init.double.field");
  const crc32_t crc_0_1 = field_crc32(f);
  displayln_info(ssprintf("%06X full read double", crc_0_1));
  qassert(crc_0_1 == crc_0);
  set_zero(f);
  read_field_double_from_float(f, "huge-data/" + tag + "/f-init.float.field");
  const crc32_t crc_0_2 = field_crc32(f);
  displayln_info(ssprintf("%06X full read float", crc_0_2));
  //
  set_zero(f);
  read_selected_field_64(f, "huge-data/" + tag + "/sf-init.64.field", fsel);
  const crc32_t crc_1_0 = field_crc32(f);
  displayln_info(ssprintf("%06X selected read 64", crc_1_0));
  qassert(crc_1_0 == crc_1);
  set_zero(f);
  read_selected_field_double(f, "huge-data/" + tag + "/sf-init.double.field",
                             fsel);
  const crc32_t crc_1_1 = field_crc32(f);
  displayln_info(ssprintf("%06X selected read double", crc_1_1));
  qassert(crc_1_1 == crc_1);
  set_zero(f);
  read_selected_field_double_from_float(
      f, "huge-data/" + tag + "/sf-init.float.field", fsel);
  const crc32_t crc_1_2 = field_crc32(f);
  displayln_info(ssprintf("%06X selected read float", crc_1_2));
  check_all_files_crc32_info("huge-data/" + tag);
}

inline void test_grid(const std::string& tag, const Long n_per_tslice)
{
  TIMER_VERBOSE("test_grid");
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  RngState rs("selected-field");
  qmkdir_info("huge-data");
  qmkdir_info("huge-data/" + tag);
  // init f
  FieldT<ComplexD> f;
  f.init(geo, 2);
  set_zero(f);
  // init fsel
  FieldSelection fsel;
  set_grid_field_selection(fsel, total_site, n_per_tslice,
                           rs.split("free-4nt8").split(0));
  // test of partial f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  only_keep_selected_points(f, fsel);
  displayln_info(ssprintf("%06X <- only_keep_selected_points", field_crc32(f)));
  // test save and load fsel
  write_field_selection(fsel, "huge-data/" + tag + "/fsel.field");
  fsel.init();
  read_field_selection(fsel, "huge-data/" + tag + "/fsel.field");
  // test of partial f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  only_keep_selected_points(f, fsel);
  displayln_info(ssprintf("%06X <- only_keep_selected_points", field_crc32(f)));
  // test of reconstructed f
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  SelectedFieldT<ComplexD> sf;
  set_selected_field(sf, f, fsel);
  set_zero(f);
  set_u_rand(f, rs.split("f-init-1"));
  displayln_info(ssprintf(": %06X <- f-init-1", field_crc32(f)));
  set_field_selected(f, sf, fsel);
  displayln_info(ssprintf("%06X <- set_field_selected", field_crc32(f)));
  // write and read field only selected
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  write_field(f, "huge-data/" + tag + "/free-4nt8-init.field");
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  write_selected_field(f, "huge-data/" + tag + "/free-4nt8-init.sfield", fsel);
  set_zero(f);
  set_u_rand(f, rs.split("f-init-3"));
  displayln_info(ssprintf(": %06X <- f-init-3", field_crc32(f)));
  read_selected_field(f, "huge-data/" + tag + "/free-4nt8-init.sfield", fsel,
                      Coordinate(1, 1, 1, 8));
  displayln_info(ssprintf("%06X <- write and read back", field_crc32(f)));
  check_all_files_crc32_info("huge-data/" + tag);
}

inline void test_selected_points(const std::string& tag, const Long n_points)
{
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  const RngState rs = RngState("test_selected_points").split(tag);
  std::vector<Coordinate> psel_std_vec;
  {
    const RngState rs_psel = rs.split("psel");
    for (int i = 0; i < n_points; ++i) {
      RngState rsi = rs_psel.split(i);
      Coordinate xgr;
      for (int m = 0; m < 4; ++m) {
        xgr[m] = rand_gen(rsi);
      }
      const Coordinate xg = mod(xgr, total_site);
      psel_std_vec.push_back(xg);
    }
  }
  PointsSelection psel(total_site, psel_std_vec);
  qmkdir_info("huge-data");
  qmkdir_info("huge-data/" + tag);
  save_points_selection_info(psel,
                             "huge-data/" + tag + "/points-selection.lati");
  const PointsSelection psel_load =
      load_points_selection_info("huge-data/" + tag + "/points-selection.lati");
  if (psel != psel_load) {
    qerr(ssprintf("ERR: psel!=psel_load: %ld %ld", (long)psel.size(),
                  (long)psel_load.size()));
  }
  qassert(psel == psel_load);
  //
  FieldT<ComplexD> f;
  f.init(geo, 2);
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(ssprintf(": %06X <- f-init", field_crc32(f)));
  //
  FieldT<ComplexD> f1;
  f1 = f;
  only_keep_selected_points(f1, psel);
  const crc32_t crc1 = field_crc32(f1);
  displayln_info(ssprintf(": %06X <- f1 only selected", crc1));
  //
  SelectedPointsT<ComplexD> sp;
  set_selected_points(sp, f, psel);
  save_selected_points(sp, "huge-data/" + tag + "/f.lat", true);
  SelectedPointsT<ComplexD> sp2;
  load_selected_points(sp2, "huge-data/" + tag + "/f.lat", true);
  FieldT<ComplexD> f2;
  set_field_selected(f2, sp2, f.geo(), psel);
  const crc32_t crc2 = field_crc32(f2);
  displayln_info(ssprintf(": %06X <- f2 set and set", crc2));
  //
  qassert(crc1 == crc2);
  //
  const Coordinate new_size_node(1, 1, 2, 4);
  const ShuffledBitSet sbs =
      mk_shuffled_bitset(total_site, psel, new_size_node);
  const std::string path = "huge-data/" + tag + "/fields";
  {
    ShuffledFieldsWriter sfw(path, new_size_node);
    SelectedFieldT<ComplexD> sf_tmp;
    set_selected_field(sf_tmp, f, sbs.fsel);
    field_save(SelectedField::from_typed(sf_tmp), sfw, "f.psel",
               FieldPrecision::Native, FieldEndian::Native);
    sfw.close();
  }
  FieldT<ComplexD> f3;
  {
    ShuffledFieldsReader sfr(path);
    Field hf(DataType::ComplexD);
    field_load(hf, sfr, "f.psel", FieldPrecision::Native, FieldEndian::Native);
    f3.init(hf.as_typed<ComplexD>());
    sfr.close();
  }
  const crc32_t crc3 = field_crc32(f3);
  displayln_info(ssprintf(": %06X <- f3 write and read", crc3));
  //
  qassert(crc1 == crc3);
  check_all_files_crc32_info("huge-data/" + tag);
}

inline void test_shift(const std::string& tag, const Long n_per_tslice,
                       const Long n_points)
{
  TIMER_VERBOSE("test_shift");
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  RngState rs = RngState("test_shift");
  FieldT<ComplexD> f;
  f.init(geo, 2);
  set_zero(f);
  set_u_rand(f, rs.split("f-init"));
  displayln_info(fname + ssprintf(": f crc32 = %08X", field_crc32(f)));
  SelectedFieldT<ComplexD> sf;
  const PointsSelection psel =
      mk_random_points_selection(total_site, n_points, rs.split("psel"));
  FieldSelection fsel;
  set_field_selection(fsel, total_site, n_per_tslice, rs.split("fsel"), psel);
  set_selected_field(sf, f, fsel);
  SelectedFieldT<ComplexD> sf0;
  sf0 = sf;
  FieldT<ComplexD> f0;
  set_field_selected(f0, sf, fsel);
  displayln_info(fname +
                 ssprintf(": f0 (with sparse) crc32 = %08X", field_crc32(f0)));
  std::vector<Coordinate> shift_list;
  shift_list.push_back(Coordinate());
  shift_list.push_back(Coordinate(12, 32, 22, -123));
  shift_list.push_back(Coordinate(0, 0, 0, -123));
  shift_list.push_back(Coordinate(0, 2, 2, 0));
  for (int i = 0; i < (int)shift_list.size(); ++i) {
    const Coordinate& shift = shift_list[i];
    f.init();
    f = f0;
    field_shift(f, f, shift);
    const crc32_t crc0 = field_crc32(f);
    displayln_info(
        fname + ssprintf(": f (with sparse and shift) crc32 = %08X ; shift=%s",
                         crc0, show(shift).c_str()));
    const ShiftShufflePlan ssp = make_shift_shuffle_plan(fsel, shift);
    f.init();
    set_zero(f);
    sf.init();
    sf = sf0;
    field_shift(sf, sf, ssp);
    set_field_selected(f, sf, ssp.fsel);
    const crc32_t crc1 = field_crc32(f);
    displayln_info(
        fname +
        ssprintf(": f (from shifted sparse field) crc32 = %08X ; shift=%s",
                 crc1, show(shift).c_str()));
    qassert(crc1 == crc0);
  }
}

int main(int argc, char* argv[])
{
  begin(&argc, &argv);
  demo();
  test("16", 16);
  test("all", -1);
  test_grid("grid-16", 16);
  test_selected_points("points-1024", 1024);
  test_shift("shift-16-1024", 2, 8);
  test_shift("shift-0-1024", 0, 8);
  test_shift("shift-16-0", 2, 0);
  displayln_info("CHECK: finished successfully.");
  Timer::display();
  end();
  return 0;
}
