#define QLAT_INSTANTIATE_FIELD_IO

#include <qlat/field-io.h>
#include <qlat/utils-io.h>

#include "field-raw-io.h"

namespace qlat
{  //

Int& dist_write_par_limit()
{
  static Int npar = get_env_long_default("q_write_par_limit", 16);
  return npar;
}

Int& dist_read_par_limit()
{
  static Int npar = get_env_long_default("q_read_par_limit", 16);
  return npar;
}

Int& get_force_field_write_sizeof_M()
{
  static Int sizeof_M = 0;
  return sizeof_M;
}

Int& get_incorrect_field_read_sizeof_M()
{
  static Int sizeof_M = 0;
  return sizeof_M;
}

bool& is_checksum_mismatch()
{
  static bool b = true;
  return b;
}

bool is_dist_field(const std::string& path)
{
  TIMER("is_dist_field");
  Long nfile = 0;
  if (get_id_node() == 0) {
    if (does_file_exist(path + "/geo-info.txt") and
        does_file_exist(path + "/checkpoint")) {
      nfile = 1;
    }
  }
  bcast(get_data(nfile));
  return nfile > 0;
}

bool is_field(const std::string& path)
{
  TIMER("is_field");
  Long nfile = 0;
  if (get_id_node() == 0) {
    QFile qfile = qfopen(path, "r");
    if (not qfile.null()) {
      const std::string header = "BEGIN_FIELD_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, qfile)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          nfile = 1;
        }
      }
    }
    qfclose(qfile);
  }
  bcast(get_data(nfile));
  return nfile > 0;
}

bool is_d_field(const std::string& path)
{
  return is_dist_field(path) or is_field(path);
}

bool dist_repartition(const Coordinate& new_size_node, const std::string& path,
                      const std::string& new_path)
// interface_function
{
  bool is_failed = false;
  const std::string npath = remove_trailing_slashes(path);
  if (std::string(npath, npath.length() - 4, 4) == ".tmp") {
    return true;
  }
  if (does_file_exist_sync_node(npath + "-lock")) {
    return true;
  }
  const std::string new_npath = remove_trailing_slashes(new_path);
  const bool is_dir = is_directory_sync_node(path);
  if (is_dir and new_size_node == Coordinate(1, 1, 1, 1) and
      (new_npath == npath or new_npath == "")) {
    displayln_info(
        ssprintf("repartition: size_node=%s ; no need to repartition '%s'.",
                 show(new_size_node).c_str(), npath.c_str()));
    return true;
  }
  if (not obtain_lock(npath + "-lock")) {
    return true;
  }
  TIMER_VERBOSE("dist_repartition");
  Field f(DataType::RealF);
  // IO working field is host side (loaded data is Cpu).
  f.set_mem_type(MemType::Cpu);
  raw_field_load_local(f, npath, FieldPrecision::Native, FieldEndian::Native,
                       Coordinate());
  if (get_incorrect_field_read_sizeof_M() != 0) {
    get_force_field_write_sizeof_M() = get_incorrect_field_read_sizeof_M();
    get_incorrect_field_read_sizeof_M() = 0;
  }
  if (new_npath == npath or new_npath == "") {
    qassert(not does_file_exist_sync_node(npath + "-repartition-new.tmp"));
    qassert(not does_file_exist_sync_node(npath + "-repartition-old.tmp"));
    const Coordinate saved_nsn =
        new_size_node == Coordinate(1, 1, 1, 1) ? Coordinate() : new_size_node;
    raw_field_save_local(f, npath + "-repartition-new.tmp",
                         FieldPrecision::Native, FieldEndian::Native,
                         saved_nsn);
    qrename_info(npath, npath + "-repartition-old.tmp");
    qrename_info(npath + "-repartition-new.tmp", npath);
    qremove_all_info(npath + "-repartition-old.tmp");
  } else {
    const Coordinate saved_nsn =
        new_size_node == Coordinate(1, 1, 1, 1) ? Coordinate() : new_size_node;
    raw_field_save_local(f, new_npath, FieldPrecision::Native,
                         FieldEndian::Native, saved_nsn);
  }
  release_lock();
  return is_failed;
}

}  // namespace qlat
