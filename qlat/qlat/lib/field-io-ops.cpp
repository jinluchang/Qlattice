#include <qlat-utils/qendian.h>
#include <qlat/field-io-ops.h>
#include <qlat/field-meta.h>
#include <qlat/field-ops.h>
#include <qlat/field.h>
#include <qlat/selected-field.h>

#include <cstddef>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>

#include "field-dispatch.h"
#include "field-raw-io.h"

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
    throw_value_error(std::string(op) + ": invalid field element type");
  }
}

void require_fsel_initialized(const FieldSelection& fsel, const char* op)
{
  if (!fsel.f_rank.initialized) {
    throw_value_error(std::string(op) + ": field selection is not initialized");
  }
}

void require_matching_geometry(const Geometry& geo1, const Geometry& geo2,
                               const char* op)
{
  if (!is_matching_geo(geo1, geo2) || geo1.eo != geo2.eo) {
    throw_value_error(std::string(op) + ": geometry mismatch");
  }
}

[[noreturn]] void throw_selected_points_field_format_error(const char* op)
{
  throw_value_error(std::string(op) +
                    ": SelectedPoints uses its own format and does not support "
                    "field-format save/load with precision/endian; use "
                    "save_selected_points/load_selected_points");
}

crc32_t selected_payload_crc32(const std::vector<char>& bytes)
{
  const Long nbytes = (Long)bytes.size();
  crc32_t ret = 0;
  if (nbytes > 0) {
    ret = crc32_par(bytes.data(), nbytes);
    ret = crc32_shift(ret, (Long)(get_num_node() - get_id_node() - 1) * nbytes);
  }
  glb_sum_in_place(get_data_char(ret));
  return ret;
}

MemType in_place_output_mem_type(const MemType target)
// In-place IO conversion output keeps an explicit Acc/Both label; a fresh or
// default Cpu target stays Cpu, and legacy Uvm/Comm targets fall back to Cpu
// (no new Uvm/Comm storage is allocated).  Result fields returned to Python
// are Cpu either because the target is fresh (default Cpu) or after the
// Python Cpu boundary converts them.
{
  if (target == MemType::Acc or target == MemType::Both) {
    return target;
  }
  return MemType::Cpu;
}

}  // namespace

Long field_save(const Field& f, const std::string& path,
                const FieldPrecision precision, const FieldEndian endian,
                const Coordinate& new_size_node)
{
  field_detail::check_handle_metadata(f, "field_save");
  check_valid_dtype(f.elem_type, "field_save");
  return raw_field_save_local(f, path, precision, endian, new_size_node);
}

Long field_save(const Field& f, ShuffledFieldsWriter& sfw,
                const std::string& field_name, const FieldPrecision precision,
                const FieldEndian endian, const bool skip_if_exists)
{
  field_detail::check_handle_metadata(f, "field_save");
  check_valid_dtype(f.elem_type, "field_save");
  return raw_field_archive_save(f, sfw, field_name, precision, endian,
                                skip_if_exists);
}

Long field_load(Field& f, const std::string& path,
                const FieldPrecision precision, const FieldEndian endian,
                const Coordinate& new_size_node)
{
  field_detail::check_handle_metadata(f, "field_load");
  check_valid_dtype(f.elem_type, "field_load");
  return raw_field_load_local(f, path, precision, endian, new_size_node);
}

Long field_load(Field& f, ShuffledFieldsReader& sfr,
                const std::string& field_name, const FieldPrecision precision,
                const FieldEndian endian)
{
  field_detail::check_handle_metadata(f, "field_load");
  check_valid_dtype(f.elem_type, "field_load");
  return raw_field_archive_load(f, sfr, field_name, precision, endian);
}

Long field_save(const SelectedField& sf, const std::string& path,
                const FieldPrecision precision, const FieldEndian endian,
                const Coordinate& new_size_node)
{
  field_detail::check_handle_metadata(sf, "field_save");
  check_valid_dtype(sf.elem_type, "field_save");
  const FieldSelection& fsel = sf.get_fsel();
  require_fsel_initialized(fsel, "field_save");
  return raw_selected_field_save_local(sf, fsel, path, precision, endian,
                                       new_size_node);
}

Long field_save(const SelectedField& sf, ShuffledFieldsWriter& sfw,
                const std::string& field_name, const FieldPrecision precision,
                const FieldEndian endian, const bool skip_if_exists)
{
  field_detail::check_handle_metadata(sf, "field_save");
  check_valid_dtype(sf.elem_type, "field_save");
  const FieldSelection& fsel = sf.get_fsel();
  require_fsel_initialized(fsel, "field_save");
  return raw_selected_field_archive_save(sf, fsel, sfw, field_name, precision,
                                         endian, skip_if_exists);
}

Long field_load(SelectedField& sf, const std::string& path,
                const FieldPrecision precision, const FieldEndian endian,
                const Coordinate& new_size_node)
{
  field_detail::check_handle_metadata(sf, "field_load");
  check_valid_dtype(sf.elem_type, "field_load");
  const FieldSelection fsel = sf.get_fsel();
  if (!fsel.f_rank.initialized) {
    throw_value_error(
        "field_load: local SelectedField load requires an "
        "initialized field selection");
  }
  return raw_selected_field_load_local(sf, path, fsel, precision, endian,
                                       new_size_node);
}

Long field_load(SelectedField& sf, ShuffledFieldsReader& sfr,
                const std::string& field_name, const FieldPrecision precision,
                const FieldEndian endian)
{
  field_detail::check_handle_metadata(sf, "field_load");
  check_valid_dtype(sf.elem_type, "field_load");
  const FieldSelection fsel = sf.get_fsel();
  const FieldSelection* known_fsel = fsel.f_rank.initialized ? &fsel : nullptr;
  return raw_selected_field_archive_load(sf, sfr, field_name, precision, endian,
                                         known_fsel);
}

Long field_save(const SelectedPoints&, const std::string&, const FieldPrecision,
                const FieldEndian)
{
  throw_selected_points_field_format_error("field_save");
}

Long field_save(const SelectedPoints&, ShuffledFieldsWriter&,
                const std::string&, const FieldPrecision, const FieldEndian)
{
  throw_selected_points_field_format_error("field_save");
}

Long field_load(SelectedPoints&, const std::string&, const FieldPrecision,
                const FieldEndian)
{
  throw_selected_points_field_format_error("field_load");
}

Long field_load(SelectedPoints&, ShuffledFieldsReader&, const std::string&,
                const FieldPrecision, const FieldEndian)
{
  throw_selected_points_field_format_error("field_load");
}

void save_selected_points(const SelectedPoints& sp, QFile& qfile,
                          const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "save_selected_points");
  check_valid_dtype(sp.elem_type, "save_selected_points");
  raw_save_selected_points(sp, qfile, is_sync_node);
}

void load_selected_points(SelectedPoints& sp, QFile& qfile,
                          const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "load_selected_points");
  check_valid_dtype(sp.elem_type, "load_selected_points");
  raw_load_selected_points(sp, qfile, is_sync_node);
}

void save_selected_points(const SelectedPoints& sp, const std::string& fn,
                          const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "save_selected_points");
  check_valid_dtype(sp.elem_type, "save_selected_points");
  raw_save_selected_points(sp, fn, is_sync_node);
}

void load_selected_points(SelectedPoints& sp, const std::string& fn,
                          const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "load_selected_points");
  check_valid_dtype(sp.elem_type, "load_selected_points");
  raw_load_selected_points(sp, fn, is_sync_node);
}

std::string save_selected_points_str(const SelectedPoints& sp,
                                     const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "save_selected_points_str");
  check_valid_dtype(sp.elem_type, "save_selected_points_str");
  return raw_save_selected_points_str(sp, is_sync_node);
}

void load_selected_points_str(SelectedPoints& sp, std::string& content,
                              const bool is_sync_node)
{
  field_detail::check_handle_metadata(sp, "load_selected_points_str");
  check_valid_dtype(sp.elem_type, "load_selected_points_str");
  raw_load_selected_points_str(sp, content, is_sync_node);
}

void convert_field_float_from_double(Field& ff, const Field& f)
{
  field_detail::check_handle_metadata(ff, "convert_field_float_from_double");
  field_detail::check_handle_metadata(f, "convert_field_float_from_double");
  const FieldElemTypeInfo src_info = field_elem_type_info(f.elem_type);
  const FieldElemTypeInfo dst_info = field_elem_type_info(ff.elem_type);
  if (src_info.sizeof_m % 8 != 0 || dst_info.sizeof_m % 4 != 0) {
    throw_value_error(
        "convert_field_float_from_double: invalid element byte size");
  }
  const Geometry geo = f.get_geo();
  if (!geo.is_only_local) {
    throw_value_error(
        "convert_field_float_from_double: requires a local geometry");
  }
  const Long n_src_bytes = (Long)f.get_multiplicity() * (Long)src_info.sizeof_m;
  if ((n_src_bytes / 2) % (Long)dst_info.sizeof_m != 0) {
    throw_value_error("convert_field_float_from_double: multiplicity mismatch");
  }
  const Int target_mult = (Int)((n_src_bytes / 2) / (Long)dst_info.sizeof_m);
  const MemType ff_mem_type = in_place_output_mem_type(ff.get_mem_type());
  Field src = field_copy(f);
  src.set_mem_type(MemType::Cpu);
  const DataView sv = src.view();
  const Long src_bytes = (Long)sv.element_count * (Long)sv.itemsize;
  const Long n_double = src_bytes / 8;
  Field out(geo, target_mult, ff.elem_type);
  out.set_mem_type(MemType::Cpu);
  DataView dv = out.view();
  if ((Long)dv.element_count * (Long)dv.itemsize != n_double * 4) {
    throw_value_error(
        "convert_field_float_from_double: target byte size mismatch");
  }
  const char* sp = (const char*)sv.data;
  char* dp = (char*)dv.data_mut;
  for (Long i = 0; i < n_double; ++i) {
    double x = 0.0;
    std::memcpy(&x, sp + i * 8, 8);
    const float y = (float)x;
    std::memcpy(dp + i * 4, &y, 4);
  }
  ff = out;
  if (ff.get_mem_type() != ff_mem_type) {
    ff.set_mem_type(ff_mem_type);
  }
}

void convert_field_double_from_float(Field& ff, const Field& f)
{
  field_detail::check_handle_metadata(ff, "convert_field_double_from_float");
  field_detail::check_handle_metadata(f, "convert_field_double_from_float");
  const FieldElemTypeInfo src_info = field_elem_type_info(f.elem_type);
  const FieldElemTypeInfo dst_info = field_elem_type_info(ff.elem_type);
  if (src_info.sizeof_m % 4 != 0 || dst_info.sizeof_m % 8 != 0) {
    throw_value_error(
        "convert_field_double_from_float: invalid element byte size");
  }
  const Geometry geo = f.get_geo();
  if (!geo.is_only_local) {
    throw_value_error(
        "convert_field_double_from_float: requires a local geometry");
  }
  const Long n_src_bytes = (Long)f.get_multiplicity() * (Long)src_info.sizeof_m;
  if ((n_src_bytes * 2) % (Long)dst_info.sizeof_m != 0) {
    throw_value_error("convert_field_double_from_float: multiplicity mismatch");
  }
  const Int target_mult = (Int)((n_src_bytes * 2) / (Long)dst_info.sizeof_m);
  const MemType ff_mem_type = in_place_output_mem_type(ff.get_mem_type());
  Field src = field_copy(f);
  src.set_mem_type(MemType::Cpu);
  const DataView sv = src.view();
  const Long src_bytes = (Long)sv.element_count * (Long)sv.itemsize;
  const Long n_float = src_bytes / 4;
  Field out(geo, target_mult, ff.elem_type);
  out.set_mem_type(MemType::Cpu);
  DataView dv = out.view();
  if ((Long)dv.element_count * (Long)dv.itemsize != n_float * 8) {
    throw_value_error(
        "convert_field_double_from_float: target byte size mismatch");
  }
  const char* sp = (const char*)sv.data;
  char* dp = (char*)dv.data_mut;
  for (Long i = 0; i < n_float; ++i) {
    float x = 0.0f;
    std::memcpy(&x, sp + i * 4, 4);
    const double y = (double)x;
    std::memcpy(dp + i * 8, &y, 8);
  }
  ff = out;
  if (ff.get_mem_type() != ff_mem_type) {
    ff.set_mem_type(ff_mem_type);
  }
}

crc32_t field_crc32(const Field& f)
{
  field_detail::check_handle_metadata(f, "field_crc32");
  check_valid_dtype(f.elem_type, "field_crc32");
  return raw_field_crc32(f);
}

crc32_t field_crc32(const SelectedField& sf)
{
  field_detail::check_handle_metadata(sf, "field_crc32");
  check_valid_dtype(sf.elem_type, "field_crc32");
  return selected_payload_crc32(raw_selected_field_bytes(sf));
}

crc32_t field_crc32(const SelectedPoints& sp)
{
  field_detail::check_handle_metadata(sp, "field_crc32");
  check_valid_dtype(sp.elem_type, "field_crc32");
  std::vector<char> bytes;
  if (sp.is_initialized()) {
    SelectedPoints c = selected_points_copy(sp);
    c.set_mem_type(MemType::Cpu);
    DataView v = c.view();
    const std::size_t n = v.element_count * v.itemsize;
    bytes.resize(n);
    if (n > 0) {
      std::memcpy(bytes.data(), v.data, n);
    }
  }
  return selected_payload_crc32(bytes);
}

void lat_data_from_selected_points(LatData& ld, const SelectedPoints& sp)
{
  field_detail::check_handle_metadata(sp, "lat_data_from_selected_points");
  check_valid_dtype(sp.elem_type, "lat_data_from_selected_points");
  ld = raw_selected_points_to_lat_data(sp);
}

void selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld)
{
  field_detail::check_handle_metadata(sp, "selected_points_from_lat_data");
  check_valid_dtype(sp.elem_type, "selected_points_from_lat_data");
  raw_selected_points_from_lat_data(sp, ld);
}

}  // namespace qlat
