#pragma once

// Internal non-installed, non-template raw-byte field I/O helpers.
// No typed FieldT<M>/SelectedFieldT<M> entry points are exposed here.

#include <qlat/core.h>
#include <qlat/field-io-ops.h>

#include <string>
#include <vector>

namespace qlat
{  //

struct API RawFieldFileInfo {
  Coordinate total_site;
  Int multiplicity;
  Int sizeof_m;
  crc32_t crc;
  RawFieldFileInfo() : multiplicity(0), sizeof_m(0), crc(0) {}
};

API crc32_t raw_field_crc32(const Field& f);

API crc32_t raw_field_simple_checksum(const Field& f);

API std::vector<char> raw_field_bytes(const Field& f);

API Field raw_field_from_bytes(const Geometry& geo, const Int multiplicity,
                               const DataType dtype,
                               const std::vector<char>& bytes);

API void raw_field_swap_endian(Field& f, const int word_size,
                               const bool stored_big, const bool do_swap);

API Field raw_field_to_float_words(const Field& f);

API Field raw_field_to_double_words(const Field& f);

API Field raw_field_from_float_words(const Field& raw_float,
                                     const DataType target_dtype);

API Field raw_field_from_double_words(const Field& raw_double,
                                      const DataType target_dtype);

API Long raw_field_serial_write(const Field& f, const std::string& path,
                                const Coordinate& new_size_node = Coordinate());

API Long raw_field_serial_read(Field& out, const std::string& path,
                               const Coordinate& new_size_node = Coordinate(),
                               const Long offset = 0,
                               const Int whence = SEEK_SET);

API Long raw_field_write_local(const Field& f, const std::string& path,
                               const Coordinate& new_size_node = Coordinate());

API Long raw_field_read_local(Field& out, const std::string& path,
                              const Coordinate& new_size_node = Coordinate());

API Long raw_field_save_local(const Field& f, const std::string& path,
                              const FieldPrecision precision,
                              const FieldEndian endian,
                              const Coordinate& new_size_node = Coordinate());

API Long raw_field_load_local(Field& out, const std::string& path,
                              const FieldPrecision precision,
                              const FieldEndian endian,
                              const Coordinate& new_size_node = Coordinate());

API void raw_field_read_geo_info(RawFieldFileInfo& info,
                                 const std::string& path);

API std::vector<char> raw_selected_field_bytes(const SelectedField& sf);

API void raw_selected_field_swap_endian(SelectedField& sf, const int word_size,
                                        const bool stored_big,
                                        const bool do_swap);

API SelectedField raw_selected_field_to_float_words(const SelectedField& sf);

API SelectedField raw_selected_field_to_double_words(const SelectedField& sf);

API SelectedField raw_selected_field_from_float_words(
    const SelectedField& raw_float, const DataType target_dtype);

API SelectedField raw_selected_field_from_double_words(
    const SelectedField& raw_double, const DataType target_dtype);

API Long raw_selected_field_save_local(
    const SelectedField& sf, const FieldSelection& fsel,
    const std::string& path, const FieldPrecision precision,
    const FieldEndian endian, const Coordinate& new_size_node = Coordinate());

API Long raw_selected_field_load_local(
    SelectedField& out, const std::string& path, const FieldSelection& fsel,
    const FieldPrecision precision, const FieldEndian endian,
    const Coordinate& new_size_node = Coordinate());

API Long raw_field_archive_save(const Field& f, ShuffledFieldsWriter& sfw,
                                const std::string& fn,
                                const FieldPrecision precision,
                                const FieldEndian endian,
                                const bool skip_if_exists = false);

API Long raw_field_archive_load(Field& out, ShuffledFieldsReader& sfr,
                                const std::string& fn,
                                const FieldPrecision precision,
                                const FieldEndian endian);

API Long raw_selected_field_archive_save(const SelectedField& sf,
                                         const FieldSelection& fsel,
                                         ShuffledFieldsWriter& sfw,
                                         const std::string& fn,
                                         const FieldPrecision precision,
                                         const FieldEndian endian,
                                         const bool skip_if_exists = false);

API Long raw_selected_field_archive_load(SelectedField& out,
                                         ShuffledFieldsReader& sfr,
                                         const std::string& fn,
                                         const FieldPrecision precision,
                                         const FieldEndian endian,
                                         const FieldSelection* known_fsel);

API void raw_save_selected_points(const SelectedPoints& sp, QFile& qfile,
                                  const bool is_sync_node = true);

API void raw_load_selected_points(SelectedPoints& sp, QFile& qfile,
                                  const bool is_sync_node = true);

API void raw_save_selected_points(const SelectedPoints& sp,
                                  const std::string& fn,
                                  const bool is_sync_node = true);

API void raw_load_selected_points(SelectedPoints& sp, const std::string& fn,
                                  const bool is_sync_node = true);

API std::string raw_save_selected_points_str(const SelectedPoints& sp,
                                             const bool is_sync_node = true);

API LatData raw_selected_points_to_lat_data(const SelectedPoints& sp);

API void raw_selected_points_from_lat_data(SelectedPoints& sp,
                                           const LatData& ld);

API void raw_load_selected_points_str(SelectedPoints& sp, std::string& content,
                                      const bool is_sync_node = true);

}  // namespace qlat
