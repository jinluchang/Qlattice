#pragma once

#include <qlat-utils/lat-data.h>
#include <qlat/core.h>
#include <qlat/field-archive.h>
#include <qlat/field-format.h>

#include <string>

namespace qlat
{  //

// Erased Field/SelectedField save/load.  The public Python API binds plain
// strings only; the enum selectors here are internal.  `field_name` is used
// only with shuffled archives.  SelectedField save/load keeps the receiver
// selection; selecting an archive field with no receiver selection recovers
// the selection stored in the archive.
API Long field_save(const Field& f, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const Coordinate& new_size_node = Coordinate());
API Long field_save(const Field& f, ShuffledFieldsWriter& sfw,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const bool skip_if_exists = false);
API Long field_load(Field& f, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const Coordinate& new_size_node = Coordinate());
API Long field_load(Field& f, ShuffledFieldsReader& sfr,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);

API Long field_save(const SelectedField& sf, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const Coordinate& new_size_node = Coordinate());
API Long field_save(const SelectedField& sf, ShuffledFieldsWriter& sfw,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const bool skip_if_exists = false);
API Long field_load(SelectedField& sf, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto,
                    const Coordinate& new_size_node = Coordinate());
API Long field_load(SelectedField& sf, ShuffledFieldsReader& sfr,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);

// SelectedPoints has its own file format (no precision/endian selectors).
// The generic field-format overloads below exist only to raise an explicit
// unsupported error when a caller goes through the wrong path.
API Long field_save(const SelectedPoints& sp, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);
API Long field_save(const SelectedPoints& sp, ShuffledFieldsWriter& sfw,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);
API Long field_load(SelectedPoints& sp, const std::string& path,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);
API Long field_load(SelectedPoints& sp, ShuffledFieldsReader& sfr,
                    const std::string& field_name,
                    const FieldPrecision precision = FieldPrecision::Native,
                    const FieldEndian endian = FieldEndian::Auto);

// SelectedPoints own-format I/O.
API void save_selected_points(const SelectedPoints& sp, QFile& qfile,
                              const bool is_sync_node = true);
API void load_selected_points(SelectedPoints& sp, QFile& qfile,
                              const bool is_sync_node = true);
API void save_selected_points(const SelectedPoints& sp, const std::string& fn,
                              const bool is_sync_node = true);
API void load_selected_points(SelectedPoints& sp, const std::string& fn,
                              const bool is_sync_node = true);
API std::string save_selected_points_str(const SelectedPoints& sp,
                                         const bool is_sync_node = true);
API void load_selected_points_str(SelectedPoints& sp, std::string& content,
                                  const bool is_sync_node = true);

API void convert_field_float_from_double(Field& ff, const Field& f);

API void convert_field_double_from_float(Field& ff, const Field& f);

API crc32_t field_crc32(const Field& f);

API crc32_t field_crc32(const SelectedField& sf);

API crc32_t field_crc32(const SelectedPoints& sp);

API void lat_data_from_selected_points(LatData& ld, const SelectedPoints& sp);

API void selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld);

}  // namespace qlat
