#include <qlat/core.h>
#include <qlat/field-format.h>
#include <qlat/field-meta.h>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "field-dispatch.h"

namespace qlat
{  //

namespace
{  //

template <typename M>
constexpr bool is_coordinate_elem_type()
{
  return std::is_same_v<M, Coordinate> || std::is_same_v<M, CoordinateD>;
}

template <typename M>
constexpr bool supports_precision_io_elem_type()
{
  return !(std::is_same_v<M, Long> || std::is_same_v<M, Int> ||
           std::is_same_v<M, Char> || std::is_same_v<M, Coordinate>);
}

template <typename M>
constexpr std::size_t storage_word_size_elem_type()
{
  if constexpr (std::is_same_v<M, Char>) {
    return 1;
  } else if constexpr (std::is_same_v<M, Int> ||
                       std::is_same_v<M, Coordinate> ||
                       std::is_same_v<M, RealF> ||
                       std::is_same_v<M, ComplexF> ||
                       std::is_same_v<M, ColorMatrixF> ||
                       std::is_same_v<M, WilsonMatrixF> ||
                       std::is_same_v<M, NonRelWilsonMatrixF> ||
                       std::is_same_v<M, IsospinMatrixF> ||
                       std::is_same_v<M, SpinMatrixF> ||
                       std::is_same_v<M, WilsonVectorF> ||
                       std::is_same_v<M, AdjointColorMatrixF>) {
    return 4;
  } else {
    return 8;
  }
}

template <typename M>
struct FieldLatDataDtype {
  static constexpr DataType value = DataType::None;
};

#define QLAT_FIELD_LAT_DATA_DTYPE_SPEC(FIELD, BASE)   \
  template <>                                         \
  struct FieldLatDataDtype<FIELD> {                   \
    static constexpr DataType value = DataType::BASE; \
  };
QLAT_FIELD_LAT_DATA_TYPE_TUPLE(QLAT_FIELD_LAT_DATA_DTYPE_SPEC,
                               QLAT_FIELD_TUPLE_SEP_NONE)
#undef QLAT_FIELD_LAT_DATA_DTYPE_SPEC

template <typename M>
constexpr DataType lat_data_dtype_for()
{
  return FieldLatDataDtype<M>::value;
}

template <typename M>
constexpr DataType data_sig_view_dtype_for()
{
  if constexpr (std::is_same_v<M, ColorMatrixF> ||
                std::is_same_v<M, WilsonMatrixF> ||
                std::is_same_v<M, NonRelWilsonMatrixF> ||
                std::is_same_v<M, IsospinMatrixF> ||
                std::is_same_v<M, SpinMatrixF> ||
                std::is_same_v<M, WilsonVectorF>) {
    return DataType::ComplexF;
  } else if constexpr (std::is_same_v<M, AdjointColorMatrix>) {
    return DataType::RealD;
  } else if constexpr (std::is_same_v<M, AdjointColorMatrixF>) {
    return DataType::RealF;
  } else if constexpr (std::is_same_v<M, ComplexF>) {
    return DataType::ComplexF;
  } else if constexpr (std::is_same_v<M, RealF>) {
    return DataType::RealF;
  } else if constexpr (std::is_same_v<M, RealD> ||
                       std::is_same_v<M, CoordinateD>) {
    return DataType::RealD;
  } else if constexpr (std::is_same_v<M, Long>) {
    return DataType::Long;
  } else if constexpr (std::is_same_v<M, Coordinate>) {
    return DataType::Int;
  } else if constexpr (std::is_same_v<M, Int>) {
    return DataType::Int;
  } else if constexpr (std::is_same_v<M, Char>) {
    return DataType::Char;
  } else {
    return DataType::ComplexD;
  }
}

template <typename M>
FieldElemTypeInfo make_field_elem_type_info(field_detail::FieldElemTypeTag<M>)
{
  FieldElemTypeInfo info;
  info.dtype = FieldElemTypeOf<M>::elem_type;
  info.name = dtype_name(info.dtype);
  if (info.name != IsBasicFieldType<M>::get_type_name()) {
    throw std::runtime_error(
        "RuntimeError: FieldElemTypeInfo: tuple/name mismatch for '" +
        info.name + "'");
  }
  info.is_complex = dtype_is_complex(info.dtype);
  info.is_integer = dtype_is_integer(info.dtype);
  info.is_coordinate = is_coordinate_elem_type<M>();
  info.is_arithmetic = !info.is_coordinate;
  info.lat_data_m_factor = 1;
  info.lat_data_dtype = lat_data_dtype_for<M>();
  info.supports_lat_data = info.lat_data_dtype != DataType::None;
  if (info.supports_lat_data && !is_lat_data_dtype(info.lat_data_dtype)) {
    throw std::runtime_error(
        "RuntimeError: FieldElemTypeInfo: non-LatData scalar dtype for '" +
        info.name + "'");
  }
  info.supports_sqrt = std::is_same_v<M, RealD>;
  info.supports_glb_max_min = std::is_same_v<M, RealD> ||
                              std::is_same_v<M, RealF> ||
                              std::is_same_v<M, Long> ||
                              std::is_same_v<M, Int> || std::is_same_v<M, Char>;
  info.supports_precision_io = supports_precision_io_elem_type<M>();
  info.sizeof_m = sizeof(M);
  info.itemsize = dtype_itemsize(info.dtype);
  info.byte_size = dtype_byte_size(info.dtype);
  info.storage_word_size = storage_word_size_elem_type<M>();
  info.data_sig_view_dtype = data_sig_view_dtype_for<M>();
  info.shape = dtype_shape(info.dtype);
  return info;
}

#define QLAT_FIELD_META_COUNT(NAME) +1
constexpr std::size_t canonical_field_elem_type_count =
    0 QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_FIELD_META_COUNT,
                                 QLAT_FIELD_TUPLE_SEP_NONE);
#undef QLAT_FIELD_META_COUNT

std::vector<FieldElemTypeInfo> make_field_elem_type_table()
{
  std::vector<FieldElemTypeInfo> table;
#define QLAT_FIELD_META_INIT(NAME)                 \
  table.push_back(make_field_elem_type_info<NAME>( \
      field_detail::FieldElemTypeTag<NAME>{}));
  QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_FIELD_META_INIT, QLAT_FIELD_TUPLE_SEP_NONE)
#undef QLAT_FIELD_META_INIT
  std::size_t lat_data_count = 0;
  for (const FieldElemTypeInfo& info : table) {
    if (info.supports_lat_data) {
      ++lat_data_count;
    }
  }
  if (table.size() != canonical_field_elem_type_count ||
      lat_data_count != canonical_field_elem_type_count) {
    throw std::runtime_error(
        "RuntimeError: FieldElemTypeInfo: canonical capability counts are "
        "incomplete");
  }
  return table;
}

const std::vector<FieldElemTypeInfo>& get_field_elem_type_table()
{
  static const std::vector<FieldElemTypeInfo> table =
      make_field_elem_type_table();
  return table;
}

}  // namespace

const FieldElemTypeInfo& field_elem_type_info(const DataType elem_type)
{
  if (elem_type != DataType::None) {
    const auto& table = get_field_elem_type_table();
    for (const FieldElemTypeInfo& info : table) {
      if (info.dtype == elem_type) {
        return info;
      }
    }
  }
  throw std::invalid_argument(
      field_detail::invalid_field_elem_type_message(elem_type));
}

bool is_valid_field_elem_type(const DataType elem_type) noexcept
{
  return elem_type != DataType::None && is_valid_dtype(elem_type);
}

std::string field_elem_type_name(const DataType elem_type)
{
  return field_elem_type_info(elem_type).name;
}

DataType field_elem_type_from_name(const std::string& elem_type_name) noexcept
{
  return dtype_from_name(elem_type_name);
}

DataType field_elem_type_data_type(const DataType elem_type) noexcept
{
  if (elem_type == DataType::None || !is_valid_dtype(elem_type)) {
    return DataType::None;
  }
  try {
    return field_elem_type_info(elem_type).lat_data_dtype;
  } catch (...) {
    return DataType::None;
  }
}

DataType field_data_sig_view_dtype(const DataType elem_type)
{
  return field_elem_type_info(elem_type).data_sig_view_dtype;
}

FieldEndian field_endian_from_string(const std::string& endian)
{
  if (endian == "auto") {
    return FieldEndian::Auto;
  } else if (endian == "native") {
    return FieldEndian::Native;
  } else if (endian == "little") {
    return FieldEndian::Little;
  } else if (endian == "big") {
    return FieldEndian::Big;
  }
  throw std::invalid_argument(
      "ValueError: FieldEndian: expected one of auto/native/little/big, got '" +
      endian + "'");
}

FieldPrecision field_precision_from_string(const std::string& precision)
{
  if (precision == "native") {
    return FieldPrecision::Native;
  } else if (precision == "double") {
    return FieldPrecision::Double;
  } else if (precision == "float") {
    return FieldPrecision::Float;
  }
  throw std::invalid_argument(
      "ValueError: FieldPrecision: expected one of native/double/float, got '" +
      precision + "'");
}

}  // namespace qlat
