#include <qlat-utils/lat-data-func.h>

#include <limits>
#include <string>

#include "lat-data-internal.h"

namespace qlat
{  //

bool is_valid_dtype(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::None:
      return false;
    case DataType::ComplexD:
    case DataType::RealD:
    case DataType::ComplexF:
    case DataType::RealF:
    case DataType::Int:
    case DataType::Long:
    case DataType::ColorMatrix:
    case DataType::WilsonMatrix:
    case DataType::NonRelWilsonMatrix:
    case DataType::IsospinMatrix:
    case DataType::SpinMatrix:
    case DataType::WilsonVector:
    case DataType::Char:
    case DataType::Coordinate:
    case DataType::CoordinateD:
    case DataType::AdjointColorMatrix:
    case DataType::ColorMatrixF:
    case DataType::WilsonMatrixF:
    case DataType::NonRelWilsonMatrixF:
    case DataType::IsospinMatrixF:
    case DataType::SpinMatrixF:
    case DataType::WilsonVectorF:
    case DataType::AdjointColorMatrixF:
      return true;
    default:
      return false;
  }
}

bool is_lat_data_dtype(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::RealD:
    case DataType::ComplexF:
    case DataType::RealF:
    case DataType::Int:
    case DataType::Long:
    case DataType::Char:
      return true;
    default:
      return false;
  }
}

bool dtype_is_complex(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::ComplexF:
    case DataType::ColorMatrix:
    case DataType::WilsonMatrix:
    case DataType::NonRelWilsonMatrix:
    case DataType::IsospinMatrix:
    case DataType::SpinMatrix:
    case DataType::WilsonVector:
    case DataType::ColorMatrixF:
    case DataType::WilsonMatrixF:
    case DataType::NonRelWilsonMatrixF:
    case DataType::IsospinMatrixF:
    case DataType::SpinMatrixF:
    case DataType::WilsonVectorF:
      return true;
    default:
      return false;
  }
}

bool dtype_is_integer(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::Int:
    case DataType::Long:
    case DataType::Char:
    case DataType::Coordinate:
      return true;
    default:
      return false;
  }
}

std::string dtype_name(const DataType dtype)
{
  if (not is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "dtype_name: invalid dtype value.");
  }
  return detail::dtype_name_internal(dtype);
}

DataType dtype_from_name(const std::string& name) noexcept
{
#define QLAT_DTYPE_FROM_NAME(NAME) \
  if (name == #NAME) {             \
    return DataType::NAME;         \
  }
  QLAT_DATA_TYPE_TUPLE(QLAT_DTYPE_FROM_NAME, QLAT_DATA_TYPE_SEP_NONE)
#undef QLAT_DTYPE_FROM_NAME
  if (name == "Int8t") {
    return DataType::Char;
  } else if (name == "Int64t") {
    return DataType::Long;
  } else if (name == "Int32t") {
    return DataType::Int;
  }
  return DataType::None;
}

std::size_t dtype_itemsize(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::ColorMatrix:
    case DataType::WilsonMatrix:
    case DataType::NonRelWilsonMatrix:
    case DataType::IsospinMatrix:
    case DataType::SpinMatrix:
    case DataType::WilsonVector:
      return sizeof(ComplexD);
    case DataType::ComplexF:
    case DataType::ColorMatrixF:
    case DataType::WilsonMatrixF:
    case DataType::NonRelWilsonMatrixF:
    case DataType::IsospinMatrixF:
    case DataType::SpinMatrixF:
    case DataType::WilsonVectorF:
      return sizeof(ComplexF);
    case DataType::RealD:
    case DataType::CoordinateD:
    case DataType::AdjointColorMatrix:
      return sizeof(RealD);
    case DataType::RealF:
    case DataType::AdjointColorMatrixF:
      return sizeof(RealF);
    case DataType::Long:
      return sizeof(Long);
    case DataType::Int:
      return sizeof(Int);
    case DataType::Char:
      return sizeof(Char);
    case DataType::Coordinate:
      return sizeof(Int);
    default:
      return 0;
  }
}

std::string dtype_format(const DataType dtype)
{
  if (not is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "dtype_format: invalid dtype value.");
  }
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::ColorMatrix:
    case DataType::WilsonMatrix:
    case DataType::NonRelWilsonMatrix:
    case DataType::IsospinMatrix:
    case DataType::SpinMatrix:
    case DataType::WilsonVector:
      return "Zd";
    case DataType::ComplexF:
    case DataType::ColorMatrixF:
    case DataType::WilsonMatrixF:
    case DataType::NonRelWilsonMatrixF:
    case DataType::IsospinMatrixF:
    case DataType::SpinMatrixF:
    case DataType::WilsonVectorF:
      return "Zf";
    case DataType::RealD:
    case DataType::CoordinateD:
    case DataType::AdjointColorMatrix:
      return "d";
    case DataType::RealF:
    case DataType::AdjointColorMatrixF:
      return "f";
    case DataType::Long:
      return "q";
    case DataType::Int:
    case DataType::Coordinate:
      return "i";
    case DataType::Char:
      return "b";
    default:
      break;
  }
  detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                        "dtype_format: invalid dtype value.");
}

std::vector<Long> dtype_shape(const DataType dtype)
{
  if (not is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "dtype_shape: invalid dtype value.");
  }
  switch (dtype) {
    case DataType::ColorMatrix:
      return {3, 3};
    case DataType::WilsonMatrix:
      return {12, 12};
    case DataType::NonRelWilsonMatrix:
      return {6, 6};
    case DataType::IsospinMatrix:
      return {2, 2};
    case DataType::SpinMatrix:
      return {4, 4};
    case DataType::WilsonVector:
      return {12};
    case DataType::AdjointColorMatrix:
    case DataType::AdjointColorMatrixF:
      return {8, 8};
    case DataType::ColorMatrixF:
      return {3, 3};
    case DataType::WilsonMatrixF:
      return {12, 12};
    case DataType::NonRelWilsonMatrixF:
      return {6, 6};
    case DataType::IsospinMatrixF:
      return {2, 2};
    case DataType::SpinMatrixF:
      return {4, 4};
    case DataType::WilsonVectorF:
      return {12};
    case DataType::Coordinate:
    case DataType::CoordinateD:
      return {4};
    default:
      return {};
  }
}

std::size_t dtype_byte_size(const DataType dtype) noexcept
{
  if (not is_valid_dtype(dtype)) {
    return 0;
  }
  std::size_t size = dtype_itemsize(dtype);
  switch (dtype) {
    case DataType::ColorMatrix:
      return size * 9;
    case DataType::WilsonMatrix:
      return size * 144;
    case DataType::NonRelWilsonMatrix:
      return size * 36;
    case DataType::IsospinMatrix:
      return size * 4;
    case DataType::SpinMatrix:
      return size * 16;
    case DataType::WilsonVector:
      return size * 12;
    case DataType::AdjointColorMatrix:
    case DataType::AdjointColorMatrixF:
      return size * 64;
    case DataType::ColorMatrixF:
      return size * 9;
    case DataType::WilsonMatrixF:
      return size * 144;
    case DataType::NonRelWilsonMatrixF:
      return size * 36;
    case DataType::IsospinMatrixF:
      return size * 4;
    case DataType::SpinMatrixF:
      return size * 16;
    case DataType::WilsonVectorF:
      return size * 12;
    case DataType::Coordinate:
    case DataType::CoordinateD:
      return size * 4;
    default:
      return size;
  }
}

// ------------------------------------------
// Strict UTF-8 validation (no overlong encodings, no surrogates, no values
// above U+10FFFF).

bool detail::is_valid_utf8(const std::string& str) noexcept
{
  const unsigned char* data = (const unsigned char*)str.data();
  const size_t size = str.size();
  size_t ii = 0;
  while (ii < size) {
    const unsigned char c = data[ii];
    if (c < 0x80) {
      ii += 1;
      continue;
    }
    size_t need = 0;
    std::uint32_t cp = 0;
    if ((c & 0xE0) == 0xC0) {
      need = 1;
      cp = (std::uint32_t)(c & 0x1F);
      if (cp < 0x02) {
        return false;
      }
    } else if ((c & 0xF0) == 0xE0) {
      need = 2;
      cp = (std::uint32_t)(c & 0x0F);
    } else if ((c & 0xF8) == 0xF0) {
      need = 3;
      cp = (std::uint32_t)(c & 0x07);
    } else {
      return false;
    }
    if (ii + need >= size) {
      return false;
    }
    for (size_t kk = 1; kk <= need; ++kk) {
      const unsigned char cc = data[ii + kk];
      if ((cc & 0xC0) != 0x80) {
        return false;
      }
      cp = (cp << 6) | (std::uint32_t)(cc & 0x3F);
    }
    if (need == 2 and cp < 0x800) {
      return false;
    }
    if (need == 3 and cp < 0x10000) {
      return false;
    }
    if (cp > 0x10FFFF) {
      return false;
    }
    if (0xD800 <= cp and cp <= 0xDFFF) {
      return false;
    }
    ii += need + 1;
  }
  return true;
}

// ------------------------------------------
// Logical metadata/shape validation (shared by public objects and the
// .lat wire metadata).  The hidden trailing re-im dimension is a wire-codec
// convention only and is validated inside lat-data-file.cpp.

std::string check_consistency(const LatInfo& info, const DataType dtype)
{
  if (not is_lat_data_dtype(dtype)) {
    return "invalid dtype value";
  }
  if ((std::uint64_t)info.size() > (std::uint64_t)LATDATA_MAX_NDIM) {
    return "logical ndim exceeds 32";
  }
  std::uint64_t count = 1;
  std::uint64_t total_labels = 0;
  std::string error_message;
  if (not detail::check_dims_common(info, count, total_labels,
                                    &error_message)) {
    return error_message;
  }
  if (not detail::check_payload_size_limits(count, dtype, &error_message)) {
    return error_message;
  }
  return std::string();
}

}  // namespace qlat
