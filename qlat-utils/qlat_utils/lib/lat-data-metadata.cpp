#include <qlat-utils/lat-data-func.h>

#include <limits>
#include <string>

#include "lat-data-internal.h"

namespace qlat
{  //

namespace
{  //

void set_error(std::string* error_message, const std::string& message) noexcept
{
  if (error_message != nullptr) {
    *error_message = message;
  }
}

}  // namespace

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
      return true;
    default:
      return false;
  }
}

bool dtype_is_complex(const DataType dtype) noexcept
{
  return dtype == DataType::ComplexD or dtype == DataType::ComplexF;
}

bool dtype_is_integer(const DataType dtype) noexcept
{
  return dtype == DataType::Int or dtype == DataType::Long;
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
  if (name == "ComplexD") {
    return DataType::ComplexD;
  } else if (name == "RealD") {
    return DataType::RealD;
  } else if (name == "ComplexF") {
    return DataType::ComplexF;
  } else if (name == "RealF") {
    return DataType::RealF;
  } else if (name == "Long") {
    return DataType::Long;
  } else if (name == "Int") {
    return DataType::Int;
  }
  return DataType::None;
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
  if (not is_valid_dtype(dtype)) {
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
