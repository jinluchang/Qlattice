#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/qar.h>

#include <limits>
#include <string>

#include "lat-data-internal.h"

namespace qlat
{  //

//
namespace detail
{  //
//
namespace
{  //

const char* error_tag_for_kind(const LatDataErrorKind kind) noexcept
{
  switch (kind) {
    case LatDataErrorKind::InvalidDtype:
    case LatDataErrorKind::InvalidMetadata:
    case LatDataErrorKind::InvalidContent:
    case LatDataErrorKind::InvalidState:
      return "ValueError";
    case LatDataErrorKind::InvalidTargetCast:
    case LatDataErrorKind::WrongElementKind:
      return "TypeError";
    case LatDataErrorKind::FileNotFound:
      return "FileNotFoundError";
    case LatDataErrorKind::IoError:
      return "OSError";
  }
  return nullptr;
}

}  // namespace
//
[[noreturn]] void throw_invalid(const LatDataErrorKind kind,
                                const std::string& msg)
{
  const char* tag = error_tag_for_kind(kind);
  throw std::invalid_argument(
      make_tagged_error(tag == nullptr ? "ValueError" : tag, msg));
}
//
[[noreturn]] void throw_runtime(const LatDataErrorKind kind,
                                const std::string& msg)
{
  const char* tag = error_tag_for_kind(kind);
  throw std::runtime_error(
      make_tagged_error(tag == nullptr ? "RuntimeError" : tag, msg));
}
//
std::string dtype_name_internal(const DataType dtype)
{
  switch (dtype) {
    case DataType::ComplexD:
      return "ComplexD";
    case DataType::RealD:
      return "RealD";
    case DataType::ComplexF:
      return "ComplexF";
    case DataType::RealF:
      return "RealF";
    case DataType::Long:
      return "Long";
    case DataType::Int:
      return "Int";
    case DataType::ColorMatrix:
      return "ColorMatrix";
    case DataType::WilsonMatrix:
      return "WilsonMatrix";
    case DataType::NonRelWilsonMatrix:
      return "NonRelWilsonMatrix";
    case DataType::IsospinMatrix:
      return "IsospinMatrix";
    case DataType::SpinMatrix:
      return "SpinMatrix";
    case DataType::WilsonVector:
      return "WilsonVector";
    case DataType::Char:
      return "Char";
    case DataType::Coordinate:
      return "Coordinate";
    case DataType::CoordinateD:
      return "CoordinateD";
    default:
      return "invalid";
  }
}
//
uint64_t element_byte_size(const DataType dtype)
{
  switch (dtype) {
    case DataType::ComplexD:
      return (uint64_t)(2 * sizeof(RealD));
    case DataType::RealD:
      return (uint64_t)sizeof(RealD);
    case DataType::ComplexF:
      return (uint64_t)(2 * sizeof(RealF));
    case DataType::RealF:
      return (uint64_t)sizeof(RealF);
    case DataType::Int:
      return (uint64_t)sizeof(Int);
    case DataType::Long:
      return (uint64_t)sizeof(Long);
    default:
      throw_invalid(LatDataErrorKind::InvalidDtype,
                    "LatData: invalid dtype value.");
  }
}
//
int dtype_kind_rank(const DataType dtype)
{
  if (not is_lat_data_dtype(dtype)) {
    return -1;
  }
  if (dtype_is_integer(dtype)) {
    return 0;
  } else if (dtype == DataType::RealF or dtype == DataType::RealD) {
    return 1;
  } else if (dtype_is_complex(dtype)) {
    return 2;
  }
  return -1;
}
//
const LatInfo& payload_info(const LatDataPayload& data)
{
  return std::visit([](const auto& x) -> const LatInfo& { return x.info; },
                    data);
}
//
uint64_t payload_res_size(const LatDataPayload& data)
{
  return std::visit(
      [](const auto& x) -> uint64_t { return (uint64_t)x.res.size(); }, data);
}
//
void set_error(std::string* error_message, const std::string& msg)
{
  if (error_message != nullptr) {
    *error_message = msg;
  }
}
//
bool check_dims_common(const LatInfo& dims, uint64_t& count,
                       uint64_t& total_labels,
                       std::string* error_message) noexcept
{
  count = 1;
  total_labels = 0;
  for (Long ii = 0; ii < (Long)dims.size(); ++ii) {
    const LatDim& dim = dims[ii];
    if (not is_valid_utf8(dim.name)) {
      set_error(error_message, "dimension name is not valid UTF-8");
      return false;
    }
    if ((uint64_t)dim.name.size() > (uint64_t)LATDATA_MAX_DIM_NAME_BYTES) {
      set_error(error_message, "dimension name exceeds 1024 UTF-8 bytes");
      return false;
    }
    if (dim.size < 0) {
      set_error(error_message, "dimension size is negative");
      return false;
    }
    if ((uint64_t)dim.size > (uint64_t)LATDATA_MAX_DIM_SIZE) {
      set_error(error_message, "dimension size exceeds 2^31-1");
      return false;
    }
    const uint64_t n_labels = (uint64_t)dim.indices.size();
    if (n_labels > (uint64_t)dim.size) {
      set_error(error_message, "labels count exceeds dimension size");
      return false;
    }
    if (n_labels > (uint64_t)LATDATA_MAX_LABELS_PER_DIM) {
      set_error(error_message, "labels count exceeds 1000000");
      return false;
    }
    for (Long jj = 0; jj < (Long)dim.indices.size(); ++jj) {
      const std::string& label = dim.indices[jj];
      if (not is_valid_utf8(label)) {
        set_error(error_message, "label is not valid UTF-8");
        return false;
      }
      if ((uint64_t)label.size() > (uint64_t)LATDATA_MAX_LABEL_BYTES) {
        set_error(error_message, "label exceeds 1024 UTF-8 bytes");
        return false;
      }
    }
    if (total_labels > (uint64_t)LATDATA_MAX_TOTAL_LABELS - n_labels) {
      set_error(error_message, "total labels exceed the limit of 4000000");
      return false;
    }
    total_labels += n_labels;
    if (dim.size == 0) {
      count = 0;
    } else if (count != 0) {
      if (count >
          (uint64_t)std::numeric_limits<Long>::max() / (uint64_t)dim.size) {
        set_error(error_message, "shape product overflows");
        return false;
      }
      count *= (uint64_t)dim.size;
    }
  }
  return true;
}
//
bool check_payload_size_limits(const uint64_t logical_count,
                               const DataType dtype,
                               std::string* error_message) noexcept
{
  if (not is_lat_data_dtype(dtype)) {
    set_error(error_message, "invalid dtype value");
    return false;
  }
  const uint64_t elem_size = element_byte_size(dtype);
  const uint64_t max_long = (uint64_t)std::numeric_limits<Long>::max();
  const uint64_t max_size_t = (uint64_t)std::numeric_limits<size_t>::max();
  const uint64_t max_bytes = max_long < max_size_t ? max_long : max_size_t;
  if (logical_count > max_bytes / elem_size) {
    set_error(error_message, "payload length exceeds the platform size limit");
    return false;
  }
  return true;
}
//
void write_lat_file(const std::string& path, const std::string& header,
                    const std::string& payload)
{
  const std::string partial = path + ".partial";
  QFile qfile = qfopen(partial, QFileMode::Write);
  if (qfile.null()) {
    throw_runtime(LatDataErrorKind::IoError,
                  "save_node: failed to open '" + partial + "'.");
  }
  bool ok = true;
  if (not header.empty()) {
    const Long n = qfwrite(header.data(), 1, (Long)header.size(), qfile);
    if (n != (Long)header.size()) {
      ok = false;
    }
  }
  if (ok and not payload.empty()) {
    const Long n = qfwrite(payload.data(), 1, (Long)payload.size(), qfile);
    if (n != (Long)payload.size()) {
      ok = false;
    }
  }
  qfclose(qfile);
  if (not ok) {
    qremove(partial);
    throw_runtime(LatDataErrorKind::IoError,
                  "save_node: failed to write '" + partial + "'.");
  }
  const Int ret = qrename(partial, path);
  if (ret != 0) {
    qremove(partial);
    throw_runtime(
        LatDataErrorKind::IoError,
        "save_node: failed to rename '" + partial + "' to '" + path + "'.");
  }
}
//
}  // namespace detail
//
}  // namespace qlat
