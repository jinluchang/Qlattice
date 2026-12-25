#include <qlat-utils/data-view.h>
#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/qendian.h>
#include <qlat-utils/type-traits.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "lat-data-internal.h"

namespace qlat
{  //

namespace
{  //

static_assert(sizeof(RealD) == 8, "RealD must be a 64-bit IEEE double");
static_assert(sizeof(RealF) == 4, "RealF must be a 32-bit IEEE float");
static_assert(sizeof(Int) == 4, "Int must be 32-bit");
static_assert(sizeof(Long) == 8, "Long must be 64-bit");
static_assert(sizeof(Char) == 1, "Char must be 8-bit");
static_assert(sizeof(ComplexD) == 2 * sizeof(RealD),
              "ComplexD must hold two components without padding");
static_assert(sizeof(ComplexF) == 2 * sizeof(RealF),
              "ComplexF must hold two components without padding");

inline void append_uint32_le(std::string& out, const std::uint32_t value)
{
  char bytes[4];
  bytes[0] = (char)(value & 0xFFu);
  bytes[1] = (char)((value >> 8) & 0xFFu);
  bytes[2] = (char)((value >> 16) & 0xFFu);
  bytes[3] = (char)((value >> 24) & 0xFFu);
  out.append(bytes, 4);
}

inline void append_uint64_le(std::string& out, const std::uint64_t value)
{
  append_uint32_le(out, (std::uint32_t)(value & 0xFFFFFFFFULL));
  append_uint32_le(out, (std::uint32_t)((value >> 32) & 0xFFFFFFFFULL));
}

inline void append_float32_le(std::string& out, const float value)
{
  std::uint32_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  append_uint32_le(out, bits);
}

inline void append_float64_le(std::string& out, const double value)
{
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  append_uint64_le(out, bits);
}

inline std::uint32_t read_uint32_le(const std::string& in, const size_t pos)
{
  return ((std::uint32_t)(std::uint8_t)in[pos + 0]) |
         ((std::uint32_t)(std::uint8_t)in[pos + 1] << 8u) |
         ((std::uint32_t)(std::uint8_t)in[pos + 2] << 16u) |
         ((std::uint32_t)(std::uint8_t)in[pos + 3] << 24u);
}

inline std::uint64_t read_uint64_le(const std::string& in, const size_t pos)
{
  return ((std::uint64_t)read_uint32_le(in, pos)) |
         ((std::uint64_t)read_uint32_le(in, pos + 4) << 32u);
}

inline RealF read_float32_le(const std::string& in, const size_t pos)
{
  const std::uint32_t bits = read_uint32_le(in, pos);
  RealF value = 0;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

inline RealD read_float64_le(const std::string& in, const size_t pos)
{
  const std::uint64_t bits = read_uint64_le(in, pos);
  RealD value = 0;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

inline Int trunc_double_to_int32(const double value) noexcept
{
  const double truncated = std::trunc(value);
  if (std::isnan(truncated) or truncated < -2147483648.0 or
      truncated >= 2147483648.0) {
    return std::numeric_limits<Int>::min();
  }
  return (Int)truncated;
}

inline Long trunc_double_to_int64(const double value) noexcept
{
  const double truncated = std::trunc(value);
  if (std::isnan(truncated) or truncated < -9223372036854775808.0 or
      truncated >= 9223372036854775808.0) {
    return std::numeric_limits<Long>::min();
  }
  return (Long)truncated;
}

// Runtime wire layout for all seven LatData element kinds.  Every element is
// a sequence of equal-size scalar components (two for complex, one otherwise)
// stored little-endian on the wire.  This keeps the codec independent of any
// element-tagged container or template instantiation.
size_t wire_component_bytes(const DataType dtype)
{
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::RealD:
    case DataType::Long:
      return sizeof(RealD);
    case DataType::ComplexF:
    case DataType::RealF:
    case DataType::Int:
      return sizeof(RealF);
    case DataType::Char:
      return sizeof(Char);
    default:
      detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                            "LatData: invalid dtype value.");
  }
}

void append_host_bytes_le(std::string& out, const char* src,
                          const size_t nbytes, const size_t component_bytes)
{
  if (nbytes == 0) {
    return;
  }
  if (not is_big_endian()) {
    out.append(src, nbytes);
    return;
  }
  const size_t old_size = out.size();
  out.resize(old_size + nbytes);
  char* dst = &out[old_size];
  const size_t ncomp = nbytes / component_bytes;
  for (size_t ii = 0; ii < ncomp; ++ii) {
    for (size_t jj = 0; jj < component_bytes; ++jj) {
      dst[ii * component_bytes + jj] =
          src[ii * component_bytes + (component_bytes - 1 - jj)];
    }
  }
}

void read_le_bytes_to_host(char* dst, const char* src, const size_t nbytes,
                           const size_t component_bytes)
{
  if (nbytes == 0) {
    return;
  }
  if (not is_big_endian()) {
    std::memcpy(dst, src, nbytes);
    return;
  }
  const size_t ncomp = nbytes / component_bytes;
  for (size_t ii = 0; ii < ncomp; ++ii) {
    for (size_t jj = 0; jj < component_bytes; ++jj) {
      dst[ii * component_bytes + jj] =
          src[ii * component_bytes + (component_bytes - 1 - jj)];
    }
  }
}

bool is_integral_dtype(const DataType dtype)
{
  return dtype == DataType::Int or dtype == DataType::Long or
         dtype == DataType::Char;
}

std::string encode_cast_payload(const DataType from, const DataType to,
                                const std::string& source, const size_t count)
{
  const size_t source_elem_bytes = (size_t)detail::element_byte_size(from);
  const size_t target_elem_bytes = (size_t)detail::element_byte_size(to);
  if (source.size() != count * source_elem_bytes) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "cast: source payload size mismatch.");
  }
  const bool source_is_integral = is_integral_dtype(from);
  std::string out;
  out.reserve(count * target_elem_bytes);
  size_t pos = 0;
  for (size_t ii = 0; ii < count; ++ii) {
    Long integer_value = 0;
    double real_value = 0.0;
    double imag_value = 0.0;
    switch (from) {
      case DataType::ComplexD:
        real_value = read_float64_le(source, pos);
        imag_value = read_float64_le(source, pos + 8);
        break;
      case DataType::RealD:
        real_value = read_float64_le(source, pos);
        break;
      case DataType::ComplexF:
        real_value = (double)read_float32_le(source, pos);
        imag_value = (double)read_float32_le(source, pos + 4);
        break;
      case DataType::RealF:
        real_value = (double)read_float32_le(source, pos);
        break;
      case DataType::Long: {
        const std::uint64_t bits = read_uint64_le(source, pos);
        Long value = 0;
        std::memcpy(&value, &bits, sizeof(value));
        integer_value = value;
        real_value = (double)integer_value;
        break;
      }
      case DataType::Int: {
        const std::uint32_t bits = read_uint32_le(source, pos);
        Int value = 0;
        std::memcpy(&value, &bits, sizeof(value));
        integer_value = (Long)value;
        real_value = (double)integer_value;
        break;
      }
      case DataType::Char: {
        Char value = 0;
        std::memcpy(&value, &source[pos], sizeof(value));
        integer_value = (Long)value;
        real_value = (double)integer_value;
        break;
      }
      default:
        detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                              "cast: invalid source dtype value.");
    }
    switch (to) {
      case DataType::ComplexD:
        append_float64_le(out, real_value);
        append_float64_le(out, imag_value);
        break;
      case DataType::RealD:
        append_float64_le(out, real_value);
        break;
      case DataType::ComplexF:
        append_float32_le(out, (RealF)real_value);
        append_float32_le(out, (RealF)imag_value);
        break;
      case DataType::RealF:
        append_float32_le(out, (RealF)real_value);
        break;
      case DataType::Int:
        if (source_is_integral) {
          append_uint32_le(out, (std::uint32_t)(std::uint64_t)integer_value);
        } else {
          append_uint32_le(out,
                           (std::uint32_t)trunc_double_to_int32(real_value));
        }
        break;
      case DataType::Char:
        if (source_is_integral) {
          out.push_back((char)(std::uint8_t)(std::uint64_t)integer_value);
        } else {
          const Int iv = trunc_double_to_int32(real_value);
          out.push_back((char)(std::uint8_t)(std::uint32_t)iv);
        }
        break;
      case DataType::Long:
        if (source_is_integral) {
          append_uint64_le(out, (std::uint64_t)integer_value);
        } else {
          append_uint64_le(out,
                           (std::uint64_t)trunc_double_to_int64(real_value));
        }
        break;
      default:
        detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                              "cast: invalid target dtype value.");
    }
    pos += source_elem_bytes;
  }
  return out;
}

}  // namespace

namespace
{  //

template <typename Elem>
LatData make_zero_lat_data_typed(const LatInfo& info, const std::uint64_t count)
{
  LatDataT<Elem> raw;
  raw.info = info;
  raw.res.resize((Long)count, MemType::Cpu);
  if (count > 0) {
    std::fill_n(raw.res.data(), (Long)count, Elem(0));
  }
  return LatData::from_typed<Elem>(raw);
}

}  // namespace

void LatData::validate_payload(const LatDataPayload& payload,
                               const DataType dtype_arg)
{
  if (not is_lat_data_dtype(dtype_arg)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "LatData: invalid dtype value.");
  }
  bool active_ok = false;
  switch (dtype_arg) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      active_ok = std::get_if<LatDataT<ComplexD>>(&payload) != nullptr;
      break;
    case DataType::RealD:
      active_ok = std::get_if<LatDataT<RealD>>(&payload) != nullptr;
      break;
    case DataType::ComplexF:
      active_ok = std::get_if<LatDataT<ComplexF>>(&payload) != nullptr;
      break;
    case DataType::RealF:
      active_ok = std::get_if<LatDataT<RealF>>(&payload) != nullptr;
      break;
    case DataType::Int:
      active_ok = std::get_if<LatDataT<Int>>(&payload) != nullptr;
      break;
    case DataType::Long:
      active_ok = std::get_if<LatDataT<Long>>(&payload) != nullptr;
      break;
    case DataType::Char:
      active_ok = std::get_if<LatDataT<Char>>(&payload) != nullptr;
      break;
  }
  if (not active_ok) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: active element kind does not match dtype '" +
            dtype_name(dtype_arg) + "'.");
  }
  const LatInfo& info = detail::payload_info(payload);
  const std::string error_message = check_consistency(info, dtype_arg);
  if (not error_message.empty()) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "LatData: invalid metadata: " + error_message + ".");
  }
  const std::uint64_t expected = (std::uint64_t)lat_info_size(info);
  if (detail::payload_res_size(payload) != expected) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: payload res size does not match the shape.");
  }
}

LatDataPayload LatData::make_scalar_payload(const DataType dtype_arg)
{
  if (not is_lat_data_dtype(dtype_arg)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "LatData: invalid dtype value.");
  }
  switch (dtype_arg) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      return LatDataPayload(LatDataT<ComplexD>());
    case DataType::RealD:
      return LatDataPayload(LatDataT<RealD>());
    case DataType::ComplexF:
      return LatDataPayload(LatDataT<ComplexF>());
    case DataType::RealF:
      return LatDataPayload(LatDataT<RealF>());
    case DataType::Int:
      return LatDataPayload(LatDataT<Int>());
    case DataType::Long:
      return LatDataPayload(LatDataT<Long>());
    case DataType::Char:
      return LatDataPayload(LatDataT<Char>());
  }
  detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                        "LatData: invalid dtype value.");
}

LatData::LatData(LatDataPayload&& payload, const DataType dtype_arg)
    : data(std::move(payload)), dtype(dtype_arg)
{
  validate_payload(data, dtype);
}

LatData::LatData() : LatData(DataType::ComplexD) {}

LatData::LatData(const DataType dtype_arg)
    : data(make_scalar_payload(dtype_arg)), dtype(dtype_arg)
{
}

LatData LatData::from_info(const LatInfo& info, const DataType dtype_arg)
{
  if (not is_lat_data_dtype(dtype_arg)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "LatData::from_info: invalid dtype value.");
  }
  const std::string error_message = check_consistency(info, dtype_arg);
  if (not error_message.empty()) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData::from_info: invalid metadata: " + error_message + ".");
  }
  const Long count_long = lat_info_size(info);
  if (count_long < 0 or
      (std::uint64_t) count_long >
          (std::uint64_t)std::numeric_limits<std::size_t>::max()) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "LatData::from_info: invalid element count.");
  }
  const std::uint64_t count = (std::uint64_t)count_long;
  switch (dtype_arg) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      return make_zero_lat_data_typed<ComplexD>(info, count);
    case DataType::RealD:
      return make_zero_lat_data_typed<RealD>(info, count);
    case DataType::ComplexF:
      return make_zero_lat_data_typed<ComplexF>(info, count);
    case DataType::RealF:
      return make_zero_lat_data_typed<RealF>(info, count);
    case DataType::Int:
      return make_zero_lat_data_typed<Int>(info, count);
    case DataType::Long:
      return make_zero_lat_data_typed<Long>(info, count);
    case DataType::Char:
      return make_zero_lat_data_typed<Char>(info, count);
  }
  detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                        "LatData::from_info: invalid dtype value.");
}

LatData::LatData(const LatData& other) : data(other.data), dtype(other.dtype) {}

LatData::LatData(LatData&& other) noexcept
    : data(std::move(other.data)), dtype(other.dtype)
{
}

LatData& LatData::operator=(const LatData& other)
{
  if (this != &other) {
    // LatData storage is Cpu-only and host views pin the payload slot; never
    // replace pinned storage.
    assert_no_host_views("LatData::operator=");
    LatDataPayload new_data = std::visit(
        [](const auto& src) -> LatDataPayload {
          using T = std::decay_t<decltype(src)>;
          T copy;
          copy.info = src.info;
          copy.res = src.res;
          return LatDataPayload(std::move(copy));
        },
        other.data);
    data = std::move(new_data);
    dtype = other.dtype;
  }
  return *this;
}

LatData& LatData::operator=(LatData&& other)
{
  if (this != &other) {
    assert_no_host_views("LatData::operator=");
    data = std::move(other.data);
    dtype = other.dtype;
  }
  return *this;
}

bool LatData::is_scalar() const
{
  const LatInfo logical = info();
  return logical.empty();
}

bool LatData::is_empty() const
{
  const LatInfo& info = detail::payload_info(data);
  for (Long ii = 0; ii < (Long)info.size(); ++ii) {
    if (info[ii].size == 0) {
      return true;
    }
  }
  return false;
}

Long LatData::get_view_count() const
{
  return std::visit(
      [](const auto& ld) -> Long { return ld.res.get_view_count(); }, data);
}

void LatData::acquire_view() const
{
  std::visit(
      [](const auto& ld) {
        auto& res = const_cast<std::decay_t<decltype(ld)>&>(ld).res;
        if (res.get_memory_index() < 0) {
          // A default-constructed/moved-from payload has no slot yet; register
          // it as a zero-size Cpu slot so a LatData view is always a Cpu view.
          res.resize(0, MemType::Cpu);
        }
        res.acquire_view();
      },
      data);
}

void LatData::release_view() const
{
  std::visit([](const auto& ld) { ld.res.release_view(); }, data);
}

void LatData::assert_no_host_views(const char* operation) const
{
  std::visit(
      [operation](const auto& ld) { ld.res.assert_no_host_views(operation); },
      data);
}

bool LatData::is_complex() const { return dtype_is_complex(dtype); }

LatInfo LatData::info() const
{
  const LatInfo& info = detail::payload_info(data);
  const std::string error_message = check_consistency(info, dtype);
  if (not error_message.empty()) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "LatData: invalid metadata: " + error_message + ".");
  }
  return info;
}

bool can_cast(const DataType from, const DataType to,
              const bool is_unsafe) noexcept
{
  if (not is_lat_data_dtype(from) or not is_lat_data_dtype(to)) {
    return false;
  }
  if (is_unsafe) {
    return true;
  }
  const int from_rank = detail::dtype_kind_rank(from);
  const int to_rank = detail::dtype_kind_rank(to);
  if (from_rank < 0 or to_rank < 0) {
    return false;
  }
  return from_rank <= to_rank;
}

LatData cast(const LatData& ld, const DataType to, const bool is_unsafe)
{
  // LatData operations are host-only: stage a non-Cpu payload (legacy
  // Uvm/Both or an accidentally Acc-typed payload) into Cpu storage first.
  const LatData cpu = detail::lat_data_cpu_copy(ld);
  const DataType from = cpu.dtype;
  if (not is_lat_data_dtype(from)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "cast: invalid source dtype value.");
  }
  if (not is_lat_data_dtype(to)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "cast: invalid target dtype value.");
  }
  if (not can_cast(from, to, is_unsafe)) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidTargetCast,
        "cast: cannot convert dtype from '" + dtype_name(from) + "' to '" +
            dtype_name(to) +
            "' under same_kind casting; use casting='unsafe' if intended.");
  }
  const LatInfo logical = cpu.info();
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  const std::uint64_t expected =
      count * (std::uint64_t)detail::element_byte_size(from);
  const DataView view = cpu.view();
  if ((std::uint64_t)view.element_count != count or
      (std::uint64_t) view.element_count * view.itemsize != expected) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "cast: source payload size mismatch.");
  }
  const std::string source = detail::encode_payload(cpu);
  const std::string payload =
      encode_cast_payload(from, to, source, (size_t)count);
  return detail::decode_payload(logical, to, payload);
}

namespace detail
{  //

bool lat_data_is_cpu(const LatData& ld)
{
  return std::visit(
      [](const auto& x) { return x.res.get_mem_type() == MemType::Cpu; },
      ld.data);
}

LatData lat_data_cpu_copy(const LatData& ld)
{
  if (lat_data_is_cpu(ld)) {
    return ld;  // read-only staging shares the Cpu payload storage
  }
  LatData out;
  out = ld;  // deep LatData copy assignment builds a Cpu payload
  return out;
}

void lat_data_ensure_cpu(LatData& ld)
{
  if (lat_data_is_cpu(ld)) {
    return;
  }
  ld.assert_no_host_views("lat_data_ensure_cpu");
  LatData out;
  out = ld;
  ld = std::move(out);
}

std::string encode_payload(const LatData& ld)
{
  const LatData cpu = lat_data_cpu_copy(ld);
  const DataType dtype = cpu.dtype;
  if (not is_lat_data_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "encode_payload: invalid dtype value.");
  }
  const LatInfo logical = cpu.info();
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  const std::uint64_t expected =
      count * (std::uint64_t)detail::element_byte_size(dtype);
  const DataView view = cpu.view();
  const std::size_t nbytes = view.element_count * view.itemsize;
  if ((std::uint64_t)view.element_count != count or
      (std::uint64_t) nbytes != expected) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "encode_payload: payload size mismatch.");
  }
  std::string out;
  out.reserve(nbytes);
  if (nbytes > 0) {
    const char* src = static_cast<const char*>(view.data);
    if (src == nullptr) {
      detail::throw_runtime(LatDataErrorKind::InvalidState,
                            "encode_payload: payload size mismatch.");
    }
    append_host_bytes_le(out, src, nbytes, wire_component_bytes(dtype));
  }
  return out;
}

LatData decode_payload(const LatInfo& info, const DataType dtype,
                       const std::string& payload)
{
  if (not is_lat_data_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "decode_payload: invalid dtype value.");
  }
  const std::string error_message = check_consistency(info, dtype);
  if (not error_message.empty()) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "decode_payload: " + error_message + ".");
  }
  const std::uint64_t count = (std::uint64_t)lat_info_size(info);
  const std::uint64_t expected =
      count * (std::uint64_t)detail::element_byte_size(dtype);
  if ((std::uint64_t)payload.size() != expected) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "decode_payload: payload length does not match the shape.");
  }
  LatData out = LatData::from_info(info, dtype);
  DataView view = out.view();
  const std::size_t nbytes = view.element_count * view.itemsize;
  if ((std::uint64_t)view.element_count != count or
      (std::uint64_t) nbytes != expected) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "decode_payload: payload size mismatch.");
  }
  if (nbytes > 0) {
    if (view.data_mut == nullptr) {
      detail::throw_runtime(LatDataErrorKind::InvalidState,
                            "decode_payload: payload size mismatch.");
    }
    read_le_bytes_to_host(static_cast<char*>(view.data_mut), payload.data(),
                          nbytes, wire_component_bytes(dtype));
  }
  return out;
}

}  // namespace detail

RealD qnorm(const LatData& ld)
{
  const DataType dtype = ld.dtype;
  if (not is_lat_data_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "qnorm: invalid dtype value.");
  }
  const LatInfo logical = ld.info();
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  const std::uint64_t expected =
      count * (std::uint64_t)detail::element_byte_size(dtype);
  const DataView view = ld.view();
  const std::size_t nbytes = view.element_count * view.itemsize;
  if ((std::uint64_t)view.element_count != count or
      (std::uint64_t) nbytes != expected) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "qnorm: payload size mismatch.");
  }
  const char* data = static_cast<const char*>(view.data);
  const std::size_t elem_bytes = (std::size_t)detail::element_byte_size(dtype);
  double sum = 0.0;
  for (std::uint64_t ii = 0; ii < count; ++ii) {
    const char* p = data + ii * elem_bytes;
    switch (dtype) {
      case DataType::ComplexD: {
        ComplexD x;
        std::memcpy(&x, p, sizeof(x));
        const double re = (double)x.real();
        const double im = (double)x.imag();
        sum += re * re + im * im;
        break;
      }
      case DataType::RealD: {
        RealD x = 0;
        std::memcpy(&x, p, sizeof(x));
        const double value = (double)x;
        sum += value * value;
        break;
      }
      case DataType::ComplexF: {
        ComplexF x;
        std::memcpy(&x, p, sizeof(x));
        const double re = (double)x.real();
        const double im = (double)x.imag();
        sum += re * re + im * im;
        break;
      }
      case DataType::RealF: {
        RealF x = 0;
        std::memcpy(&x, p, sizeof(x));
        const double value = (double)x;
        sum += value * value;
        break;
      }
      case DataType::Int: {
        Int x = 0;
        std::memcpy(&x, p, sizeof(x));
        const double value = (double)x;
        sum += value * value;
        break;
      }
      case DataType::Long: {
        Long x = 0;
        std::memcpy(&x, p, sizeof(x));
        const double value = (double)x;
        sum += value * value;
        break;
      }
      case DataType::Char: {
        Char x = 0;
        std::memcpy(&x, p, sizeof(x));
        const double value = (double)x;
        sum += value * value;
        break;
      }
      case DataType::None:
        break;
    }
  }
  return sum;
}

}  // namespace qlat
