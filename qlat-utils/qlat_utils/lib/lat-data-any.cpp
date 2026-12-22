#include <qlat-utils/lat-data-func.h>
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

// Canonical little-endian element bytes: complex elements are written as a
// real component followed by an imaginary component (no padding, no type tag).
template <typename Elem>
void append_element_le(std::string& out, const Elem& value)
{
  if constexpr (std::is_same_v<Elem, ComplexD>) {
    append_float64_le(out, (double)value.real());
    append_float64_le(out, (double)value.imag());
  } else if constexpr (std::is_same_v<Elem, ComplexF>) {
    append_float32_le(out, (float)value.real());
    append_float32_le(out, (float)value.imag());
  } else if constexpr (std::is_integral<Elem>::value) {
    if constexpr (sizeof(Elem) == 4) {
      append_uint32_le(out, (std::uint32_t)value);
    } else {
      append_uint64_le(out, (std::uint64_t)value);
    }
  } else if constexpr (sizeof(Elem) == 4) {
    append_float32_le(out, (float)value);
  } else {
    append_float64_le(out, (double)value);
  }
}

template <typename Elem>
Elem read_element_le(const std::string& in, const size_t pos)
{
  if constexpr (std::is_same_v<Elem, ComplexD>) {
    const RealD re = read_float64_le(in, pos);
    const RealD im = read_float64_le(in, pos + 8);
    return Elem(re, im);
  } else if constexpr (std::is_same_v<Elem, ComplexF>) {
    const RealF re = read_float32_le(in, pos);
    const RealF im = read_float32_le(in, pos + 4);
    return Elem(re, im);
  } else if constexpr (std::is_integral<Elem>::value) {
    Elem value = 0;
    if constexpr (sizeof(Elem) == 4) {
      const std::uint32_t bits = read_uint32_le(in, pos);
      std::memcpy(&value, &bits, sizeof(value));
    } else {
      const std::uint64_t bits = read_uint64_le(in, pos);
      std::memcpy(&value, &bits, sizeof(value));
    }
    return value;
  } else if constexpr (sizeof(Elem) == 4) {
    return read_float32_le(in, pos);
  } else {
    return read_float64_le(in, pos);
  }
}

template <typename Elem>
std::string encode_typed_payload(const LatDataT<Elem>& obj)
{
  std::string out;
  out.reserve(obj.res.size() * sizeof(Elem));
  for (size_t ii = 0; ii < obj.res.size(); ++ii) {
    append_element_le<Elem>(out, obj.res[ii]);
  }
  return out;
}

template <typename Elem>
LatDataT<Elem> decode_typed_payload(const LatInfo& info,
                                    const std::string& payload,
                                    const size_t count)
{
  LatDataT<Elem> raw;
  raw.info = info;
  raw.res.resize(count);
  size_t pos = 0;
  for (size_t ii = 0; ii < count; ++ii) {
    raw.res[ii] = read_element_le<Elem>(payload, pos);
    pos += sizeof(Elem);
  }
  return raw;
}

template <typename SElem>
std::string encode_cast_payload(const LatDataT<SElem>& obj, const DataType to,
                                const size_t count)
{
  std::string out;
  const size_t target_elem_bytes = (size_t)detail::element_byte_size(to);
  out.reserve(count * target_elem_bytes);
  for (size_t ii = 0; ii < count; ++ii) {
    Long integer_value = 0;
    double real_value = 0.0;
    double imag_value = 0.0;
    if constexpr (std::is_integral<SElem>::value) {
      integer_value = (Long)obj.res[ii];
      real_value = (double)integer_value;
    } else if constexpr (is_complex<SElem>()) {
      real_value = (double)obj.res[ii].real();
      imag_value = (double)obj.res[ii].imag();
    } else {
      real_value = (double)obj.res[ii];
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
        if constexpr (std::is_integral<SElem>::value) {
          append_uint32_le(out, (std::uint32_t)(std::uint64_t)integer_value);
        } else {
          append_uint32_le(out,
                           (std::uint32_t)trunc_double_to_int32(real_value));
        }
        break;
      case DataType::Long:
        if constexpr (std::is_integral<SElem>::value) {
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
  }
  return out;
}

template <typename Elem>
double qnorm_typed(const LatDataT<Elem>& obj)
{
  double sum = 0.0;
  for (size_t ii = 0; ii < obj.res.size(); ++ii) {
    const Elem& x = obj.res[ii];
    if constexpr (is_complex<Elem>()) {
      const double re = (double)x.real();
      const double im = (double)x.imag();
      sum += re * re + im * im;
    } else {
      const double value = (double)x;
      sum += value * value;
    }
  }
  return sum;
}

}  // namespace

namespace
{  //

template <typename Elem>
LatData make_zero_lat_data_typed(const LatInfo& info, const std::uint64_t count)
{
  LatDataT<Elem> raw;
  raw.info = info;
  raw.res.resize((Long)count);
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

LatData& LatData::operator=(LatData&& other) noexcept
{
  if (this != &other) {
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

namespace
{  //

template <typename Elem>
LatData cast_typed(const LatData& ld, const LatInfo& logical, const DataType to)
{
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  const LatDataT<Elem>& view = ld.as_typed<Elem>();
  if ((std::uint64_t)view.res.size() != count) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "cast: source payload size mismatch.");
  }
  const std::string payload =
      encode_cast_payload<Elem>(view, to, (size_t)count);
  return detail::decode_payload(logical, to, payload);
}

}  // namespace

LatData cast(const LatData& ld, const DataType to, const bool is_unsafe)
{
  const DataType from = ld.dtype;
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
  const LatInfo logical = ld.info();
  switch (from) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      return cast_typed<ComplexD>(ld, logical, to);
    case DataType::RealD:
      return cast_typed<RealD>(ld, logical, to);
    case DataType::ComplexF:
      return cast_typed<ComplexF>(ld, logical, to);
    case DataType::RealF:
      return cast_typed<RealF>(ld, logical, to);
    case DataType::Int:
      return cast_typed<Int>(ld, logical, to);
    case DataType::Long:
      return cast_typed<Long>(ld, logical, to);
  }
  detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                        "cast: invalid source dtype value.");
}

namespace detail
{  //

template <typename Elem>
std::string encode_payload_checked(const LatData& ld, const LatInfo& logical)
{
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  const LatDataT<Elem>& view = ld.as_typed<Elem>();
  if ((std::uint64_t)view.res.size() != count) {
    detail::throw_runtime(LatDataErrorKind::InvalidState,
                          "encode_payload: payload size mismatch.");
  }
  return encode_typed_payload<Elem>(view);
}

std::string encode_payload(const LatData& ld)
{
  const DataType dtype = ld.dtype;
  if (not is_lat_data_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "encode_payload: invalid dtype value.");
  }
  const LatInfo logical = ld.info();
  switch (dtype) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      return encode_payload_checked<ComplexD>(ld, logical);
    case DataType::RealD:
      return encode_payload_checked<RealD>(ld, logical);
    case DataType::ComplexF:
      return encode_payload_checked<ComplexF>(ld, logical);
    case DataType::RealF:
      return encode_payload_checked<RealF>(ld, logical);
    case DataType::Int:
      return encode_payload_checked<Int>(ld, logical);
    case DataType::Long:
      return encode_payload_checked<Long>(ld, logical);
  }
  return std::string();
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
  const size_t n = (size_t)count;
  switch (dtype) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD:
      return LatData::from_typed<ComplexD>(
          decode_typed_payload<ComplexD>(info, payload, n));
    case DataType::RealD:
      return LatData::from_typed<RealD>(
          decode_typed_payload<RealD>(info, payload, n));
    case DataType::ComplexF:
      return LatData::from_typed<ComplexF>(
          decode_typed_payload<ComplexF>(info, payload, n));
    case DataType::RealF:
      return LatData::from_typed<RealF>(
          decode_typed_payload<RealF>(info, payload, n));
    case DataType::Int:
      return LatData::from_typed<Int>(
          decode_typed_payload<Int>(info, payload, n));
    case DataType::Long:
      return LatData::from_typed<Long>(
          decode_typed_payload<Long>(info, payload, n));
  }
  detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                        "decode_payload: invalid dtype value.");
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
  switch (dtype) {
    case DataType::None:
      // Invalid sentinel; validation above rejects it.
      break;
    case DataType::ComplexD: {
      const LatDataT<ComplexD>& view = ld.as_typed<ComplexD>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<ComplexD>(view);
    }
    case DataType::RealD: {
      const LatDataT<RealD>& view = ld.as_typed<RealD>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<RealD>(view);
    }
    case DataType::ComplexF: {
      const LatDataT<ComplexF>& view = ld.as_typed<ComplexF>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<ComplexF>(view);
    }
    case DataType::RealF: {
      const LatDataT<RealF>& view = ld.as_typed<RealF>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<RealF>(view);
    }
    case DataType::Int: {
      const LatDataT<Int>& view = ld.as_typed<Int>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<Int>(view);
    }
    case DataType::Long: {
      const LatDataT<Long>& view = ld.as_typed<Long>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm: payload size mismatch.");
      }
      return qnorm_typed<Long>(view);
    }
  }
  return 0.0;
}

}  // namespace qlat
