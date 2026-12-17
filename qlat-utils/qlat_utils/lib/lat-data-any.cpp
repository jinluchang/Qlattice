#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/type-traits.h>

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

namespace latdata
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
  if constexpr (qlat::is_same<Elem, ComplexD>()) {
    append_float64_le(out, (double)value.real());
    append_float64_le(out, (double)value.imag());
  } else if constexpr (qlat::is_same<Elem, ComplexF>()) {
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
  if constexpr (qlat::is_same<Elem, ComplexD>()) {
    const RealD re = read_float64_le(in, pos);
    const RealD im = read_float64_le(in, pos + 8);
    return Elem(re, im);
  } else if constexpr (qlat::is_same<Elem, ComplexF>()) {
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
  const size_t target_elem_bytes =
      (size_t)latdata::detail::element_byte_size(to);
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
double qnorm_double_typed(const LatDataT<Elem>& obj)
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

inline void add_limb_product(std::vector<std::uint32_t>& limbs,
                             const std::uint64_t value, const size_t offset)
{
  const std::uint32_t low = (std::uint32_t)(value & 0xFFFFFFFFULL);
  const std::uint32_t high = (std::uint32_t)((value >> 32) & 0xFFFFFFFFULL);
  if (offset >= limbs.size()) {
    limbs.resize(offset + 1, 0);
  }
  std::uint64_t sum = (std::uint64_t)limbs[offset] + low;
  limbs[offset] = (std::uint32_t)(sum & 0xFFFFFFFFULL);
  std::uint64_t carry = sum >> 32;
  if (high == 0 and carry == 0) {
    return;
  }
  size_t pos = offset + 1;
  std::uint64_t add = (std::uint64_t)high + carry;
  while (add != 0) {
    if (pos >= limbs.size()) {
      limbs.resize(pos + 1, 0);
    }
    const std::uint64_t s = (std::uint64_t)limbs[pos] + (add & 0xFFFFFFFFULL);
    limbs[pos] = (std::uint32_t)(s & 0xFFFFFFFFULL);
    add = (add >> 32) + (s >> 32);
    pos += 1;
  }
}

inline void add_square_limbs(std::vector<std::uint32_t>& limbs,
                             const std::uint64_t magnitude)
{
  const std::uint64_t lo = magnitude & 0xFFFFFFFFULL;
  const std::uint64_t hi = (magnitude >> 32) & 0xFFFFFFFFULL;
  add_limb_product(limbs, lo * lo, 0);
  add_limb_product(limbs, lo * hi, 1);
  add_limb_product(limbs, lo * hi, 1);
  add_limb_product(limbs, hi * hi, 2);
}

inline std::uint64_t signed_raw_magnitude(const Long value) noexcept
{
  if (value < 0) {
    return (std::uint64_t)(-(value + 1)) + 1ULL;
  }
  return (std::uint64_t)value;
}

std::string limbs_to_decimal(std::vector<std::uint32_t> limbs)
{
  while (not limbs.empty() and limbs.back() == 0) {
    limbs.pop_back();
  }
  if (limbs.empty()) {
    return "0";
  }
  const std::uint64_t base = 1000000000ULL;
  std::vector<std::uint32_t> chunks;
  while (not limbs.empty()) {
    std::uint64_t rem = 0;
    for (size_t ii = limbs.size(); ii > 0; --ii) {
      const std::uint64_t cur = (rem << 32) | (std::uint64_t)limbs[ii - 1];
      limbs[ii - 1] = (std::uint32_t)(cur / base);
      rem = cur % base;
    }
    chunks.push_back((std::uint32_t)rem);
    while (not limbs.empty() and limbs.back() == 0) {
      limbs.pop_back();
    }
  }
  std::string out;
  out += ssprintf("%u", (unsigned)chunks.back());
  for (size_t ii = chunks.size() - 1; ii > 0; --ii) {
    out += ssprintf("%09u", (unsigned)chunks[ii - 1]);
  }
  return out;
}

}  // namespace

}  // namespace latdata

void LatData::validate_payload(const LatDataPayload& payload,
                               const DataType dtype_arg)
{
  if (not latdata::is_valid_dtype(dtype_arg)) {
    latdata::detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                                   "LatData: invalid dtype value.");
  }
  bool active_ok = false;
  switch (dtype_arg) {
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
    latdata::detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: active element kind does not match dtype '" +
            latdata::dtype_name(dtype_arg) + "'.");
  }
  const LatInfo& info = latdata::detail::payload_info(payload);
  std::string error_message;
  if (not latdata::check_logical_metadata(info, dtype_arg, &error_message)) {
    latdata::detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: invalid metadata: " + error_message + ".");
  }
  const std::uint64_t expected = (std::uint64_t)lat_info_size(info);
  if (latdata::detail::payload_res_size(payload) != expected) {
    latdata::detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: payload res size does not match the shape.");
  }
}

LatDataPayload LatData::make_scalar_payload(const DataType dtype_arg)
{
  if (not latdata::is_valid_dtype(dtype_arg)) {
    latdata::detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                                   "LatData: invalid dtype value.");
  }
  switch (dtype_arg) {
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
  latdata::detail::throw_invalid(LatDataErrorKind::InvalidDtype,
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

LatData::LatData(const LatData& other) : data(other.data), dtype(other.dtype) {}

LatData::LatData(LatData&& other) noexcept
    : data(std::move(other.data)), dtype(other.dtype)
{
}

LatData& LatData::operator=(const LatData& other)
{
  if (this != &other) {
    LatData tmp(other);
    std::swap(data, tmp.data);
    std::swap(dtype, tmp.dtype);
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
  const LatInfo& info = latdata::detail::payload_info(data);
  for (Long ii = 0; ii < (Long)info.size(); ++ii) {
    if (info[ii].size == 0) {
      return true;
    }
  }
  return false;
}

bool LatData::is_complex() const { return latdata::dtype_is_complex(dtype); }

LatInfo LatData::info() const
{
  const LatInfo& info = latdata::detail::payload_info(data);
  std::string error_message;
  if (not latdata::check_logical_metadata(info, dtype, &error_message)) {
    latdata::detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "LatData: invalid metadata: " + error_message + ".");
  }
  return info;
}

namespace latdata
{  //

bool can_cast(const DataType from, const DataType to,
              const bool is_unsafe) noexcept
{
  if (not latdata::is_valid_dtype(from) or not latdata::is_valid_dtype(to)) {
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
  return from_payload(logical, to, payload);
}

}  // namespace

LatData cast(const LatData& ld, const DataType to, const bool is_unsafe)
{
  const DataType from = ld.dtype;
  if (not latdata::is_valid_dtype(from)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "cast: invalid source dtype value.");
  }
  if (not latdata::is_valid_dtype(to)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "cast: invalid target dtype value.");
  }
  if (not can_cast(from, to, is_unsafe)) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidTargetCast,
        "cast: cannot convert dtype from '" + latdata::dtype_name(from) +
            "' to '" + latdata::dtype_name(to) +
            "' under same_kind casting; use casting='unsafe' if intended.");
  }
  const LatInfo logical = ld.info();
  switch (from) {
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
  if (not latdata::is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "encode_payload: invalid dtype value.");
  }
  const LatInfo logical = ld.info();
  switch (dtype) {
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

LatData from_payload(const LatInfo& info, const DataType dtype,
                     const std::string& payload)
{
  if (not latdata::is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "from_payload: invalid dtype value.");
  }
  std::string error_message;
  if (not latdata::check_logical_metadata(info, dtype, &error_message)) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "from_payload: " + error_message + ".");
  }
  const std::uint64_t count = (std::uint64_t)lat_info_size(info);
  const std::uint64_t expected =
      count * (std::uint64_t)detail::element_byte_size(dtype);
  if ((std::uint64_t)payload.size() != expected) {
    detail::throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "from_payload: payload length does not match the shape.");
  }
  const size_t n = (size_t)count;
  switch (dtype) {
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
                        "from_payload: invalid dtype value.");
}

double qnorm_double(const LatData& ld)
{
  const DataType dtype = ld.dtype;
  if (not latdata::is_valid_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "qnorm_double: invalid dtype value.");
  }
  const LatInfo logical = ld.info();
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  switch (dtype) {
    case DataType::ComplexD: {
      const LatDataT<ComplexD>& view = ld.as_typed<ComplexD>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<ComplexD>(view);
    }
    case DataType::RealD: {
      const LatDataT<RealD>& view = ld.as_typed<RealD>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<RealD>(view);
    }
    case DataType::ComplexF: {
      const LatDataT<ComplexF>& view = ld.as_typed<ComplexF>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<ComplexF>(view);
    }
    case DataType::RealF: {
      const LatDataT<RealF>& view = ld.as_typed<RealF>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<RealF>(view);
    }
    case DataType::Int: {
      const LatDataT<Int>& view = ld.as_typed<Int>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<Int>(view);
    }
    case DataType::Long: {
      const LatDataT<Long>& view = ld.as_typed<Long>();
      if ((std::uint64_t)view.res.size() != count) {
        detail::throw_runtime(LatDataErrorKind::InvalidState,
                              "qnorm_double: payload size mismatch.");
      }
      return qnorm_double_typed<Long>(view);
    }
  }
  return 0.0;
}

std::vector<std::uint32_t> qnorm_int_limbs(const LatData& ld)
{
  const DataType dtype = ld.dtype;
  if (not latdata::dtype_is_integer(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "qnorm_int_limbs: expected Long or Int dtype, got '" +
                              latdata::dtype_name(dtype) + "'.");
  }
  const LatInfo logical = ld.info();
  const std::uint64_t count = (std::uint64_t)lat_info_size(logical);
  std::vector<std::uint32_t> limbs;
  if (dtype == DataType::Int) {
    const LatDataT<Int>& view = ld.as_typed<Int>();
    if ((std::uint64_t)view.res.size() != count) {
      detail::throw_runtime(LatDataErrorKind::InvalidState,
                            "qnorm_int_limbs: payload size mismatch.");
    }
    for (size_t ii = 0; ii < view.res.size(); ++ii) {
      const std::uint64_t magnitude = signed_raw_magnitude((Long)view.res[ii]);
      add_square_limbs(limbs, magnitude);
    }
  } else {
    const LatDataT<Long>& view = ld.as_typed<Long>();
    if ((std::uint64_t)view.res.size() != count) {
      detail::throw_runtime(LatDataErrorKind::InvalidState,
                            "qnorm_int_limbs: payload size mismatch.");
    }
    for (size_t ii = 0; ii < view.res.size(); ++ii) {
      const std::uint64_t magnitude = signed_raw_magnitude(view.res[ii]);
      add_square_limbs(limbs, magnitude);
    }
  }
  while (not limbs.empty() and limbs.back() == 0) {
    limbs.pop_back();
  }
  return limbs;
}

std::string qnorm_int_decimal(const LatData& ld)
{
  return limbs_to_decimal(qnorm_int_limbs(ld));
}

}  // namespace latdata

}  // namespace qlat
