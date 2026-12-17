#pragma once

#include <qlat-utils/lat-data.h>
#include <qlat-utils/mpi-auto.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>

#include <cstdint>
#include <cstring>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace qlat
{  //

const std::string lat_data_header = "#!/usr/bin/env lat-io-glimpse\n";
// Recommended file extension ".lat"

const std::string lat_data_int_header = "#!/usr/bin/env lat-io-int-glimpse\n";
// Recommended file extension ".lati"

const std::string lat_data_long_header = "#!/usr/bin/env lat-io-long-glimpse\n";
// Recommended file extension ".latl"

const std::string lat_data_real_f_header =
    "#!/usr/bin/env lat-io-real-f-glimpse\n";
// Recommended file extension ".latf"

// ------------------------------------------

template <typename T>
LatDataT<T>::LatDataT()
{
  init();
}

template <typename T>
void LatDataT<T>::init()
{
  clear(info);
  clear(res);
  res.resize(1);
  res[0] = T(0);
}

template <typename T>
Int LatDataT<T>::ndim() const
{
  return info.size();
}

template <typename T>
T* LatDataT<T>::data()
{
  return res.data();
}

template <typename T>
const T* LatDataT<T>::data() const
{
  return res.data();
}

// ------------------------------------------
// Element-tagged containers.  `LatDataT<T>` is the canonical C++ container;
// the six supported element tags are checked by
// `is_supported_element_by_lat_data<T>()`.
// There are no separate concrete container structs.

namespace latdata
{  //
//
// Return-type SFINAE guard for the element-tagged container helpers.  It
// keeps unrelated explicit template calls (for example qlat's qnorm<M>() for
// field elements) from instantiating LatDataT<T> as an overload candidate.
template <typename T, typename R>
using LatDataElementReturn =
    std::enable_if_t<is_supported_element_by_lat_data<T>(), R>;
//
}  // namespace latdata

// ------------------------------------------

// MPI collective status codes for bcast_with_local_status() and
// load_with_local_status().
enum class LatDataMpiStatus : std::uint32_t {
  Ok = 0,
  InvalidRequest = 1,
  LiveView = 2,
  InvalidContent = 3,
  FileError = 4,
  Disagreement = 5,
  InvalidCast = 6,
};

// Internal status-carrying exceptions.  Public methods throw these classes,
// which derive from std::invalid_argument / std::runtime_error as specified by
// the C++ API, so Cython can map the detail category to the Python taxonomy.
enum class LatDataErrorKind : std::uint8_t {
  InvalidDtype = 1,
  InvalidTargetCast = 2,
  InvalidMetadata = 3,
  InvalidContent = 4,
  FileNotFound = 5,
  IoError = 6,
  WrongElementKind = 7,
  InvalidState = 8,
};

struct API LatDataInvalidArgument : public std::invalid_argument {
  LatDataErrorKind kind;
  LatDataInvalidArgument(const LatDataErrorKind error_kind,
                         const std::string& msg)
      : std::invalid_argument(msg), kind(error_kind)
  {
  }
};

struct API LatDataRuntimeError : public std::runtime_error {
  //
  LatDataErrorKind kind;
  LatDataRuntimeError(const LatDataErrorKind error_kind, const std::string& msg)
      : std::runtime_error(msg), kind(error_kind)
  {
  }
};

// Collective failures carry the protocol status code for Cython mapping; the
// public C++ type remains std::runtime_error (LatDataRuntimeError).
struct API LatDataCollectiveError : public LatDataRuntimeError {
  std::uint32_t status;
  LatDataCollectiveError(const LatDataErrorKind error_kind,
                         const std::uint32_t status_code,
                         const std::string& msg)
      : LatDataRuntimeError(error_kind, msg), status(status_code)
  {
  }
};

// ------------------------------------------

LatDim lat_dim_number(const std::string& name, const Long start, const Long end,
                      const Long inc = 1);

std::string show(const LatDim& dim);

std::string show(const LatInfo& info);

LatDim read_lat_dim(const std::string& str);

LatInfo read_lat_info(const std::string& str);

inline Long lat_info_size(const LatInfo& info, const Int level = 0)
{
  Long total = 1;
  for (Int i = level; i < (Int)info.size(); ++i) {
    total *= info[i].size;
  }
  return total;
}

template <typename VecS>
LatDim lat_dim_string(const std::string& name, const VecS& indices)
{
  LatDim dim;
  dim.name = name;
  dim.size = indices.size();
  for (Int i = 0; i < dim.size; ++i) {
    dim.indices.push_back(indices[i]);
  }
  return dim;
}

Long lat_dim_idx(const LatDim& dim, const std::string& idx);

inline Long lat_dim_idx(const LatDim& dim, const Long& idx)
{
  Qassert((Long)dim.indices.size() <= dim.size);
  Qassert(0 <= idx and idx < dim.size);
  return idx;
}

template <typename VecS>
Long lat_info_offset(const LatInfo& info, const VecS& idx)
// will return offset at the level the idx specify
// VecS can be std::vector<std::string> or std::vector<Long>
// or can be array of certain length
{
  Qassert((Long)idx.size() <= (Long)info.size());
  Long ret = 0;
  for (Int i = 0; i < (Int)idx.size(); ++i) {
    const Long k = lat_dim_idx(info[i], idx[i]);
    ret = ret * info[i].size + k;
  }
  return ret;
}

inline std::string idx_name(const LatDim& dim, const Long idx)
{
  if (0 == (Long)dim.indices.size()) {
    return show(idx);
  } else if (idx < (Long)dim.indices.size()) {
    return dim.indices[idx];
  } else {
    return show(-idx - 1);
  }
}

inline bool operator==(const LatDim& d1, const LatDim& d2)
{
  // return d1.name == d2.name and d1.size == d2.size and d1.indices ==
  // d2.indices;
  return d1.name == d2.name and d1.size == d2.size;
}

inline bool operator!=(const LatDim& d1, const LatDim& d2)
{
  return not(d1 == d2);
}

// ------------------------------------------
// Element-tagged container helpers.

template <typename T>
latdata::LatDataElementReturn<T, bool> is_initialized(const LatDataT<T>& ld)
{
  return ld.res.size() > 0;
}

template <typename T>
latdata::LatDataElementReturn<T, void> clear(LatDataT<T>& ld)
{
  ld.init();
}

template <typename T>
latdata::LatDataElementReturn<T, Long> lat_data_size(const LatDataT<T>& ld,
                                                     const Int level = 0)
{
  return lat_info_size(ld.info, level);
}

template <typename T>
latdata::LatDataElementReturn<T, void> lat_data_alloc(LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, bool> is_zero(const LatDataT<T>& ld)
{
  if (ld.info.size() > 0) {
    return false;
  }
  if (ld.res.size() > 1) {
    return false;
  }
  Qassert(ld.res.size() == 1);
  return ld.res[0] == T(0);
}

template <typename T>
latdata::LatDataElementReturn<T, Vector<T>> get_data(const LatDataT<T>& ld)
{
  return get_data(ld.res);
}

template <typename T, typename VecS>
latdata::LatDataElementReturn<T, Long> lat_data_offset(const LatDataT<T>& ld,
                                                       const VecS& idx)
// will return offset at the level the idx specify
// VecS can be std::vector<std::string> or std::vector<Long>
// or can be array of certain length
{
  return lat_info_offset(ld.info, idx);
}

template <typename T>
latdata::LatDataElementReturn<T, void> set_zero(LatDataT<T>& ld)
{
  memset(ld.res.data(), 0, ld.res.size() * sizeof(T));
}

template <typename T>
latdata::LatDataElementReturn<T, bool> is_matching(const LatDataT<T>& ld1,
                                                   const LatDataT<T>& ld2)
{
  return ld1.res.size() == ld2.res.size() and ld1.info == ld2.info;
}

template <typename T, typename VecS>
latdata::LatDataElementReturn<T, Vector<T>> lat_data_get(LatDataT<T>& ld,
                                                         const VecS& idx)
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  Vector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <typename T, typename VecS>
latdata::LatDataElementReturn<T, Vector<T>> lat_data_get_const(
    const LatDataT<T>& ld, const VecS& idx)
// Be cautious about the const property
// 改不改靠自觉
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  Vector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <typename T>
latdata::LatDataElementReturn<T, Vector<T>> lat_data_get(LatDataT<T>& ld)
{
  array<Int, 0> idx;
  return lat_data_get(ld, idx);
}

template <typename T>
latdata::LatDataElementReturn<T, Vector<T>> lat_data_get_const(
    const LatDataT<T>& ld)
// Be cautious about the const property
// 改不改靠自觉
{
  array<Int, 0> idx;
  return lat_data_get_const(ld, idx);
}

template <typename T>
latdata::LatDataElementReturn<T, Int> glb_sum(LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, Int> bcast(LatDataT<T>& ld, const Int root);

// ------------------------------------------
// Element-typed display, norm and arithmetic.

template <typename T>
latdata::LatDataElementReturn<T, std::string> show(const LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, void> print(const LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, RealD> qnorm(const LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator*=(
    LatDataT<T>& ld, const RealD factor);

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator*=(
    LatDataT<T>& ld, const ComplexD& factor)
{
  static_assert(is_complex<T>(),
                "complex factor requires a complex element type");
  const T c_factor = static_cast<T>(factor);
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= c_factor;
  }
  return ld;
}

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const LatDataT<T>& ld,
                                                        const RealD factor);

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const RealD factor,
                                                        const LatDataT<T>& ld);

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const LatDataT<T>& ld,
                                                        const ComplexD& factor)
{
  static_assert(is_complex<T>(),
                "complex factor requires a complex element type");
  LatDataT<T> ret;
  ret.info = ld.info;
  ret.res = ld.res;
  const T c_factor = static_cast<T>(factor);
  for (Long i = 0; i < (Long)ret.res.size(); ++i) {
    ret.res[(size_t)i] *= c_factor;
  }
  return ret;
}

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const ComplexD& factor,
                                                        const LatDataT<T>& ld)
{
  return ld * factor;
}

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator+=(
    LatDataT<T>& ld, const LatDataT<T>& ld1);

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator-=(
    LatDataT<T>& ld, const LatDataT<T>& ld1);

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator+(const LatDataT<T>& ld1,
                                                        const LatDataT<T>& ld2);

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator-(const LatDataT<T>& ld1,
                                                        const LatDataT<T>& ld2);

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator-(const LatDataT<T>& ld);

#define QLAT_LAT_DATA_EXTERN_TEMPLATE(T)                                      \
  extern template void lat_data_alloc<T>(LatDataT<T>&);                       \
  extern template Int glb_sum<T>(LatDataT<T>&);                               \
  extern template Int bcast<T>(LatDataT<T>&, const Int);                      \
  extern template std::string show<T>(const LatDataT<T>&);                    \
  extern template void print<T>(const LatDataT<T>&);                          \
  extern template RealD qnorm<T>(const LatDataT<T>&);                         \
  extern template const LatDataT<T>& operator*=                               \
      <T>(LatDataT<T>&, const RealD);                                         \
  extern template LatDataT<T> operator* <T>(const LatDataT<T>&, const RealD); \
  extern template LatDataT<T> operator* <T>(const RealD, const LatDataT<T>&); \
  extern template const LatDataT<T>& operator+=                               \
      <T>(LatDataT<T>&, const LatDataT<T>&);                                  \
  extern template const LatDataT<T>& operator-=                               \
      <T>(LatDataT<T>&, const LatDataT<T>&);                                  \
  extern template LatDataT<T> operator+                                       \
      <T>(const LatDataT<T>&, const LatDataT<T>&);                            \
  extern template LatDataT<T> operator-                                       \
      <T>(const LatDataT<T>&, const LatDataT<T>&);                            \
  extern template LatDataT<T> operator- <T>(const LatDataT<T>&)

QLAT_LAT_DATA_EXTERN_TEMPLATE(ComplexD);
QLAT_LAT_DATA_EXTERN_TEMPLATE(RealD);
QLAT_LAT_DATA_EXTERN_TEMPLATE(ComplexF);
QLAT_LAT_DATA_EXTERN_TEMPLATE(RealF);
QLAT_LAT_DATA_EXTERN_TEMPLATE(Long);
QLAT_LAT_DATA_EXTERN_TEMPLATE(Int);

#undef QLAT_LAT_DATA_EXTERN_TEMPLATE

namespace latdata
{  //
//
// Internal C++ helpers shared by the legacy codec, pickle (P1-04), MPI
// metadata (P1-03), and the Cython layer.  They are not extra public contract
// beyond r5 §7.4.
//
API bool is_valid_dtype(const DataType dtype) noexcept;
//
API bool dtype_is_complex(const DataType dtype) noexcept;
//
API bool dtype_is_integer(const DataType dtype) noexcept;
//
API std::string dtype_name(const DataType dtype);
//
API bool dtype_from_name(const std::string& name, DataType& dtype) noexcept;
//
// Validate logical metadata and shape limits.  There is no hidden trailing
// `re-im` dimension in the in-memory representation; the legacy `.lat` codec
// owns that wire-only convention.  Error details, if requested, explain which
// limit or field failed.
API bool check_logical_metadata(const LatInfo& info, const DataType dtype,
                                std::string* error_message = nullptr) noexcept;
//
}  // namespace latdata

namespace latdata
{  //

API bool can_cast(const DataType from, const DataType to,
                  const bool is_unsafe) noexcept;

API LatData cast(const LatData& ld, const DataType to, const bool is_unsafe);

// Canonical little-endian row-major element-byte image.  Complex elements are
// stored as a real then an imaginary little-endian component; there is no
// type tag or header.  from_payload validates the logical metadata and
// payload length, then decodes the canonical bytes.
API std::string encode_payload(const LatData& ld);

API LatData from_payload(const LatInfo& info, const DataType dtype,
                         const std::string& payload);

// Exact integer qnorm uses a portable multiword unsigned accumulator (no
// __int128).  Floating/complex qnorm uses a double accumulator.
API double qnorm_double(const LatData& ld);

API std::vector<std::uint32_t> qnorm_int_limbs(const LatData& ld);

API std::string qnorm_int_decimal(const LatData& ld);

// Integer arithmetic on the element containers uses ordinary C++ Int/Long
// operations; overflow behavior is not pinned or wrapped.

// Internal Cython-callable collective entry points used to inject a local
// precondition status discovered at the Python boundary (for example a live
// buffer view on a receiver/load target).  The public methods pass status 0.
// `local_status` is a LatDataMpiStatus value; `local_message` is optional.
API void bcast_with_local_status(LatData& ld, const Int root,
                                 const std::uint32_t local_status,
                                 const std::string& local_message);

API void load_with_local_status(LatData& ld, const std::string& path,
                                const std::optional<DataType> target,
                                const std::uint32_t local_status,
                                const std::string& local_message);

}  // namespace latdata

// Public LatData collective operations.
API void bcast(LatData& ld, const Int root);
//
API void glb_sum_in_place(LatData& ld);
//
API LatData glb_sum(const LatData& ld);

// Existing node-0 helper names with the dtype-carrying wrapper.  The old
// typed overloads are removed.  The sync-node helpers use the collective MPI
// load protocol; save_info is node-0 only.
void API lat_data_save_info(const std::string& path, const LatData& ld);

void API
lat_data_load_sync_node(LatData& ld, const std::string& path,
                        const std::optional<DataType> target = std::nullopt);

LatData API
lat_data_load_sync_node(const std::string& path,
                        const std::optional<DataType> target = std::nullopt);

template <typename T>
LatDataT<T>& LatData::as_typed()
{
  static_assert(is_supported_element_by_lat_data<T>(),
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  LatDataT<T>* p = std::get_if<LatDataT<T>>(&data);
  if (nullptr == p) {
    throw LatDataRuntimeError(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <typename T>
const LatDataT<T>& LatData::as_typed() const
{
  static_assert(is_supported_element_by_lat_data<T>(),
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  const LatDataT<T>* p = std::get_if<LatDataT<T>>(&data);
  if (nullptr == p) {
    throw LatDataRuntimeError(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <typename T>
LatData LatData::from_typed(const LatDataT<T>& ld)
{
  static_assert(is_supported_element_by_lat_data<T>(),
                "LatData::from_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  if constexpr (is_supported_element_by_lat_data<T>()) {
    LatDataPayload payload(ld);
    return LatData(std::move(payload), element_to_data_type<T>());
  } else {
    return LatData();
  }
}

}  // namespace qlat
