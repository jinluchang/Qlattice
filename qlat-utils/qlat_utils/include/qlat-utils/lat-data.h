#pragma once

#include <qlat-utils/crc32.h>
#include <qlat-utils/data-type.h>
#include <qlat-utils/data-view.h>
#include <qlat-utils/mpi-auto.h>
#include <qlat-utils/qar.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/utils-io.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>
#include <stdint.h>
#include <zlib.h>

#include <cassert>
#include <cstdint>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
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

struct API LatDim {
  std::string name;
  Long size;                         // size of this dimension
  std::vector<std::string> indices;  // indices names
                                     // (default: "-1", "-2", "-3", ...)
                                     // If indices.size() < size then example
                                     // will be indices[0], indices[1], "-3",
                                     // "-4", ... Duplicate labels are allowed
                                     // in the metadata, but lat_dim_idx
                                     // rejects ambiguous lookups.
  //
  LatDim() { size = 0; }
};

typedef std::vector<LatDim> LatInfo;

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

template <class VecS>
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

template <class VecS>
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

template <class T>
struct API LatDataT {
  LatInfo info;
  std::vector<T> res;
  //
  LatDataT() { init(); }
  //
  void init()
  {
    clear(info);
    clear(res);
    res.resize(1);
    res[0] = T(0);
  }
  //
  Int ndim() const { return info.size(); }
  T* data() { return res.data(); }
  const T* data() const { return res.data(); }
};

// ------------------------------------------

template <class T>
bool is_initialized(const LatDataT<T>& ld)
{
  return ld.res.size() > 0;
}

template <class T>
void clear(LatDataT<T>& ld)
{
  ld.init();
}

template <class T>
Long lat_data_size(const LatDataT<T>& ld, const Int level = 0)
{
  return lat_info_size(ld.info, level);
}

template <class T>
void lat_data_alloc(LatDataT<T>& ld)
{
  ld.res.resize(lat_data_size(ld));
}

template <class T>
bool is_zero(const LatDataT<T>& ld)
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

template <class T>
Vector<T> get_data(const LatDataT<T>& ld)
{
  return get_data(ld.res);
}

template <class T, class VecS>
Long lat_data_offset(const LatDataT<T>& ld, const VecS& idx)
// will return offset at the level the idx specify
// VecS can be std::vector<std::string> or std::vector<Long>
// or can be array of certain length
{
  return lat_info_offset(ld.info, idx);
}

template <class T>
void set_zero(LatDataT<T>& ld)
{
  memset(ld.res.data(), 0, ld.res.size() * sizeof(T));
}

template <class T>
bool is_matching(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  return ld1.res.size() == ld2.res.size() and ld1.info == ld2.info;
}

template <class T, class VecS>
Vector<T> lat_data_get(LatDataT<T>& ld, const VecS& idx)
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  Vector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <class T, class VecS>
Vector<T> lat_data_get_const(const LatDataT<T>& ld, const VecS& idx)
// Be cautious about the const property
// 改不改靠自觉
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  Vector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <class T>
Vector<T> lat_data_get(LatDataT<T>& ld)
{
  array<Int, 0> idx;
  return lat_data_get(ld, idx);
}

template <class T>
Vector<T> lat_data_get_const(const LatDataT<T>& ld)
// Be cautious about the const property
// 改不改靠自觉
{
  array<Int, 0> idx;
  return lat_data_get_const(ld, idx);
}

template <class T>
Int glb_sum(LatDataT<T>& ld)
{
  return glb_sum_vec(get_data(ld.res));
}

template <class T>
Int bcast(LatDataT<T>& ld, const Int root)
{
  TIMER("bcast(ld,root)");
  if (1 == get_num_node()) {
    return 0;
  }
  Int ret = 0;
  std::string info_str;
  if (get_id_node() == root) {
    info_str = show(ld.info);
  }
  ret = bcast_val(info_str, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    Qassert((Long)ld.res.size() == lat_data_size(ld));
  } else {
    ld.info = read_lat_info(info_str);
    lat_data_alloc(ld);
  }
  ret = bcast_val(ld.res, root);
  return ret;
}

// ------------------------------------------
// Element-tagged containers.  `LatDataT<T>` is the canonical C++ container;
// the six supported element tags are whitelisted by `LatDataElementTraits`.
// There are no separate concrete container structs.

namespace latdata
{  //

template <class T>
struct LatDataElementTraits : std::false_type {
};

template <>
struct LatDataElementTraits<ComplexD> : std::true_type {
  static constexpr DataType dtype = DataType::ComplexD;
};

template <>
struct LatDataElementTraits<RealD> : std::true_type {
  static constexpr DataType dtype = DataType::RealD;
};

template <>
struct LatDataElementTraits<ComplexF> : std::true_type {
  static constexpr DataType dtype = DataType::ComplexF;
};

template <>
struct LatDataElementTraits<RealF> : std::true_type {
  static constexpr DataType dtype = DataType::RealF;
};

template <>
struct LatDataElementTraits<Int> : std::true_type {
  static constexpr DataType dtype = DataType::Int;
};

template <>
struct LatDataElementTraits<Long> : std::true_type {
  static constexpr DataType dtype = DataType::Long;
};

}  // namespace latdata

// ------------------------------------------
// Element-typed display, norm and arithmetic.

template <class T>
std::string show(const LatDataT<T>& ld)
{
  std::ostringstream out;
  const LatInfo& info = ld.info;
  const Long ndim = (Long)info.size();
  out << "# ";
  for (Long a = 0; a < ndim; ++a) {
    if (0 == a) {
      out << ssprintf("%10s ", info[a].name.c_str());
    } else {
      out << ssprintf("%12s ", info[a].name.c_str());
    }
  }
  if constexpr (is_complex<T>()) {
    out << ssprintf("%24s %24s\n", "RE-VALUE", "IM-VALUE");
  } else {
    out << ssprintf("%24s\n", "VALUE");
  }
  std::vector<Long> idx(info.size(), 0);
  const Long size = lat_data_size(ld);
  for (Long k = 0; k < size; ++k) {
    for (Long a = 0; a < ndim; ++a) {
      out << ssprintf("%12s ", idx_name(info[a], idx[a]).c_str());
    }
    const T& value = ld.res[lat_data_offset(ld, idx)];
    if constexpr (is_complex<T>()) {
      out << ssprintf("%24.17E %24.17E\n", (double)value.real(),
                      (double)value.imag());
    } else if constexpr (std::is_integral<T>::value) {
      out << ssprintf("%24ld\n", (long)value);
    } else {
      out << ssprintf("%24.17E\n", (double)value);
    }
    if (ndim > 0) {
      idx[(size_t)(ndim - 1)] += 1;
      for (Long a = ndim - 1; a > 0; --a) {
        if (idx[(size_t)a] == info[(size_t)a].size) {
          idx[(size_t)a] = 0;
          idx[(size_t)(a - 1)] += 1;
        }
      }
    }
  }
  return out.str();
}

template <class T>
void print(const LatDataT<T>& ld)
{
  const LatInfo& info = ld.info;
  display(ssprintf("%s", show(info).c_str()));
  std::vector<Long> idx(info.size(), 0);
  const Long size = lat_data_size(ld);
  for (Long k = 0; k < size; ++k) {
    for (Long a = 0; a < (Long)info.size(); ++a) {
      display(ssprintf("%s[%8s] ", info[(size_t)a].name.c_str(),
                       idx_name(info[(size_t)a], idx[(size_t)a]).c_str()));
    }
    const T& value = ld.res[lat_data_offset(ld, idx)];
    if constexpr (is_complex<T>()) {
      display(ssprintf("(%24.17E %24.17E)\n", (double)value.real(),
                       (double)value.imag()));
    } else if constexpr (std::is_integral<T>::value) {
      display(ssprintf("%24ld\n", (long)value));
    } else {
      display(ssprintf("%24.17E\n", (double)value));
    }
    if (not info.empty()) {
      idx.back() += 1;
      for (Long a = (Long)info.size() - 1; a > 0; --a) {
        if (idx[(size_t)a] == info[(size_t)a].size) {
          idx[(size_t)a] = 0;
          idx[(size_t)(a - 1)] += 1;
        }
      }
    }
  }
}

template <class T>
RealD qnorm(const LatDataT<T>& ld)
{
  RealD sum = 0.0;
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    sum += qnorm(ld.res[(size_t)i]);
  }
  return sum;
}

template <class T>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const RealD factor)
{
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= factor;
  }
  return ld;
}

template <class T>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const ComplexD& factor)
{
  static_assert(is_complex<T>(),
                "complex factor requires a complex element type");
  const T c_factor = static_cast<T>(factor);
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= c_factor;
  }
  return ld;
}

template <class T>
LatDataT<T> operator*(const LatDataT<T>& ld, const RealD factor)
{
  LatDataT<T> ret;
  ret.info = ld.info;
  ret.res = ld.res;
  for (Long i = 0; i < (Long)ret.res.size(); ++i) {
    ret.res[(size_t)i] *= factor;
  }
  return ret;
}

template <class T>
LatDataT<T> operator*(const RealD factor, const LatDataT<T>& ld)
{
  return ld * factor;
}

template <class T>
LatDataT<T> operator*(const LatDataT<T>& ld, const ComplexD& factor)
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

template <class T>
LatDataT<T> operator*(const ComplexD& factor, const LatDataT<T>& ld)
{
  return ld * factor;
}

template <class T>
const LatDataT<T>& operator+=(LatDataT<T>& ld, const LatDataT<T>& ld1)
{
  if (is_zero(ld)) {
    ld.info = ld1.info;
    ld.res = ld1.res;
  } else {
    if (not is_matching(ld, ld1)) {
      displayln("operator+=(ld,ld1): ld.info: " + show(ld.info));
      displayln("operator+=(ld,ld1): ld1.info: " + show(ld1.info));
      Qassert(false);
    }
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] += ld1.res[(size_t)i];
    }
  }
  return ld;
}

template <class T>
const LatDataT<T>& operator-=(LatDataT<T>& ld, const LatDataT<T>& ld1)
{
  if (is_zero(ld)) {
    ld.info = ld1.info;
    lat_data_alloc(ld);
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] = -ld1.res[(size_t)i];
    }
  } else {
    if (not is_matching(ld, ld1)) {
      displayln("operator-=(ld,ld1): ld.info: " + show(ld.info));
      displayln("operator-=(ld,ld1): ld1.info: " + show(ld1.info));
      Qassert(false);
    }
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] -= ld1.res[(size_t)i];
    }
  }
  return ld;
}

template <class T>
LatDataT<T> operator+(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret += ld2;
  return ret;
}

template <class T>
LatDataT<T> operator-(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret -= ld2;
  return ret;
}

template <class T>
LatDataT<T> operator-(const LatDataT<T>& ld)
{
  LatDataT<T> ret;
  ret -= ld;
  return ret;
}

// ------------------------------------------
// LatData: C++17 type-erased handle over the six element-tagged containers.
// The handle carries the authoritative six-way dtype (DataType, defined in
// <qlat-utils/data-type.h>, included above) and the canonical element payload
// (complex elements stored as ComplexD/ComplexF).  All file I/O goes through
// this handle.

using LatDataPayload =
    std::variant<LatDataT<ComplexD>, LatDataT<RealD>, LatDataT<ComplexF>,
                 LatDataT<RealF>, LatDataT<Long>, LatDataT<Int>>;

enum class LatDataCastMode : std::uint8_t {
  SameKind = 0,
  Unsafe = 1,
};

// MPI collective wire protocol (design r5 §7.3).
inline constexpr std::uint32_t LATDATA_MPI_DESCRIPTOR_VERSION = 1;

enum class LatDataMpiStatus : std::uint32_t {
  Ok = 0,
  InvalidRequest = 1,
  LiveView = 2,
  InvalidContent = 3,
  FileError = 4,
  Disagreement = 5,
  InvalidCast = 6,
};

struct LatDataMpiDescriptor {
  std::uint32_t descriptor_version;
  std::uint32_t status;
  std::uint32_t error_msg_len;
  std::uint8_t dtype;
  std::uint32_t ndim;
  std::uint32_t root;
  std::uint8_t target_dtype;
  std::uint64_t payload_len;
  std::uint32_t metadata_len;
  std::uint32_t metadata_crc;
};

// Shared metadata/shape limits (design r5 §5.4).
inline constexpr Long LATDATA_MAX_NDIM = 32;
inline constexpr Long LATDATA_MAX_DIM_NAME_BYTES = 1024;
inline constexpr Long LATDATA_MAX_LABEL_BYTES = 1024;
inline constexpr Long LATDATA_MAX_LABELS_PER_DIM = 1000000;
inline constexpr Long LATDATA_MAX_TOTAL_LABELS = 4000000;
inline constexpr Long LATDATA_MAX_DIM_SIZE = 2147483647;
inline constexpr Long LATDATA_MAX_HEADER_BYTES = 64 * 1024 * 1024;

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

class API LatDataInvalidArgument : public std::invalid_argument
{
 public:
  LatDataInvalidArgument(const LatDataErrorKind kind, const std::string& msg)
      : std::invalid_argument(msg), kind_(kind)
  {
  }
  LatDataErrorKind kind() const noexcept { return kind_; }

 private:
  LatDataErrorKind kind_;
};

class API LatDataRuntimeError : public std::runtime_error
{
 public:
  LatDataRuntimeError(const LatDataErrorKind kind, const std::string& msg)
      : std::runtime_error(msg), kind_(kind)
  {
  }
  LatDataErrorKind kind() const noexcept { return kind_; }
  //
 private:
  LatDataErrorKind kind_;
};

// Collective failures carry the protocol status code for Cython mapping; the
// public C++ type remains std::runtime_error (LatDataRuntimeError).
class API LatDataCollectiveError : public LatDataRuntimeError
{
 public:
  LatDataCollectiveError(const LatDataErrorKind kind,
                         const std::uint32_t status, const std::string& msg)
      : LatDataRuntimeError(kind, msg), status_(status)
  {
  }
  std::uint32_t status() const noexcept { return status_; }

 private:
  std::uint32_t status_;
};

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
API bool is_valid_utf8(const std::string& str) noexcept;
//
// Validate logical metadata and shape limits.  There is no hidden trailing
// `re-im` dimension in the in-memory representation; the legacy `.lat` codec
// owns that wire-only convention.  Error details, if requested, explain which
// limit or field failed.
API bool check_logical_metadata(const LatInfo& info, const DataType dtype,
                                std::string* error_message = nullptr) noexcept;
//
}  // namespace latdata

class API LatData
{
  LatDataPayload data_;
  DataType dtype_;
  //
  struct RawTag {
  };
  //
  LatData(const RawTag&, LatDataPayload&& data, const DataType dtype);
  //
  static LatDataPayload make_scalar_payload(const DataType dtype);
  //
  static void validate_payload(const LatDataPayload& data,
                               const DataType dtype);
  //
 public:
  LatData();  // shape-() scalar ComplexD, one zero logical element
  //
  explicit LatData(const DataType dtype);  // shape-() scalar of dtype
  //
  LatData(const LatData& other);
  //
  LatData(LatData&& other) noexcept;
  //
  LatData& operator=(const LatData& other);
  //
  LatData& operator=(LatData&& other) noexcept;
  //
  ~LatData() = default;
  //
  // Bridge from an element-tagged container.  T is one of the whitelisted
  // element types (ComplexD, RealD, ComplexF, RealF, Long, Int); it determines
  // the dtype, so no dtype argument is needed.  Logical metadata and the
  // shape/payload invariants are validated.
  template <class T>
  static LatData from_typed(const LatDataT<T>& ld);
  //
  DataType dtype() const;
  //
  bool is_scalar() const;
  //
  bool is_empty() const;
  //
  bool is_complex() const;
  //
  LatInfo info() const;
  //
  // Non-owning runtime-typed view of the payload.  The owning LatData must
  // outlive the view; the view carries no lifetime guard.
  DataView view();
  //
  DataView view() const;
  //
  // View-safe metadata replacement: changes only info/names/labels and
  // preserves the existing payload storage (and thus live raw views).  The
  // new metadata must keep the current dtype, dimensions, and dimension sizes.
  void set_info_in_place(const LatInfo& info);
  //
  // Direct element-tagged access to the active container.  T is the element
  // type; a mismatch throws LatDataRuntimeError(WrongElementKind).
  template <class T>
  LatDataT<T>& as_typed();
  //
  template <class T>
  const LatDataT<T>& as_typed() const;
  //
  // Legacy .lat serialization; no state/dtype/magic/trailer fields in the
  // file.  save() writes on node 0 only; save_node() is local.
  void save(const std::string& path) const;
  //
  void save_node(const std::string& path) const;
  //
  std::string save_str() const;
  //
  // Collective load (definition provided by P1-03).
  void load(const std::string& path,
            const std::optional<DataType> target = std::nullopt);
  //
  // Local load variants.
  void load_node(const std::string& path,
                 const std::optional<DataType> target = std::nullopt);
  //
  void load_str(std::string& content,
                const std::optional<DataType> target = std::nullopt);
  //
  void load(QFile& qfile, const std::optional<DataType> target = std::nullopt);
  //
  // Collective operations (definitions provided by P1-03).
  void bcast(Int root);
  //
  void glb_sum_in_place();
  //
  LatData glb_sum() const;
};

template <class T>
LatDataT<T>& LatData::as_typed()
{
  static_assert(latdata::LatDataElementTraits<T>::value,
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  LatDataT<T>* p = std::get_if<LatDataT<T>>(&data_);
  if (nullptr == p) {
    throw LatDataRuntimeError(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <class T>
const LatDataT<T>& LatData::as_typed() const
{
  static_assert(latdata::LatDataElementTraits<T>::value,
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  const LatDataT<T>* p = std::get_if<LatDataT<T>>(&data_);
  if (nullptr == p) {
    throw LatDataRuntimeError(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <class T>
LatData LatData::from_typed(const LatDataT<T>& ld)
{
  static_assert(latdata::LatDataElementTraits<T>::value,
                "LatData::from_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  if constexpr (latdata::LatDataElementTraits<T>::value) {
    LatDataPayload payload(ld);
    return LatData(RawTag{}, std::move(payload),
                   latdata::LatDataElementTraits<T>::dtype);
  } else {
    return LatData();
  }
}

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

}  // namespace qlat
