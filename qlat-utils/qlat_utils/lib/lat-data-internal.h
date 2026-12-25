#pragma once

#include <qlat-utils/lat-data-func.h>

#include <cstdint>
#include <stdexcept>
#include <string>

namespace qlat
{  //

// Private error categories for the standard-exception contract.  The public
// headers intentionally expose only std::invalid_argument / std::runtime_error
// with a canonical "<PythonExceptionName>: <message>" tag.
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

// Internal LatData metadata/display helpers and `.lat` file-header constants.
LatDim read_lat_dim(const std::string& str);
LatInfo read_lat_info(const std::string& str);
std::string show(const LatDim& dim);
std::string show(const LatInfo& info);
#define QLAT_LAT_DATA_INTERNAL_HIDDEN __attribute__((visibility("hidden")))
QLAT_LAT_DATA_INTERNAL_HIDDEN extern const std::string lat_data_header;
// Recommended file extension ".lat"
QLAT_LAT_DATA_INTERNAL_HIDDEN extern const std::string lat_data_int_header;
// Recommended file extension ".lati"
QLAT_LAT_DATA_INTERNAL_HIDDEN extern const std::string lat_data_long_header;
// Recommended file extension ".latl"
QLAT_LAT_DATA_INTERNAL_HIDDEN extern const std::string lat_data_real_f_header;
// Recommended file extension ".latf"
QLAT_LAT_DATA_INTERNAL_HIDDEN extern const std::string lat_data_char_header;
// Recommended file extension ".latc"
#undef QLAT_LAT_DATA_INTERNAL_HIDDEN

// Explicit-instantiation control for the private LatData template
// implementation.
#define QLAT_LAT_DATA_EXTERN_TEMPLATE(T)                                      \
  extern template void lat_data_alloc<T>(LatDataT<T>&);                       \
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
QLAT_LAT_DATA_EXTERN_TEMPLATE(Char);

#undef QLAT_LAT_DATA_EXTERN_TEMPLATE

#define QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(T)                                 \
  extern template struct LatDataT<T>;                                          \
  extern template bool is_initialized<T>(const LatDataT<T>&);                  \
  extern template void clear<T>(LatDataT<T>&);                                 \
  extern template Long lat_data_size<T>(const LatDataT<T>&, const Int);        \
  extern template bool is_zero<T>(const LatDataT<T>&);                         \
  extern template Vector<T> get_data<T>(const LatDataT<T>&);                   \
  extern template void set_zero<T>(LatDataT<T>&);                              \
  extern template bool is_matching<T>(const LatDataT<T>&, const LatDataT<T>&); \
  extern template Vector<T> lat_data_get<T>(LatDataT<T>&);                     \
  extern template ConstVector<T> lat_data_get_const<T>(const LatDataT<T>&);    \
  extern template LatDataT<T>& LatData::as_typed<T>();                         \
  extern template const LatDataT<T>& LatData::as_typed<T>() const;             \
  extern template LatData LatData::from_typed<T>(const LatDataT<T>&)

QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(ComplexD);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(RealD);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(ComplexF);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(RealF);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(Long);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(Int);
QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE(Char);

#undef QLAT_LAT_DATA_MOVED_EXTERN_TEMPLATE

// MPI collective wire protocol (design r5 §7.3).
inline constexpr std::uint32_t LATDATA_MPI_DESCRIPTOR_VERSION = 1;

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

namespace detail
{  //

// LatData payloads are host-only and always live in Cpu storage.  These
// helpers inspect/convert a payload: a deep copy under LatData copy
// assignment always lands in Cpu storage (copying the host side of legacy
// Uvm/Both payloads and staging an Acc payload to Cpu).  There is no public
// LatData set_mem_type/get_mem_type.
__attribute__((visibility("hidden"))) bool lat_data_is_cpu(const LatData& ld);

__attribute__((visibility("hidden"))) LatData
lat_data_cpu_copy(const LatData& ld);

__attribute__((visibility("hidden"))) void lat_data_ensure_cpu(LatData& ld);

// Private canonical payload codec (little-endian row-major element bytes;
// complex elements are real then imaginary components).  These declarations
// live only in this non-installed header and have hidden visibility; public
// code uses save/load (and their .lat/MPI wire formats) instead.  Internal
// .lat/MPI/C++ codec implementations call these helpers directly.
__attribute__((visibility("hidden"))) std::string encode_payload(
    const LatData& ld);

__attribute__((visibility("hidden"))) LatData decode_payload(
    const LatInfo& info, const DataType dtype, const std::string& payload);

__attribute__((visibility("hidden"))) bool is_valid_utf8(
    const std::string& str) noexcept;

__attribute__((visibility("hidden"))) inline bool is_python_error_tag(
    const std::string& tag) noexcept
{
  return tag == "ValueError" or tag == "TypeError" or tag == "BufferError" or
         tag == "FileNotFoundError" or tag == "OSError" or
         tag == "RuntimeError";
}

__attribute__((visibility("hidden"))) inline std::string make_tagged_error(
    const std::string& tag, const std::string& message)
{
  std::string ret = tag;
  ret.append(": ");
  ret.append(message);
  return ret;
}

__attribute__((visibility("hidden"))) inline std::string error_tag_from_message(
    const std::string& message)
{
  const std::size_t sep = message.find(": ");
  if (sep == std::string::npos) {
    return std::string();
  }
  const std::string tag = message.substr(0, sep);
  return is_python_error_tag(tag) ? tag : std::string();
}

__attribute__((visibility("hidden"))) inline std::string
error_message_from_what(const std::string& what)
{
  const std::size_t sep = what.find(": ");
  if (sep == std::string::npos) {
    return what;
  }
  const std::string tag = what.substr(0, sep);
  return is_python_error_tag(tag) ? what.substr(sep + 2) : what;
}

__attribute__((visibility("hidden"))) inline bool error_tag_is_io(
    const std::string& tag) noexcept
{
  return tag == "FileNotFoundError" or tag == "OSError";
}

[[noreturn]] void throw_invalid(const LatDataErrorKind kind,
                                const std::string& msg);

[[noreturn]] void throw_runtime(const LatDataErrorKind kind,
                                const std::string& msg);

[[noreturn]] __attribute__((visibility("hidden"))) inline void
throw_runtime_tag(const std::string& tag, const std::string& msg)
{
  throw std::runtime_error(make_tagged_error(tag, msg));
}

std::string dtype_name_internal(const DataType dtype);

uint64_t element_byte_size(const DataType dtype);

int dtype_kind_rank(const DataType dtype);

const LatInfo& payload_info(const LatDataPayload& data);

uint64_t payload_res_size(const LatDataPayload& data);

bool check_dims_common(const LatInfo& dims, uint64_t& count,
                       uint64_t& total_labels,
                       std::string* error_message) noexcept;

bool check_payload_size_limits(const uint64_t logical_count,
                               const DataType dtype,
                               std::string* error_message) noexcept;

void write_lat_file(const std::string& path, const std::string& header,
                    const std::string& payload);

struct LatFileContent {
  std::string header;
  std::string payload;
};

LatFileContent build_lat_content(const LatData& ld);

LatData parse_lat_stream(QFile& qfile, const std::optional<DataType>& target);

}  // namespace detail

}  // namespace qlat
