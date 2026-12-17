#pragma once

#include <qlat-utils/lat-data-func.h>

#include <cstdint>
#include <string>

namespace qlat
{  //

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

namespace latdata
{  //

bool is_valid_utf8(const std::string& str) noexcept;

namespace detail
{  //

[[noreturn]] void throw_invalid(const LatDataErrorKind kind,
                                const std::string& msg);

[[noreturn]] void throw_runtime(const LatDataErrorKind kind,
                                const std::string& msg);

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

void write_legacy_file(const std::string& path, const std::string& header,
                       const std::string& payload);

struct LegacyContent {
  std::string header;
  std::string payload;
};

LegacyContent build_legacy_content(const LatData& ld);

LatData parse_legacy_stream(QFile& qfile,
                            const std::optional<DataType>& target);

}  // namespace detail

}  // namespace latdata

}  // namespace qlat
