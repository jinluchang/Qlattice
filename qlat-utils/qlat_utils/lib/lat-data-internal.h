#pragma once

#include <qlat-utils/lat-data.h>

#include <string>

namespace qlat
{  //

namespace latdata
{  //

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
