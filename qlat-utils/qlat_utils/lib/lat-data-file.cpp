#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/qar.h>

#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "lat-data-internal.h"

namespace qlat
{  //

// `.lat` file-header constants (hidden; the `.lat` codec is their only user).
const std::string lat_data_header = "#!/usr/bin/env lat-io-glimpse\n";
// Recommended file extension ".lat"

const std::string lat_data_int_header = "#!/usr/bin/env lat-io-int-glimpse\n";
// Recommended file extension ".lati"

const std::string lat_data_long_header = "#!/usr/bin/env lat-io-long-glimpse\n";
// Recommended file extension ".latl"

const std::string lat_data_real_f_header =
    "#!/usr/bin/env lat-io-real-f-glimpse\n";
// Recommended file extension ".latf"

const std::string lat_data_char_header = "#!/usr/bin/env lat-io-char-glimpse\n";
// Recommended file extension ".latc"

namespace detail
{  //

namespace
{  //

// ---------------------------------------------------------------------------
// `.lat` wire-only conventions.  The hidden trailing `re-im` dimension
// and the RealD/RealF header families are private to this codec; the in-memory
// model stores logical metadata and ComplexD/ComplexF elements directly.

LatDim make_hidden_re_im_dim()
{
  return lat_dim_string("re-im", make_array<std::string>("re", "im"));
}

bool is_hidden_re_im_dim(const LatDim& dim) noexcept
{
  return dim.name == "re-im" and dim.size == 2 and dim.indices.size() == 2 and
         dim.indices[0] == "re" and dim.indices[1] == "im";
}

enum class LatHeaderKind {
  RealD,
  RealF,
  Int,
  Long,
  Char,
};

void set_error(std::string* error_message, const std::string& msg)
{
  if (error_message != nullptr) {
    *error_message = msg;
  }
}

bool check_wire_metadata(const LatInfo& wire_info, const DataType dtype,
                         std::string* error_message) noexcept
{
  if (not is_lat_data_dtype(dtype)) {
    set_error(error_message, "invalid dtype value");
    return false;
  }
  const bool is_complex = dtype_is_complex(dtype);
  LatInfo logical_info = wire_info;
  std::uint64_t hidden_labels = 0;
  if (is_complex) {
    if (wire_info.empty() or not is_hidden_re_im_dim(wire_info.back())) {
      set_error(error_message,
                "complex dtype requires the canonical trailing hidden re-im "
                "dimension");
      return false;
    }
    logical_info.pop_back();
    hidden_labels = 2;
  } else if (not wire_info.empty() and wire_info.back().name == "re-im") {
    set_error(error_message,
              "non-complex .lat metadata may not end with a re-im name");
    return false;
  }
  if ((std::uint64_t)logical_info.size() > (std::uint64_t)LATDATA_MAX_NDIM) {
    set_error(error_message, "logical ndim exceeds 32");
    return false;
  }
  std::uint64_t count = 1;
  std::uint64_t total_labels = 0;
  if (not check_dims_common(logical_info, count, total_labels, error_message)) {
    return false;
  }
  if (is_complex) {
    if (total_labels >
        (std::uint64_t)LATDATA_MAX_TOTAL_LABELS - hidden_labels) {
      set_error(error_message, "total labels exceed the limit of 4000000");
      return false;
    }
    total_labels += hidden_labels;
  }
  return check_payload_size_limits(count, dtype, error_message);
}

[[noreturn]] void throw_content(const std::string& message)
{
  throw_runtime(LatDataErrorKind::InvalidContent, ".lat content: " + message);
}

bool parse_uint64_strict(const std::string& digits, std::uint64_t& value)
{
  if (digits.empty()) {
    return false;
  }
  value = 0;
  for (size_t ii = 0; ii < digits.size(); ++ii) {
    const char c = digits[ii];
    if (c < '0' or c > '9') {
      return false;
    }
    const std::uint64_t digit = (std::uint64_t)(c - '0');
    if (value > (std::numeric_limits<std::uint64_t>::max() - digit) / 10) {
      return false;
    }
    value = value * 10 + digit;
  }
  return true;
}

std::string read_header_line(QFile& qfile, std::uint64_t& header_bytes)
{
  std::string line = qgetline(qfile);
  if (line.empty()) {
    throw_content("truncated or empty header");
  }
  header_bytes += (std::uint64_t)line.size();
  if (header_bytes > (std::uint64_t)LATDATA_MAX_HEADER_BYTES) {
    throw_content("header exceeds the 64 MiB limit");
  }
  return line;
}

LatDim parse_dim_line(const std::string& line)
{
  if (line.size() < 2 or line.back() != '\n') {
    throw_content("malformed dim line");
  }
  const size_t end = line.size() - 1;
  size_t pos = 0;
  LatDim dim;
  if (line[pos] != '"') {
    throw_content("malformed dim line");
  }
  pos += 1;
  const size_t name_start = pos;
  while (pos < end and line[pos] != '"') {
    pos += 1;
  }
  if (pos >= end) {
    throw_content("malformed dim line");
  }
  dim.name = line.substr(name_start, pos - name_start);
  pos += 1;
  if (dim.name.find('\0') != std::string::npos) {
    throw_content("metadata contains a NUL byte");
  }
  if (pos >= end or line[pos] != '[') {
    throw_content("malformed dim line");
  }
  pos += 1;
  const size_t size_start = pos;
  while (pos < end and line[pos] >= '0' and line[pos] <= '9') {
    pos += 1;
  }
  const std::string size_digits = line.substr(size_start, pos - size_start);
  std::uint64_t size_value = 0;
  if (not parse_uint64_strict(size_digits, size_value)) {
    throw_content("malformed dim size");
  }
  if (size_value > (std::uint64_t)LATDATA_MAX_DIM_SIZE) {
    throw_content("dim size exceeds 2^31-1");
  }
  if (pos >= end or line[pos] != ']') {
    throw_content("malformed dim line");
  }
  pos += 1;
  if (pos >= end or line[pos] != ':') {
    throw_content("malformed dim line");
  }
  pos += 1;
  dim.size = (Long)size_value;
  while (pos < end) {
    if (line[pos] != ' ') {
      throw_content("malformed labels");
    }
    pos += 1;
    if (pos >= end or line[pos] != '"') {
      throw_content("malformed labels");
    }
    pos += 1;
    const size_t label_start = pos;
    while (pos < end and line[pos] != '"') {
      pos += 1;
    }
    if (pos >= end) {
      throw_content("malformed labels");
    }
    std::string label = line.substr(label_start, pos - label_start);
    if (label.find('\0') != std::string::npos) {
      throw_content("metadata contains a NUL byte");
    }
    dim.indices.push_back(std::move(label));
    pos += 1;
  }
  return dim;
}

struct ParsedHeader {
  LatInfo wire_info;
  DataType dtype;
  std::uint64_t data_size;
  std::uint32_t crc;
};

LatHeaderKind header_kind_from_header(const std::string& header)
{
  if (header == lat_data_header) {
    return LatHeaderKind::RealD;
  } else if (header == lat_data_real_f_header) {
    return LatHeaderKind::RealF;
  } else if (header == lat_data_int_header) {
    return LatHeaderKind::Int;
  } else if (header == lat_data_long_header) {
    return LatHeaderKind::Long;
  } else if (header == lat_data_char_header) {
    return LatHeaderKind::Char;
  } else {
    throw_content("empty or unknown element-kind header");
  }
}

std::uint64_t parse_uint64_line(const std::string& line, const char* what)
{
  if (line.empty() or line.back() != '\n') {
    throw_content(std::string("malformed ") + what);
  }
  std::uint64_t value = 0;
  if (not parse_uint64_strict(line.substr(0, line.size() - 1), value)) {
    throw_content(std::string("malformed ") + what);
  }
  return value;
}

static std::uint32_t parse_crc_line(const std::string& line)
{
  static const char* prefix = "crc32: ";
  const size_t prefix_len = 7;
  if (line.size() != prefix_len + 8 + 1 or line.back() != '\n' or
      line.compare(0, prefix_len, prefix) != 0) {
    throw_content("malformed crc32 line");
  }
  std::uint32_t crc = 0;
  for (size_t ii = 0; ii < 8; ++ii) {
    const char c = line[prefix_len + ii];
    std::uint32_t digit = 0;
    if (c >= '0' and c <= '9') {
      digit = (std::uint32_t)(c - '0');
    } else if (c >= 'A' and c <= 'F') {
      digit = (std::uint32_t)(c - 'A' + 10);
    } else if (c >= 'a' and c <= 'f') {
      digit = (std::uint32_t)(c - 'a' + 10);
    } else {
      throw_content("malformed crc32 line");
    }
    crc = (crc << 4) | digit;
  }
  return crc;
}

ParsedHeader read_lat_header(QFile& qfile)
{
  ParsedHeader parsed;
  std::uint64_t header_bytes = 0;
  const std::string header = read_header_line(qfile, header_bytes);
  const LatHeaderKind kind = header_kind_from_header(header);
  std::string line = read_header_line(qfile, header_bytes);
  if (line != "data_size\n") {
    throw_content("missing data_size header line");
  }
  line = read_header_line(qfile, header_bytes);
  parsed.data_size = parse_uint64_line(line, "data_size value");
  line = read_header_line(qfile, header_bytes);
  if (line.size() < 8 or line.back() != '\n' or
      line.compare(0, 6, "ndim: ") != 0) {
    throw_content("malformed ndim header");
  }
  const std::string ndim_digits = line.substr(6, line.size() - 7);
  std::uint64_t ndim_value = 0;
  if (not parse_uint64_strict(ndim_digits, ndim_value)) {
    throw_content("malformed ndim header");
  }
  if (ndim_value > 33) {
    throw_content("ndim exceeds the limit of 32 logical dimensions");
  }
  parsed.wire_info.reserve((size_t)ndim_value);
  for (std::uint64_t ii = 0; ii < ndim_value; ++ii) {
    line = read_header_line(qfile, header_bytes);
    parsed.wire_info.push_back(parse_dim_line(line));
  }
  line = read_header_line(qfile, header_bytes);
  parsed.crc = parse_crc_line(line);
  line = read_header_line(qfile, header_bytes);
  if (line != "END_HEADER\n") {
    throw_content("missing END_HEADER");
  }
  const bool is_complex_capable =
      kind == LatHeaderKind::RealD or kind == LatHeaderKind::RealF;
  bool has_hidden = false;
  if (not parsed.wire_info.empty()) {
    const LatDim& last = parsed.wire_info.back();
    if (last.name == "re-im") {
      if (not is_hidden_re_im_dim(last)) {
        throw_content("ambiguous trailing re-im dimension");
      }
      if (not is_complex_capable) {
        throw_content("complex Int/Long element kind is invalid");
      }
      has_hidden = true;
    }
  }
  if (has_hidden) {
    if (kind == LatHeaderKind::RealD) {
      parsed.dtype = DataType::ComplexD;
    } else {
      parsed.dtype = DataType::ComplexF;
    }
  } else {
    if (kind == LatHeaderKind::RealD) {
      parsed.dtype = DataType::RealD;
    } else if (kind == LatHeaderKind::RealF) {
      parsed.dtype = DataType::RealF;
    } else if (kind == LatHeaderKind::Int) {
      parsed.dtype = DataType::Int;
    } else if (kind == LatHeaderKind::Char) {
      parsed.dtype = DataType::Char;
    } else {
      parsed.dtype = DataType::Long;
    }
  }
  std::string error_message;
  if (not check_wire_metadata(parsed.wire_info, parsed.dtype, &error_message)) {
    throw_content(error_message);
  }
  return parsed;
}

}  // namespace

LatData parse_lat_stream(QFile& qfile, const std::optional<DataType>& target)
{
  if (target.has_value() and not is_lat_data_dtype(*target)) {
    throw_invalid(LatDataErrorKind::InvalidDtype,
                  "load: invalid target dtype value.");
  }
  const ParsedHeader parsed = read_lat_header(qfile);
  const bool has_hidden = dtype_is_complex(parsed.dtype);
  LatInfo logical_wire = parsed.wire_info;
  if (has_hidden) {
    logical_wire.pop_back();
  }
  std::uint64_t count = 1;
  for (Long ii = 0; ii < (Long)logical_wire.size(); ++ii) {
    count *= (std::uint64_t)logical_wire[ii].size;
  }
  const std::uint64_t expected =
      count * (std::uint64_t)element_byte_size(parsed.dtype);
  if (parsed.data_size != expected) {
    throw_content(ssprintf("data_size %llu != expected %llu",
                           (unsigned long long)parsed.data_size,
                           (unsigned long long)expected));
  }
  const Long payload_len = (Long)parsed.data_size;
  std::string payload((size_t)payload_len, '\0');
  if (payload_len > 0) {
    const Long got = qfread(&payload[0], 1, payload_len, qfile);
    if (got != payload_len) {
      throw_content("truncated payload");
    }
  }
  const std::uint32_t computed =
      (std::uint32_t)crc32(payload.data(), payload_len);
  if (computed != parsed.crc) {
    throw_content("CRC mismatch");
  }
  LatData result = decode_payload(logical_wire, parsed.dtype, payload);
  if (target.has_value() and *target != parsed.dtype) {
    result = cast(result, *target, false);
  }
  return result;
}

LatFileContent build_lat_content(const LatData& ld)
{
  const DataType dtype = ld.dtype;
  if (not is_lat_data_dtype(dtype)) {
    throw_invalid(LatDataErrorKind::InvalidDtype, "save: invalid dtype value.");
  }
  const LatInfo logical = ld.info();
  const std::string error_message = check_consistency(logical, dtype);
  if (not error_message.empty()) {
    throw_invalid(LatDataErrorKind::InvalidMetadata, "save: " + error_message);
  }
  const bool is_complex = dtype_is_complex(dtype);
  if (not is_complex and not logical.empty() and
      logical.back().name == "re-im") {
    throw_invalid(
        LatDataErrorKind::InvalidMetadata,
        "save: non-complex object may not end with a public dim named re-im.");
  }
  for (Long ii = 0; ii < (Long)logical.size(); ++ii) {
    const LatDim& dim = logical[ii];
    if (dim.name.find('"') != std::string::npos or
        dim.name.find('\n') != std::string::npos or
        dim.name.find('\0') != std::string::npos) {
      throw_invalid(LatDataErrorKind::InvalidMetadata,
                    "save: dimension name is not representable in .lat text.");
    }
    for (Long jj = 0; jj < (Long)dim.indices.size(); ++jj) {
      const std::string& label = dim.indices[jj];
      if (label.find('"') != std::string::npos or
          label.find('\n') != std::string::npos or
          label.find('\0') != std::string::npos) {
        throw_invalid(
            LatDataErrorKind::InvalidMetadata,
            "save: dimension label is not representable in .lat text.");
      }
    }
  }
  LatInfo wire_info = logical;
  if (is_complex) {
    wire_info.push_back(make_hidden_re_im_dim());
  }
  std::string wire_error;
  if (not check_wire_metadata(wire_info, dtype, &wire_error)) {
    throw_invalid(LatDataErrorKind::InvalidMetadata, "save: " + wire_error);
  }
  const std::string payload = encode_payload(ld);
  std::string element_header;
  if (dtype == DataType::ComplexD or dtype == DataType::RealD) {
    element_header = lat_data_header;
  } else if (dtype == DataType::ComplexF or dtype == DataType::RealF) {
    element_header = lat_data_real_f_header;
  } else if (dtype == DataType::Int) {
    element_header = lat_data_int_header;
  } else if (dtype == DataType::Char) {
    element_header = lat_data_char_header;
  } else {
    element_header = lat_data_long_header;
  }
  std::string metadata = ssprintf("ndim: %ld\n", (Long)wire_info.size());
  for (Long ii = 0; ii < (Long)wire_info.size(); ++ii) {
    const LatDim& dim = wire_info[ii];
    metadata += "\"" + dim.name + "\"[" + ssprintf("%ld", dim.size) + "]:";
    for (Long jj = 0; jj < (Long)dim.indices.size(); ++jj) {
      metadata += " \"" + dim.indices[jj] + "\"";
    }
    metadata += "\n";
  }
  const std::uint32_t crc =
      (std::uint32_t)crc32(payload.data(), (Long)payload.size());
  LatFileContent ret;
  ret.header = element_header +
               ssprintf("data_size\n%ld\n", (Long)payload.size()) + metadata +
               ssprintf("crc32: %08X\n", (unsigned)crc) + "END_HEADER\n";
  if ((uint64_t)ret.header.size() > (uint64_t)LATDATA_MAX_HEADER_BYTES) {
    throw_invalid(LatDataErrorKind::InvalidMetadata,
                  "save: .lat header exceeds the 64 MiB limit.");
  }
  ret.payload = payload;
  return ret;
}

}  // namespace detail

void LatData::save(const std::string& path) const
{
  if (get_id_node() == 0) {
    save_node(path);
  }
}

void LatData::save_node(const std::string& path) const
{
  const detail::LatFileContent content = detail::build_lat_content(*this);
  detail::write_lat_file(path, content.header, content.payload);
}

std::string LatData::save_str() const
{
  const detail::LatFileContent content = detail::build_lat_content(*this);
  return content.header + content.payload;
}

void LatData::load(QFile& qfile, const std::optional<DataType> target)
{
  if (qfile.null()) {
    detail::throw_runtime(LatDataErrorKind::IoError, "load: QFile is null.");
  }
  LatData result = detail::parse_lat_stream(qfile, target);
  *this = std::move(result);
}

void LatData::load_node(const std::string& path,
                        const std::optional<DataType> target)
{
  QFile qfile = qfopen(path, QFileMode::Read);
  if (qfile.null()) {
    detail::throw_runtime(LatDataErrorKind::FileNotFound,
                          "load_node: failed to open '" + path + "'.");
  }
  try {
    load(qfile, target);
  } catch (...) {
    qfclose(qfile);
    throw;
  }
  qfclose(qfile);
}

void LatData::load_str(std::string& content,
                       const std::optional<DataType> target)
{
  QFile qfile =
      qfopen(QFileType::String, "/ load LatData /", QFileMode::Read, content);
  if (qfile.null()) {
    detail::throw_runtime(LatDataErrorKind::IoError,
                          "load_str: failed to open a string QFile.");
  }
  try {
    load(qfile, target);
  } catch (...) {
    qfclose(qfile);
    throw;
  }
  qfclose(qfile);
}

void lat_data_save_info(const std::string& path, const LatData& ld)
{
  ld.save(path);
}

}  // namespace qlat
