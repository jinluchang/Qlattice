#include <qlat-utils/data-view.h>
#include <qlat-utils/lat-data-func.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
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

// Fixed-size MPI descriptor/error-status helpers (design r5 §7.3).

// Frozen LatData MPI wire dtype codes.  These are historical on-wire bytes and
// are deliberately independent of DataType enum ordering/values.  Measured from
// the pre-decoupling implementation where the wire byte was the DataType enum
// value: ComplexD=1, RealD=2, ComplexF=3, RealF=4, Long=5, Int=6, Char=13.
// 0 is the "no dtype"/"no target" descriptor sentinel.  Do not renumber; the
// .lat textual headers and field/QAR formats are separate frozen mappings.
constexpr std::uint8_t lat_data_mpi_wire_code(const DataType dtype) noexcept
{
  switch (dtype) {
    case DataType::ComplexD:
      return 1;
    case DataType::RealD:
      return 2;
    case DataType::ComplexF:
      return 3;
    case DataType::RealF:
      return 4;
    case DataType::Long:
      return 5;
    case DataType::Int:
      return 6;
    case DataType::Char:
      return 13;
    case DataType::None:
    default:
      return 0;
  }
}

constexpr DataType lat_data_mpi_wire_dtype(const std::uint8_t code) noexcept
{
  switch (code) {
    case 0:
      return DataType::None;
    case 1:
      return DataType::ComplexD;
    case 2:
      return DataType::RealD;
    case 3:
      return DataType::ComplexF;
    case 4:
      return DataType::RealF;
    case 5:
      return DataType::Long;
    case 6:
      return DataType::Int;
    case 13:
      return DataType::Char;
    default:
      return DataType::None;
  }
}

int mpi_status_priority(const std::uint32_t status) noexcept
{
  switch (status) {
    case 4:
      return 6;  // file I/O
    case 3:
      return 5;  // invalid file/content
    case 1:
      return 4;  // invalid local request/root
    case 2:
      return 3;  // live target view
    case 6:
      return 2;  // illegal explicit conversion
    case 5:
      return 1;  // inter-rank disagreement
    default:
      return 0;
  }
}

const char* mpi_status_tag(const std::uint32_t status) noexcept
{
  switch (status) {
    case 1:
      return "ValueError";
    case 2:
      return "BufferError";
    case 3:
      return "ValueError";
    case 4:
      // FileNotFoundError is an OSError; the collective keeps this fixed tag
      // so every rank maps the same category.
      return "FileNotFoundError";
    case 5:
      return "RuntimeError";
    case 6:
      return "TypeError";
    default:
      return "RuntimeError";
  }
}

std::string mpi_status_default_message(const std::uint32_t status)
{
  switch (status) {
    case 1:
      return "collective: invalid local request or root.";
    case 2:
      return "collective: target has a live view.";
    case 3:
      return "collective: invalid .lat content.";
    case 4:
      return "collective: missing or unreadable .lat file.";
    case 5:
      return "collective: inter-rank disagreement.";
    case 6:
      return "collective: illegal explicit dtype conversion.";
    default:
      return "collective: failed.";
  }
}

[[noreturn]] void throw_collective_status(const std::uint32_t status,
                                          const std::string& message)
{
  detail::throw_runtime_tag(
      mpi_status_tag(status),
      message.empty() ? mpi_status_default_message(status) : message);
}

struct LocalError {
  std::uint32_t status = 0;
  std::string message;
};

void set_local_error(LocalError& error, std::uint32_t status,
                     const std::string& message)
{
  if (status == 0) {
    return;
  }
  if (status > 6) {
    status = 1;
  }
  if (error.status == 0 or
      mpi_status_priority(status) > mpi_status_priority(error.status)) {
    error.status = status;
    error.message = message;
  }
}

void set_descriptor_error(LatDataMpiDescriptor& desc, const LocalError& error)
{
  desc.status = error.status;
  desc.error_msg_len =
      error.message.size() >
              (std::size_t)std::numeric_limits<std::uint32_t>::max()
          ? std::numeric_limits<std::uint32_t>::max()
          : (std::uint32_t)error.message.size();
}

void append_u32_le(std::string& out, const std::uint32_t value)
{
  out.push_back((char)(std::uint8_t)(value & 0xffu));
  out.push_back((char)(std::uint8_t)((value >> 8u) & 0xffu));
  out.push_back((char)(std::uint8_t)((value >> 16u) & 0xffu));
  out.push_back((char)(std::uint8_t)((value >> 24u) & 0xffu));
}

void append_u64_le(std::string& out, const std::uint64_t value)
{
  append_u32_le(out, (std::uint32_t)(value & 0xffffffffu));
  append_u32_le(out, (std::uint32_t)((value >> 32u) & 0xffffffffu));
}

bool read_u8(const std::string& blob, std::size_t& pos, std::uint8_t& value)
{
  if (pos >= blob.size()) {
    return false;
  }
  value = (std::uint8_t)blob[pos];
  pos += 1;
  return true;
}

bool read_u32_le(const std::string& blob, std::size_t& pos,
                 std::uint32_t& value)
{
  if (pos > blob.size() or blob.size() - pos < 4) {
    return false;
  }
  value = ((std::uint32_t)(std::uint8_t)blob[pos + 0]) |
          ((std::uint32_t)(std::uint8_t)blob[pos + 1] << 8u) |
          ((std::uint32_t)(std::uint8_t)blob[pos + 2] << 16u) |
          ((std::uint32_t)(std::uint8_t)blob[pos + 3] << 24u);
  pos += 4;
  return true;
}

bool read_u64_le(const std::string& blob, std::size_t& pos,
                 std::uint64_t& value)
{
  std::uint32_t lo = 0;
  std::uint32_t hi = 0;
  if (not read_u32_le(blob, pos, lo) or not read_u32_le(blob, pos, hi)) {
    return false;
  }
  value = ((std::uint64_t)hi << 32u) | (std::uint64_t)lo;
  return true;
}

std::uint32_t blob_crc(const std::string& blob)
{
  if (blob.empty()) {
    return 0;
  }
  return (std::uint32_t)crc32(blob.data(), (Long)blob.size());
}

std::uint64_t expected_payload_bytes(const LatInfo& info, const DataType dtype)
{
  std::uint64_t count = 1;
  for (std::size_t ii = 0; ii < info.size(); ++ii) {
    count *= (std::uint64_t)info[ii].size;
  }
  return count * (std::uint64_t)detail::element_byte_size(dtype);
}

std::string encode_metadata_blob(const LatInfo& info, const DataType dtype)
{
  if (not is_lat_data_dtype(dtype)) {
    detail::throw_invalid(LatDataErrorKind::InvalidDtype,
                          "MPI metadata: invalid dtype value.");
  }
  const std::string error = check_consistency(info, dtype);
  if (not error.empty()) {
    detail::throw_invalid(LatDataErrorKind::InvalidMetadata,
                          "MPI metadata: " + error);
  }
  std::string blob;
  blob.reserve(5 + 4 * info.size());
  blob.push_back((char)lat_data_mpi_wire_code(dtype));
  append_u32_le(blob, (std::uint32_t)info.size());
  for (std::size_t ii = 0; ii < info.size(); ++ii) {
    const LatDim& dim = info[ii];
    append_u32_le(blob, (std::uint32_t)dim.name.size());
    blob.append(dim.name);
    append_u64_le(blob, (std::uint64_t)dim.size);
    append_u32_le(blob, (std::uint32_t)dim.indices.size());
    for (std::size_t jj = 0; jj < dim.indices.size(); ++jj) {
      const std::string& label = dim.indices[jj];
      append_u32_le(blob, (std::uint32_t)label.size());
      blob.append(label);
    }
  }
  return blob;
}

bool decode_metadata_blob(const std::string& blob, LatInfo& info,
                          DataType& dtype, std::string& error)
{
  info.clear();
  std::size_t pos = 0;
  std::uint8_t dtype_code = 0;
  if (not read_u8(blob, pos, dtype_code)) {
    error = "missing dtype";
    return false;
  }
  const DataType wire_dtype = lat_data_mpi_wire_dtype(dtype_code);
  if (wire_dtype == DataType::None or not is_lat_data_dtype(wire_dtype)) {
    error = "invalid dtype";
    return false;
  }
  dtype = wire_dtype;
  std::uint32_t ndim = 0;
  if (not read_u32_le(blob, pos, ndim)) {
    error = "missing ndim";
    return false;
  }
  if ((std::uint64_t)ndim > (std::uint64_t)LATDATA_MAX_NDIM) {
    error = "ndim exceeds 32";
    return false;
  }
  info.reserve((std::size_t)ndim);
  std::uint64_t total_labels = 0;
  for (std::uint32_t ii = 0; ii < ndim; ++ii) {
    std::uint32_t name_len = 0;
    if (not read_u32_le(blob, pos, name_len)) {
      error = "missing dimension name length";
      return false;
    }
    if ((std::uint64_t)name_len > (std::uint64_t)LATDATA_MAX_DIM_NAME_BYTES) {
      error = "dimension name exceeds 1024 UTF-8 bytes";
      return false;
    }
    if ((std::uint64_t)name_len > (std::uint64_t)(blob.size() - pos)) {
      error = "truncated dimension name";
      return false;
    }
    std::string name;
    name.assign(blob.data() + pos, (std::size_t)name_len);
    pos += (std::size_t)name_len;
    std::uint64_t size = 0;
    if (not read_u64_le(blob, pos, size)) {
      error = "missing dimension size";
      return false;
    }
    if (size > (std::uint64_t)LATDATA_MAX_DIM_SIZE) {
      error = "dimension size exceeds 2^31-1";
      return false;
    }
    std::uint32_t nlabels = 0;
    if (not read_u32_le(blob, pos, nlabels)) {
      error = "missing label count";
      return false;
    }
    if ((std::uint64_t)nlabels > (std::uint64_t)LATDATA_MAX_LABELS_PER_DIM) {
      error = "labels count exceeds 1000000";
      return false;
    }
    if ((std::uint64_t)nlabels > size) {
      error = "labels count exceeds dimension size";
      return false;
    }
    if ((std::uint64_t)nlabels >
        (std::uint64_t)LATDATA_MAX_TOTAL_LABELS - total_labels) {
      error = "total labels exceed the limit of 4000000";
      return false;
    }
    total_labels += (std::uint64_t)nlabels;
    if ((std::uint64_t)nlabels > (std::uint64_t)(blob.size() - pos) / 4u) {
      error = "truncated labels";
      return false;
    }
    std::vector<std::string> labels;
    labels.reserve((std::size_t)nlabels);
    for (std::uint32_t jj = 0; jj < nlabels; ++jj) {
      std::uint32_t label_len = 0;
      if (not read_u32_le(blob, pos, label_len)) {
        error = "missing label length";
        return false;
      }
      if ((std::uint64_t)label_len > (std::uint64_t)LATDATA_MAX_LABEL_BYTES) {
        error = "label exceeds 1024 UTF-8 bytes";
        return false;
      }
      if ((std::uint64_t)label_len > (std::uint64_t)(blob.size() - pos)) {
        error = "truncated label";
        return false;
      }
      std::string label;
      label.assign(blob.data() + pos, (std::size_t)label_len);
      pos += (std::size_t)label_len;
      labels.push_back(std::move(label));
    }
    LatDim dim;
    dim.name = std::move(name);
    dim.size = (Long)size;
    dim.indices = std::move(labels);
    info.push_back(std::move(dim));
  }
  if (pos != blob.size()) {
    error = "trailing bytes after metadata blob";
    return false;
  }
  const std::string check_error = check_consistency(info, dtype);
  if (not check_error.empty()) {
    error = check_error;
    info.clear();
    return false;
  }
  return true;
}

std::vector<LatDataMpiDescriptor> gather_descriptors(
    const LatDataMpiDescriptor& local)
{
  const Int num_node = get_num_node();
  if (num_node < 1) {
    throw_collective_status(5, "MPI descriptor Allgather: invalid num_node.");
  }
  std::vector<LatDataMpiDescriptor> descs((std::size_t)num_node);
  const Int rc = allgather_byte_vec(descs.data(), &local,
                                    (Long)sizeof(LatDataMpiDescriptor));
  if (rc != 0) {
    throw_collective_status(5, "MPI descriptor Allgather failed.");
  }
  for (std::size_t ii = 0; ii < descs.size(); ++ii) {
    if (descs[ii].descriptor_version != LATDATA_MPI_DESCRIPTOR_VERSION) {
      throw_collective_status(5, "MPI descriptor version mismatch.");
    }
  }
  return descs;
}

struct SelectedLocalError {
  bool found = false;
  Int rank = -1;
  std::uint32_t status = 0;
};

SelectedLocalError select_local_errors(
    const std::vector<LatDataMpiDescriptor>& descs)
{
  SelectedLocalError best;
  for (std::size_t ii = 0; ii < descs.size(); ++ii) {
    const std::uint32_t status = descs[ii].status;
    if (status == 0) {
      continue;
    }
    const Int rank = (Int)ii;
    if (not best.found or
        mpi_status_priority(status) > mpi_status_priority(best.status) or
        (mpi_status_priority(status) == mpi_status_priority(best.status) and
         rank < best.rank)) {
      best.found = true;
      best.rank = rank;
      best.status = status;
    }
  }
  return best;
}

[[noreturn]] void raise_local_selection(
    const std::vector<LatDataMpiDescriptor>& descs,
    const SelectedLocalError& selected, const std::string& local_message)
{
  if (not selected.found) {
    throw_collective_status(5, "collective: no local error selected.");
  }
  const LatDataMpiDescriptor& desc = descs[(std::size_t)selected.rank];
  std::string message;
  if (desc.error_msg_len > 0) {
    if ((std::uint64_t)desc.error_msg_len >
        (std::uint64_t)LATDATA_MAX_HEADER_BYTES) {
      throw_collective_status(5, "collective: error detail is too large.");
    }
    message.resize((std::size_t)desc.error_msg_len, '\0');
    if (selected.rank == get_id_node()) {
      const std::size_t ncopy = std::min(message.size(), local_message.size());
      if (ncopy > 0) {
        std::copy_n(local_message.begin(), ncopy, message.begin());
      }
    }
    const Int rc =
        bcast_byte_vec(&message[0], (Long)message.size(), selected.rank);
    if (rc != 0) {
      throw_collective_status(5, "collective: error detail Bcast failed.");
    }
    while (not message.empty() and message.back() == '\0') {
      message.pop_back();
    }
    if (message.empty()) {
      message = mpi_status_default_message(selected.status);
    }
  } else {
    message = mpi_status_default_message(selected.status);
  }
  throw_collective_status(selected.status, message);
}

void reduce_payload_in_work(LatData& work)
{
  const DataType dtype = work.dtype;
  if (not is_lat_data_dtype(dtype)) {
    throw_collective_status(5, "glb_sum: invalid local dtype.");
  }
  DataView view = work.view();
  const Long nbytes = (Long)(view.element_count * view.itemsize);
  if (nbytes == 0) {
    return;
  }
  if (view.data_mut == nullptr) {
    throw_collective_status(5, "glb_sum: payload is not CPU-accessible.");
  }
  Int rc = 0;
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::RealD:
      rc = glb_sum_real_d_vec(view.data_mut, nbytes);
      break;
    case DataType::ComplexF:
    case DataType::RealF:
      rc = glb_sum_real_f_vec(view.data_mut, nbytes);
      break;
    case DataType::Int:
      rc = glb_sum_int_vec(view.data_mut, nbytes);
      break;
    case DataType::Long:
      rc = glb_sum_long_vec(view.data_mut, nbytes);
      break;
    case DataType::Char:
      rc = glb_sum_byte_vec(view.data_mut, nbytes);
      break;
    case DataType::None:
      break;
  }
  if (rc != 0) {
    throw_collective_status(5, "glb_sum: payload Allreduce failed.");
  }
}

struct GlbSumResult {
  LatInfo info;
  DataType dtype = DataType::ComplexD;
  std::string payload;
};

GlbSumResult collective_glb_sum_core(const LatData& ld,
                                     const bool keep_local_labels)
{
  const Int id = get_id_node();
  LocalError local_error;
  LatDataMpiDescriptor desc{};
  desc.descriptor_version = LATDATA_MPI_DESCRIPTOR_VERSION;
  const DataType dtype = ld.dtype;
  LatInfo local_info;
  std::string local_metadata;
  std::string local_payload;
  try {
    if (not is_lat_data_dtype(dtype)) {
      set_local_error(local_error, 1, "glb_sum: invalid local dtype.");
    } else {
      local_info = ld.info();
      local_metadata = encode_metadata_blob(local_info, dtype);
      if (local_metadata.size() >
          (std::size_t)std::numeric_limits<std::uint32_t>::max()) {
        set_local_error(local_error, 1,
                        "glb_sum: metadata blob exceeds 32-bit length.");
      } else {
        local_payload = detail::encode_payload(ld);
        if ((std::uint64_t)local_payload.size() !=
            expected_payload_bytes(local_info, dtype)) {
          set_local_error(local_error, 1,
                          "glb_sum: local payload disagrees with metadata.");
        }
      }
    }
  } catch (const std::exception& e) {
    set_local_error(local_error, 1,
                    std::string("glb_sum: invalid local data: ") +
                        detail::error_message_from_what(e.what()));
  } catch (...) {
    set_local_error(local_error, 1, "glb_sum: invalid local data.");
  }
  desc.dtype = is_lat_data_dtype(dtype) ? lat_data_mpi_wire_code(dtype) : 0;
  desc.ndim = (std::uint32_t)local_info.size();
  desc.payload_len = (std::uint64_t)local_payload.size();
  desc.metadata_len =
      local_metadata.size() >
              (std::size_t)std::numeric_limits<std::uint32_t>::max()
          ? 0u
          : (std::uint32_t)local_metadata.size();
  desc.metadata_crc = blob_crc(local_metadata);
  set_descriptor_error(desc, local_error);
  //
  const std::vector<LatDataMpiDescriptor> descs = gather_descriptors(desc);
  const SelectedLocalError selected = select_local_errors(descs);
  if (selected.found) {
    raise_local_selection(descs, selected, local_error.message);
  }
  const DataType agreed_dtype = lat_data_mpi_wire_dtype(descs[0].dtype);
  if (not is_lat_data_dtype(agreed_dtype)) {
    throw_collective_status(3, "glb_sum: root dtype is invalid.");
  }
  for (std::size_t ii = 1; ii < descs.size(); ++ii) {
    if (descs[ii].dtype != descs[0].dtype or descs[ii].ndim != descs[0].ndim) {
      throw_collective_status(5,
                              "glb_sum: dtype or ndim differs across ranks.");
    }
  }
  // Phase 2: exchange logical metadata; labels are deliberately ignored.
  const std::size_t num_node = descs.size();
  std::vector<Long> recv_sizes(num_node);
  std::uint64_t total = 0;
  for (std::size_t ii = 0; ii < num_node; ++ii) {
    const Long len = (Long)descs[ii].metadata_len;
    if (len <= 0) {
      throw_collective_status(3, "glb_sum: invalid metadata length.");
    }
    if ((std::uint64_t)len > std::numeric_limits<std::size_t>::max() - total) {
      throw_collective_status(5, "glb_sum: metadata sizes overflow.");
    }
    recv_sizes[ii] = len;
    total += (std::uint64_t)len;
  }
  std::vector<char> recv((std::size_t)total, '\0');
  const Int rc =
      allgatherv_byte_vec(recv.data(), local_metadata.data(),
                          (Long)local_metadata.size(), recv_sizes.data());
  if (rc != 0) {
    throw_collective_status(5, "glb_sum: metadata Allgatherv failed.");
  }
  std::vector<LatInfo> infos(num_node);
  std::size_t offset = 0;
  for (std::size_t ii = 0; ii < num_node; ++ii) {
    const std::size_t len = (std::size_t)recv_sizes[ii];
    if (offset > recv.size() or len > recv.size() - offset) {
      throw_collective_status(5, "glb_sum: metadata receive overflow.");
    }
    std::string segment(recv.data() + offset, len);
    offset += len;
    if (blob_crc(segment) != descs[ii].metadata_crc) {
      throw_collective_status(5, "glb_sum: metadata CRC mismatch.");
    }
    LatInfo info;
    DataType blob_dtype = DataType::ComplexD;
    std::string error;
    if (not decode_metadata_blob(segment, info, blob_dtype, error)) {
      throw_collective_status(3, "glb_sum: invalid metadata blob: " + error);
    }
    if (lat_data_mpi_wire_code(blob_dtype) != descs[ii].dtype or
        (std::uint64_t) info.size() != (std::uint64_t)descs[ii].ndim) {
      throw_collective_status(
          5, "glb_sum: metadata blob disagrees with descriptor.");
    }
    infos[ii] = std::move(info);
  }
  for (std::size_t ii = 1; ii < num_node; ++ii) {
    if (infos[ii].size() != infos[0].size()) {
      throw_collective_status(
          5, "glb_sum: logical names or sizes differ across ranks.");
    }
    for (std::size_t jj = 0; jj < infos[0].size(); ++jj) {
      if (infos[ii][jj].name != infos[0][jj].name or
          infos[ii][jj].size != infos[0][jj].size) {
        throw_collective_status(
            5, "glb_sum: logical names or sizes differ across ranks.");
      }
    }
  }
  const std::uint64_t expected = expected_payload_bytes(infos[0], agreed_dtype);
  for (std::size_t ii = 0; ii < num_node; ++ii) {
    if (descs[ii].payload_len != expected) {
      throw_collective_status(
          3, "glb_sum: payload length disagrees with logical metadata.");
    }
  }
  // Phase 3: one dtype-appropriate bulk Allreduce of the payload.
  // LatData copy construction shares the typed vector payload; use the deep
  // copy assignment so the Allreduce works on an independent payload and
  // never mutates a const caller (or any alias of ld).
  LatData work;
  work = ld;
  reduce_payload_in_work(work);
  GlbSumResult result;
  result.dtype = agreed_dtype;
  result.info = keep_local_labels ? infos[(std::size_t)id] : infos[0];
  result.payload = detail::encode_payload(work);
  if ((std::uint64_t)result.payload.size() != expected) {
    throw_collective_status(
        3, "glb_sum: reduced payload length disagrees with metadata.");
  }
  return result;
}

}  // namespace

// ----------------------------

static void bcast_core(LatData& ld, const Int root);

static void load_core(LatData& ld, const std::string& path,
                      const std::optional<DataType> target);

Int bcast(LatData& ld, const Int root)
{
  bcast_core(ld, root);
  return 0;
}

LatData glb_sum(const LatData& ld)
{
  const GlbSumResult result = collective_glb_sum_core(ld, false);
  return detail::decode_payload(result.info, result.dtype, result.payload);
}

Int glb_sum_in_place(LatData& ld)
{
  const GlbSumResult result = collective_glb_sum_core(ld, true);
  LatData decoded =
      detail::decode_payload(result.info, result.dtype, result.payload);
  if (ld.dtype != decoded.dtype) {
    detail::throw_runtime(
        LatDataErrorKind::InvalidState,
        "glb_sum_in_place: reduced dtype changed unexpectedly.");
  }
  // LatData is host-only Cpu; convert a legacy non-Cpu payload first (a live
  // host view blocks the conversion with a tagged BufferError).
  detail::lat_data_ensure_cpu(ld);
  DataView dst = ld.view();
  const DataView src = decoded.view();
  const std::size_t dst_bytes = dst.element_count * dst.itemsize;
  const std::size_t src_bytes = src.element_count * src.itemsize;
  if (dst_bytes != src_bytes) {
    detail::throw_runtime(
        LatDataErrorKind::InvalidState,
        "glb_sum_in_place: reduced payload size changed unexpectedly.");
  }
  if (dst_bytes > 0) {
    if (dst.data_mut == nullptr or src.data == nullptr) {
      detail::throw_runtime(
          LatDataErrorKind::InvalidState,
          "glb_sum_in_place: reduced payload changed unexpectedly.");
    }
    std::memcpy(dst.data_mut, src.data, dst_bytes);
  }
  return 0;
}

void LatData::load(const std::string& path,
                   const std::optional<DataType> target)
{
  load_core(*this, path, target);
}

static void load_core(LatData& ld, const std::string& path,
                      const std::optional<DataType> target)
{
  const Int id = get_id_node();
  LocalError local_error;
  const bool target_valid =
      (not target.has_value()) or is_lat_data_dtype(*target);
  const std::uint8_t target_code =
      target_valid and target.has_value() ? lat_data_mpi_wire_code(*target) : 0;
  if (not target_valid) {
    set_local_error(local_error, 1, "load: invalid target dtype.");
  }
  LatDataMpiDescriptor desc{};
  desc.descriptor_version = LATDATA_MPI_DESCRIPTOR_VERSION;
  desc.root = 0;
  desc.target_dtype = target_code;
  std::string source_metadata;
  std::string source_payload;
  bool have_source = false;
  if (id == 0) {
    LatData source;
    try {
      source.load_node(path, std::nullopt);
      have_source = true;
    } catch (const std::invalid_argument& e) {
      set_local_error(local_error, 3,
                      detail::error_message_from_what(e.what()));
    } catch (const std::runtime_error& e) {
      const std::string what = e.what();
      const std::string tag = detail::error_tag_from_message(what);
      const std::uint32_t status = detail::error_tag_is_io(tag) ? 4 : 3;
      set_local_error(local_error, status,
                      detail::error_message_from_what(what));
    } catch (const std::exception& e) {
      set_local_error(local_error, 3, e.what());
    } catch (...) {
      set_local_error(local_error, 3, "load: failed to read .lat file.");
    }
    if (have_source) {
      try {
        const DataType dtype = source.dtype;
        const LatInfo info = source.info();
        source_metadata = encode_metadata_blob(info, dtype);
        source_payload = detail::encode_payload(source);
        if (source_metadata.size() >
            (std::size_t)std::numeric_limits<std::uint32_t>::max()) {
          set_local_error(local_error, 3,
                          "load: source metadata exceeds 32-bit length.");
        } else if ((std::uint64_t)source_payload.size() !=
                   expected_payload_bytes(info, dtype)) {
          set_local_error(
              local_error, 3,
              "load: source payload disagrees with its logical metadata.");
        } else {
          desc.dtype = lat_data_mpi_wire_code(dtype);
          desc.ndim = (std::uint32_t)info.size();
          desc.payload_len = (std::uint64_t)source_payload.size();
          desc.metadata_len = (std::uint32_t)source_metadata.size();
          desc.metadata_crc = blob_crc(source_metadata);
        }
      } catch (const std::exception& e) {
        set_local_error(local_error, 3,
                        std::string("load: failed to encode source data: ") +
                            detail::error_message_from_what(e.what()));
        have_source = false;
      } catch (...) {
        set_local_error(local_error, 3, "load: failed to encode source data.");
        have_source = false;
      }
    }
  } else {
    try {
      const DataType dtype = ld.dtype;
      const LatInfo info = ld.info();
      const std::string metadata = encode_metadata_blob(info, dtype);
      if (metadata.size() >
          (std::size_t)std::numeric_limits<std::uint32_t>::max()) {
        set_local_error(local_error, 1,
                        "load: local metadata exceeds 32-bit length.");
      } else {
        desc.dtype = lat_data_mpi_wire_code(dtype);
        desc.ndim = (std::uint32_t)info.size();
        desc.payload_len = expected_payload_bytes(info, dtype);
        desc.metadata_len = (std::uint32_t)metadata.size();
        desc.metadata_crc = blob_crc(metadata);
      }
    } catch (const std::exception& e) {
      set_local_error(local_error, 1,
                      std::string("load: invalid local data: ") +
                          detail::error_message_from_what(e.what()));
    } catch (...) {
      set_local_error(local_error, 1, "load: invalid local data.");
    }
  }
  set_descriptor_error(desc, local_error);
  const std::vector<LatDataMpiDescriptor> descs = gather_descriptors(desc);
  const SelectedLocalError selected = select_local_errors(descs);
  if (selected.found) {
    raise_local_selection(descs, selected, local_error.message);
  }
  const DataType root_dtype = lat_data_mpi_wire_dtype(descs[0].dtype);
  if (not is_lat_data_dtype(root_dtype) or (id == 0 and not have_source)) {
    throw_collective_status(3, "load: root source data is invalid.");
  }
  bool same_target = true;
  for (std::size_t ii = 1; ii < descs.size(); ++ii) {
    if (descs[ii].target_dtype != descs[0].target_dtype) {
      same_target = false;
    }
  }
  bool illegal_conversion = false;
  for (std::size_t ii = 0; ii < descs.size(); ++ii) {
    const std::uint8_t code = descs[ii].target_dtype;
    if (code != 0) {
      const DataType target_dtype = lat_data_mpi_wire_dtype(code);
      if (target_dtype == DataType::None or
          not is_lat_data_dtype(target_dtype) or
          not can_cast(root_dtype, target_dtype, false)) {
        illegal_conversion = true;
      }
    }
  }
  if (illegal_conversion) {
    throw_collective_status(
        6, "load: illegal explicit dtype conversion under same_kind.");
  }
  if (not same_target) {
    throw_collective_status(5,
                            "load: target dtype requests differ across ranks.");
  }
  const std::uint32_t metadata_len = descs[0].metadata_len;
  if (metadata_len == 0) {
    throw_collective_status(3, "load: root metadata is empty.");
  }
  std::string root_metadata;
  if (id == 0) {
    root_metadata = std::move(source_metadata);
  } else {
    root_metadata.resize((std::size_t)metadata_len, '\0');
  }
  const Int rc_meta = bcast_byte_vec(&root_metadata[0], (Long)metadata_len, 0);
  if (rc_meta != 0) {
    throw_collective_status(5, "load: metadata Bcast failed.");
  }
  if (blob_crc(root_metadata) != descs[0].metadata_crc) {
    throw_collective_status(3, "load: root metadata CRC mismatch.");
  }
  LatInfo info;
  DataType blob_dtype = DataType::ComplexD;
  std::string decode_error;
  if (not decode_metadata_blob(root_metadata, info, blob_dtype, decode_error)) {
    throw_collective_status(3, "load: invalid root metadata: " + decode_error);
  }
  if (lat_data_mpi_wire_code(blob_dtype) != descs[0].dtype or
      (std::uint64_t) info.size() != (std::uint64_t)descs[0].ndim) {
    throw_collective_status(
        3, "load: root metadata blob disagrees with descriptor.");
  }
  const std::uint64_t expected = expected_payload_bytes(info, blob_dtype);
  if (descs[0].payload_len != expected) {
    throw_collective_status(
        3, "load: root payload length disagrees with metadata.");
  }
  std::string payload;
  if (id == 0) {
    payload = std::move(source_payload);
  } else {
    payload.resize((std::size_t)expected, '\0');
  }
  if (expected > 0) {
    const Int rc_payload = bcast_byte_vec(&payload[0], (Long)payload.size(), 0);
    if (rc_payload != 0) {
      throw_collective_status(5, "load: payload Bcast failed.");
    }
  }
  LatData decoded;
  try {
    decoded = detail::decode_payload(info, blob_dtype, payload);
  } catch (const std::exception& e) {
    throw_collective_status(3, std::string("load: invalid payload: ") +
                                   detail::error_message_from_what(e.what()));
  } catch (...) {
    throw_collective_status(3, "load: invalid payload.");
  }
  const std::uint8_t target_code_final = descs[0].target_dtype;
  if (target_code_final != 0) {
    const DataType target_dtype_final =
        lat_data_mpi_wire_dtype(target_code_final);
    if (target_dtype_final != blob_dtype) {
      try {
        decoded = cast(decoded, target_dtype_final, false);
      } catch (const std::exception& e) {
        throw_collective_status(6,
                                std::string("load: dtype conversion failed: ") +
                                    detail::error_message_from_what(e.what()));
      } catch (...) {
        throw_collective_status(6, "load: dtype conversion failed.");
      }
    }
  }
  ld = std::move(decoded);
}

static void bcast_core(LatData& ld, const Int root)
{
  const Int id = get_id_node();
  LocalError local_error;
  const bool root_valid = root >= 0 and root < get_num_node();
  if (not root_valid) {
    set_local_error(local_error, 1, "bcast: root is outside [0, num_node).");
  }
  LatDataMpiDescriptor desc{};
  desc.descriptor_version = LATDATA_MPI_DESCRIPTOR_VERSION;
  desc.root = root_valid ? (std::uint32_t)root : 0u;
  desc.target_dtype = 0;
  const DataType dtype = ld.dtype;
  LatInfo info;
  std::string metadata;
  std::uint64_t expected = 0;
  try {
    if (not is_lat_data_dtype(dtype)) {
      set_local_error(local_error, 1, "bcast: invalid local dtype.");
    } else {
      info = ld.info();
      metadata = encode_metadata_blob(info, dtype);
      expected = expected_payload_bytes(info, dtype);
      if (metadata.size() >
          (std::size_t)std::numeric_limits<std::uint32_t>::max()) {
        set_local_error(local_error, 1,
                        "bcast: metadata blob exceeds 32-bit length.");
      }
    }
  } catch (const std::exception& e) {
    set_local_error(local_error, 1,
                    std::string("bcast: invalid local data: ") +
                        detail::error_message_from_what(e.what()));
  } catch (...) {
    set_local_error(local_error, 1, "bcast: invalid local data.");
  }
  desc.dtype = is_lat_data_dtype(dtype) ? lat_data_mpi_wire_code(dtype) : 0;
  desc.ndim = (std::uint32_t)info.size();
  desc.payload_len = expected;
  desc.metadata_len =
      metadata.size() > (std::size_t)std::numeric_limits<std::uint32_t>::max()
          ? 0u
          : (std::uint32_t)metadata.size();
  desc.metadata_crc = blob_crc(metadata);
  std::string root_payload;
  const bool local_root_candidate = root_valid and root == id;
  if (local_root_candidate and local_error.status == 0) {
    try {
      root_payload = detail::encode_payload(ld);
      if ((std::uint64_t)root_payload.size() != expected) {
        set_local_error(
            local_error, 1,
            "bcast: root payload length disagrees with its metadata.");
      }
    } catch (const std::exception& e) {
      set_local_error(local_error, 1,
                      std::string("bcast: invalid root data: ") +
                          detail::error_message_from_what(e.what()));
    } catch (...) {
      set_local_error(local_error, 1, "bcast: invalid root data.");
    }
  }
  set_descriptor_error(desc, local_error);
  const std::vector<LatDataMpiDescriptor> descs = gather_descriptors(desc);
  const SelectedLocalError selected = select_local_errors(descs);
  if (selected.found) {
    raise_local_selection(descs, selected, local_error.message);
  }
  const std::uint32_t root_code = descs[0].root;
  for (std::size_t ii = 1; ii < descs.size(); ++ii) {
    if (descs[ii].root != root_code) {
      throw_collective_status(5, "bcast: root argument differs across ranks.");
    }
  }
  if ((Int)root_code >= get_num_node()) {
    throw_collective_status(1, "bcast: invalid root argument.");
  }
  const Int src_root = (Int)root_code;
  const LatDataMpiDescriptor& root_desc = descs[(std::size_t)src_root];
  if (lat_data_mpi_wire_dtype(root_desc.dtype) == DataType::None or
      not is_lat_data_dtype(lat_data_mpi_wire_dtype(root_desc.dtype))) {
    throw_collective_status(3, "bcast: root dtype is invalid.");
  }
  const std::uint32_t metadata_len = root_desc.metadata_len;
  if (metadata_len == 0) {
    throw_collective_status(3, "bcast: root metadata is empty.");
  }
  std::string root_metadata;
  if (id == src_root) {
    root_metadata = std::move(metadata);
  } else {
    root_metadata.resize((std::size_t)metadata_len, '\0');
  }
  const Int rc_meta =
      bcast_byte_vec(&root_metadata[0], (Long)metadata_len, src_root);
  if (rc_meta != 0) {
    throw_collective_status(5, "bcast: metadata Bcast failed.");
  }
  if (blob_crc(root_metadata) != root_desc.metadata_crc) {
    throw_collective_status(3, "bcast: root metadata CRC mismatch.");
  }
  LatInfo info_dec;
  DataType blob_dtype = DataType::ComplexD;
  std::string decode_error;
  if (not decode_metadata_blob(root_metadata, info_dec, blob_dtype,
                               decode_error)) {
    throw_collective_status(3, "bcast: invalid root metadata: " + decode_error);
  }
  if (lat_data_mpi_wire_code(blob_dtype) != root_desc.dtype or
      (std::uint64_t) info_dec.size() != (std::uint64_t)root_desc.ndim) {
    throw_collective_status(
        3, "bcast: root metadata blob disagrees with descriptor.");
  }
  expected = expected_payload_bytes(info_dec, blob_dtype);
  if (root_desc.payload_len != expected) {
    throw_collective_status(
        3, "bcast: root payload length disagrees with metadata.");
  }
  std::string payload;
  if (id == src_root) {
    payload = std::move(root_payload);
  } else {
    payload.resize((std::size_t)expected, '\0');
  }
  if (expected > 0) {
    const Int rc_payload =
        bcast_byte_vec(&payload[0], (Long)payload.size(), src_root);
    if (rc_payload != 0) {
      throw_collective_status(5, "bcast: payload Bcast failed.");
    }
  }
  if (id != src_root) {
    try {
      LatData decoded = detail::decode_payload(info_dec, blob_dtype, payload);
      ld = std::move(decoded);
    } catch (const std::exception& e) {
      throw_collective_status(3, std::string("bcast: invalid payload: ") +
                                     detail::error_message_from_what(e.what()));
    } catch (...) {
      throw_collective_status(3, "bcast: invalid payload.");
    }
  } else {
    // Keep the root result in host-only Cpu storage as well.
    detail::lat_data_ensure_cpu(ld);
  }
}

void API lat_data_load_sync_node(LatData& ld, const std::string& path,
                                 const std::optional<DataType> target)
{
  ld.load(path, target);
}

LatData API lat_data_load_sync_node(const std::string& path,
                                    const std::optional<DataType> target)
{
  LatData ld;
  ld.load(path, target);
  return ld;
}

}  // namespace qlat
