#include <qlat-utils/data-view.h>
#include <qlat-utils/lat-data.h>
#include <qlat-utils/qar.h>
#include <qlat-utils/qendian.h>
#include <qlat-utils/utils-io.h>
#include <qlat/field-meta.h>
#include <qlat/field-ops.h>
#include <qlat/field-shuffle.h>
#include <qlat/field.h>
#include <qlat/selected-field.h>

#include <algorithm>
#include <cstring>
#include <sstream>
#include <stdexcept>

#include "field-raw-io.h"

namespace qlat
{  //

// Non-template declarations of existing qlat parameters (defined in lib/*.cpp).
API Int& dist_write_par_limit();
API Int& dist_read_par_limit();
API Int& get_force_field_write_sizeof_M();
API Int& get_incorrect_field_read_sizeof_M();
API bool& is_checksum_mismatch();

std::string make_selected_field_header(const Geometry& geo, Int multiplicity,
                                       const Int sizeof_M, const crc32_t crc32);
Long read_selected_geo_info(Coordinate& total_site, Int& multiplicity,
                            Int& sizeof_M, crc32_t& crc,
                            const std::string& path);

namespace
{  //

[[noreturn]] void raw_throw_error(const std::string& message)
{
  throw std::runtime_error("RuntimeError: " + message);
}

[[noreturn]] void raw_throw_value(const std::string& message)
{
  throw std::invalid_argument("ValueError: " + message);
}

// Host staging for the type-erased field handles.  File IO/archive helpers
// are host operations:
// - read-only inputs are read through HostFieldRead (Acc is staged into an
//   owned Cpu copy; Both is read on its host side after sync_to_cpu; the
//   source is never changed),
// - in-place targets are written through with_host_field (the target keeps
//   its memory type: Both syncs back to Acc, Acc stages a Cpu copy and copies
//   the payload back, Cpu/Uvm/Comm run directly),
// - freshly created/loaded fields are Cpu.

template <typename Fn>
void raw_with_host_field(Field& f, Fn&& fn)
{
  std::visit([&](auto& x) { with_host_field(x, fn); }, f.data);
}

template <typename Fn>
void raw_with_host_field(SelectedField& sf, Fn&& fn)
{
  std::visit([&](auto& x) { with_host_field(x, fn); }, sf.data);
}

template <typename T>
std::vector<char> raw_field_like_bytes(const T& f)
// Owned bytes from a host-accessible view of a FieldT/SelectedFieldT;
// read-only source left untouched.
{
  if (not is_initialized(f)) {
    return {};
  }
  HostFieldRead<T> host(f);
  const T& c = host.get();
  const Long n = c.field.data_size();
  std::vector<char> ret((size_t)n);
  if (n > 0) {
    std::memcpy(ret.data(), c.field.data(), (size_t)n);
  }
  return ret;
}

template <typename T>
std::vector<char> raw_points_like_bytes(const T& sp)
// Owned bytes from a host-accessible view of a SelectedPointsT; read-only
// source left untouched.
{
  if (not is_initialized(sp)) {
    return {};
  }
  HostFieldRead<T> host(sp);
  const T& c = host.get();
  const Long n = c.points.data_size();
  std::vector<char> ret((size_t)n);
  if (n > 0) {
    std::memcpy(ret.data(), c.points.data(), (size_t)n);
  }
  return ret;
}

inline MemType raw_host_dest_mem_type(const MemType target)
// In-place IO/archive destination: keep an explicit Acc/Both target label;
// Cpu and legacy Uvm/Comm targets resolve to Cpu so no Uvm/Comm storage is
// created for loaded or returned payloads.
{
  if (target == MemType::Acc or target == MemType::Both) {
    return target;
  }
  return MemType::Cpu;
}

void raw_choose_endian(const FieldEndian endian, const bool stored_big,
                       bool& do_swap)
{
  switch (endian) {
    case FieldEndian::Auto:
      do_swap = true;
      return;
    case FieldEndian::Native:
      do_swap = false;
      return;
    case FieldEndian::Little:
      do_swap = true;
      return;
    case FieldEndian::Big:
      do_swap = true;
      return;
  }
  raw_throw_value("field_io: invalid endian selector");
}

bool raw_endian_is_big(const FieldEndian endian)
{
  if (endian == FieldEndian::Auto) {
    return true;  // local/archive caller chooses stored_big separately
  }
  if (endian == FieldEndian::Big) {
    return true;
  }
  return false;
}

Coordinate raw_get_default_serial_new_size_node(const Geometry& geo,
                                                const Int max_num_ = 0)
{
  const Int num_node = geo.geon.num_node;
  const Int max_num =
      (max_num_ <= 0) or (max_num_ > num_node) ? num_node : max_num_;
  const Coordinate total_site = geo.total_site();
  Coordinate new_size_node = Coordinate(1, 1, 1, total_site[3]);
  while (max_num < new_size_node[3]) {
    if (new_size_node[3] % 2 == 0) {
      new_size_node[3] /= 2;
    } else if (new_size_node[3] % 3 == 0) {
      new_size_node[3] /= 3;
    } else if (new_size_node[3] % 5 == 0) {
      new_size_node[3] /= 5;
    } else if (new_size_node[3] % 7 == 0) {
      new_size_node[3] /= 7;
    } else if (new_size_node[3] % 11 == 0) {
      new_size_node[3] /= 11;
    } else if (new_size_node[3] % 13 == 0) {
      new_size_node[3] /= 13;
    } else {
      new_size_node[3] = 1;
    }
  }
  qassert(total_site % new_size_node == Coordinate());
  return new_size_node;
}

std::string raw_make_field_header(const Geometry& geo, const Int multiplicity,
                                  const Int sizeof_M, const crc32_t crc32)
{
  const Coordinate total_site = geo.total_site();
  std::ostringstream out;
  out << "BEGIN_FIELD_HEADER" << std::endl;
  out << "field_version = 1.0" << std::endl;
  out << "total_site[0] = " << total_site[0] << std::endl;
  out << "total_site[1] = " << total_site[1] << std::endl;
  out << "total_site[2] = " << total_site[2] << std::endl;
  out << "total_site[3] = " << total_site[3] << std::endl;
  out << "multiplicity = " << multiplicity << std::endl;
  out << "sizeof(M) = " << sizeof_M << std::endl;
  out << ssprintf("field_crc32 = %08X", crc32) << std::endl;
  out << "END_HEADER" << std::endl;
  return out.str();
}

void raw_shuffle_comm(std::vector<char>& recv_buffer,
                      const std::vector<char>& send_buffer,
                      const ShuffleCommPlan& scp, const Long block_bytes)
{
  SYNC_NODE();
  const Int mpi_tag = 4;
  std::vector<MPI_Request> reqs;
  for (size_t i = 0; i < scp.recv_msg_infos.size(); ++i) {
    const ShufflePlanMsgInfo& mi = scp.recv_msg_infos[i];
    mpi_irecv(recv_buffer.data() + mi.idx * block_bytes, mi.size * block_bytes,
              MPI_BYTE, mi.id_node, mpi_tag, get_comm(), reqs);
  }
  for (size_t i = 0; i < scp.send_msg_infos.size(); ++i) {
    const ShufflePlanMsgInfo& mi = scp.send_msg_infos[i];
    mpi_isend(const_cast<char*>(send_buffer.data() + mi.idx * block_bytes),
              mi.size * block_bytes, MPI_BYTE, mi.id_node, mpi_tag, get_comm(),
              reqs);
  }
  mpi_waitall(reqs);
  SYNC_NODE();
}

void raw_shuffle_comm_back(std::vector<char>& send_buffer,
                           const std::vector<char>& recv_buffer,
                           const ShuffleCommPlan& scp, const Long block_bytes)
{
  SYNC_NODE();
  const Int mpi_tag = 5;
  std::vector<MPI_Request> reqs;
  for (size_t i = 0; i < scp.send_msg_infos.size(); ++i) {
    const ShufflePlanMsgInfo& mi = scp.send_msg_infos[i];
    mpi_irecv(send_buffer.data() + mi.idx * block_bytes, mi.size * block_bytes,
              MPI_BYTE, mi.id_node, mpi_tag, get_comm(), reqs);
  }
  for (size_t i = 0; i < scp.recv_msg_infos.size(); ++i) {
    const ShufflePlanMsgInfo& mi = scp.recv_msg_infos[i];
    mpi_isend(const_cast<char*>(recv_buffer.data() + mi.idx * block_bytes),
              mi.size * block_bytes, MPI_BYTE, mi.id_node, mpi_tag, get_comm(),
              reqs);
  }
  mpi_waitall(reqs);
  SYNC_NODE();
}

void raw_shuffle_field(std::vector<Field>& fs, const Field& f,
                       const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    fs.clear();
    fs.push_back(f);
    return;
  }
  TIMER_VERBOSE_FLOPS("raw_shuffle_field");
  SYNC_NODE();
  qassert(f.is_initialized());
  const Geometry geo = f.get_geo();
  const Int mult = f.get_multiplicity();
  const DataType dtype = f.elem_type;
  const Long block_bytes =
      (Long)mult * (Long)field_elem_type_info(dtype).sizeof_m;
  if (sp.new_size_node != Coordinate()) {
    displayln_info(
        0,
        fname + ssprintf(": %s -> %s (total_site: %s ; site_size: %d )",
                         show(geo.geon.size_node).c_str(),
                         show(sp.new_size_node).c_str(),
                         show(geo.total_site()).c_str(),
                         (int)(mult * field_elem_type_info(dtype).sizeof_m)));
  }
  qassert(sp.geo_send == geo_resize(geo));
  fs.clear();
  const Long total_bytes = sp.scp.global_comm_size * block_bytes;
  timer.flops += total_bytes;
  const std::vector<char> fbytes = raw_field_bytes(f);
  std::vector<char> send_buffer(sp.scp.total_send_size * block_bytes);
  for (size_t i = 0; i < sp.send_pack_infos.size(); ++i) {
    const ShufflePlanSendPackInfo& pi = sp.send_pack_infos[i];
    memcpy(send_buffer.data() + pi.buffer_idx * block_bytes,
           fbytes.data() + pi.field_idx * block_bytes, pi.size * block_bytes);
  }
  std::vector<char> recv_buffer(sp.scp.total_recv_size * block_bytes);
  raw_shuffle_comm(recv_buffer, send_buffer, sp.scp, block_bytes);
  send_buffer.clear();
  send_buffer.shrink_to_fit();
  fs.resize(sp.geos_recv.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fs[i] = Field(sp.geos_recv[i], mult, dtype);
    fs[i].set_mem_type(MemType::Cpu);
  }
  for (size_t i = 0; i < sp.recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = sp.recv_pack_infos[i];
    DataView v = fs[pi.local_geos_idx].view();
    memcpy((char*)v.data_mut + pi.field_idx * block_bytes,
           recv_buffer.data() + pi.buffer_idx * block_bytes,
           pi.size * block_bytes);
  }
  SYNC_NODE();
}

void raw_shuffle_field_back(Field& f, const std::vector<Field>& fs,
                            const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    qassert(fs.size() == 1);
    qassert(fs[0].is_initialized());
    const MemType dst_mem_type = raw_host_dest_mem_type(f.get_mem_type());
    f = fs[0];
    if (f.get_mem_type() != dst_mem_type) {
      f.set_mem_type(dst_mem_type);
    }
    return;
  }
  SYNC_NODE();
  qassert(f.is_initialized());
  const Geometry geo = f.get_geo();
  const Int mult = f.get_multiplicity();
  const DataType dtype = f.elem_type;
  const Long block_bytes =
      (Long)mult * (Long)field_elem_type_info(dtype).sizeof_m;
  std::vector<std::vector<char>> fsbytes(fs.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fsbytes[i] = raw_field_bytes(fs[i]);
  }
  std::vector<char> recv_buffer(sp.scp.total_recv_size * block_bytes);
  for (size_t i = 0; i < sp.recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = sp.recv_pack_infos[i];
    memcpy(recv_buffer.data() + pi.buffer_idx * block_bytes,
           fsbytes[pi.local_geos_idx].data() + pi.field_idx * block_bytes,
           pi.size * block_bytes);
  }
  std::vector<char> send_buffer(sp.scp.total_send_size * block_bytes);
  raw_shuffle_comm_back(send_buffer, recv_buffer, sp.scp, block_bytes);
  recv_buffer.clear();
  recv_buffer.shrink_to_fit();
  // In-place target: write its payload through a host view while preserving
  // the field's memory type.
  raw_with_host_field(f, [&](auto& fc) {
    const Long nbytes = fc.field.data_size();
    char* const dp = nbytes == 0 ? NULL : (char*)fc.field.data();
    for (size_t i = 0; i < sp.send_pack_infos.size(); ++i) {
      const ShufflePlanSendPackInfo& pi = sp.send_pack_infos[i];
      qassert((Long)(pi.field_idx + pi.size) * block_bytes <= nbytes);
      memcpy(dp + pi.field_idx * block_bytes,
             send_buffer.data() + pi.buffer_idx * block_bytes,
             pi.size * block_bytes);
    }
  });
  SYNC_NODE();
}

}  // namespace

crc32_t raw_field_simple_checksum(const Field& f)
{
  TIMER("raw_field_simple_checksum");
  const std::vector<char> bytes = raw_field_bytes(f);
  const Long nbytes = (Long)bytes.size();
  qassert(nbytes % 4 == 0);
  const uint32_t* p = (const uint32_t*)bytes.data();
  crc32_t ret = 0;
  for (Long i = 0; i < nbytes / 4; ++i) {
    ret += p[i];
  }
  Long sum = ret;
  glb_sum_in_place(sum);
  ret = (crc32_t)sum;
  return ret;
}

crc32_t raw_field_crc32(const Field& f)
{
  TIMER_VERBOSE_FLOPS("raw_field_crc32");
  const Geometry geo = f.get_geo();
  const Coordinate new_size_node = raw_get_default_serial_new_size_node(geo);
  std::vector<Field> fs;
  const ShufflePlan& sp = get_shuffle_plan(geo.total_site(), new_size_node);
  raw_shuffle_field(fs, f, sp);
  crc32_t ret = 0;
  for (size_t i = 0; i < fs.size(); ++i) {
    const Int new_id_node = fs[i].get_geo().geon.id_node;
    const Int new_num_node = fs[i].get_geo().geon.num_node;
    const std::vector<char> bytes = raw_field_bytes(fs[i]);
    ret ^= crc32_shift(
        crc32_par(bytes.data(), bytes.size()),
        (Long)(new_num_node - new_id_node - 1) * (Long)bytes.size());
  }
  glb_sum_in_place(get_data_char(ret));
  timer.flops += (Long)raw_field_bytes(f).size() * geo.geon.num_node;
  return ret;
}

std::vector<char> raw_field_bytes(const Field& f)
{
  if (!f.is_initialized()) {
    return {};
  }
  return std::visit([](const auto& x) { return raw_field_like_bytes(x); },
                    f.data);
}

Field raw_field_from_bytes(const Geometry& geo, const Int multiplicity,
                           const DataType dtype, const std::vector<char>& bytes)
{
  Field ret(geo, multiplicity, dtype);
  ret.set_mem_type(MemType::Cpu);
  DataView v = ret.view();
  const std::size_t n = v.element_count * v.itemsize;
  if (n != bytes.size()) {
    raw_throw_value("raw_field_from_bytes: byte size mismatch");
  }
  if (n > 0) {
    memcpy(v.data_mut, bytes.data(), n);
  }
  return ret;
}

void raw_field_swap_endian(Field& f, const int word_size, const bool stored_big,
                           const bool do_swap)
{
  if (!do_swap || word_size == 1) {
    return;
  }
  // In-place target: swap bytes through a host view while preserving the
  // field's memory type.
  raw_with_host_field(f, [&](auto& fc) {
    const Long data_size = fc.field.data_size();
    if (data_size == 0) {
      return;
    }
    void* data = (void*)fc.field.data();
    if (word_size == 4) {
      if (stored_big) {
        to_from_big_endian<4>(data, data_size, false);
      } else {
        to_from_little_endian<4>(data, data_size, false);
      }
      return;
    }
    if (word_size == 8) {
      if (stored_big) {
        to_from_big_endian<8>(data, data_size, false);
      } else {
        to_from_little_endian<8>(data, data_size, false);
      }
      return;
    }
    raw_throw_value("raw_field_swap_endian: unsupported word size");
  });
}

Field raw_field_to_float_words(const Field& f)
{
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  if (!info.supports_precision_io || info.storage_word_size != 8) {
    raw_throw_value("raw_field_to_float_words: unsupported dtype");
  }
  const Geometry geo = f.get_geo();
  if (!geo.is_only_local) {
    raw_throw_value("raw_field_to_float_words: requires local geometry");
  }
  const Long n = (Long)f.get_multiplicity() * info.sizeof_m;
  if (n % 8 != 0) {
    raw_throw_value("raw_field_to_float_words: invalid element size");
  }
  const Int target_mult = (Int)(n / 8);
  const std::vector<char> src = raw_field_bytes(f);
  const Long n_double = (Long)src.size() / 8;
  std::vector<char> dst(n_double * 4);
  for (Long i = 0; i < n_double; ++i) {
    double x;
    memcpy(&x, src.data() + i * 8, 8);
    const float y = (float)x;
    memcpy(dst.data() + i * 4, &y, 4);
  }
  return raw_field_from_bytes(geo, target_mult, DataType::RealF, dst);
}

Field raw_field_to_double_words(const Field& f)
{
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  if (!info.supports_precision_io || info.storage_word_size != 4) {
    raw_throw_value("raw_field_to_double_words: unsupported dtype");
  }
  const Geometry geo = f.get_geo();
  if (!geo.is_only_local) {
    raw_throw_value("raw_field_to_double_words: requires local geometry");
  }
  const Long n = (Long)f.get_multiplicity() * info.sizeof_m;
  if (n % 4 != 0) {
    raw_throw_value("raw_field_to_double_words: invalid element size");
  }
  const Long target_bytes = n * 2;
  if (target_bytes % 8 != 0) {
    raw_throw_value("raw_field_to_double_words: invalid target multiplicity");
  }
  const Int target_mult = (Int)(target_bytes / 8);
  const std::vector<char> src = raw_field_bytes(f);
  const Long n_float = (Long)src.size() / 4;
  std::vector<char> dst(n_float * 8);
  for (Long i = 0; i < n_float; ++i) {
    float x;
    memcpy(&x, src.data() + i * 4, 4);
    const double y = (double)x;
    memcpy(dst.data() + i * 8, &y, 8);
  }
  return raw_field_from_bytes(geo, target_mult, DataType::RealD, dst);
}

static Field raw_field_from_words(const Field& raw_words,
                                  const DataType target_dtype,
                                  const bool from_float)
{
  const FieldElemTypeInfo target_info = field_elem_type_info(target_dtype);
  const Geometry geo = raw_words.get_geo();
  const Int raw_mult = raw_words.get_multiplicity();
  const Int raw_size = (Int)field_elem_type_info(raw_words.elem_type).sizeof_m;
  const Long raw_bytes = (Long)raw_mult * raw_size * (Long)geo.local_volume();
  Long target_mult = 0;
  if (from_float) {
    // raw_size == 4; double words are 8-byte.
    if ((raw_mult * 4 * 2) % target_info.sizeof_m != 0) {
      raw_throw_value("raw_field_from_float_words: multiplicity mismatch");
    }
    target_mult = (raw_mult * 4 * 2) / (Int)target_info.sizeof_m;
  } else {
    // raw_size == 8; target words are 4-byte.
    if ((raw_mult * 8) % (2 * target_info.sizeof_m) != 0) {
      raw_throw_value("raw_field_from_double_words: multiplicity mismatch");
    }
    target_mult = (raw_mult * 8) / (2 * target_info.sizeof_m);
  }
  const std::vector<char> src = raw_field_bytes(raw_words);
  if (from_float) {
    const Long n = (Long)src.size() / 4;
    std::vector<char> dst(n * 8);
    for (Long i = 0; i < n; ++i) {
      float x;
      memcpy(&x, src.data() + i * 4, 4);
      const double y = (double)x;
      memcpy(dst.data() + i * 8, &y, 8);
    }
    return raw_field_from_bytes(geo, target_mult, target_dtype, dst);
  } else {
    const Long n = (Long)src.size() / 8;
    std::vector<char> dst(n * 4);
    for (Long i = 0; i < n; ++i) {
      double x;
      memcpy(&x, src.data() + i * 8, 8);
      const float y = (float)x;
      memcpy(dst.data() + i * 4, &y, 4);
    }
    return raw_field_from_bytes(geo, target_mult, target_dtype, dst);
  }
}

Field raw_field_from_float_words(const Field& raw_float,
                                 const DataType target_dtype)
{
  if (raw_float.elem_type != DataType::RealF) {
    raw_throw_value("raw_field_from_float_words: expected RealF words");
  }
  return raw_field_from_words(raw_float, target_dtype, true);
}

Field raw_field_from_double_words(const Field& raw_double,
                                  const DataType target_dtype)
{
  if (raw_double.elem_type != DataType::RealD) {
    raw_throw_value("raw_field_from_double_words: expected RealD words");
  }
  return raw_field_from_words(raw_double, target_dtype, false);
}

void raw_field_read_geo_info(RawFieldFileInfo& info, const std::string& path)
{
  if (get_id_node() == 0) {
    QFile qfile = qfopen(path, "r");
    if (not qfile.null()) {
      const std::string header = "BEGIN_FIELD_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, qfile)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          std::vector<std::string> infos;
          infos.push_back(header);
          while (infos.back() != "END_HEADER\n" && infos.back() != "") {
            infos.push_back(qgetline(qfile));
          }
          for (Int m = 0; m < 4; ++m) {
            reads(info.total_site[m],
                  info_get_prop(infos, ssprintf("total_site[%d] = ", m)));
          }
          reads(info.multiplicity, info_get_prop(infos, "multiplicity = "));
          reads(info.sizeof_m, info_get_prop(infos, "sizeof(M) = "));
          info.crc = read_crc32(info_get_prop(infos, "field_crc32 = "));
        }
      }
    }
    qfclose(qfile);
  }
  bcast(Vector<Coordinate>(&info.total_site, 1));
  bcast(Vector<int>(&info.multiplicity, 1));
  bcast(Vector<int>(&info.sizeof_m, 1));
  bcast(Vector<crc32_t>(&info.crc, 1));
}

Long raw_field_serial_write(const Field& f, const std::string& path,
                            const Coordinate& new_size_node_)
{
  TIMER_VERBOSE_FLOPS("raw_field_serial_write");
  const Geometry geo = f.get_geo();
  const Coordinate new_size_node =
      new_size_node_ == Coordinate()
          ? raw_get_default_serial_new_size_node(geo, dist_write_par_limit())
          : new_size_node_;
  const Int mult = f.get_multiplicity();
  const Long site_bytes =
      (Long)mult * (Long)field_elem_type_info(f.elem_type).sizeof_m;
  const ShufflePlan& sp = get_shuffle_plan(geo.total_site(), new_size_node);
  std::vector<Field> fs;
  raw_shuffle_field(fs, f, sp);
  const Int mpi_tag = 6;
  const Int new_num_node = (Int)volume(new_size_node);
  const Long node_bytes =
      (Long)geo.total_volume() / (Long)new_num_node * site_bytes;
  const Long file_size = node_bytes * (Long)new_num_node;
  if (get_id_node() == 0) {
    qassert(fs.size() > 0);
    QFile qfile = qfopen(path, "a");
    qassert(not qfile.null());
    const Int num_node = get_num_node();
    std::vector<char> buf((size_t)node_bytes);
    for (Int new_id_node = 0; new_id_node < new_num_node; ++new_id_node) {
      const Int id_node =
          get_id_node_from_new_id_node(new_id_node, new_num_node, num_node);
      if (0 == id_node) {
        qassert((size_t)new_id_node < fs.size());
        const std::vector<char> b = raw_field_bytes(fs[new_id_node]);
        qassert((Long)b.size() == node_bytes);
        qfwrite(b.data(), 1, (Long)b.size(), qfile);
      } else {
        mpi_recv(buf.data(), node_bytes, MPI_BYTE, id_node, mpi_tag,
                 get_comm());
        qfwrite(buf.data(), 1, node_bytes, qfile);
      }
    }
    qfclose(qfile);
  } else {
    for (size_t i = 0; i < fs.size(); ++i) {
      const std::vector<char> b = raw_field_bytes(fs[i]);
      qassert((Long)b.size() == node_bytes);
      mpi_send((void*)b.data(), node_bytes, MPI_BYTE, 0, mpi_tag, get_comm());
    }
  }
  timer.flops += file_size;
  return file_size;
}

Long raw_field_serial_read(Field& out, const std::string& path,
                           const Coordinate& new_size_node_, const Long offset,
                           const Int whence)
{
  if (not does_file_exist_qar_sync_node(path)) {
    return 0;
  }
  const Geometry geo = out.get_geo();
  const Int mult = out.get_multiplicity();
  const DataType dtype = out.elem_type;
  const Long site_bytes =
      (Long)mult * (Long)field_elem_type_info(dtype).sizeof_m;
  const Coordinate new_size_node =
      new_size_node_ == Coordinate()
          ? raw_get_default_serial_new_size_node(geo, dist_read_par_limit())
          : new_size_node_;
  const Int new_num_node = (Int)volume(new_size_node);
  const Long node_bytes =
      (Long)geo.total_volume() / (Long)new_num_node * site_bytes;
  const std::vector<Geometry> new_geos =
      make_dist_io_geos(geo.total_site(), new_size_node);
  std::vector<Field> fs(new_geos.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fs[i] = Field(new_geos[i], mult, dtype);
    fs[i].set_mem_type(MemType::Cpu);
  }
  if (fs.size() > 0) {
    QFile qfile = qfopen(path, "r");
    qassert(not qfile.null());
    const Long new_id_node0 = (Long)fs[0].get_geo().geon.id_node;
    qfseek(qfile, offset + new_id_node0 * node_bytes, whence);
    for (size_t i = 0; i < fs.size(); ++i) {
      DataView v = fs[i].view();
      const Long n = (Long)v.element_count * (Long)v.itemsize;
      qassert(n == node_bytes);
      const Long got = qfread(v.data_mut, 1, (size_t)n, qfile);
      if (got != n) {
        qfclose(qfile);
        return 0;
      }
    }
    qfclose(qfile);
  }
  const ShufflePlan& sp = get_shuffle_plan(geo.total_site(), new_size_node);
  raw_shuffle_field_back(out, fs, sp);
  SYNC_NODE();
  return node_bytes * (Long)new_num_node;
}

Long raw_field_write_local(const Field& f, const std::string& path,
                           const Coordinate& new_size_node_)
{
  if (!f.is_initialized()) {
    raw_throw_value("field_save: field is not initialized");
  }
  if (new_size_node_ != Coordinate()) {
    raw_throw_error(
        "field_save: distributed/QAR new_size_node write not yet "
        "implemented in raw layer");
  }
  TIMER_VERBOSE_FLOPS("field_write_local");
  displayln_info(fname + ssprintf(": fn='%s'.", path.c_str()));
  const Geometry geo = f.get_geo();
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  const crc32_t crc = raw_field_crc32(f);
  if (get_force_field_write_sizeof_M() == 0) {
    qtouch_info(path + ".partial",
                raw_make_field_header(geo, f.get_multiplicity(),
                                      (Int)info.sizeof_m, crc));
  } else {
    const Int sizeof_M = get_force_field_write_sizeof_M();
    qassert((f.get_multiplicity() * (Int)info.sizeof_m) % sizeof_M == 0);
    const Int multiplicity =
        (f.get_multiplicity() * (Int)info.sizeof_m) / sizeof_M;
    qtouch_info(path + ".partial",
                raw_make_field_header(geo, multiplicity, sizeof_M, crc));
    get_force_field_write_sizeof_M() = 0;
  }
  const Long file_size =
      raw_field_serial_write(f, path + ".partial", Coordinate());
  qrename_info(path + ".partial", path);
  timer.flops += file_size;
  return file_size;
}

Long raw_field_read_local(Field& out, const std::string& path,
                          const Coordinate& new_size_node_)
{
  if (does_file_exist_qar_sync_node(path + "/geo-info.txt")) {
    raw_throw_error(
        "field_load: distributed/QAR new_size_node read not yet "
        "implemented in raw layer");
  }
  TIMER_VERBOSE_FLOPS("field_read_local");
  displayln_info(fname + ssprintf(": fn='%s'.", path.c_str()));
  const MemType out_mem_type = out.get_mem_type();
  RawFieldFileInfo info;
  raw_field_read_geo_info(info, path);
  if (info.total_site == Coordinate() or info.multiplicity == 0) {
    return 0;
  }
  const FieldElemTypeInfo target_info = field_elem_type_info(out.elem_type);
  get_incorrect_field_read_sizeof_M() = 0;
  Int target_mult = info.multiplicity;
  if (info.sizeof_m != (Int)target_info.sizeof_m) {
    get_incorrect_field_read_sizeof_M() = info.sizeof_m;
    displayln_info(fname +
                   ssprintf(": WARNING: sizeof(M) do not match. Expected %d, "
                            "Actual file %d",
                            (Int)target_info.sizeof_m, info.sizeof_m));
    qassert((target_mult * info.sizeof_m) % (Int)target_info.sizeof_m == 0);
    target_mult = (target_mult * info.sizeof_m) / (Int)target_info.sizeof_m;
  }
  Geometry geo;
  geo.init(info.total_site);
  out = Field(geo, target_mult, out.elem_type);
  out.set_mem_type(MemType::Cpu);
  const Long data_size = (Long)geo.geon.num_node * geo.local_volume() *
                         target_mult * (Long)target_info.sizeof_m;
  const Coordinate new_size_node =
      new_size_node_ == Coordinate()
          ? raw_get_default_serial_new_size_node(geo, dist_read_par_limit())
          : new_size_node_;
  const Long file_size =
      raw_field_serial_read(out, path, new_size_node, -data_size, SEEK_END);
  if (file_size != data_size) {
    displayln_info(fname + ssprintf(": file size do not match read_size=%ld vs "
                                    "data_size=%ld",
                                    file_size, data_size));
    qassert(false);
  }
  const crc32_t f_crc = raw_field_crc32(out);
  const bool is_checking = is_checksum_mismatch();
  is_checksum_mismatch() = false;
  if (info.crc != f_crc) {
    displayln_info(
        fname +
        ssprintf(": WARNING: file crc32 do not match read_info_crc=%06X "
                 "vs read_data_crc=%06X",
                 info.crc, f_crc));
    is_checksum_mismatch() = true;
  }
  if (is_checking) {
    qassert(is_checksum_mismatch() == false);
  }
  out.set_mem_type(out_mem_type);
  timer.flops += file_size;
  return file_size;
}

static crc32_t raw_dist_crc32_of_bytes(const std::vector<char>& bytes)
{
  return crc32_par(bytes.data(), (Long)bytes.size());
}

static Long raw_field_dist_write(const Field& f,
                                 const Coordinate& new_size_node,
                                 const std::string& path)
{
  TIMER_VERBOSE_FLOPS("raw_field_dist_write");
  const Geometry geo = f.get_geo();
  qassert(geo.is_only_local);
  const Coordinate total_site = geo.total_site();
  const Int new_num_node = (Int)volume(new_size_node);
  const ShufflePlan& sp = get_shuffle_plan(total_site, new_size_node);
  std::vector<Field> fs;
  raw_shuffle_field(fs, f, sp);
  const std::string pp = path + ".partial";
  qmkdir_p(pp, default_dir_mode());
  for (Int i = 0;
       i < std::min(new_num_node, DATA_READ_WRITE_NUMBER_OF_DIRECTORIES); ++i) {
    qmkdir(pp + ssprintf("/%02d", i), default_dir_mode());
  }
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  Int disk_mult = f.get_multiplicity();
  Int disk_sizeof_M = (Int)info.sizeof_m;
  if (get_force_field_write_sizeof_M() != 0) {
    disk_sizeof_M = get_force_field_write_sizeof_M();
    qassert((disk_mult * (Int)info.sizeof_m) % disk_sizeof_M == 0);
    disk_mult = (disk_mult * (Int)info.sizeof_m) / disk_sizeof_M;
    get_force_field_write_sizeof_M() = 0;
  }
  for (size_t k = 0; k < fs.size(); ++k) {
    if (fs[k].is_initialized() and fs[k].get_geo().geon.id_node == 0) {
      const Geometry g = fs[k].get_geo();
      if (get_id_node() == 0) {
        const std::string fn = pp + "/geo-info.txt";
        QFile fp = qfopen(fn, "w");
        qassert(not fp.null());
        qwrite_data(ssprintf("node_file_size = %ld\n",
                             disk_sizeof_M * disk_mult * g.local_volume()),
                    fp);
        qwrite_data(ssprintf("multiplicity = %d\n", disk_mult), fp);
        qwrite_data(ssprintf("sizeof(M) = %d\n", disk_sizeof_M), fp);
        qwrite_data(ssprintf("geo.geon.num_node = %d\n", g.geon.num_node), fp);
        qwrite_data(
            ssprintf("geo.geon.size_node[0] = %d\n", g.geon.size_node[0]), fp);
        qwrite_data(
            ssprintf("geo.geon.size_node[1] = %d\n", g.geon.size_node[1]), fp);
        qwrite_data(
            ssprintf("geo.geon.size_node[2] = %d\n", g.geon.size_node[2]), fp);
        qwrite_data(
            ssprintf("geo.geon.size_node[3] = %d\n", g.geon.size_node[3]), fp);
        qwrite_data(ssprintf("geo.local_volume() = %ld\n", g.local_volume()),
                    fp);
        qwrite_data(ssprintf("geo.node_site[0] = %d\n", g.node_site[0]), fp);
        qwrite_data(ssprintf("geo.node_site[1] = %d\n", g.node_site[1]), fp);
        qwrite_data(ssprintf("geo.node_site[2] = %d\n", g.node_site[2]), fp);
        qwrite_data(ssprintf("geo.node_site[3] = %d\n", g.node_site[3]), fp);
        qwrite_data(ssprintf("PI = %.20f\n", PI), fp);
        const char* pic = (const char*)&PI;
        qwrite_data(
            ssprintf("PI_double = %hhx %hhx %hhx %hhx %hhx %hhx %hhx %hhx\n",
                     pic[0], pic[1], pic[2], pic[3], pic[4], pic[5], pic[6],
                     pic[7]),
            fp);
        const RealF PIf = PI;
        const char* pifc = (const char*)&PIf;
        qwrite_data(ssprintf("PI_float = %hhx %hhx %hhx %hhx\n", pifc[0],
                             pifc[1], pifc[2], pifc[3]),
                    fp);
        qfclose(fp);
      }
      break;
    }
  }
  SYNC_NODE();
  std::vector<crc32_t> crcs(new_num_node, 0);
  Long total_bytes = 0;
  for (size_t k = 0; k < fs.size(); ++k) {
    if (!fs[k].is_initialized()) {
      continue;
    }
    const Int id_node = fs[k].get_geo().geon.id_node;
    qassert(0 <= id_node && id_node < new_num_node);
    const std::vector<char> bytes = raw_field_bytes(fs[k]);
    const std::string fn = dist_file_name(pp, id_node, new_num_node);
    QFile fp = qfopen(fn, "w");
    qassert(not fp.null());
    if (!bytes.empty()) {
      const Long nw = qfwrite(bytes.data(), 1, (Long)bytes.size(), fp);
      qassert(nw == (Long)bytes.size());
    }
    qfclose(fp);
    crcs[id_node] = crc32_shift(crcs[id_node], (Long)bytes.size()) ^
                    crc32_par(bytes.data(), (Long)bytes.size());
    total_bytes += (Long)bytes.size();
  }
  SYNC_NODE();
  glb_sum_in_place(total_bytes);
  glb_sum_in_place(get_data_char(crcs));
  std::vector<uint32_t> crcs_be(crcs.begin(), crcs.end());
  for (size_t i = 0; i < crcs_be.size(); ++i) {
    uint32_t x = crcs_be[i];
    crcs_be[i] = ((x & 0xffu) << 24) | ((x & 0xff00u) << 8) |
                 ((x & 0xff0000u) >> 8) | ((x & 0xff000000u) >> 24);
  }
  const crc32_t global_crc =
      crc32(crcs_be.data(), (Long)(crcs_be.size() * sizeof(uint32_t)));
  if (get_id_node() == 0) {
    const std::string fn = pp + "/checksums.txt";
    QFile fp = qfopen(fn, "w");
    qassert(not fp.null());
    qwrite_data(ssprintf("%08X\n", global_crc), fp);
    qwrite_data("\n", fp);
    for (size_t i = 0; i < crcs.size(); ++i) {
      qwrite_data(ssprintf("%08X\n", crcs[i]), fp);
    }
    qfclose(fp);
  }
  qtouch_info(pp + "/checkpoint");
  qrename_info(pp, path);
  timer.flops += total_bytes;
  return total_bytes;
}

static std::string raw_dist_root_for_path(const std::string& path)
{
  if (does_file_exist_qar_sync_node(path + "/geo-info.txt")) {
    return path;
  }
  if (!does_file_exist_qar_sync_node(path)) {
    return "";
  }
  if (is_directory_sync_node(path)) {
    return "";
  }
  std::string cur = dirname(path);
  for (Int i = 0; i < 4; ++i) {
    if (cur.empty()) {
      break;
    }
    if (does_file_exist_qar_sync_node(cur + "/geo-info.txt")) {
      return cur;
    }
    const std::string parent = dirname(cur);
    if (parent == cur or parent.empty()) {
      break;
    }
    cur = parent;
  }
  return "";
}

static Long raw_field_dist_read(const std::string& path,
                                const DataType read_dtype, Field& out,
                                const Coordinate& expected_size_node)
{
  TIMER_VERBOSE_FLOPS("raw_field_dist_read");
  if (!does_file_exist_qar_sync_node(path + "/checkpoint")) {
    return 0;
  }
  Int disk_mult = 0;
  Int disk_sizeof_M = 0;
  Coordinate size_node;
  Coordinate node_site;
  if (get_id_node() == 0) {
    const std::vector<std::string> lines = qgetlines(path + "/geo-info.txt");
    reads(disk_mult,
          info_get_prop(lines, "multiplicity = ", "geo.multiplicity = "));
    reads(disk_sizeof_M, info_get_prop(lines, "sizeof(M) = "));
    for (Int i = 0; i < 4; ++i) {
      reads(size_node[i],
            info_get_prop(lines, ssprintf("geo.geon.size_node[%d] = ", i),
                          ssprintf("geo.sizeNode[%d] = ", i)));
      reads(node_site[i],
            info_get_prop(lines, ssprintf("geo.node_site[%d] = ", i),
                          ssprintf("geo.nodeSite[%d] = ", i)));
    }
  }
  bcast(disk_mult);
  bcast(disk_sizeof_M);
  bcast(size_node);
  bcast(node_site);
  if (expected_size_node != Coordinate() and expected_size_node != size_node) {
    raw_throw_value(
        "field_load: new_size_node argument does not match the distributed "
        "directory geo-info.txt");
  }
  const Coordinate total_site = size_node * node_site;
  const Int new_num_node = (Int)volume(size_node);
  const Int read_sizeof = (Int)field_elem_type_info(read_dtype).sizeof_m;
  if (disk_sizeof_M <= 0 || (disk_mult * disk_sizeof_M) % read_sizeof != 0) {
    raw_throw_error(
        "field_load: distributed field geometry/multiplicity mismatch");
  }
  const Int read_mult = (disk_mult * disk_sizeof_M) / read_sizeof;
  std::vector<Geometry> geos = make_dist_io_geos(total_site, size_node);
  // Construct each shard independently: copying one Field into all elements
  // would share its payload slot (MemoryView).
  std::vector<Field> fs;
  fs.reserve(geos.size());
  for (size_t i = 0; i < geos.size(); ++i) {
    fs.emplace_back(read_dtype);
  }
  Long total_bytes = 0;
  std::vector<crc32_t> crcs(new_num_node, 0);
  for (size_t i = 0; i < geos.size(); ++i) {
    const Int id_node = geos[i].geon.id_node;
    qassert(0 <= id_node && id_node < new_num_node);
    const std::string fn = dist_file_name(path, id_node, new_num_node);
    QFile fp = qfopen(fn, "r");
    if (fp.null()) {
      raw_throw_error("field_load: failed to open distributed field file '" +
                      fn + "'");
    }
    const Long expected =
        (Long)read_mult * read_sizeof * geos[i].local_volume();
    std::vector<char> bytes((size_t)expected);
    if (expected > 0) {
      const Long nr = qfread(bytes.data(), 1, expected, fp);
      qassert(nr == expected);
    }
    qfclose(fp);
    if (!bytes.empty()) {
      crcs[id_node] = crc32_shift(crcs[id_node], (Long)bytes.size()) ^
                      crc32_par(bytes.data(), (Long)bytes.size());
    }
    fs[i] = raw_field_from_bytes(geos[i], read_mult, read_dtype, bytes);
    total_bytes += expected;
  }
  glb_sum_in_place(total_bytes);
  glb_sum_in_place(get_data_char(crcs));
  std::vector<uint32_t> crcs_be(crcs.begin(), crcs.end());
  for (size_t i = 0; i < crcs_be.size(); ++i) {
    uint32_t x = crcs_be[i];
    crcs_be[i] = ((x & 0xffu) << 24) | ((x & 0xff00u) << 8) |
                 ((x & 0xff0000u) >> 8) | ((x & 0xff000000u) >> 24);
  }
  const crc32_t global_crc =
      crc32(crcs_be.data(), (Long)(crcs_be.size() * sizeof(uint32_t)));
  const bool is_checking = is_checksum_mismatch();
  is_checksum_mismatch() = false;
  if (get_id_node() == 0) {
    const std::string fn = path + "/checksums.txt";
    if (not does_file_exist(fn)) {
      displayln_info(fname +
                     ssprintf(": WARNING '%s' does not exist.", fn.c_str()));
    } else {
      const std::vector<std::string> lines = qgetlines(fn);
      for (size_t i = 0; i < crcs.size() and i + 2 < lines.size(); ++i) {
        if (read_crc32(lines[i + 2]) != crcs[i]) {
          displayln_info(fname +
                         ssprintf(": WARNING: checksums of file ; i=%d ; "
                                  "checksum.txt=%08X ; computed=%08X ; path=%s",
                                  (int)i, read_crc32(lines[i + 2]), crcs[i],
                                  path.c_str()));
          is_checksum_mismatch() = true;
        }
      }
      if (lines.size() > 0 and read_crc32(lines[0]) != global_crc) {
        displayln_info(
            fname +
            ssprintf(": WARNING: checksums of files ; checksum.txt=%08X ; "
                     "computed=%08X ; path=%s",
                     read_crc32(lines[0]), global_crc, path.c_str()));
        is_checksum_mismatch() = true;
      }
    }
  }
  if (is_checking) {
    qassert(is_checksum_mismatch() == false);
  }
  Geometry geo;
  geo.init(total_site);
  Field raw(geo, read_mult, read_dtype);
  raw.set_mem_type(MemType::Cpu);
  const ShufflePlan& sp = get_shuffle_plan(total_site, size_node);
  raw_shuffle_field_back(raw, fs, sp);
  out = raw;
  return total_bytes;
}

Long raw_field_save_local(const Field& f, const std::string& path,
                          const FieldPrecision precision,
                          const FieldEndian endian,
                          const Coordinate& new_size_node_)
{
  if (!f.is_initialized()) {
    raw_throw_value("field_save: field is not initialized");
  }
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = true;  // local
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  Field out;
  if (precision == FieldPrecision::Native) {
    out = field_copy(f);
    raw_field_swap_endian(out, (int)info.storage_word_size, stored_big,
                          do_swap);
  } else {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_save: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (precision == FieldPrecision::Float) {
      if (info.storage_word_size == 4) {
        out = field_copy(f);
        raw_field_swap_endian(out, 4, stored_big, do_swap);
      } else {
        if (!f.get_geo().is_only_local) {
          raw_throw_value(
              "field_save: precision conversion requires a local "
              "geometry");
        }
        out = raw_field_to_float_words(f);
        raw_field_swap_endian(out, 4, stored_big, do_swap);
      }
    } else if (precision == FieldPrecision::Double) {
      if (info.storage_word_size == 8) {
        out = field_copy(f);
        raw_field_swap_endian(out, 8, stored_big, do_swap);
      } else {
        if (!f.get_geo().is_only_local) {
          raw_throw_value(
              "field_save: precision conversion requires a local "
              "geometry");
        }
        out = raw_field_to_double_words(f);
        raw_field_swap_endian(out, 8, stored_big, do_swap);
      }
    } else {
      raw_throw_value("field_save: invalid precision selector");
    }
  }
  if (new_size_node_ != Coordinate()) {
    return raw_field_dist_write(out, new_size_node_, path);
  }
  return raw_field_write_local(out, path, Coordinate());
}

static Long raw_field_read_any(Field& tmp, const std::string& path,
                               const Coordinate& new_size_node)
{
  const std::string dist_root = raw_dist_root_for_path(path);
  if (!dist_root.empty()) {
    if (new_size_node != Coordinate()) {
      return raw_field_dist_read(dist_root, tmp.elem_type, tmp, new_size_node);
    }
    return raw_field_dist_read(dist_root, tmp.elem_type, tmp, Coordinate());
  }
  if (new_size_node != Coordinate()) {
    raw_throw_value(
        "field_load: new_size_node was given but the path is not a "
        "distributed/QAR field directory");
  }
  return raw_field_read_local(tmp, path, new_size_node);
}

Long raw_field_load_local(Field& out, const std::string& path,
                          const FieldPrecision precision,
                          const FieldEndian endian,
                          const Coordinate& new_size_node_)
{
  const MemType out_mem_type = out.get_mem_type();
  const FieldElemTypeInfo info = field_elem_type_info(out.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = true;  // local
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  if (precision == FieldPrecision::Native) {
    Field tmp(out.elem_type);
    const Long n = raw_field_read_any(tmp, path, new_size_node_);
    if (n == 0) {
      return 0;
    }
    raw_field_swap_endian(tmp, (int)info.storage_word_size, stored_big,
                          do_swap);
    out = tmp;
    out.set_mem_type(out_mem_type);
    return n;
  }
  if (!info.supports_precision_io) {
    raw_throw_value("field_load: precision conversion is not supported for '" +
                    std::string(info.name) + "'");
  }
  if (precision == FieldPrecision::Float) {
    if (info.storage_word_size == 4) {
      Field tmp(out.elem_type);
      const Long n = raw_field_read_any(tmp, path, new_size_node_);
      if (n == 0) {
        return 0;
      }
      raw_field_swap_endian(tmp, 4, stored_big, do_swap);
      out = tmp;
      out.set_mem_type(out_mem_type);
      return n;
    }
    Field raw(DataType::RealF);
    const Long n = raw_field_read_any(raw, path, new_size_node_);
    if (n == 0) {
      return 0;
    }
    raw_field_swap_endian(raw, 4, stored_big, do_swap);
    if (!raw.get_geo().is_only_local) {
      raw_throw_value(
          "field_load: precision conversion requires a local geometry");
    }
    out = raw_field_from_float_words(raw, out.elem_type);
    out.set_mem_type(out_mem_type);
    return n;
  }
  if (precision == FieldPrecision::Double) {
    if (info.storage_word_size == 8) {
      Field tmp(out.elem_type);
      const Long n = raw_field_read_any(tmp, path, new_size_node_);
      if (n == 0) {
        return 0;
      }
      raw_field_swap_endian(tmp, 8, stored_big, do_swap);
      out = tmp;
      out.set_mem_type(out_mem_type);
      return n;
    }
    Field raw(DataType::RealD);
    const Long n = raw_field_read_any(raw, path, new_size_node_);
    if (n == 0) {
      return 0;
    }
    raw_field_swap_endian(raw, 8, stored_big, do_swap);
    if (!raw.get_geo().is_only_local) {
      raw_throw_value(
          "field_load: precision conversion requires a local geometry");
    }
    out = raw_field_from_double_words(raw, out.elem_type);
    out.set_mem_type(out_mem_type);
    return n;
  }
  raw_throw_value("field_load: invalid precision selector");
}

std::vector<char> raw_selected_field_bytes(const SelectedField& sf)
{
  if (!sf.is_initialized()) {
    return {};
  }
  return std::visit([](const auto& x) { return raw_field_like_bytes(x); },
                    sf.data);
}

static SelectedField raw_selected_field_from_bytes(
    const FieldSelection& fsel, const Int multiplicity, const DataType dtype,
    const std::vector<char>& bytes)
{
  SelectedField ret(fsel, multiplicity, dtype);
  ret.set_mem_type(MemType::Cpu);
  DataView v = ret.view();
  const std::size_t n = v.element_count * v.itemsize;
  if (n != bytes.size()) {
    raw_throw_value("raw_selected_field_from_bytes: byte size mismatch");
  }
  if (n > 0) {
    memcpy(v.data_mut, bytes.data(), n);
  }
  return ret;
}

void raw_selected_field_swap_endian(SelectedField& sf, const int word_size,
                                    const bool stored_big, const bool do_swap)
{
  if (!sf.is_initialized() or !do_swap || word_size == 1) {
    return;
  }
  // In-place target: swap bytes through a host view while preserving the
  // field's memory type.
  raw_with_host_field(sf, [&](auto& fc) {
    const Long data_size = fc.field.data_size();
    if (data_size == 0) {
      return;
    }
    void* data = (void*)fc.field.data();
    if (word_size == 4) {
      if (stored_big) {
        to_from_big_endian<4>(data, data_size, false);
      } else {
        to_from_little_endian<4>(data, data_size, false);
      }
      return;
    }
    if (word_size == 8) {
      if (stored_big) {
        to_from_big_endian<8>(data, data_size, false);
      } else {
        to_from_little_endian<8>(data, data_size, false);
      }
      return;
    }
    raw_throw_value("raw_selected_field_swap_endian: unsupported word size");
  });
}

SelectedField raw_selected_field_to_float_words(const SelectedField& sf)
{
  const FieldElemTypeInfo info = field_elem_type_info(sf.elem_type);
  if (!info.supports_precision_io || info.storage_word_size != 8) {
    raw_throw_value("raw_selected_field_to_float_words: unsupported dtype");
  }
  const Geometry geo = sf.get_geo();
  if (!geo.is_only_local) {
    raw_throw_value(
        "raw_selected_field_to_float_words: requires local geometry");
  }
  const Long n = (Long)sf.get_multiplicity() * info.sizeof_m;
  if (n % 8 != 0) {
    raw_throw_value("raw_selected_field_to_float_words: invalid element size");
  }
  const Int target_mult = (Int)(n / 8);
  const std::vector<char> src = raw_selected_field_bytes(sf);
  const Long n_double = (Long)src.size() / 8;
  std::vector<char> dst(n_double * 4);
  for (Long i = 0; i < n_double; ++i) {
    double x;
    memcpy(&x, src.data() + i * 8, 8);
    const float y = (float)x;
    memcpy(dst.data() + i * 4, &y, 4);
  }
  return raw_selected_field_from_bytes(sf.get_fsel(), target_mult,
                                       DataType::RealF, dst);
}

SelectedField raw_selected_field_to_double_words(const SelectedField& sf)
{
  const FieldElemTypeInfo info = field_elem_type_info(sf.elem_type);
  if (!info.supports_precision_io || info.storage_word_size != 4) {
    raw_throw_value("raw_selected_field_to_double_words: unsupported dtype");
  }
  const Geometry geo = sf.get_geo();
  if (!geo.is_only_local) {
    raw_throw_value(
        "raw_selected_field_to_double_words: requires local geometry");
  }
  const Long n = (Long)sf.get_multiplicity() * info.sizeof_m;
  if (n % 4 != 0) {
    raw_throw_value("raw_selected_field_to_double_words: invalid element size");
  }
  const Long target_bytes = n * 2;
  if (target_bytes % 8 != 0) {
    raw_throw_value(
        "raw_selected_field_to_double_words: invalid target multiplicity");
  }
  const Int target_mult = (Int)(target_bytes / 8);
  const std::vector<char> src = raw_selected_field_bytes(sf);
  const Long n_float = (Long)src.size() / 4;
  std::vector<char> dst(n_float * 8);
  for (Long i = 0; i < n_float; ++i) {
    float x;
    memcpy(&x, src.data() + i * 4, 4);
    const double y = (double)x;
    memcpy(dst.data() + i * 8, &y, 8);
  }
  return raw_selected_field_from_bytes(sf.get_fsel(), target_mult,
                                       DataType::RealD, dst);
}

static SelectedField raw_selected_field_from_words(
    const SelectedField& raw_words, const DataType target_dtype,
    const bool from_float)
{
  const FieldElemTypeInfo target_info = field_elem_type_info(target_dtype);
  const Int raw_mult = raw_words.get_multiplicity();
  Int target_mult = 0;
  if (from_float) {
    if ((raw_mult * 4 * 2) % (Int)target_info.sizeof_m != 0) {
      raw_throw_value(
          "raw_selected_field_from_float_words: multiplicity mismatch");
    }
    target_mult = (raw_mult * 4 * 2) / (Int)target_info.sizeof_m;
  } else {
    if ((raw_mult * 8) % (2 * (Int)target_info.sizeof_m) != 0) {
      raw_throw_value(
          "raw_selected_field_from_double_words: multiplicity mismatch");
    }
    target_mult = (raw_mult * 8) / (2 * (Int)target_info.sizeof_m);
  }
  const std::vector<char> src = raw_selected_field_bytes(raw_words);
  if (from_float) {
    const Long n = (Long)src.size() / 4;
    std::vector<char> dst(n * 8);
    for (Long i = 0; i < n; ++i) {
      float x;
      memcpy(&x, src.data() + i * 4, 4);
      const double y = (double)x;
      memcpy(dst.data() + i * 8, &y, 8);
    }
    return raw_selected_field_from_bytes(raw_words.get_fsel(), target_mult,
                                         target_dtype, dst);
  } else {
    const Long n = (Long)src.size() / 8;
    std::vector<char> dst(n * 4);
    for (Long i = 0; i < n; ++i) {
      double x;
      memcpy(&x, src.data() + i * 8, 8);
      const float y = (float)x;
      memcpy(dst.data() + i * 4, &y, 4);
    }
    return raw_selected_field_from_bytes(raw_words.get_fsel(), target_mult,
                                         target_dtype, dst);
  }
}

SelectedField raw_selected_field_from_float_words(
    const SelectedField& raw_float, const DataType target_dtype)
{
  if (raw_float.elem_type != DataType::RealF) {
    raw_throw_value("raw_selected_field_from_float_words: expected RealF");
  }
  return raw_selected_field_from_words(raw_float, target_dtype, true);
}

SelectedField raw_selected_field_from_double_words(
    const SelectedField& raw_double, const DataType target_dtype)
{
  if (raw_double.elem_type != DataType::RealD) {
    raw_throw_value("raw_selected_field_from_double_words: expected RealD");
  }
  return raw_selected_field_from_words(raw_double, target_dtype, false);
}

static void raw_shuffle_selected_field(std::vector<SelectedField>& fs,
                                       const SelectedField& f,
                                       const std::vector<FieldSelection>& fsels,
                                       const ShufflePlan& sp)
{
  TIMER_VERBOSE_FLOPS("raw_shuffle_selected_field");
  qassert(is_initialized(sp));
  const Int mult = f.get_multiplicity();
  const DataType dtype = f.elem_type;
  const Long block_bytes =
      (Long)mult * (Long)field_elem_type_info(dtype).sizeof_m;
  if (is_no_shuffle(sp)) {
    fs.clear();
    fs.push_back(f);
    return;
  }
  SYNC_NODE();
  qassert(sp.geo_send == geo_resize(f.get_geo()));
  const Long total_bytes = sp.scp.global_comm_size * block_bytes;
  timer.flops += total_bytes;
  const std::vector<char> fbytes = raw_selected_field_bytes(f);
  std::vector<char> send_buffer(sp.scp.total_send_size * block_bytes);
  for (size_t i = 0; i < sp.send_pack_infos.size(); ++i) {
    const ShufflePlanSendPackInfo& pi = sp.send_pack_infos[i];
    memcpy(send_buffer.data() + pi.buffer_idx * block_bytes,
           fbytes.data() + pi.field_idx * block_bytes, pi.size * block_bytes);
  }
  std::vector<char> recv_buffer(sp.scp.total_recv_size * block_bytes);
  raw_shuffle_comm(recv_buffer, send_buffer, sp.scp, block_bytes);
  send_buffer.clear();
  send_buffer.shrink_to_fit();
  fs.resize(fsels.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fs[i] = SelectedField(fsels[i], mult, dtype);
    fs[i].set_mem_type(MemType::Cpu);
  }
  for (size_t i = 0; i < sp.recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = sp.recv_pack_infos[i];
    DataView v = fs[pi.local_geos_idx].view();
    memcpy((char*)v.data_mut + pi.field_idx * block_bytes,
           recv_buffer.data() + pi.buffer_idx * block_bytes,
           pi.size * block_bytes);
  }
  SYNC_NODE();
}

static void raw_shuffle_selected_field_back(
    SelectedField& f, const std::vector<SelectedField>& fs,
    const std::vector<FieldSelection>& fsels, const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    qassert(fs.size() == 1);
    const MemType dst_mem_type = raw_host_dest_mem_type(f.get_mem_type());
    f = fs[0];
    if (f.get_mem_type() != dst_mem_type) {
      f.set_mem_type(dst_mem_type);
    }
    return;
  }
  SYNC_NODE();
  qassert(f.is_initialized());
  const Int mult = f.get_multiplicity();
  const DataType dtype = f.elem_type;
  const Long block_bytes =
      (Long)mult * (Long)field_elem_type_info(dtype).sizeof_m;
  std::vector<std::vector<char>> fsbytes(fs.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fsbytes[i] = raw_selected_field_bytes(fs[i]);
  }
  std::vector<char> recv_buffer(sp.scp.total_recv_size * block_bytes);
  for (size_t i = 0; i < sp.recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = sp.recv_pack_infos[i];
    memcpy(recv_buffer.data() + pi.buffer_idx * block_bytes,
           fsbytes[pi.local_geos_idx].data() + pi.field_idx * block_bytes,
           pi.size * block_bytes);
  }
  std::vector<char> send_buffer(sp.scp.total_send_size * block_bytes);
  raw_shuffle_comm_back(send_buffer, recv_buffer, sp.scp, block_bytes);
  recv_buffer.clear();
  recv_buffer.shrink_to_fit();
  // In-place target: write its payload through a host view while preserving
  // the field's memory type.
  raw_with_host_field(f, [&](auto& fc) {
    const Long nbytes = fc.field.data_size();
    char* const dp = nbytes == 0 ? NULL : (char*)fc.field.data();
    for (size_t i = 0; i < sp.send_pack_infos.size(); ++i) {
      const ShufflePlanSendPackInfo& pi = sp.send_pack_infos[i];
      qassert((Long)(pi.field_idx + pi.size) * block_bytes <= nbytes);
      memcpy(dp + pi.field_idx * block_bytes,
             send_buffer.data() + pi.buffer_idx * block_bytes,
             pi.size * block_bytes);
    }
  });
  SYNC_NODE();
}

Long raw_selected_field_save_local(const SelectedField& sf,
                                   const FieldSelection& fsel,
                                   const std::string& path,
                                   const FieldPrecision precision,
                                   const FieldEndian endian,
                                   const Coordinate& new_size_node_)
{
  TIMER_VERBOSE_FLOPS("raw_selected_field_save_local");
  if (!sf.is_initialized()) {
    raw_throw_value("field_save: SelectedField is not initialized");
  }
  if (!fsel.f_rank.initialized) {
    raw_throw_value("field_save: field selection is not initialized");
  }
  if (!is_matching_geo(sf.get_geo(), fsel.get_geo())) {
    raw_throw_value("field_save: geometry mismatch");
  }
  if (!sf.get_geo().is_only_local) {
    raw_throw_value("field_save: SelectedField geometry must be local");
  }
  const FieldElemTypeInfo info = field_elem_type_info(sf.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = true;
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  SelectedField out;
  if (precision == FieldPrecision::Native) {
    out = selected_field_copy(sf);
    raw_selected_field_swap_endian(out, (int)info.storage_word_size, stored_big,
                                   do_swap);
  } else {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_save: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (precision == FieldPrecision::Float) {
      if (info.storage_word_size == 4) {
        out = selected_field_copy(sf);
        raw_selected_field_swap_endian(out, 4, stored_big, do_swap);
      } else {
        out = raw_selected_field_to_float_words(sf);
        raw_selected_field_swap_endian(out, 4, stored_big, do_swap);
      }
    } else if (precision == FieldPrecision::Double) {
      if (info.storage_word_size == 8) {
        out = selected_field_copy(sf);
        raw_selected_field_swap_endian(out, 8, stored_big, do_swap);
      } else {
        out = raw_selected_field_to_double_words(sf);
        raw_selected_field_swap_endian(out, 8, stored_big, do_swap);
      }
    } else {
      raw_throw_value("field_save: invalid precision selector");
    }
  }
  const Geometry geo = out.get_geo();
  const Int mult = out.get_multiplicity();
  const Int sizeof_m = (Int)field_elem_type_info(out.elem_type).sizeof_m;
  const Coordinate new_size_node =
      new_size_node_ != Coordinate()
          ? new_size_node_
          : raw_get_default_serial_new_size_node(geo, dist_write_par_limit());
  qassert(new_size_node[0] == 1);
  qassert(new_size_node[1] == 1);
  qassert(new_size_node[2] == 1);
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  if (is_no_shuffle(sp)) {
    // make_shuffle_plan sparse always yields at least the recv shard list.
    if (fsels.empty()) {
      fsels.push_back(fsel);
    }
  }
  qassert(fsels.size() > 0);
  std::vector<SelectedField> sfs;
  raw_shuffle_selected_field(sfs, out, fsels, sp);
  qassert(fsels.size() == sfs.size());
  const Int new_num_node = volume(new_size_node);
  std::vector<Long> n_elems_vec(new_num_node, 0);
  for (size_t i = 0; i < sfs.size(); ++i) {
    const Int id_node = fsels[i].f_rank.geo().geon.id_node;
    n_elems_vec[id_node] = fsels[i].n_elems;
  }
  glb_sum_in_place(n_elems_vec);
  std::vector<Long> data_offset_vec(new_num_node + 1, 0);
  Long total_bytes = 0;
  for (Int i = 0; i < new_num_node; ++i) {
    data_offset_vec[i] = total_bytes;
    total_bytes += n_elems_vec[i] * (Long)mult * sizeof_m;
  }
  data_offset_vec[new_num_node] = total_bytes;
  crc32_t crc = 0;
  for (size_t i = 0; i < sfs.size(); ++i) {
    const Int new_id_node = sfs[i].get_geo().geon.id_node;
    const std::vector<char> bytes = raw_selected_field_bytes(sfs[i]);
    crc ^= crc32_shift(crc32_par(bytes.data(), bytes.size()),
                       (total_bytes - data_offset_vec[new_id_node + 1]));
  }
  glb_sum_in_place(get_data_char(crc));
  if (get_force_field_write_sizeof_M() == 0) {
    qtouch_info(path + ".partial",
                make_selected_field_header(geo, mult, sizeof_m, crc));
  } else {
    const Int forced = get_force_field_write_sizeof_M();
    qassert((mult * sizeof_m) % forced == 0);
    qtouch_info(path + ".partial",
                make_selected_field_header(geo, (mult * sizeof_m) / forced,
                                           forced, crc));
    get_force_field_write_sizeof_M() = 0;
  }
  const Int mpi_tag = 8;
  if (get_id_node() == 0) {
    qassert(sfs.size() > 0);
    QFile fp = qfopen(path + ".partial", "a");
    qassert(not fp.null());
    const Int num_node = get_num_node();
    for (Int new_id_node = 0; new_id_node < new_num_node; ++new_id_node) {
      const Int id_node =
          get_id_node_from_new_id_node(new_id_node, new_num_node, num_node);
      const Long nbytes = n_elems_vec[new_id_node] * (Long)mult * sizeof_m;
      std::vector<char> buf(nbytes);
      if (0 == id_node) {
        const std::vector<char> b = raw_selected_field_bytes(sfs[new_id_node]);
        if (nbytes > 0) {
          memcpy(buf.data(), b.data(), nbytes);
        }
      } else {
        mpi_recv(buf.data(), nbytes, MPI_BYTE, id_node, mpi_tag, get_comm());
      }
      if (nbytes > 0) {
        qfwrite(buf.data(), 1, nbytes, fp);
      }
    }
    qfclose(fp);
  } else {
    for (size_t i = 0; i < sfs.size(); ++i) {
      const std::vector<char> b = raw_selected_field_bytes(sfs[i]);
      mpi_send((void*)b.data(), b.size(), MPI_BYTE, 0, mpi_tag, get_comm());
    }
  }
  qrename_info(path + ".partial", path);
  timer.flops += total_bytes;
  return total_bytes;
}

Long raw_selected_field_load_local(SelectedField& out, const std::string& path,
                                   const FieldSelection& fsel,
                                   const FieldPrecision precision,
                                   const FieldEndian endian,
                                   const Coordinate& new_size_node_)
{
  TIMER_VERBOSE_FLOPS("raw_selected_field_load_local");
  const MemType out_mem_type = out.get_mem_type();
  if (!fsel.f_rank.initialized) {
    raw_throw_value("field_load: field selection is not initialized");
  }
  Coordinate total_site;
  Int multiplicity = 0;
  Int sizeof_M = 0;
  crc32_t crc_info = 0;
  const Long pos = read_selected_geo_info(total_site, multiplicity, sizeof_M,
                                          crc_info, path);
  if (total_site == Coordinate() or multiplicity == 0) {
    return 0;
  }
  const FieldElemTypeInfo info = field_elem_type_info(out.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = true;
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  DataType read_dtype = out.elem_type;
  Int read_mult = multiplicity;
  bool need_word_float = false;
  bool need_word_double = false;
  if (precision == FieldPrecision::Native) {
    if (sizeof_M != (Int)info.sizeof_m) {
      qassert((read_mult * sizeof_M) % (Int)info.sizeof_m == 0);
      read_mult = (read_mult * sizeof_M) / (Int)info.sizeof_m;
    }
  } else if (precision == FieldPrecision::Float) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 4) {
      if (sizeof_M != 4) {
        raw_throw_value("field_load: float precision file size mismatch");
      }
    } else {
      read_dtype = DataType::RealF;
      read_mult = multiplicity;
      need_word_float = true;
    }
  } else if (precision == FieldPrecision::Double) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 8) {
      if (sizeof_M != 8) {
        raw_throw_value("field_load: double precision file size mismatch");
      }
    } else {
      read_dtype = DataType::RealD;
      read_mult = multiplicity;
      need_word_double = true;
    }
  } else {
    raw_throw_value("field_load: invalid precision selector");
  }
  Geometry geo;
  geo.init(total_site);
  qassert(fsel.f_rank.geo() == geo);
  const Coordinate new_size_node =
      new_size_node_ != Coordinate()
          ? new_size_node_
          : raw_get_default_serial_new_size_node(geo, dist_read_par_limit());
  qassert(new_size_node[0] == 1);
  qassert(new_size_node[1] == 1);
  qassert(new_size_node[2] == 1);
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  if (is_no_shuffle(sp) and fsels.empty()) {
    fsels.push_back(fsel);
  }
  const Int new_num_node = volume(new_size_node);
  const Int sizeof_read = (Int)field_elem_type_info(read_dtype).sizeof_m;
  std::vector<SelectedField> sfs(fsels.size());
  for (size_t i = 0; i < sfs.size(); ++i) {
    sfs[i] = SelectedField(fsels[i], read_mult, read_dtype);
    sfs[i].set_mem_type(MemType::Cpu);
  }
  std::vector<Long> n_elems_vec(new_num_node, 0);
  for (size_t i = 0; i < fsels.size(); ++i) {
    const Int id_node = fsels[i].f_rank.geo().geon.id_node;
    n_elems_vec[id_node] = fsels[i].n_elems;
  }
  glb_sum_in_place(n_elems_vec);
  std::vector<Long> data_offset_vec(new_num_node + 1, 0);
  Long total_bytes = 0;
  for (Int i = 0; i < new_num_node; ++i) {
    data_offset_vec[i] = total_bytes;
    total_bytes += n_elems_vec[i] * (Long)read_mult * sizeof_read;
  }
  data_offset_vec[new_num_node] = total_bytes;
  crc32_t crc = 0;
  if (sfs.size() > 0) {
    QFile fp = qfopen(path, "r");
    qassert(not fp.null());
    qfseek(fp, pos + data_offset_vec[sfs[0].get_geo().geon.id_node], SEEK_SET);
    for (size_t i = 0; i < sfs.size(); ++i) {
      const Int new_id_node = sfs[i].get_geo().geon.id_node;
      DataView v = sfs[i].view();
      const Long n = (Long)v.element_count * (Long)v.itemsize;
      const Long got = qfread(v.data_mut, 1, n, fp);
      if (got != n) {
        qfclose(fp);
        raw_throw_error("field_load: selected field file is truncated");
      }
      crc ^= crc32_shift(crc32_par(v.data, n),
                         (total_bytes - data_offset_vec[new_id_node + 1]));
    }
    qfclose(fp);
  }
  glb_sum_in_place(get_data_char(crc));
  if (crc != crc_info) {
    raw_throw_error(ssprintf(
        "field_load: selected field crc mismatch %08X vs %08X", crc, crc_info));
  }
  // raw shuffle back into a SelectedField of the read dtype/multiplicity
  SelectedField data_sf(fsel, read_mult, read_dtype);
  data_sf.set_mem_type(MemType::Cpu);
  raw_shuffle_selected_field_back(data_sf, sfs, fsels, sp);
  raw_selected_field_swap_endian(
      data_sf, (Int)field_elem_type_info(read_dtype).storage_word_size,
      stored_big, do_swap);
  if (need_word_float) {
    out = raw_selected_field_from_float_words(data_sf, out.elem_type);
  } else if (need_word_double) {
    out = raw_selected_field_from_double_words(data_sf, out.elem_type);
  } else {
    out = data_sf;
  }
  out.set_mem_type(out_mem_type);
  timer.flops += total_bytes;
  return total_bytes;
}

static Field raw_archive_prepare_field_save(const Field& f,
                                            const FieldPrecision precision,
                                            const FieldEndian endian)
{
  const FieldElemTypeInfo info = field_elem_type_info(f.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = false;  // archive little
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  Field out;
  if (precision == FieldPrecision::Native) {
    out = field_copy(f);
    raw_field_swap_endian(out, (int)info.storage_word_size, stored_big,
                          do_swap);
    return out;
  }
  if (!info.supports_precision_io) {
    raw_throw_value("field_save: precision conversion is not supported for '" +
                    std::string(info.name) + "'");
  }
  if (precision == FieldPrecision::Float) {
    if (info.storage_word_size == 4) {
      out = field_copy(f);
      raw_field_swap_endian(out, 4, stored_big, do_swap);
    } else {
      out = raw_field_to_float_words(f);
      raw_field_swap_endian(out, 4, stored_big, do_swap);
    }
    return out;
  }
  if (precision == FieldPrecision::Double) {
    if (info.storage_word_size == 8) {
      out = field_copy(f);
      raw_field_swap_endian(out, 8, stored_big, do_swap);
    } else {
      out = raw_field_to_double_words(f);
      raw_field_swap_endian(out, 8, stored_big, do_swap);
    }
    return out;
  }
  raw_throw_value("field_save: invalid precision selector");
}

static SelectedField raw_archive_prepare_selected_save(
    const SelectedField& sf, const FieldPrecision precision,
    const FieldEndian endian)
{
  const FieldElemTypeInfo info = field_elem_type_info(sf.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = false;
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  if (precision == FieldPrecision::Native) {
    SelectedField out = selected_field_copy(sf);
    raw_selected_field_swap_endian(out, (int)info.storage_word_size, stored_big,
                                   do_swap);
    return out;
  }
  if (!info.supports_precision_io) {
    raw_throw_value("field_save: precision conversion is not supported for '" +
                    std::string(info.name) + "'");
  }
  if (precision == FieldPrecision::Float) {
    if (info.storage_word_size == 4) {
      SelectedField out = selected_field_copy(sf);
      raw_selected_field_swap_endian(out, 4, stored_big, do_swap);
      return out;
    }
    SelectedField out = raw_selected_field_to_float_words(sf);
    raw_selected_field_swap_endian(out, 4, stored_big, do_swap);
    return out;
  }
  if (precision == FieldPrecision::Double) {
    if (info.storage_word_size == 8) {
      SelectedField out = selected_field_copy(sf);
      raw_selected_field_swap_endian(out, 8, stored_big, do_swap);
      return out;
    }
    SelectedField out = raw_selected_field_to_double_words(sf);
    raw_selected_field_swap_endian(out, 8, stored_big, do_swap);
    return out;
  }
  raw_throw_value("field_save: invalid precision selector");
}

Long raw_field_archive_save(const Field& f, ShuffledFieldsWriter& sfw,
                            const std::string& fn,
                            const FieldPrecision precision,
                            const FieldEndian endian, const bool skip_if_exists)
{
  TIMER_VERBOSE_FLOPS("raw_field_archive_save");
  if (!f.is_initialized()) {
    raw_throw_value("field_save: field is not initialized");
  }
  if (skip_if_exists) {
    if (fn.empty()) {
      raw_throw_value("field_save: skip_if_exists requires field_name");
    }
    if (does_file_exist_sync_node(sfw, fn)) {
      return 0;
    }
  }
  Field out = raw_archive_prepare_field_save(f, precision, endian);
  const Geometry geo = out.get_geo();
  const Coordinate total_site = geo.total_site();
  const ShufflePlan& sp = get_shuffle_plan(total_site, sfw.new_size_node);
  std::vector<Field> fs;
  raw_shuffle_field(fs, out, sp);
  qassert(fs.size() == sfw.fws.size());
  Long total_bytes = 0;
  const Int num_node = volume(sfw.new_size_node);
  const Int n_cycle = std::max(1, num_node / dist_write_par_limit());
  for (Int cycle = 0; cycle < n_cycle; ++cycle) {
    for (size_t i = 0; i < fs.size(); ++i) {
      const Int id_node = sfw.fws[i].geon.id_node;
      qassert(0 <= id_node && id_node < num_node);
      if (id_node % n_cycle == cycle) {
        const std::vector<char> bytes = raw_field_bytes(fs[i]);
        std::vector<char> data = bytes;
        total_bytes +=
            write(sfw.fws[i], fn, fs[i].get_geo(), get_data(data), false);
      }
    }
    SYNC_NODE();
  }
  glb_sum_in_place(total_bytes);
  save_fields_index(sfw, fn);
  timer.flops += total_bytes;
  return total_bytes;
}

static Long raw_archive_read_field_shards(
    std::vector<Field>& fs, Coordinate& total_site, Int& multiplicity,
    const DataType read_dtype, ShuffledFieldsReader& sfr, const std::string& fn)
{
  const size_t n = sfr.frs.size();
  std::vector<Coordinate> ts(n);
  std::vector<std::vector<char>> datas(n);
  std::vector<char> sparses(n, 0);
  std::vector<Long> counts(n, 0);
  Long total_bytes = 0;
  Long zero_size_count = 0;
  const Int num_node = volume(sfr.new_size_node);
  const Int n_cycle = std::max(1, num_node / dist_read_par_limit());
  for (Int cycle = 0; cycle < n_cycle; ++cycle) {
    for (size_t i = 0; i < n; ++i) {
      const Int id_node = sfr.frs[i].geon.id_node;
      qassert(0 <= id_node && id_node < num_node);
      if (id_node % n_cycle == cycle) {
        bool is_sp = false;
        const Long bytes = read(sfr.frs[i], fn, ts[i], datas[i], is_sp);
        sparses[i] = is_sp ? 1 : 0;
        counts[i] = bytes;
        if (0 == bytes) {
          zero_size_count += 1;
          qassert(0 == total_bytes);
        } else {
          total_bytes += bytes;
        }
      }
    }
    SYNC_NODE();
  }
  glb_sum_in_place(total_bytes);
  if (0 != zero_size_count) {
    qassert(0 == total_bytes);
  }
  if (0 == total_bytes) {
    return 0;
  }
  total_site = Coordinate();
  multiplicity = 0;
  // Construct each shard independently: std::vector::assign(n, value) copies
  // one value n times, which shares qlat MemoryView slots; later per-shard
  // deep assignment could not write into the shared destination.
  fs.clear();
  fs.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    fs.emplace_back(read_dtype);
  }
  const Int sizeof_read = (Int)field_elem_type_info(read_dtype).sizeof_m;
  for (size_t i = 0; i < n; ++i) {
    if (counts[i] == 0) {
      fs[i] = Field(read_dtype);
      continue;
    }
    const GeometryNode& geon = sfr.frs[i].geon;
    qassert(ts[i] != Coordinate());
    if (total_site == Coordinate()) {
      total_site = ts[i];
    } else {
      qassert(total_site == ts[i]);
    }
    const Coordinate node_site = ts[i] / geon.size_node;
    const Long local_volume = volume(node_site);
    std::vector<char> data = datas[i];
    if (sparses[i]) {
      data = bitset_decompress(data, local_volume);
    }
    if (data.empty()) {
      fs[i] = Field(read_dtype);
      continue;
    }
    const Long local_data_size = (Long)data.size();
    qassert(local_data_size % local_volume == 0);
    const Long site_data_size = local_data_size / local_volume;
    qassert(site_data_size % sizeof_read == 0);
    const Int mult = (Int)(site_data_size / sizeof_read);
    if (multiplicity == 0) {
      multiplicity = mult;
    } else {
      qassert(multiplicity == mult);
    }
    Geometry geo;
    geo.init(geon, node_site);
    fs[i] = raw_field_from_bytes(geo, mult, read_dtype, data);
  }
  // A sparse selected-field record read as a full Field: shards with no
  // selected points carry no compressed payload and must become zero fields
  // with the same geometry/multiplicity (cf. set_field_info_from_fields).
  // File-layout shards can all live on another rank (e.g. an existing QAR
  // layout with fewer file nodes than the current MPI job); broadcast the
  // record metadata from whichever rank actually holds the shard payload.
  const Long total_bytes_global = total_bytes;
  if (0 == total_bytes_global) {
    return 0;
  }
  total_site = f_bcast_any(total_site, total_site != Coordinate());
  multiplicity = f_bcast_any(multiplicity, multiplicity != 0);
  if (0 == multiplicity) {
    raw_throw_value(
        "field_load: selected field record has no selected points; cannot "
        "determine multiplicity");
  }
  for (size_t i = 0; i < n; ++i) {
    if (counts[i] == 0 or fs[i].is_initialized()) {
      continue;
    }
    const GeometryNode& geon = sfr.frs[i].geon;
    const Coordinate node_site = total_site / geon.size_node;
    const Long local_volume = volume(node_site);
    Geometry geo;
    geo.init(geon, node_site);
    const Long nbytes = local_volume * (Long)multiplicity * (Long)sizeof_read;
    std::vector<char> zeros((size_t)nbytes, 0);
    fs[i] = raw_field_from_bytes(geo, multiplicity, read_dtype, zeros);
  }
  return total_bytes;
}

Long raw_field_archive_load(Field& out, ShuffledFieldsReader& sfr,
                            const std::string& fn,
                            const FieldPrecision precision,
                            const FieldEndian endian)
{
  TIMER_VERBOSE_FLOPS("raw_field_archive_load");
  const MemType out_mem_type = out.get_mem_type();
  const FieldElemTypeInfo info = field_elem_type_info(out.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = false;
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  DataType read_dtype = out.elem_type;
  bool need_float = false;
  bool need_double = false;
  if (precision == FieldPrecision::Native) {
    // read target dtype directly
  } else if (precision == FieldPrecision::Float) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 4) {
      read_dtype = out.elem_type;
    } else {
      read_dtype = DataType::RealF;
      need_float = true;
    }
  } else if (precision == FieldPrecision::Double) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 8) {
      read_dtype = out.elem_type;
    } else {
      read_dtype = DataType::RealD;
      need_double = true;
    }
  } else {
    raw_throw_value("field_load: invalid precision selector");
  }
  std::vector<Field> fs;
  Coordinate total_site;
  Int mult = 0;
  const Long total_bytes =
      raw_archive_read_field_shards(fs, total_site, mult, read_dtype, sfr, fn);
  if (total_bytes == 0) {
    return 0;
  }
  Geometry geo;
  geo.init(total_site);
  Field raw(geo, mult, read_dtype);
  raw.set_mem_type(MemType::Cpu);
  const ShufflePlan& sp = get_shuffle_plan(total_site, sfr.new_size_node);
  raw_shuffle_field_back(raw, fs, sp);
  const FieldElemTypeInfo read_info = field_elem_type_info(read_dtype);
  raw_field_swap_endian(raw, (int)read_info.storage_word_size, stored_big,
                        do_swap);
  if (need_float) {
    out = raw_field_from_float_words(raw, out.elem_type);
  } else if (need_double) {
    out = raw_field_from_double_words(raw, out.elem_type);
  } else {
    out = raw;
  }
  out.set_mem_type(out_mem_type);
  timer.flops += total_bytes;
  return total_bytes;
}

Long raw_selected_field_archive_save(const SelectedField& sf,
                                     const FieldSelection& fsel,
                                     ShuffledFieldsWriter& sfw,
                                     const std::string& fn,
                                     const FieldPrecision precision,
                                     const FieldEndian endian,
                                     const bool skip_if_exists)
{
  TIMER_VERBOSE_FLOPS("raw_selected_field_archive_save");
  if (!sf.is_initialized()) {
    raw_throw_value("field_save: SelectedField is not initialized");
  }
  if (!fsel.f_rank.initialized) {
    raw_throw_value("field_save: field selection is not initialized");
  }
  if (!is_matching_geo(sf.get_geo(), fsel.get_geo())) {
    raw_throw_value("field_save: geometry mismatch");
  }
  if (skip_if_exists) {
    if (fn.empty()) {
      raw_throw_value("field_save: skip_if_exists requires field_name");
    }
    if (does_file_exist_sync_node(sfw, fn)) {
      return 0;
    }
  }
  SelectedField out = raw_archive_prepare_selected_save(sf, precision, endian);
  const ShuffledBitSet sbs = mk_shuffled_bitset(fsel, sfw.new_size_node);
  std::vector<SelectedField> sfs;
  raw_shuffle_selected_field(sfs, out, sbs.fsels, sbs.sp);
  qassert(sfs.size() == sfw.fws.size());
  Long total_bytes = 0;
  const Int num_node = volume(sfw.new_size_node);
  const Int n_cycle = std::max(1, num_node / dist_write_par_limit());
  for (Int cycle = 0; cycle < n_cycle; ++cycle) {
    for (size_t i = 0; i < sfs.size(); ++i) {
      const Int id_node = sfw.fws[i].geon.id_node;
      qassert(0 <= id_node && id_node < num_node);
      if (id_node % n_cycle == cycle) {
        const std::vector<char> raw_sf = raw_selected_field_bytes(sfs[i]);
        std::vector<char> data(sbs.vbs[i].bytes.size());
        for (size_t k = 0; k < data.size(); ++k) {
          data[k] = (char)sbs.vbs[i].bytes[k];
        }
        data.insert(data.end(), raw_sf.begin(), raw_sf.end());
        total_bytes +=
            write(sfw.fws[i], fn, sfs[i].get_geo(), get_data(data), true);
      }
    }
    SYNC_NODE();
  }
  glb_sum_in_place(total_bytes);
  save_fields_index(sfw, fn);
  timer.flops += total_bytes;
  return total_bytes;
}

static Long raw_archive_read_selected_shards(
    std::vector<SelectedField>& sfs, std::vector<FieldSelection>& fsels,
    std::vector<Field>& rank_shards, Coordinate& total_site, Int& mult,
    const DataType read_dtype, ShuffledFieldsReader& sfr, const std::string& fn,
    const ShuffledBitSet* known_sbs)
{
  const size_t n = sfr.frs.size();
  std::vector<Coordinate> ts(n);
  std::vector<std::vector<char>> datas(n);
  std::vector<char> sparses(n, 0);
  std::vector<Long> counts(n, 0);
  Long total_bytes = 0;
  Long zero_size_count = 0;
  const Int num_node = volume(sfr.new_size_node);
  const Int n_cycle = std::max(1, num_node / dist_read_par_limit());
  for (Int cycle = 0; cycle < n_cycle; ++cycle) {
    for (size_t i = 0; i < n; ++i) {
      const Int id_node = sfr.frs[i].geon.id_node;
      qassert(0 <= id_node && id_node < num_node);
      if (id_node % n_cycle == cycle) {
        bool is_sp = false;
        const Long bytes = read(sfr.frs[i], fn, ts[i], datas[i], is_sp);
        sparses[i] = is_sp ? 1 : 0;
        counts[i] = bytes;
        if (0 == bytes) {
          zero_size_count += 1;
          qassert(0 == total_bytes);
        } else {
          total_bytes += bytes;
        }
      }
    }
    SYNC_NODE();
  }
  glb_sum_in_place(total_bytes);
  if (0 != zero_size_count) {
    qassert(0 == total_bytes);
  }
  if (0 == total_bytes) {
    return 0;
  }
  total_site = Coordinate();
  mult = 0;
  const Int sizeof_read = (Int)field_elem_type_info(read_dtype).sizeof_m;
  // Construct each shard independently: std::vector::assign(n, value) copies
  // one value n times, which shares qlat MemoryView slots; the later
  // per-shard deep assignment (fsels[i] = ...) would then fail
  // can_write_memory() on the shared destination.
  sfs.clear();
  sfs.reserve(n);
  fsels.clear();
  fsels.reserve(n);
  rank_shards.clear();
  rank_shards.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    sfs.emplace_back(read_dtype);
    fsels.emplace_back();
    rank_shards.emplace_back(read_dtype);
  }
  for (size_t i = 0; i < n; ++i) {
    if (counts[i] == 0) {
      continue;
    }
    qassert(sparses[i]);
    const GeometryNode& geon = sfr.frs[i].geon;
    total_site = ts[i];
    const Coordinate node_site = ts[i] / geon.size_node;
    const Long local_volume = volume(node_site);
    const size_t nbytes = 1 + (local_volume - 1) / 8;
    qassert(datas[i].size() >= nbytes);
    Geometry geo_shard;
    geo_shard.init(geon, node_site);
    BitSet bs(local_volume);
    bs.set(datas[i].data(), nbytes);
    if (bs.cN == 0) {
      if (known_sbs == nullptr) {
        FieldSelection sfsel;
        sfsel.f_rank.init(geo_shard, 1);
        bs.set_f_rank(sfsel.f_rank);
        update_field_selection(sfsel);
        fsels[i] = sfsel;
        Field rank_shard(geo_shard, 1, DataType::Long);
        rank_shard.set_mem_type(MemType::Cpu);
        DataView rv = rank_shard.view();
        const std::vector<char> rbytes = raw_field_like_bytes(
            static_cast<const FieldT<int64_t>&>(sfsel.f_rank));
        qassert((Long)rv.element_count * (Long)rv.itemsize ==
                (Long)rbytes.size());
        if (!rbytes.empty()) {
          memcpy(rv.data_mut, rbytes.data(), rbytes.size());
        }
        rank_shards[i] = rank_shard;
      } else {
        fsels[i] = known_sbs->fsels[i];
      }
      sfs[i] = SelectedField(read_dtype);
      continue;
    }
    const Long sz_compressed = (Long)datas[i].size() - (Long)nbytes;
    qassert(sz_compressed % bs.cN == 0);
    const Long sz_block = sz_compressed / bs.cN;
    qassert(sz_block % sizeof_read == 0);
    const Int shard_mult = (Int)(sz_block / sizeof_read);
    if (mult == 0) {
      mult = shard_mult;
    } else {
      qassert(mult == shard_mult);
    }
    const char* raw_data = datas[i].data() + nbytes;
    const Long block_bytes = sz_block;
    if (known_sbs != nullptr) {
      const FieldSelection& shard_fsel = known_sbs->fsels[i];
      fsels[i] = shard_fsel;
      SelectedField s(shard_fsel, shard_mult, read_dtype);
      s.set_mem_type(MemType::Cpu);
      std::vector<Long> pos_of_local(local_volume, -1);
      Long pos = 0;
      for (Long l = 0; l < local_volume; ++l) {
        if (bs.get(l)) {
          pos_of_local[l] = pos;
          pos += 1;
        }
      }
      DataView v = s.view();
      // Selection metadata is dual Both on CUDA/HIP (or explicit Acc):
      // stage a read-only host view before indexing the metadata payload.
      HostReadView<Long> indices_view(shard_fsel.indices);
      for (Long k = 0; k < indices_view.size(); ++k) {
        const Long l = indices_view[k];
        qassert(0 <= l && l < local_volume);
        const Long p = pos_of_local[l];
        if (p < 0) {
          raw_throw_error(
              "field_load: selected field does not contain "
              "receiver selection");
        }
        memcpy((char*)v.data_mut + k * block_bytes, raw_data + p * block_bytes,
               block_bytes);
      }
      sfs[i] = s;
    } else {
      FieldSelection sfsel;
      sfsel.f_rank.init(geo_shard, 1);
      bs.set_f_rank(sfsel.f_rank);
      update_field_selection(sfsel);
      fsels[i] = sfsel;
      SelectedField s(sfsel, shard_mult, read_dtype);
      s.set_mem_type(MemType::Cpu);
      DataView v = s.view();
      qassert((Long)v.element_count * (Long)v.itemsize ==
              (Long)bs.cN * block_bytes);
      memcpy(v.data_mut, raw_data, (size_t)((Long)bs.cN * block_bytes));
      sfs[i] = s;
      Field rank_shard(geo_shard, 1, DataType::Long);
      rank_shard.set_mem_type(MemType::Cpu);
      DataView rv = rank_shard.view();
      const std::vector<char> rbytes = raw_field_like_bytes(
          static_cast<const FieldT<int64_t>&>(sfsel.f_rank));
      qassert((Long)rv.element_count * (Long)rv.itemsize ==
              (Long)rbytes.size());
      if (!rbytes.empty()) {
        memcpy(rv.data_mut, rbytes.data(), rbytes.size());
      }
      rank_shards[i] = rank_shard;
    }
  }
  if (0 != total_bytes) {
    total_site = f_bcast_any(total_site, total_site != Coordinate());
    mult = f_bcast_any(mult, mult != 0);
  }
  return total_bytes;
}

Long raw_selected_field_archive_load(SelectedField& out,
                                     ShuffledFieldsReader& sfr,
                                     const std::string& fn,
                                     const FieldPrecision precision,
                                     const FieldEndian endian,
                                     const FieldSelection* known_fsel)
{
  TIMER_VERBOSE_FLOPS("raw_selected_field_archive_load");
  const MemType out_mem_type = out.get_mem_type();
  const FieldElemTypeInfo info = field_elem_type_info(out.elem_type);
  bool do_swap = false;
  bool stored_big = false;
  if (endian == FieldEndian::Auto) {
    do_swap = true;
    stored_big = false;
  } else {
    raw_choose_endian(endian, stored_big, do_swap);
    stored_big = raw_endian_is_big(endian);
  }
  DataType read_dtype = out.elem_type;
  bool need_float = false;
  bool need_double = false;
  if (precision == FieldPrecision::Native) {
  } else if (precision == FieldPrecision::Float) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 4) {
      read_dtype = out.elem_type;
    } else {
      read_dtype = DataType::RealF;
      need_float = true;
    }
  } else if (precision == FieldPrecision::Double) {
    if (!info.supports_precision_io) {
      raw_throw_value(
          "field_load: precision conversion is not supported for '" +
          std::string(info.name) + "'");
    }
    if (info.storage_word_size == 8) {
      read_dtype = out.elem_type;
    } else {
      read_dtype = DataType::RealD;
      need_double = true;
    }
  } else {
    raw_throw_value("field_load: invalid precision selector");
  }
  ShuffledBitSet known_sbs;
  const ShuffledBitSet* known_sbs_ptr = nullptr;
  if (known_fsel != nullptr) {
    known_sbs = mk_shuffled_bitset(*known_fsel, sfr.new_size_node);
    known_sbs_ptr = &known_sbs;
  }
  std::vector<SelectedField> sfs;
  std::vector<FieldSelection> fsels;
  std::vector<Field> rank_shards;
  Coordinate total_site;
  Int mult = 0;
  const Long total_bytes = raw_archive_read_selected_shards(
      sfs, fsels, rank_shards, total_site, mult, read_dtype, sfr, fn,
      known_sbs_ptr);
  if (total_bytes == 0) {
    return 0;
  }
  Geometry geo;
  geo.init(total_site);
  FieldSelection recovered;
  const FieldSelection* use_fsel = known_fsel;
  if (known_fsel == nullptr) {
    Field rank_global(geo, 1, DataType::Long);
    rank_global.set_mem_type(MemType::Cpu);
    const ShufflePlan& sp = get_shuffle_plan(total_site, sfr.new_size_node);
    raw_shuffle_field_back(rank_global, rank_shards, sp);
    recovered.f_rank.init(geo, 1);
    DataView rv = rank_global.view();
    // recovered.f_rank is selection metadata (dual Both on CUDA/HIP): write
    // through the host view so the copied ranks are flushed back to Acc
    // before update_field_selection stages its read-only host view.
    with_host_field(static_cast<FieldT<int64_t>&>(recovered.f_rank),
                    [&](FieldT<int64_t>& f_rank_host) {
                      const Long n = f_rank_host.field.data_size();
                      qassert((Long)rv.element_count * (Long)rv.itemsize == n);
                      if (n > 0) {
                        memcpy((void*)f_rank_host.field.data(), rv.data,
                               (size_t)n);
                      }
                    });
    update_field_selection(recovered);
    use_fsel = &recovered;
  }
  SelectedField raw_sf;
  std::vector<FieldSelection> plan_fsels;
  const ShufflePlan sp2 =
      make_shuffle_plan(plan_fsels, *use_fsel, sfr.new_size_node);
  if (known_sbs_ptr != nullptr) {
    raw_sf = SelectedField(known_sbs.fsel, mult, read_dtype);
    raw_sf.set_mem_type(MemType::Cpu);
    raw_shuffle_selected_field_back(raw_sf, sfs, known_sbs.fsels, known_sbs.sp);
  } else {
    raw_sf = SelectedField(*use_fsel, mult, read_dtype);
    raw_sf.set_mem_type(MemType::Cpu);
    raw_shuffle_selected_field_back(raw_sf, sfs, plan_fsels, sp2);
  }
  const FieldElemTypeInfo read_info = field_elem_type_info(read_dtype);
  raw_selected_field_swap_endian(raw_sf, (int)read_info.storage_word_size,
                                 stored_big, do_swap);
  if (need_float) {
    out = raw_selected_field_from_float_words(raw_sf, out.elem_type);
  } else if (need_double) {
    out = raw_selected_field_from_double_words(raw_sf, out.elem_type);
  } else {
    out = raw_sf;
  }
  out.set_mem_type(out_mem_type);
  timer.flops += total_bytes;
  return total_bytes;
}

static LatDim raw_lat_dim_number(const std::string& name, const Long start,
                                 const Long end, const Long inc = 1)
{
  LatDim dim;
  dim.name = name;
  if (start == 0 and inc == 1) {
    dim.size = end + 1;
  } else {
    for (Long i = start; i <= end; i += inc) {
      dim.size += 1;
      dim.indices.push_back(show(i));
    }
  }
  return dim;
}

LatData raw_selected_points_to_lat_data(const SelectedPoints& sp)
{
  if (!sp.is_initialized()) {
    raw_throw_value("save_selected_points: SelectedPoints is not initialized");
  }
  if (sp.get_points_dist_type() != PointsDistType::Global) {
    raw_throw_value(
        "save_selected_points: SelectedPoints points_dist_type "
        "must be Global");
  }
  const FieldElemTypeInfo info = field_elem_type_info(sp.elem_type);
  if (!info.supports_lat_data) {
    raw_throw_value("save_selected_points: dtype '" + std::string(info.name) +
                    "' is not supported by the SelectedPoints LatData format");
  }
  const DataType lat_dtype = info.lat_data_dtype;
  const Long m_factor = (Long)info.lat_data_m_factor;
  const Long itemsize = (Long)dtype_itemsize(lat_dtype);
  Qassert(m_factor == 1);
  if (itemsize <= 0 || (Long)info.sizeof_m % itemsize != 0) {
    raw_throw_value("save_selected_points: incompatible LatData element size");
  }
  const Long n_v = (Long)info.sizeof_m / itemsize;
  if (n_v <= 0) {
    raw_throw_value("save_selected_points: invalid LatData component count");
  }
  const Long n_points = sp.get_n_points();
  const Int mult = sp.get_multiplicity();
  const Long m_dim = (Long)mult * m_factor;
  LatInfo linfo;
  linfo.push_back(raw_lat_dim_number("idx", 0, n_points - 1));
  linfo.push_back(raw_lat_dim_number("m", 0, m_dim - 1));
  linfo.push_back(raw_lat_dim_number("v", 0, n_v - 1));
  LatData ld = LatData::from_info(linfo, lat_dtype);
  const std::vector<char> bytes = std::visit(
      [](const auto& x) { return raw_points_like_bytes(x); }, sp.data);
  DataView lv = ld.view();
  qassert((Long)lv.element_count * (Long)lv.itemsize == (Long)bytes.size());
  if (!bytes.empty()) {
    memcpy(lv.data_mut, bytes.data(), bytes.size());
  }
  return ld;
}

void raw_selected_points_from_lat_data(SelectedPoints& sp, const LatData& ld)
{
  const MemType sp_mem_type = sp.get_mem_type();
  const FieldElemTypeInfo info = field_elem_type_info(sp.elem_type);
  if (!info.supports_lat_data) {
    raw_throw_value("load_selected_points: dtype '" + std::string(info.name) +
                    "' is not supported by the SelectedPoints LatData format");
  }
  const DataType lat_dtype = info.lat_data_dtype;
  if (ld.dtype != lat_dtype) {
    raw_throw_value(
        ssprintf("load_selected_points: expected dtype '%s', got '%s'.",
                 dtype_name(lat_dtype).c_str(), dtype_name(ld.dtype).c_str()));
  }
  const LatInfo linfo = ld.info();
  if (linfo.size() != 3 || linfo[0].name != "idx" || linfo[1].name != "m" ||
      linfo[2].name != "v") {
    raw_throw_value("load_selected_points: invalid LatData dimensions");
  }
  const Long n_points = linfo[0].size;
  const Long m_dim = linfo[1].size;
  const Long n_v = linfo[2].size;
  const Long m_factor = (Long)info.lat_data_m_factor;
  const Long itemsize = (Long)dtype_itemsize(lat_dtype);
  Qassert(m_factor == 1);
  if (itemsize <= 0 || (Long)info.sizeof_m % itemsize != 0) {
    raw_throw_value("load_selected_points: incompatible LatData element size");
  }
  const Long expected_n_v = (Long)info.sizeof_m / itemsize;
  if (n_v != expected_n_v) {
    raw_throw_value("load_selected_points: LatData v dimension mismatch");
  }
  Qassert(m_factor == 1);
  const Long field_mult = m_dim;
  if (n_points < 0 || field_mult < 0 || field_mult > (Long)INT32_MAX) {
    raw_throw_value("load_selected_points: invalid LatData shape");
  }
  SelectedPoints out(n_points, (Int)field_mult, PointsDistType::Global,
                     sp.elem_type);
  out.set_mem_type(MemType::Cpu);
  const DataView lv = ld.view();
  DataView ov = out.view();
  const Long nbytes = (Long)ov.element_count * (Long)ov.itemsize;
  if ((Long)lv.element_count * (Long)lv.itemsize != nbytes) {
    raw_throw_error("load_selected_points: LatData payload size mismatch");
  }
  if (nbytes > 0) {
    memcpy(ov.data_mut, lv.data, nbytes);
  }
  sp = out;
  sp.set_mem_type(sp_mem_type);
}

static std::string raw_selected_points_save_str(const SelectedPoints& sp)
{
  const LatData ld = raw_selected_points_to_lat_data(sp);
  return ld.save_str();
}

static void raw_selected_points_bcast(SelectedPoints& sp, const Int root)
{
  if (get_num_node() <= 1) {
    return;
  }
  const MemType sp_mem_type = sp.get_mem_type();
  if (get_id_node() == root) {
    Qassert(sp.is_initialized());
    Qassert(sp.get_points_dist_type() == PointsDistType::Global);
  }
  Long n_points = get_id_node() == root ? sp.get_n_points() : 0;
  Int mult = get_id_node() == root ? sp.get_multiplicity() : 0;
  bcast(n_points, root);
  bcast(mult, root);
  if (get_id_node() != root) {
    sp = SelectedPoints(n_points, mult, PointsDistType::Global, sp.elem_type);
    sp.set_mem_type(MemType::Cpu);
  }
  std::vector<char> bytes;
  if (get_id_node() == root) {
    bytes = std::visit([](const auto& x) { return raw_points_like_bytes(x); },
                       sp.data);
  } else {
    DataView v = sp.view();
    bytes.resize(v.element_count * v.itemsize);
  }
  std::vector<Char> cbytes(bytes.size());
  if (!bytes.empty()) {
    memcpy(cbytes.data(), bytes.data(), bytes.size());
  }
  Vector<Char> vb = get_data(cbytes);
  bcast(vb, root);
  if (get_id_node() != root and not cbytes.empty()) {
    DataView v = sp.view();
    memcpy(v.data_mut, cbytes.data(), cbytes.size());
  }
  sp.set_mem_type(sp_mem_type);
}

void raw_save_selected_points(const SelectedPoints& sp, QFile& qfile,
                              const bool is_sync_node)
{
  TIMER_VERBOSE("raw_save_selected_points");
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    qwrite_data(raw_selected_points_save_str(sp), qfile);
  }
  if (is_sync_node) {
    sync_node("save_selected_points");
  }
}

void raw_load_selected_points(SelectedPoints& sp, QFile& qfile,
                              const bool is_sync_node)
{
  TIMER_VERBOSE("raw_load_selected_points");
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    LatData ld;
    ld.load(qfile);
    raw_selected_points_from_lat_data(sp, ld);
  }
  if (is_sync_node) {
    raw_selected_points_bcast(sp, root);
  }
}

void raw_save_selected_points(const SelectedPoints& sp, const std::string& fn,
                              const bool is_sync_node)
{
  TIMER_VERBOSE("raw_save_selected_points");
  QFile qfile;
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    qfile = qfopen(fn + ".partial", "w");
    raw_save_selected_points(sp, qfile, false);
    qfclose(qfile);
    qrename(fn + ".partial", fn);
  }
  if (is_sync_node) {
    sync_node("save_selected_points");
  }
}

void raw_load_selected_points(SelectedPoints& sp, const std::string& fn,
                              const bool is_sync_node)
{
  TIMER_VERBOSE("raw_load_selected_points");
  QFile qfile;
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    qfile = qfopen(fn, "r");
    raw_load_selected_points(sp, qfile, false);
    qfclose(qfile);
  }
  if (is_sync_node) {
    raw_selected_points_bcast(sp, root);
  }
}

std::string raw_save_selected_points_str(const SelectedPoints& sp,
                                         const bool is_sync_node)
{
  TIMER_VERBOSE("raw_save_selected_points_str");
  const Int root = 0;
  std::string ret;
  if (not is_sync_node or get_id_node() == root) {
    ret = raw_selected_points_save_str(sp);
  }
  if (is_sync_node) {
    sync_node("save_selected_points_str");
  }
  return ret;
}

void raw_load_selected_points_str(SelectedPoints& sp, std::string& content,
                                  const bool is_sync_node)
{
  TIMER_VERBOSE("raw_load_selected_points_str");
  const Int root = 0;
  if (not is_sync_node or get_id_node() == root) {
    LatData ld;
    ld.load_str(content);
    raw_selected_points_from_lat_data(sp, ld);
  }
  if (is_sync_node) {
    raw_selected_points_bcast(sp, root);
  }
}

}  // namespace qlat
