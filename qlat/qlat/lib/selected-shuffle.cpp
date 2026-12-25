#include <qlat/selected-shuffle.h>

#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "qlat-utils/coordinate.h"
#include "qlat-utils/mpi-auto.h"
#include "qlat-utils/qacc.h"
#include "qlat-utils/timer.h"
#include "qlat-utils/types.h"
#include "qlat-utils/vector.h"
#include "qlat/core.h"
#include "qlat/mpi.h"

namespace qlat
{  //

namespace
{

bool vector_has_exec_access(const vector<Char>& v)
// Whether the vector's storage is accessible from the side that executes the
// CommAcc qmem_for kernels.  A CPU-only build has a single host side.
{
#ifdef QLAT_USE_ACC
  if (v.n == 0) {
    return true;
  }
  if (get_eff_mem_type(MemType::CommAcc) == MemType::Acc) {
    return v.memory_view.get_p_acc() != NULL;
  }
  return v.memory_view.p != NULL;
#else
  (void)v;
  return true;
#endif
}

bool vector_has_host_access(const vector<Char>& v);

void reuse_shuffle_buffer(SelectedPointsT<Char>& buf, const Long n_points,
                          const Int multiplicity,
                          const PointsDistType points_dist_type,
                          const MemType mem_type = MemType::CommAcc)
{
  if (buf.initialized && buf.n_points == n_points &&
      buf.multiplicity == multiplicity &&
      buf.points_dist_type == points_dist_type &&
      (n_points == 0 or get_eff_mem_type(buf.points.get_mem_type()) ==
                            get_eff_mem_type(mem_type))) {
    return;
  }
  buf.init();
  // Explicit target: an existing slot may still carry the previous call's
  // type even when the new target equals the build default.
  buf.set_mem_type(mem_type);
  buf.init(n_points, multiplicity, points_dist_type);
}

MemType resolve_shuffle_dest_mem_type(
    const std::optional<MemType>& requested_dest_mem_type,
    const std::vector<SelectedPointsT<Char>>& src_vec,
    const vector<Long>& expected_n_points)
// Resolve the shuffle destination memory type (cheap data movement):
// an explicit Cpu or Acc request is honored; the auto policy selects Acc only
// for uniform explicit Acc non-empty sources (so the result preserves the
// source payload type) and Cpu for uniform Cpu, mixed, empty or legacy
// (Both/Uvm/Comm) sources.  No Uvm destination is ever created.
{
  if (requested_dest_mem_type.has_value()) {
    const MemType requested = *requested_dest_mem_type;
    if (requested == MemType::Acc or requested == MemType::Cpu) {
      return requested;
    }
  }
  if (src_vec.size() != expected_n_points.size()) {
    return MemType::Cpu;
  }
  bool found = false;
  MemType mem_type = MemType::Cpu;
  for (std::size_t i = 0; i < src_vec.size(); ++i) {
    if (expected_n_points[i] == 0) {
      continue;
    }
    const MemType cur = src_vec[i].points.get_mem_type();
    if (cur != MemType::Acc and cur != MemType::Cpu) {
      return MemType::Cpu;
    }
    if (not found) {
      mem_type = cur;
      found = true;
    } else if (mem_type != cur) {
      return MemType::Cpu;
    }
  }
  return (found and mem_type == MemType::Acc) ? MemType::Acc : MemType::Cpu;
}

void init_shuffle_dest(SelectedPointsT<Char>& dest, const Long n_points,
                       const Int multiplicity,
                       const PointsDistType points_dist_type,
                       const MemType dest_mem_type)
{
  dest.init();
  // Explicit target: dest.init() preserves a previous slot type, which may
  // differ from the newly resolved destination type.
  dest.points.set_mem_type(dest_mem_type);
  dest.init(n_points, multiplicity, points_dist_type);
}

void reuse_shuffle_dest(SelectedPointsT<Char>& dest, const Long n_points,
                        const Int multiplicity,
                        const PointsDistType points_dist_type,
                        const MemType dest_mem_type = MemType::Cpu)
{
  if (dest.initialized && dest.n_points == n_points &&
      dest.multiplicity == multiplicity &&
      dest.points_dist_type == points_dist_type &&
      dest.points.get_mem_type() == dest_mem_type) {
    return;
  }
  init_shuffle_dest(dest, n_points, multiplicity, points_dist_type,
                    dest_mem_type);
}

qacc void assign_shuffle_chars(Vector<Char> dst, const ConstVector<Char>& src)
// Inline the small fixed-size copies used by FFT full-field shuffles (ComplexD
// is 16 bytes, ComplexF is 8 bytes) instead of calling memcpy per point.
{
  const Long n = dst.size();
  qassert(n == src.size());
#ifdef QLAT_IN_ACC
  assign(dst, src);
#else
  Char* d = dst.data();
  const Char* s = src.data();
  if (n == 16 and (((reinterpret_cast<std::uintptr_t>(d) |
                     reinterpret_cast<std::uintptr_t>(s)) &
                    7u) == 0)) {
    std::uint64_t a = 0;
    std::uint64_t b = 0;
    std::memcpy(&a, s, 8);
    std::memcpy(&b, s + 8, 8);
    std::memcpy(d, &a, 8);
    std::memcpy(d + 8, &b, 8);
  } else if (n == 8 and (((reinterpret_cast<std::uintptr_t>(d) |
                           reinterpret_cast<std::uintptr_t>(s)) &
                          7u) == 0)) {
    std::uint64_t a = 0;
    std::memcpy(&a, s, 8);
    std::memcpy(d, &a, 8);
  } else if (n > 0) {
    std::memcpy(d, s, static_cast<std::size_t>(n));
  }
#endif
}

inline void copy_host_multiplicity(Char* d, const Char* s,
                                   const Int multiplicity)
{
  if (multiplicity == 16) {
    std::uint64_t a = 0;
    std::uint64_t b = 0;
    std::memcpy(&a, s, 8);
    std::memcpy(&b, s + 8, 8);
    std::memcpy(d, &a, 8);
    std::memcpy(d + 8, &b, 8);
  } else if (multiplicity == 8) {
    std::uint64_t a = 0;
    std::memcpy(&a, s, 8);
    std::memcpy(d, &a, 8);
  } else {
    qassert(multiplicity > 0);
    std::memcpy(d, s, static_cast<std::size_t>(multiplicity));
  }
}

template <bool SRC_SINGLE, bool DST_SINGLE>
void host_copy_meta_pass(const Long* meta, const Long n_points,
                         const int stride,
                         const std::vector<const Char*>& src_ptrs,
                         const std::vector<Char*>& dst_ptrs,
                         const Char* src_single, Char* dst_single,
                         const Int multiplicity, const int src_field_col,
                         const int src_off_col, const int dst_field_col,
                         const int dst_off_col)
// CPU pointwise pass with raw host pointers instead of qmem_for metadata
// wrappers.  Used whenever the communication staging and fields are host
// accessible.
{
  if (n_points == 0) {
    return;
  }
  const Long mult = multiplicity;
  qthread_for(idx, n_points, {
    const Long* v = meta + idx * stride;
    const Char* s = SRC_SINGLE
                        ? (src_single + v[src_off_col] * mult)
                        : (src_ptrs[v[src_field_col]] + v[src_off_col] * mult);
    Char* d = DST_SINGLE ? (dst_single + v[dst_off_col] * mult)
                         : (dst_ptrs[v[dst_field_col]] + v[dst_off_col] * mult);
    copy_host_multiplicity(d, s, multiplicity);
  });
}

template <typename Vec>
bool generic_host_pointwise_possible(const Vec& sp0_vec, const Vec& sp_vec,
                                     const SelectedPointsT<Char>& sp,
                                     const SelectedPointsT<Char>& sp0)
{
#ifdef QLAT_USE_ACC
  if (get_eff_mem_type(MemType::CommAcc) != MemType::Cpu) {
    return false;
  }
#endif
  for (Long i = 0; i < (Long)sp0_vec.size(); ++i) {
    const SelectedPointsT<Char>& spc = sp0_vec[i];
    if (spc.n_points > 0 and not vector_has_host_access(spc.points)) {
      return false;
    }
  }
  for (Long i = 0; i < (Long)sp_vec.size(); ++i) {
    const SelectedPointsT<Char>& spc = sp_vec[i];
    if (spc.n_points > 0 and not vector_has_host_access(spc.points)) {
      return false;
    }
  }
  if (sp.n_points > 0 and not vector_has_host_access(sp.points)) {
    return false;
  }
  if (sp0.n_points > 0 and not vector_has_host_access(sp0.points)) {
    return false;
  }
  return true;
}

template <typename SrcVec, typename DstVec>
void make_host_field_pointers(std::vector<const Char*>& src_ptrs,
                              const SrcVec& src_vec,
                              std::vector<Char*>& dst_ptrs,
                              const DstVec& dst_vec)
{
  src_ptrs.resize(src_vec.size());
  for (std::size_t i = 0; i < src_vec.size(); ++i) {
    src_ptrs[i] =
        src_vec[i].points.n > 0
            ? static_cast<const Char*>(src_vec[i].points.memory_view.p)
            : nullptr;
  }
  dst_ptrs.resize(dst_vec.size());
  for (std::size_t i = 0; i < dst_vec.size(); ++i) {
    dst_ptrs[i] = dst_vec[i].points.n > 0
                      ? static_cast<Char*>(dst_vec[i].points.memory_view.p)
                      : nullptr;
  }
}

template <typename SrcVec, typename DstVec>
void make_device_field_pointers(std::vector<const Char*>& src_ptrs,
                                const SrcVec& src_vec,
                                std::vector<Char*>& dst_ptrs,
                                const DstVec& dst_vec)
// Accelerator-side pointers for the plain pointer tables used by the generic
// qmem_for passes.  The non-plain SelectedPointsT handles stay in Cpu host
// containers and are never dereferenced from a device kernel.
{
  src_ptrs.resize(src_vec.size());
  for (std::size_t i = 0; i < src_vec.size(); ++i) {
    src_ptrs[i] = src_vec[i].points.n > 0
                      ? static_cast<const Char*>(
                            src_vec[i].points.memory_view.get_p_acc())
                      : nullptr;
  }
  dst_ptrs.resize(dst_vec.size());
  for (std::size_t i = 0; i < dst_vec.size(); ++i) {
    dst_ptrs[i] =
        dst_vec[i].points.n > 0
            ? static_cast<Char*>(dst_vec[i].points.memory_view.get_p_acc())
            : nullptr;
  }
}

vectorGeneric<const Char*> make_device_pointer_table_acc(
    const std::vector<const Char*>& host_ptrs)
// Copy a host pointer table into a plain Acc vector (device-accessible index
// table) using the same pattern as the field split/merge tabulations.
{
  vectorGeneric<const Char*> table((Long)host_ptrs.size(), MemType::Acc);
  if (not host_ptrs.empty()) {
    copy_mem(static_cast<void*>(table.data_acc()), MemType::Acc,
             const_cast<void*>(static_cast<const void*>(host_ptrs.data())),
             MemType::Cpu, (Long)host_ptrs.size() * (Long)sizeof(const Char*));
  }
  return table;
}

vectorGeneric<Char*> make_device_pointer_table_acc(
    const std::vector<Char*>& host_ptrs)
{
  vectorGeneric<Char*> table((Long)host_ptrs.size(), MemType::Acc);
  if (not host_ptrs.empty()) {
    copy_mem(static_cast<void*>(table.data_acc()), MemType::Acc,
             const_cast<void*>(static_cast<const void*>(host_ptrs.data())),
             MemType::Cpu, (Long)host_ptrs.size() * (Long)sizeof(Char*));
  }
  return table;
}

void init_selected_points_char_stage(SelectedPointsT<Char>& dst,
                                     const SelectedPointsT<Char>& src)
// Stage source points in a communication buffer on the execution side.
{
  dst.initialized = src.initialized;
  dst.points_dist_type = src.points_dist_type;
  dst.multiplicity = src.multiplicity;
  dst.n_points = src.n_points;
  dst.points.set_mem_type(MemType::CommAcc);
  dst.points = src.points;
}

const void* get_comm_send_pointer(const vector<Char>& v)
// MPI is CUDA-aware in the CUDA builds, so a CommAcc buffer maps to its Acc
// side when q_mem_type_comm_use_acc is enabled.
{
#ifdef QLAT_USE_ACC
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return get_data_acc_const(v).data();
  }
#endif
  return get_data_const(v).data();
}

void* get_comm_recv_pointer(vector<Char>& v)
{
#ifdef QLAT_USE_ACC
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return get_data_acc(v).data();
  }
#endif
  return get_data(v).data();
}

bool vector_has_host_access(const vector<Char>& v)
// Whether the vector's storage can be accessed by ordinary host code.
{
  if (v.n == 0) {
    return true;
  }
#ifndef QLAT_USE_ACC
  // CPU-only builds place every payload in host memory even when an explicit
  // Acc label was requested.
  return v.memory_view.p != nullptr;
#else
  // Both is host-accessible (a host read must sync_to_cpu first; callers do
  // that before the host passes); Acc and Acc-side CommAcc have no host
  // pointer.
  return is_host_accessible(v.get_mem_type()) and v.memory_view.p != nullptr;
#endif
}

#ifdef QLAT_USE_ACC
const void* get_block_acc_pointer(const vector<Char>& v)
// Pointer usable by qacc_MemcpyAsync on the accelerator side.
{
  if (v.n == 0) {
    return nullptr;
  }
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return v.memory_view.get_p_acc();
  }
  return v.memory_view.p;
}
#else
const void* get_block_acc_pointer(const vector<Char>&) { return nullptr; }
#endif

void copy_block_range(vector<Char>& dst, const Long dst_point_offset,
                      const vector<Char>& src, const Long src_point_offset,
                      const Long n_points, const Int multiplicity,
                      const bool use_acc)
{
  if (n_points == 0) {
    return;
  }
  qassert(multiplicity > 0);
  qassert(dst_point_offset >= 0 and src_point_offset >= 0);
  const Long bytes = n_points * static_cast<Long>(multiplicity);
  qassert(dst_point_offset * multiplicity + bytes <= dst.n);
  qassert(src_point_offset * multiplicity + bytes <= src.n);
  if (not use_acc) {
    Char* d = static_cast<Char*>(dst.memory_view.p) +
              dst_point_offset * static_cast<Long>(multiplicity);
    const Char* s = static_cast<const Char*>(src.memory_view.p) +
                    src_point_offset * static_cast<Long>(multiplicity);
    std::memcpy(d, s, static_cast<std::size_t>(bytes));
    return;
  }
#ifdef QLAT_USE_ACC
  const MemType eff_dst = get_eff_mem_type(dst.get_mem_type());
  const MemType eff_src = get_eff_mem_type(src.get_mem_type());
  Char* d = static_cast<Char*>(const_cast<void*>(get_block_acc_pointer(dst))) +
            dst_point_offset * static_cast<Long>(multiplicity);
  const Char* s = static_cast<const Char*>(get_block_acc_pointer(src)) +
                  src_point_offset * static_cast<Long>(multiplicity);
  if (eff_src == MemType::Cpu and eff_dst == MemType::Cpu) {
    std::memcpy(d, s, static_cast<std::size_t>(bytes));
    return;
  }
  qacc_MemcpyKind kind = qacc_MemcpyDefault;
  if (eff_src == MemType::Cpu and eff_dst == MemType::Acc) {
    kind = qacc_MemcpyHostToDevice;
  } else if (eff_src == MemType::Acc and eff_dst == MemType::Cpu) {
    kind = qacc_MemcpyDeviceToHost;
  } else if (eff_src == MemType::Acc and eff_dst == MemType::Acc) {
    kind = qacc_MemcpyDeviceToDevice;
  }
  const qacc_Error err =
      qacc_MemcpyAsync(d, s, static_cast<std::size_t>(bytes), kind);
  if (err != qacc_Success) {
    qerr(ssprintf("shuffle_selected_points: async copy failed (%d)",
                  static_cast<int>(err)));
  }
#else
  qassert(false);
#endif
}

void sync_block_acc(const bool use_acc)
{
#ifdef QLAT_USE_ACC
  if (use_acc) {
    const qacc_Error err = qacc_DeviceSynchronize();
    if (err != qacc_Success) {
      qerr(ssprintf("shuffle_selected_points: accelerator sync failed (%d)",
                    static_cast<int>(err)));
    }
  }
#else
  (void)use_acc;
#endif
}

void post_mpi_shuffle_exchange(const void* sendbuf, const Long* sendcounts,
                               const Long* sdispls, void* recvbuf,
                               const Long* recvcounts, const Long* rdispls,
                               const Int multiplicity,
                               std::vector<MPI_Request>& requests)
// Post nonblocking all-to-all byte exchange.  Callers can execute local work
// (or enqueue accelerator copies) while the exchange is in flight, then call
// mpi_waitall before unpacking the received data.
{
  if (multiplicity <= 0) {
    return;
  }
  const Int num_node = get_num_node();
  const Int id_node = get_id_node();
  const int mpi_tag = 13;
  for (Int r = 0; r < num_node; ++r) {
    if (r == id_node or recvcounts[r] <= 0) {
      continue;
    }
    Char* ptr = static_cast<Char*>(recvbuf) +
                static_cast<Long>(rdispls[r]) * multiplicity;
    mpi_irecv(ptr, static_cast<Long>(recvcounts[r]) * multiplicity, MPI_BYTE, r,
              mpi_tag, get_comm(), requests);
  }
  for (Int r = 0; r < num_node; ++r) {
    if (r == id_node or sendcounts[r] <= 0) {
      continue;
    }
    const Char* ptr = static_cast<const Char*>(sendbuf) +
                      static_cast<Long>(sdispls[r]) * multiplicity;
    mpi_isend(ptr, static_cast<Long>(sendcounts[r]) * multiplicity, MPI_BYTE, r,
              mpi_tag, get_comm(), requests);
  }
}

void allocate_block_shuffle_dest(std::vector<SelectedPointsT<Char>>& spc_vec,
                                 const SelectedShufflePlan& ssp,
                                 const PointsDistType pdt,
                                 const Int multiplicity, const bool reuse_dest,
                                 const MemType dest_mem_type,
                                 std::vector<SelectedPointsT<Char>>& scratch)
{
  const Int num_recv = ssp.num_selected_points_recv;
  if (reuse_dest) {
    scratch.resize(num_recv);
    for (Int i = 0; i < num_recv; ++i) {
      reuse_shuffle_dest(scratch[i], ssp.n_points_selected_points_recv[i],
                         multiplicity, pdt, dest_mem_type);
    }
    spc_vec.resize(num_recv);
    for (Int i = 0; i < num_recv; ++i) {
      spc_vec[i] = SelectedPointsT<Char>(scratch[i]);
    }
  } else {
    spc_vec.resize(num_recv);
    for (Int i = 0; i < num_recv; ++i) {
      init_shuffle_dest(spc_vec[i], ssp.n_points_selected_points_recv[i],
                        multiplicity, pdt, dest_mem_type);
    }
  }
}

void allocate_block_shuffle_back_dest(
    std::vector<SelectedPointsT<Char>>& spc_vec, const SelectedShufflePlan& ssp,
    const PointsDistType pdt, const Int multiplicity, const bool reuse_dest,
    const MemType dest_mem_type, std::vector<SelectedPointsT<Char>>& scratch)
{
  const Int num_send = ssp.num_selected_points_send;
  if (reuse_dest) {
    scratch.resize(num_send);
    for (Int i = 0; i < num_send; ++i) {
      reuse_shuffle_dest(scratch[i], ssp.n_points_selected_points_send[i],
                         multiplicity, pdt, dest_mem_type);
    }
    spc_vec.resize(num_send);
    for (Int i = 0; i < num_send; ++i) {
      spc_vec[i] = SelectedPointsT<Char>(scratch[i]);
    }
  } else {
    spc_vec.resize(num_send);
    for (Int i = 0; i < num_send; ++i) {
      init_shuffle_dest(spc_vec[i], ssp.n_points_selected_points_send[i],
                        multiplicity, pdt, dest_mem_type);
    }
  }
}

bool check_fft_block_source(const SelectedShufflePlan& ssp,
                            const std::vector<SelectedPointsT<Char>>& spc0_vec,
                            const vector<Long>& expected_n_points,
                            const PointsDistType expected_pdt,
                            const Int multiplicity, const MemType dest_mem_type,
                            bool& use_acc)
// Check whether the plan and source vector fit the complete-field block
// fast path, and choose the host or accelerator copy mode.
{
  if (not ssp.fft_fields_block or multiplicity <= 0) {
    return false;
  }
  if (ssp.fft_local_volume <= 0 or ssp.fft_total_volume <= 0 or
      ssp.fft_run_len <= 0 or ssp.fft_run_count <= 0) {
    return false;
  }
  if (ssp.fft_run_len * ssp.fft_run_count != ssp.fft_local_volume) {
    return false;
  }
  if (ssp.fft_local_volume * static_cast<Long>(get_num_node()) !=
      ssp.fft_total_volume) {
    return false;
  }
  if (static_cast<Long>(ssp.fft_owner.size()) != ssp.num_selected_points_send or
      static_cast<Long>(ssp.fft_slot.size()) != ssp.num_selected_points_send) {
    return false;
  }
  if (static_cast<Long>(ssp.fft_n_recv_slots.size()) !=
      static_cast<Long>(get_num_node())) {
    return false;
  }
  if (static_cast<Long>(ssp.fft_recv_units.size()) !=
      ssp.num_selected_points_recv) {
    return false;
  }
  if (static_cast<Long>(ssp.fft_run_starts.size()) !=
      static_cast<Long>(get_num_node()) * ssp.fft_run_count) {
    return false;
  }
  if (spc0_vec.size() != expected_n_points.size()) {
    return false;
  }
#ifdef QLAT_USE_ACC
  // The destination type is already resolved to Cpu or Acc by the caller.
  use_acc = dest_mem_type == MemType::Acc;
#else
  (void)dest_mem_type;
  use_acc = false;
#endif
  for (std::size_t i = 0; i < spc0_vec.size(); ++i) {
    const Long n_points = expected_n_points[i];
    if (n_points == 0) {
      continue;
    }
    const SelectedPointsT<Char>& sp = spc0_vec[i];
    if (not sp.initialized or sp.n_points != n_points or
        sp.points_dist_type != expected_pdt or
        sp.multiplicity != multiplicity) {
      return false;
    }
    if (sp.points.n != n_points * static_cast<Long>(multiplicity)) {
      return false;
    }
    if (use_acc) {
#ifdef QLAT_USE_ACC
      if (get_block_acc_pointer(sp.points) == nullptr) {
        return false;
      }
#endif
    } else if (not vector_has_host_access(sp.points)) {
      return false;
    }
  }
  return true;
}

void run_fft_block_forward(std::vector<SelectedPointsT<Char>>& spc_vec,
                           const std::vector<SelectedPointsT<Char>>& spc0_vec,
                           const SelectedShufflePlan& ssp,
                           const Int multiplicity, const bool reuse_dest,
                           const bool use_acc, const MemType dest_mem_type)
{
  // The destination type is already resolved (Cpu or Acc).  Communication
  // staging buffers follow the comm policy: CommAcc maps to the device side
  // only when q_mem_type_comm_use_acc is enabled, otherwise to host memory.
  const MemType stage_mem_type =
      dest_mem_type == MemType::Acc ? MemType::CommAcc : MemType::Cpu;
  if (use_acc) {
    // Device copy mode reads the Acc side of dual sources.
    for (std::size_t i = 0; i < spc0_vec.size(); ++i) {
      if (is_both_dual_mem_type(spc0_vec[i].points.get_mem_type())) {
        spc0_vec[i].points.sync_to_acc();
      }
    }
  } else {
    // Host copy mode reads the host side of dual sources.
    for (std::size_t i = 0; i < spc0_vec.size(); ++i) {
      if (is_both_dual_mem_type(spc0_vec[i].points.get_mem_type())) {
        spc0_vec[i].points.sync_to_cpu();
      }
    }
  }
  allocate_block_shuffle_dest(spc_vec, ssp, ssp.points_dist_type_recv,
                              multiplicity, reuse_dest, dest_mem_type,
                              ssp.shuffle_dest_recv);
  SelectedPointsT<Char>& sp = ssp.shuffle_buffer_recv;
  SelectedPointsT<Char>& sp0 = ssp.shuffle_buffer_send;
  reuse_shuffle_buffer(sp, ssp.total_count_recv, multiplicity,
                       PointsDistType::Local, stage_mem_type);
  reuse_shuffle_buffer(sp0, ssp.total_count_send, multiplicity,
                       PointsDistType::Local, stage_mem_type);
  const Int id_node = get_id_node();
  const Int num_node = get_num_node();
  const Long L = ssp.fft_local_volume;
  const Long run_len = ssp.fft_run_len;
  const Long run_count = ssp.fft_run_count;
  const Int num_send = ssp.num_selected_points_send;
  const Int num_recv = ssp.num_selected_points_recv;
  const bool host_mode = not use_acc;
  if (not host_mode) {
    qassert(get_block_acc_pointer(sp.points) != nullptr or
            ssp.total_count_recv == 0);
    qassert(get_block_acc_pointer(sp0.points) != nullptr or
            ssp.total_count_send == 0);
  } else {
    qassert(vector_has_host_access(sp.points));
    qassert(vector_has_host_access(sp0.points));
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-block-send");
    for (Int u = 0; u < num_send; ++u) {
      const Int r = ssp.fft_owner[u];
      if (r == id_node) {
        continue;
      }
      const Long dst_off =
          ssp.sdispls[r] + static_cast<Long>(ssp.fft_slot[u]) * L;
      copy_block_range(sp0.points, dst_off, spc0_vec[u].points, 0, L,
                       multiplicity, use_acc);
    }
  }
  sync_block_acc(use_acc);
  std::vector<MPI_Request> requests;
  {
    TIMER_FLOPS("shuffle_selected_points_char-block-mpi");
    post_mpi_shuffle_exchange(
        get_comm_send_pointer(sp0.points), ssp.sendcounts.data(),
        ssp.sdispls.data(), get_comm_recv_pointer(sp.points),
        ssp.recvcounts.data(), ssp.rdispls.data(), multiplicity, requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-block-local");
    const Long self_base = static_cast<Long>(id_node) * run_count;
    for (Int j = 0; j < num_recv; ++j) {
      const Long u = ssp.fft_recv_units[j];
      for (Long run = 0; run < run_count; ++run) {
        copy_block_range(spc_vec[j].points, ssp.fft_run_starts[self_base + run],
                         spc0_vec[u].points, run * run_len, run_len,
                         multiplicity, use_acc);
      }
    }
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-block-mpi_wait");
    mpi_waitall(requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-block-recv");
    for (Int j = 0; j < num_recv; ++j) {
      for (Int src = 0; src < num_node; ++src) {
        if (src == id_node or ssp.recvcounts[src] <= 0) {
          continue;
        }
        const Long src_base = static_cast<Long>(src) * run_count;
        for (Long run = 0; run < run_count; ++run) {
          const Long recv_off =
              ssp.rdispls[src] + static_cast<Long>(j) * L + run * run_len;
          copy_block_range(spc_vec[j].points,
                           ssp.fft_run_starts[src_base + run], sp.points,
                           recv_off, run_len, multiplicity, use_acc);
        }
      }
    }
  }
  sync_block_acc(use_acc);
}

void run_fft_block_back(std::vector<SelectedPointsT<Char>>& spc_vec,
                        const std::vector<SelectedPointsT<Char>>& spc0_vec,
                        const SelectedShufflePlan& ssp, const Int multiplicity,
                        const bool reuse_dest, const bool use_acc,
                        const MemType dest_mem_type)
{
  const MemType stage_mem_type =
      dest_mem_type == MemType::Acc ? MemType::CommAcc : MemType::Cpu;
  if (use_acc) {
    for (std::size_t i = 0; i < spc0_vec.size(); ++i) {
      if (is_both_dual_mem_type(spc0_vec[i].points.get_mem_type())) {
        spc0_vec[i].points.sync_to_acc();
      }
    }
  } else {
    for (std::size_t i = 0; i < spc0_vec.size(); ++i) {
      if (is_both_dual_mem_type(spc0_vec[i].points.get_mem_type())) {
        spc0_vec[i].points.sync_to_cpu();
      }
    }
  }
  allocate_block_shuffle_back_dest(spc_vec, ssp, ssp.points_dist_type_send,
                                   multiplicity, reuse_dest, dest_mem_type,
                                   ssp.shuffle_dest_send);
  SelectedPointsT<Char>& sp = ssp.shuffle_buffer_send;
  SelectedPointsT<Char>& sp0 = ssp.shuffle_buffer_recv;
  reuse_shuffle_buffer(sp, ssp.total_count_send, multiplicity,
                       PointsDistType::Local, stage_mem_type);
  reuse_shuffle_buffer(sp0, ssp.total_count_recv, multiplicity,
                       PointsDistType::Local, stage_mem_type);
  const Int id_node = get_id_node();
  const Int num_node = get_num_node();
  const Long L = ssp.fft_local_volume;
  const Long run_len = ssp.fft_run_len;
  const Long run_count = ssp.fft_run_count;
  const Int num_send = ssp.num_selected_points_send;
  const Int num_recv = ssp.num_selected_points_recv;
  const bool host_mode = not use_acc;
  if (not host_mode) {
    qassert(get_block_acc_pointer(sp.points) != nullptr or
            ssp.total_count_send == 0);
    qassert(get_block_acc_pointer(sp0.points) != nullptr or
            ssp.total_count_recv == 0);
  } else {
    qassert(vector_has_host_access(sp.points));
    qassert(vector_has_host_access(sp0.points));
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-block-send");
    for (Int r = 0; r < num_node; ++r) {
      if (r == id_node or ssp.recvcounts[r] <= 0) {
        continue;
      }
      const Long dst_base = ssp.rdispls[r];
      const Long src_base = static_cast<Long>(r) * run_count;
      for (Int j = 0; j < num_recv; ++j) {
        const Long dst_chunk = dst_base + static_cast<Long>(j) * L;
        for (Long run = 0; run < run_count; ++run) {
          copy_block_range(sp0.points, dst_chunk + run * run_len,
                           spc0_vec[j].points,
                           ssp.fft_run_starts[src_base + run], run_len,
                           multiplicity, use_acc);
        }
      }
    }
  }
  sync_block_acc(use_acc);
  std::vector<MPI_Request> requests;
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-block-mpi");
    post_mpi_shuffle_exchange(
        get_comm_send_pointer(sp0.points), ssp.recvcounts.data(),
        ssp.rdispls.data(), get_comm_recv_pointer(sp.points),
        ssp.sendcounts.data(), ssp.sdispls.data(), multiplicity, requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-block-local");
    const Long self_base = static_cast<Long>(id_node) * run_count;
    for (Int j = 0; j < num_recv; ++j) {
      const Long u = ssp.fft_recv_units[j];
      for (Long run = 0; run < run_count; ++run) {
        copy_block_range(spc_vec[u].points, run * run_len, spc0_vec[j].points,
                         ssp.fft_run_starts[self_base + run], run_len,
                         multiplicity, use_acc);
      }
    }
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-block-mpi_wait");
    mpi_waitall(requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-block-recv");
    for (Int u = 0; u < num_send; ++u) {
      const Int owner = ssp.fft_owner[u];
      if (owner == id_node) {
        continue;
      }
      const Long src_off =
          ssp.sdispls[owner] + static_cast<Long>(ssp.fft_slot[u]) * L;
      copy_block_range(spc_vec[u].points, 0, sp.points, src_off, L,
                       multiplicity, use_acc);
    }
  }
  sync_block_acc(use_acc);
}

}  // namespace

void SelectedShufflePlan::init()
{
  points_dist_type_send = PointsDistType::Local;
  points_dist_type_recv = PointsDistType::Random;
  total_site = Coordinate();
  size_node_send.clear();
  coor_node_send.clear();
  size_node_recv.clear();
  coor_node_recv.clear();
  // Plan metadata is host-side Cpu; the CommAcc plan index tables are staged
  // explicitly before the device qmem_for passes.
  size_node_send.set_mem_type(MemType::Cpu);
  coor_node_send.set_mem_type(MemType::Cpu);
  size_node_recv.set_mem_type(MemType::Cpu);
  coor_node_recv.set_mem_type(MemType::Cpu);
  num_selected_points_send = 0;
  num_selected_points_recv = 0;
  n_points_selected_points_send.clear();
  n_points_selected_points_recv.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_recv.set_mem_type(MemType::Cpu);
  SelectedPointsT<Long>& spi_s = shuffle_idx_points_send;
  SelectedPointsT<Long>& spi_r = shuffle_idx_points_recv;
  SelectedPointsT<Long>& spi_l = shuffle_idx_points_local;
  spi_s.init();
  spi_r.init();
  spi_l.init();
  spi_s.set_mem_type(MemType::Cpu);
  spi_r.set_mem_type(MemType::Cpu);
  spi_l.set_mem_type(MemType::Cpu);
  total_count_send = 0;
  total_count_recv = 0;
  total_count_local = 0;
  sendcounts.clear();
  recvcounts.clear();
  sdispls.clear();
  rdispls.clear();
  sendcounts.set_mem_type(MemType::Cpu);
  recvcounts.set_mem_type(MemType::Cpu);
  sdispls.set_mem_type(MemType::Cpu);
  rdispls.set_mem_type(MemType::Cpu);
  shuffle_buffer_send.init();
  shuffle_buffer_recv.init();
  shuffle_dest_send.clear();
  shuffle_dest_recv.clear();
  fft_fields_block = false;
  fft_local_volume = 0;
  fft_total_volume = 0;
  fft_run_len = 0;
  fft_run_count = 0;
  fft_owner.clear();
  fft_slot.clear();
  fft_n_recv_slots.clear();
  fft_recv_units.clear();
  fft_run_starts.clear();
}

// ------------------------------

Int get_multiplicity_from_selected_points(
    const std::vector<SelectedPointsT<Char>>& spc0_vec)
// Extract multiplicity from a vector of SelectedPointsT<Char>.
// Only considers non-empty entries (n_points > 0) for the multiplicity value.
// Asserts that all non-empty entries have the same multiplicity.
// Returns the multiplicity, or 0 if all entries are empty.
// This is a collective operation (calls glb_sum).
{
  Int multiplicity = 0;
  bool found = false;
  for (Int i = 0; i < (Int)spc0_vec.size(); ++i) {
    if (spc0_vec[i].n_points > 0) {
      if (not found) {
        multiplicity = spc0_vec[i].multiplicity;
        found = true;
      } else {
        qassert(spc0_vec[i].multiplicity == multiplicity);
      }
    }
  }
  const bool has_data = found;
  // Broadcast the multiplicity from any node that has data.
  const Int multiplicity_out =
      f_bcast_any(has_data ? multiplicity : 0, has_data);
  return multiplicity_out;
}

// ------------------------------

void shuffle_selected_points_char(
    std::vector<SelectedPointsT<Char>>& spc_vec,
    const std::vector<SelectedPointsT<Char>>& spc0_vec,
    const SelectedShufflePlan& ssp, const Int multiplicity_override,
    const bool reuse_dest, const std::optional<MemType> requested_dest_mem_type)
// spc0_vec is the source to be send.
// spc_vec is the dest to be filled by received data.
// The size of the `std::vector`s and the size of `SelectedPointsT`s (both send
// and recv) should be set (matching `ssp`) before calling this function.
// All non-empty entries (n_points > 0) should have the same `multiplicity`.
// Empty entries (n_points == 0) are skipped.
{
  TIMER_FLOPS("shuffle_selected_points_char(spc_vec,spc0_vec,ssp)");
  const Int num_selected_points_send = ssp.num_selected_points_send;
  const Int num_selected_points_recv = ssp.num_selected_points_recv;
  qassert(num_selected_points_send == (Long)spc0_vec.size());
  const Int multiplicity =
      multiplicity_override > 0
          ? multiplicity_override
          : get_multiplicity_from_selected_points(spc0_vec);
  const MemType dest_mem_type = resolve_shuffle_dest_mem_type(
      requested_dest_mem_type, spc0_vec, ssp.n_points_selected_points_send);
  {
    bool use_block_acc = false;
    if (check_fft_block_source(ssp, spc0_vec, ssp.n_points_selected_points_send,
                               ssp.points_dist_type_send, multiplicity,
                               dest_mem_type, use_block_acc)) {
      run_fft_block_forward(spc_vec, spc0_vec, ssp, multiplicity, reuse_dest,
                            use_block_acc, dest_mem_type);
      timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                      ssp.total_count_local) *
                     multiplicity;
      return;
    }
  }
  std::vector<SelectedPointsT<Char>> stage0_vec(num_selected_points_send);
  vectorGeneric<SelectedPointsT<Char>> sp0_vec(num_selected_points_send,
                                               MemType::Cpu);
  vectorGeneric<SelectedPointsT<Char>> sp_vec(num_selected_points_recv,
                                              MemType::Cpu);
  set_zero(sp0_vec);
  set_zero(sp_vec);
  for (Int i = 0; i < num_selected_points_send; ++i) {
    if (0 == ssp.n_points_selected_points_send[i]) {
      continue;
    }
    qassert(spc0_vec[i].n_points == ssp.n_points_selected_points_send[i]);
    qassert(spc0_vec[i].initialized == true);
    qassert(spc0_vec[i].points_dist_type == ssp.points_dist_type_send);
    qassert(spc0_vec[i].multiplicity == multiplicity);
    if (vector_has_exec_access(spc0_vec[i].points)) {
      sp0_vec[i] = SelectedPointsT<Char>(spc0_vec[i]);
    } else {
      init_selected_points_char_stage(stage0_vec[i], spc0_vec[i]);
      sp0_vec[i] = SelectedPointsT<Char>(stage0_vec[i]);
    }
  }
  if (reuse_dest) {
    std::vector<SelectedPointsT<Char>>& scratch = ssp.shuffle_dest_recv;
    scratch.resize(num_selected_points_recv);
    for (Int i = 0; i < num_selected_points_recv; ++i) {
      reuse_shuffle_dest(scratch[i], ssp.n_points_selected_points_recv[i],
                         multiplicity, ssp.points_dist_type_recv,
                         dest_mem_type);
    }
    spc_vec.resize(num_selected_points_recv);
    for (Int i = 0; i < num_selected_points_recv; ++i) {
      spc_vec[i] = SelectedPointsT<Char>(scratch[i]);
    }
  } else {
    spc_vec.resize(num_selected_points_recv);
    for (Int i = 0; i < num_selected_points_recv; ++i) {
      init_shuffle_dest(spc_vec[i], ssp.n_points_selected_points_recv[i],
                        multiplicity, ssp.points_dist_type_recv, dest_mem_type);
    }
  }
  std::vector<MemType> dest_mem_type_vec(num_selected_points_recv,
                                         dest_mem_type);
  for (Int i = 0; i < num_selected_points_recv; ++i) {
    dest_mem_type_vec[i] = spc_vec[i].points.get_mem_type();
    if (not vector_has_exec_access(spc_vec[i].points)) {
      spc_vec[i].set_mem_type(MemType::CommAcc);
    }
    sp_vec[i] = SelectedPointsT<Char>(spc_vec[i]);
  }
  SelectedPointsT<Long> spi_s(ssp.shuffle_idx_points_send);
  SelectedPointsT<Long> spi_r(ssp.shuffle_idx_points_recv);
  SelectedPointsT<Long> spi_l(ssp.shuffle_idx_points_local);
  qassert(spi_s.initialized);
  qassert(spi_s.multiplicity == 3);
  qassert(spi_s.n_points == ssp.total_count_send);
  qassert(spi_s.points.get_mem_type() == MemType::CommAcc);
  qassert(spi_r.initialized);
  qassert(spi_r.multiplicity == 3);
  qassert(spi_r.n_points == ssp.total_count_recv);
  qassert(spi_r.points.get_mem_type() == MemType::CommAcc);
  qassert(spi_l.initialized);
  qassert(spi_l.multiplicity == 4);
  qassert(spi_l.n_points == ssp.total_count_local);
  qassert(spi_l.points.get_mem_type() == MemType::CommAcc);
  // Reuse the plan-owned staging buffers.  `sp` receives the shuffled data and
  // `sp0` packs the send side; the reverse shuffle swaps the two roles.
  SelectedPointsT<Char>& sp = ssp.shuffle_buffer_recv;
  SelectedPointsT<Char>& sp0 = ssp.shuffle_buffer_send;
  reuse_shuffle_buffer(sp, ssp.total_count_recv, multiplicity,
                       PointsDistType::Local);
  reuse_shuffle_buffer(sp0, ssp.total_count_send, multiplicity,
                       PointsDistType::Local);
  const bool host_pointwise =
      generic_host_pointwise_possible(sp0_vec, sp_vec, sp, sp0);
  std::vector<const Char*> src_ptrs;
  std::vector<Char*> dst_ptrs;
  vectorGeneric<const Char*> src_ptrs_acc;
  vectorGeneric<Char*> dst_ptrs_acc;
  const Long* meta_s = nullptr;
  const Long* meta_r = nullptr;
  const Long* meta_l = nullptr;
  const Char* stage_send = nullptr;
  Char* stage_recv = nullptr;
  if (host_pointwise) {
    for (Int i = 0; i < num_selected_points_send; ++i) {
      if (is_both_dual_mem_type(sp0_vec[i].points.get_mem_type())) {
        sp0_vec[i].points.sync_to_cpu();
      }
    }
    make_host_field_pointers(src_ptrs, sp0_vec, dst_ptrs, sp_vec);
    meta_s = reinterpret_cast<const Long*>(get_data_const(spi_s.points).data());
    meta_r = reinterpret_cast<const Long*>(get_data_const(spi_r.points).data());
    meta_l = reinterpret_cast<const Long*>(get_data_const(spi_l.points).data());
    stage_send = sp0.points.n > 0
                     ? static_cast<const Char*>(sp0.points.memory_view.p)
                     : nullptr;
    stage_recv =
        sp.points.n > 0 ? static_cast<Char*>(sp.points.memory_view.p) : nullptr;
  } else {
    for (Int i = 0; i < num_selected_points_send; ++i) {
      if (is_both_dual_mem_type(sp0_vec[i].points.get_mem_type())) {
        sp0_vec[i].points.sync_to_acc();
      }
    }
#ifdef QLAT_USE_ACC
    std::vector<const Char*> dev_src_ptrs;
    std::vector<Char*> dev_dst_ptrs;
    make_device_field_pointers(dev_src_ptrs, sp0_vec, dev_dst_ptrs, sp_vec);
    src_ptrs_acc = make_device_pointer_table_acc(dev_src_ptrs);
    dst_ptrs_acc = make_device_pointer_table_acc(dev_dst_ptrs);
#endif
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-send");
    timer.flops += spi_s.n_points * multiplicity;
    if (host_pointwise) {
      host_copy_meta_pass<false, true>(
          meta_s, spi_s.n_points, 3, src_ptrs, dst_ptrs, nullptr,
          const_cast<Char*>(stage_send), multiplicity, 0, 1, 0, 2);
    } else {
      qmem_for(idx, spi_s.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_s.get_elems_const(idx);
        const Long idx_selected_points_send = v[0];
        const Long idx_within_field_send = v[1];
        const Long idx_buffer_send = v[2];
        qassert(0 <= idx_selected_points_send and
                idx_selected_points_send < num_selected_points_send);
        const Char* src = src_ptrs_acc[idx_selected_points_send] +
                          idx_within_field_send * multiplicity;
        const ConstVector<Char> v_val(src, multiplicity);
        Vector<Char> v1_val = sp0.get_elems(idx_buffer_send);
        assign_shuffle_chars(v1_val, v_val);
      });
    }
  }
  // Start the nonblocking exchange so the local pass can overlap it.
  std::vector<MPI_Request> requests;
  {
    TIMER_FLOPS("shuffle_selected_points_char-mpi");
    post_mpi_shuffle_exchange(
        get_comm_send_pointer(sp0.points), ssp.sendcounts.data(),
        ssp.sdispls.data(), get_comm_recv_pointer(sp.points),
        ssp.recvcounts.data(), ssp.rdispls.data(), multiplicity, requests);
    timer.flops +=
        (ssp.total_count_send + ssp.total_count_recv) / 2 * multiplicity;
    timer.flops +=
        (ssp.total_count_send + ssp.total_count_recv) / 2 * multiplicity;
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-local");
    timer.flops += spi_l.n_points * multiplicity;
    if (host_pointwise) {
      host_copy_meta_pass<false, false>(meta_l, spi_l.n_points, 4, src_ptrs,
                                        dst_ptrs, nullptr, nullptr,
                                        multiplicity, 0, 1, 2, 3);
    } else {
      qmem_for(idx, spi_l.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_l.get_elems_const(idx);
        const Long idx_selected_points_send = v[0];
        const Long idx_within_field_send = v[1];
        const Long idx_selected_points_recv = v[2];
        const Long idx_within_field_recv = v[3];
        qassert(0 <= idx_selected_points_send and
                idx_selected_points_send < num_selected_points_send);
        qassert(0 <= idx_selected_points_recv and
                idx_selected_points_recv < num_selected_points_recv);
        const Char* src = src_ptrs_acc[idx_selected_points_send] +
                          idx_within_field_send * multiplicity;
        Char* dst = dst_ptrs_acc[idx_selected_points_recv] +
                    idx_within_field_recv * multiplicity;
        assign_shuffle_chars(Vector<Char>(dst, multiplicity),
                             ConstVector<Char>(src, multiplicity));
      });
    }
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-mpi_wait");
    mpi_waitall(requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_char-recv");
    timer.flops += spi_r.n_points * multiplicity;
    // perform final reordering.
    if (host_pointwise) {
      host_copy_meta_pass<true, false>(meta_r, spi_r.n_points, 3, src_ptrs,
                                       dst_ptrs, stage_recv, nullptr,
                                       multiplicity, 0, 2, 0, 1);
    } else {
      qmem_for(idx, spi_r.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_r.get_elems_const(idx);
        const Long idx_selected_points_recv = v[0];
        const Long idx_within_field_recv = v[1];
        const Long idx_buffer_recv = v[2];
        qassert(0 <= idx_selected_points_recv and
                idx_selected_points_recv < num_selected_points_recv);
        const ConstVector<Char> v_val = sp.get_elems_const(idx_buffer_recv);
        Char* dst = dst_ptrs_acc[idx_selected_points_recv] +
                    idx_within_field_recv * multiplicity;
        assign_shuffle_chars(Vector<Char>(dst, multiplicity), v_val);
      });
    }
  }
  // Release the temporary destination selected-point buffers before restoring
  // the output memory type.
  sp_vec.clear();
  for (Int i = 0; i < num_selected_points_recv; ++i) {
    if (spc_vec[i].points.get_mem_type() != dest_mem_type_vec[i]) {
      spc_vec[i].set_mem_type(dest_mem_type_vec[i]);
    }
  }
  timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                  ssp.total_count_local) *
                 multiplicity;
}

void shuffle_selected_points_back_char(
    std::vector<SelectedPointsT<Char>>& spc_vec,
    const std::vector<SelectedPointsT<Char>>& spc0_vec,
    const SelectedShufflePlan& ssp, const Int multiplicity_override,
    const bool reuse_dest, const std::optional<MemType> requested_dest_mem_type)
// spc0_vec is the source to be send.
// spc_vec is the dest to be filled by received data.
// The size of the `std::vector`s and the size of `SelectedPointsT`s (both send
// and recv) should be set (matching `ssp`) before calling this function.
// All non-empty entries (n_points > 0) should have the same `multiplicity`.
// Empty entries (n_points == 0) are skipped.
// The shuffle direction is opposite to `shuffle_selected_points_char` (or the
// direction suggested by `ssp`).
{
  TIMER_FLOPS("shuffle_selected_points_back_char(spc_vec,spc0_vec,ssp)");
  const Int num_selected_points_send = ssp.num_selected_points_send;
  const Int num_selected_points_recv = ssp.num_selected_points_recv;
  qassert(num_selected_points_recv == (Long)spc0_vec.size());
  const Int multiplicity =
      multiplicity_override > 0
          ? multiplicity_override
          : get_multiplicity_from_selected_points(spc0_vec);
  const MemType dest_mem_type = resolve_shuffle_dest_mem_type(
      requested_dest_mem_type, spc0_vec, ssp.n_points_selected_points_recv);
  {
    bool use_block_acc = false;
    if (check_fft_block_source(ssp, spc0_vec, ssp.n_points_selected_points_recv,
                               ssp.points_dist_type_recv, multiplicity,
                               dest_mem_type, use_block_acc)) {
      run_fft_block_back(spc_vec, spc0_vec, ssp, multiplicity, reuse_dest,
                         use_block_acc, dest_mem_type);
      timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                      ssp.total_count_local) *
                     multiplicity;
      return;
    }
  }
  std::vector<SelectedPointsT<Char>> stage0_vec(num_selected_points_recv);
  vectorGeneric<SelectedPointsT<Char>> sp0_vec(num_selected_points_recv,
                                               MemType::Cpu);
  vectorGeneric<SelectedPointsT<Char>> sp_vec(num_selected_points_send,
                                              MemType::Cpu);
  set_zero(sp0_vec);
  set_zero(sp_vec);
  for (Int i = 0; i < num_selected_points_recv; ++i) {
    if (0 == ssp.n_points_selected_points_recv[i]) {
      continue;
    }
    qassert(ssp.n_points_selected_points_recv[i] == spc0_vec[i].n_points);
    qassert(spc0_vec[i].initialized == true);
    qassert(spc0_vec[i].points_dist_type == ssp.points_dist_type_recv);
    qassert(spc0_vec[i].multiplicity == multiplicity);
    if (vector_has_exec_access(spc0_vec[i].points)) {
      sp0_vec[i] = SelectedPointsT<Char>(spc0_vec[i]);
    } else {
      init_selected_points_char_stage(stage0_vec[i], spc0_vec[i]);
      sp0_vec[i] = SelectedPointsT<Char>(stage0_vec[i]);
    }
  }
  if (reuse_dest) {
    std::vector<SelectedPointsT<Char>>& scratch = ssp.shuffle_dest_send;
    scratch.resize(num_selected_points_send);
    for (Int i = 0; i < num_selected_points_send; ++i) {
      reuse_shuffle_dest(scratch[i], ssp.n_points_selected_points_send[i],
                         multiplicity, ssp.points_dist_type_send,
                         dest_mem_type);
    }
    spc_vec.resize(num_selected_points_send);
    for (Int i = 0; i < num_selected_points_send; ++i) {
      spc_vec[i] = SelectedPointsT<Char>(scratch[i]);
    }
  } else {
    spc_vec.resize(num_selected_points_send);
    for (Int i = 0; i < num_selected_points_send; ++i) {
      init_shuffle_dest(spc_vec[i], ssp.n_points_selected_points_send[i],
                        multiplicity, ssp.points_dist_type_send, dest_mem_type);
    }
  }
  std::vector<MemType> dest_mem_type_vec(num_selected_points_send,
                                         dest_mem_type);
  for (Int i = 0; i < num_selected_points_send; ++i) {
    dest_mem_type_vec[i] = spc_vec[i].points.get_mem_type();
    if (not vector_has_exec_access(spc_vec[i].points)) {
      spc_vec[i].set_mem_type(MemType::CommAcc);
    }
    sp_vec[i] = SelectedPointsT<Char>(spc_vec[i]);
  }
  SelectedPointsT<Long> spi_s(ssp.shuffle_idx_points_send);
  SelectedPointsT<Long> spi_r(ssp.shuffle_idx_points_recv);
  SelectedPointsT<Long> spi_l(ssp.shuffle_idx_points_local);
  qassert(spi_s.initialized);
  qassert(spi_s.multiplicity == 3);
  qassert(spi_s.n_points == ssp.total_count_send);
  qassert(spi_s.points.get_mem_type() == MemType::CommAcc);
  qassert(spi_r.initialized);
  qassert(spi_r.multiplicity == 3);
  qassert(spi_r.n_points == ssp.total_count_recv);
  qassert(spi_r.points.get_mem_type() == MemType::CommAcc);
  qassert(spi_l.initialized);
  qassert(spi_l.multiplicity == 4);
  qassert(spi_l.n_points == ssp.total_count_local);
  qassert(spi_l.points.get_mem_type() == MemType::CommAcc);
  SelectedPointsT<Char>& sp = ssp.shuffle_buffer_send;
  SelectedPointsT<Char>& sp0 = ssp.shuffle_buffer_recv;
  reuse_shuffle_buffer(sp, ssp.total_count_send, multiplicity,
                       PointsDistType::Local);
  reuse_shuffle_buffer(sp0, ssp.total_count_recv, multiplicity,
                       PointsDistType::Local);
  const bool host_pointwise =
      generic_host_pointwise_possible(sp0_vec, sp_vec, sp, sp0);
  std::vector<const Char*> src_ptrs;
  std::vector<Char*> dst_ptrs;
  vectorGeneric<const Char*> src_ptrs_acc;
  vectorGeneric<Char*> dst_ptrs_acc;
  const Long* meta_s = nullptr;
  const Long* meta_r = nullptr;
  const Long* meta_l = nullptr;
  const Char* stage_send = nullptr;
  Char* stage_recv = nullptr;
  if (host_pointwise) {
    for (Int i = 0; i < num_selected_points_recv; ++i) {
      if (is_both_dual_mem_type(sp0_vec[i].points.get_mem_type())) {
        sp0_vec[i].points.sync_to_cpu();
      }
    }
    make_host_field_pointers(src_ptrs, sp0_vec, dst_ptrs, sp_vec);
    meta_s = reinterpret_cast<const Long*>(get_data_const(spi_s.points).data());
    meta_r = reinterpret_cast<const Long*>(get_data_const(spi_r.points).data());
    meta_l = reinterpret_cast<const Long*>(get_data_const(spi_l.points).data());
    stage_send = sp0.points.n > 0
                     ? static_cast<const Char*>(sp0.points.memory_view.p)
                     : nullptr;
    stage_recv =
        sp.points.n > 0 ? static_cast<Char*>(sp.points.memory_view.p) : nullptr;
  } else {
    for (Int i = 0; i < num_selected_points_recv; ++i) {
      if (is_both_dual_mem_type(sp0_vec[i].points.get_mem_type())) {
        sp0_vec[i].points.sync_to_acc();
      }
    }
#ifdef QLAT_USE_ACC
    std::vector<const Char*> dev_src_ptrs;
    std::vector<Char*> dev_dst_ptrs;
    make_device_field_pointers(dev_src_ptrs, sp0_vec, dev_dst_ptrs, sp_vec);
    src_ptrs_acc = make_device_pointer_table_acc(dev_src_ptrs);
    dst_ptrs_acc = make_device_pointer_table_acc(dev_dst_ptrs);
#endif
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-send");
    timer.flops += spi_r.n_points * multiplicity;
    if (host_pointwise) {
      host_copy_meta_pass<false, true>(
          meta_r, spi_r.n_points, 3, src_ptrs, dst_ptrs, nullptr,
          const_cast<Char*>(stage_send), multiplicity, 0, 1, 0, 2);
    } else {
      qmem_for(idx, spi_r.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_r.get_elems_const(idx);
        const Long idx_selected_points_recv = v[0];
        const Long idx_within_field_recv = v[1];
        const Long idx_buffer_recv = v[2];
        qassert(0 <= idx_selected_points_recv and
                idx_selected_points_recv < num_selected_points_recv);
        const Char* src = src_ptrs_acc[idx_selected_points_recv] +
                          idx_within_field_recv * multiplicity;
        const ConstVector<Char> v_val(src, multiplicity);
        Vector<Char> v1_val = sp0.get_elems(idx_buffer_recv);
        assign_shuffle_chars(v1_val, v_val);
      });
    }
  }
  // Start the nonblocking exchange so the local pass can overlap it.
  std::vector<MPI_Request> requests;
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-mpi");
    post_mpi_shuffle_exchange(
        get_comm_send_pointer(sp0.points), ssp.recvcounts.data(),
        ssp.rdispls.data(), get_comm_recv_pointer(sp.points),
        ssp.sendcounts.data(), ssp.sdispls.data(), multiplicity, requests);
    timer.flops +=
        (ssp.total_count_send + ssp.total_count_recv) / 2 * multiplicity;
    timer.flops +=
        (ssp.total_count_send + ssp.total_count_recv) / 2 * multiplicity;
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-local");
    timer.flops += spi_l.n_points * multiplicity;
    if (host_pointwise) {
      host_copy_meta_pass<false, false>(meta_l, spi_l.n_points, 4, src_ptrs,
                                        dst_ptrs, nullptr, nullptr,
                                        multiplicity, 2, 3, 0, 1);
    } else {
      qmem_for(idx, spi_l.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_l.get_elems_const(idx);
        const Long idx_selected_points_send = v[0];
        const Long idx_within_field_send = v[1];
        const Long idx_selected_points_recv = v[2];
        const Long idx_within_field_recv = v[3];
        qassert(0 <= idx_selected_points_send and
                idx_selected_points_send < num_selected_points_send);
        qassert(0 <= idx_selected_points_recv and
                idx_selected_points_recv < num_selected_points_recv);
        const Char* src = src_ptrs_acc[idx_selected_points_recv] +
                          idx_within_field_recv * multiplicity;
        Char* dst = dst_ptrs_acc[idx_selected_points_send] +
                    idx_within_field_send * multiplicity;
        assign_shuffle_chars(Vector<Char>(dst, multiplicity),
                             ConstVector<Char>(src, multiplicity));
      });
    }
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-mpi_wait");
    mpi_waitall(requests);
  }
  {
    TIMER_FLOPS("shuffle_selected_points_back_char-recv");
    timer.flops += spi_s.n_points * multiplicity;
    // perform final reordering.
    if (host_pointwise) {
      host_copy_meta_pass<true, false>(meta_s, spi_s.n_points, 3, src_ptrs,
                                       dst_ptrs, stage_recv, nullptr,
                                       multiplicity, 0, 2, 0, 1);
    } else {
      qmem_for(idx, spi_s.n_points, MemType::CommAcc, {
        const ConstVector<Long> v = spi_s.get_elems_const(idx);
        const Long idx_selected_points_send = v[0];
        const Long idx_within_field_send = v[1];
        const Long idx_buffer_send = v[2];
        qassert(0 <= idx_selected_points_send and
                idx_selected_points_send < num_selected_points_send);
        const ConstVector<Char> v_val = sp.get_elems_const(idx_buffer_send);
        Char* dst = dst_ptrs_acc[idx_selected_points_send] +
                    idx_within_field_send * multiplicity;
        assign_shuffle_chars(Vector<Char>(dst, multiplicity), v_val);
      });
    }
  }
  // Release the temporary destination selected-point buffers before restoring
  // the output memory type.
  sp_vec.clear();
  for (Int i = 0; i < num_selected_points_send; ++i) {
    if (spc_vec[i].points.get_mem_type() != dest_mem_type_vec[i]) {
      spc_vec[i].set_mem_type(dest_mem_type_vec[i]);
    }
  }
  timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                  ssp.total_count_local) *
                 multiplicity;
}

// ------------------------------

void shuffle_selected_points_char(SelectedPointsT<Char>& spc,
                                  const SelectedPointsT<Char>& spc0,
                                  const SelectedShufflePlan& ssp)
{
  TIMER_FLOPS("shuffle_selected_points_char(spc,spc0,ssp)");
  qassert(ssp.num_selected_points_send == 1);
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(1);
  spc0_vec[0] = SelectedPointsT<Char>(spc0);
  shuffle_selected_points_char(spc_vec, spc0_vec, ssp);
  qassert(spc_vec.size() == 1);
  qswap_cast(spc, spc_vec[0]);
  timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                  ssp.total_count_local) *
                 spc0.multiplicity;
}

void shuffle_selected_points_back_char(SelectedPointsT<Char>& spc,
                                       const SelectedPointsT<Char>& spc0,
                                       const SelectedShufflePlan& ssp)
{
  TIMER_FLOPS("shuffle_selected_points_back_char(spc,spc0,ssp)");
  qassert(ssp.num_selected_points_send == 1);
  qassert(ssp.num_selected_points_recv == 1);
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(1);
  spc0_vec[0] = SelectedPointsT<Char>(spc0);
  shuffle_selected_points_back_char(spc_vec, spc0_vec, ssp);
  qassert(spc_vec.size() == 1);
  qswap_cast(spc, spc_vec[0]);
  timer.flops += ((ssp.total_count_send + ssp.total_count_recv) / 2 +
                  ssp.total_count_local) *
                 spc0.multiplicity;
}

void shuffle_points_selection(std::vector<PointsSelection>& psel_vec,
                              const std::vector<PointsSelection>& psel0_vec,
                              const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_points_selection(psel_vec,psel0_vec,ssp)");
  qassert(ssp.num_selected_points_send == (Long)psel0_vec.size());
  qassert(f_glb_sum((Long)psel0_vec.size()) > 0);
  const Coordinate& total_site = ssp.total_site;
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(psel0_vec.size());
  for (Int i = 0; i < (Int)psel0_vec.size(); ++i) {
    if (0 == ssp.n_points_selected_points_send[i]) {
      continue;
    }
    qassert(psel0_vec[i].size() == ssp.n_points_selected_points_send[i]);
    qassert(psel0_vec[i].initialized == true);
    qassert(psel0_vec[i].points_dist_type == ssp.points_dist_type_send);
    qassert(psel0_vec[i].total_site == total_site);
    spc0_vec[i] = psel0_vec[i].as_selected_points().as_type<Char>();
  }
  shuffle_selected_points_char(spc_vec, spc0_vec, ssp);
  psel_vec.resize(spc_vec.size());
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    Coordinate total_site2 = total_site;
    qswap_cast(psel_vec[i], spc_vec[i], total_site2);
    // PointsSelection output is selection metadata: Both on CUDA/HIP (Cpu on
    // CPU-only builds) so device reads and host reads stay coherent.
    psel_vec[i].set_mem_type(selection_metadata_mem_type());
  }
}

void shuffle_points_selection_back(
    std::vector<PointsSelection>& psel_vec,
    const std::vector<PointsSelection>& psel0_vec,
    const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_points_selection_back(psel_vec,psel0_vec,ssp)");
  qassert(ssp.num_selected_points_recv == (Long)psel0_vec.size());
  qassert(f_glb_sum((Long)psel0_vec.size()) > 0);
  const Coordinate total_site =
      f_bcast_any(psel0_vec.size() > 0 ? psel0_vec[0].total_site : Coordinate(),
                  psel0_vec.size() > 0);
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(psel0_vec.size());
  for (Int i = 0; i < (Int)psel0_vec.size(); ++i) {
    qassert(psel0_vec[i].size() == ssp.n_points_selected_points_recv[i]);
    qassert(psel0_vec[i].points_dist_type == ssp.points_dist_type_recv);
    qassert(psel0_vec[i].total_site == total_site);
    spc0_vec[i] = psel0_vec[i].as_selected_points().as_type<Char>();
  }
  shuffle_selected_points_back_char(spc_vec, spc0_vec, ssp);
  psel_vec.resize(spc_vec.size());
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    Coordinate total_site2 = total_site;
    qswap_cast(psel_vec[i], spc_vec[i], total_site2);
    psel_vec[i].set_mem_type(selection_metadata_mem_type());
  }
}

void shuffle_points_selection(PointsSelection& psel,
                              const PointsSelection& psel0,
                              const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_points_selection(psel,psel0,ssp)");
  qassert(psel0.points_dist_type == ssp.points_dist_type_send);
  qassert(ssp.num_selected_points_send == 1);
  qassert(ssp.num_selected_points_recv == 1);
  const Long n_points = ssp.n_points_selected_points_recv[0];
  psel.init(psel0.total_site, n_points);
  psel.points_dist_type = ssp.points_dist_type_recv;
  SelectedPointsT<Char> pselc;
  const SelectedPointsT<Char> pselc0(
      psel0.as_selected_points().as_type<Char>());
  shuffle_selected_points_char(pselc, pselc0, ssp);
  Coordinate total_site2 = psel0.total_site;
  qswap_cast(psel, pselc, total_site2);
  psel.set_mem_type(selection_metadata_mem_type());
}

void shuffle_points_selection_back(PointsSelection& psel,
                                   const PointsSelection& psel0,
                                   const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_points_selection_back(psel,psel0,ssp)");
  qassert(psel0.points_dist_type == ssp.points_dist_type_recv);
  qassert(ssp.num_selected_points_send == 1);
  qassert(ssp.num_selected_points_recv == 1);
  SelectedPointsT<Char> pselc;
  const SelectedPointsT<Char> pselc0(
      psel0.as_selected_points().as_type<Char>());
  shuffle_selected_points_back_char(pselc, pselc0, ssp);
  Coordinate total_site2 = psel0.total_site;
  qswap_cast(psel, pselc, total_site2);
  psel.set_mem_type(selection_metadata_mem_type());
}

// ------------------------------

static void set_selected_shuffle_plan_no_reorder(
    SelectedShufflePlan& ssp, const SelectedPointsT<Long>& sp_instruction,
    const vector<Long>& n_points_selected_points_send,
    const PointsDistType points_dist_type_send,
    const PointsDistType points_dist_type_recv)
// Collective operation.
// partially set SelectedShufflePlan
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_plan_no_reorder"
      "(ssp,sp_inst,vec,pdts,pdtr)");
  ssp.init();
  const Int num_node = get_num_node();
  const Int id_node_local = get_id_node();
  qassert(sp_instruction.initialized == true);
  qassert(sp_instruction.points_dist_type == PointsDistType::Local);
  qassert(sp_instruction.multiplicity == 5);
  ssp.points_dist_type_send = points_dist_type_send;
  ssp.points_dist_type_recv = points_dist_type_recv;
  ssp.num_selected_points_send = n_points_selected_points_send.size();
  ssp.num_selected_points_recv = 1;
  ssp.n_points_selected_points_send = n_points_selected_points_send;
  ssp.n_points_selected_points_recv.resize(1);
  set_zero(ssp.n_points_selected_points_recv);
  SelectedPointsT<Long>& spi_s = ssp.shuffle_idx_points_send;
  SelectedPointsT<Long>& spi_r = ssp.shuffle_idx_points_recv;
  SelectedPointsT<Long>& spi_l = ssp.shuffle_idx_points_local;
  ssp.sdispls.resize(num_node);
  ssp.rdispls.resize(num_node);
  ssp.sendcounts.resize(num_node);
  ssp.recvcounts.resize(num_node);
  set_zero(ssp.sdispls);
  set_zero(ssp.rdispls);
  set_zero(ssp.sendcounts);
  set_zero(ssp.recvcounts);
  // Host-only plan build: stage the read-only instruction payload.
  HostFieldRead<SelectedPointsT<Long>> sp_inst_view(sp_instruction);
  const SelectedPointsT<Long>& sp_inst0 = sp_inst_view.get();
  qfor(idx, sp_instruction.n_points, {
    const ConstVector<Long> v = sp_inst0.get_elems_const(idx);
    // const Int idx_selected_points_send = v[0];
    // const Long idx_within_send_field = v[1];
    const Int id_node_send_to = v[2];
    // const Int idx_selected_points_recv = v[3];
    // const Long rank_within_field_recv = v[4];
    if (id_node_send_to == id_node_local) {
      ssp.total_count_local += 1;
    } else {
      ssp.total_count_send += 1;
      ssp.sendcounts[id_node_send_to] += 1;
    }
  });
  Long sdispl = 0;
  qfor(id_node, num_node, {
    ssp.sdispls[id_node] = sdispl;
    sdispl += ssp.sendcounts[id_node];
  });
  qassert(ssp.total_count_send == sdispl);
  Long idx_local = 0;
  Long idx_send = 0;
  Long c_idx_local = 0;
  vector<Long> c_idx_vec(MemType::Cpu);
  c_idx_vec = ssp.sdispls;
  spi_l.init(ssp.total_count_local, 4, PointsDistType::Local);
  spi_s.init(ssp.total_count_send, 3, PointsDistType::Local);
  set_zero(spi_l);
  set_zero(spi_s);
  qfor(idx, sp_instruction.n_points, {
    const ConstVector<Long> v = sp_inst0.get_elems_const(idx);
    const Int idx_selected_points_send = v[0];
    const Long idx_within_send_field = v[1];
    const Int id_node_send_to = v[2];
    // const Int idx_selected_points_recv = v[3];
    // const Long rank_within_field_recv = v[4];
    if (id_node_send_to == id_node_local) {
      Vector<Long> v = spi_l.get_elems(idx_local);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = 0;
      v[3] = c_idx_local;
      c_idx_local += 1;
      idx_local += 1;
    } else {
      Vector<Long> v = spi_s.get_elems(idx_send);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = c_idx_vec[id_node_send_to];
      c_idx_vec[id_node_send_to] += 1;
      idx_send += 1;
    }
  });
  spi_s.set_mem_type(MemType::CommAcc);
  qassert(idx_local == ssp.total_count_local);
  qassert(idx_send == ssp.total_count_send);
  qassert(c_idx_local == ssp.total_count_local);
  qfor(id_node, num_node - 1,
       { qassert(c_idx_vec[id_node] == ssp.sdispls[id_node + 1]); });
  qassert(c_idx_vec[num_node - 1] == ssp.total_count_send);
  MPI_Alltoall(ssp.sendcounts.data(), sizeof(Long), MPI_BYTE,
               ssp.recvcounts.data(), sizeof(Long), MPI_BYTE, get_comm());
  Long rdispl = 0;
  qfor(id_node, num_node, {
    ssp.rdispls[id_node] = rdispl;
    rdispl += ssp.recvcounts[id_node];
  });
  ssp.total_count_recv = rdispl;
  spi_r.init(ssp.total_count_recv, 3, PointsDistType::Local);
  qthread_for(idx, spi_r.n_points, {
    Vector<Long> v = spi_r.get_elems(idx);
    v[0] = 0;
    v[1] = ssp.total_count_local + idx;
    v[2] = idx;
  });
  ssp.n_points_selected_points_recv[0] =
      ssp.total_count_local + ssp.total_count_recv;
}

void set_selected_shuffle_plan(
    SelectedShufflePlan& ssp, const SelectedPointsT<Long>& sp_instruction,
    const vector<Long>& n_points_selected_points_send,
    const PointsDistType points_dist_type_send,
    const PointsDistType points_dist_type_recv,
    const Int num_selected_points_recv)
// Collective operation.
// make shuffle plan
//
// num_selected_points_recv: default 0, the suggested minimum number of number
// of SelectedPointsT after the Shuffle. Can be different in different nodes.
// The final number can be different if a larger number is needed in the
// shuffle.
//
// Internally call `set_selected_shuffle_plan_no_reorder`.
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
//
// After this function, still need to set:
// total_site
// size_node_send
// coor_node_send
// size_node_recv
// coor_node_recv
{
  TIMER(
      "set_selected_shuffle_plan"
      "(ssp,sp_inst,vec,pdts,pdtr,num_sp_recv)");
  set_selected_shuffle_plan_no_reorder(
      ssp, sp_instruction, n_points_selected_points_send, points_dist_type_send,
      points_dist_type_recv);
  SelectedPointsT<Long>& spi_s = ssp.shuffle_idx_points_send;
  SelectedPointsT<Long>& spi_r = ssp.shuffle_idx_points_recv;
  SelectedPointsT<Long>& spi_l = ssp.shuffle_idx_points_local;
  spi_s.set_mem_type(MemType::CommAcc);
  spi_r.set_mem_type(MemType::CommAcc);
  spi_l.set_mem_type(MemType::CommAcc);
  // Make a sampling send data
  std::vector<SelectedPointsT<Long>> spc0_vec(ssp.num_selected_points_send);
  for (Int i = 0; i < ssp.num_selected_points_send; ++i) {
    spc0_vec[i].set_mem_type(MemType::Cpu);
    spc0_vec[i].init(ssp.n_points_selected_points_send[i], 2,
                     ssp.points_dist_type_send);
    set_zero(spc0_vec[i]);
  }
  HostFieldRead<SelectedPointsT<Long>> sp_inst_view(sp_instruction);
  const SelectedPointsT<Long>& sp_inst0 = sp_inst_view.get();
  qthread_for(idx, sp_instruction.n_points, {
    const ConstVector<Long> v = sp_inst0.get_elems_const(idx);
    const Int idx_selected_points_send = v[0];
    const Long idx_within_send_field = v[1];
    // const Int id_node_send_to = v[2];
    const Int idx_selected_points_recv = v[3];
    const Long rank_within_field_recv = v[4];
    Vector<Long> v_s =
        spc0_vec[idx_selected_points_send].get_elems(idx_within_send_field);
    v_s[0] = idx_selected_points_recv;
    v_s[1] = rank_within_field_recv;
  });
  std::vector<SelectedPointsT<Long>> spc_vec(1);
  shuffle_selected_points(spc_vec, spc0_vec, ssp);
  qassert(spc_vec.size() == 1);
  SelectedPointsT<Long>& spc = spc_vec[0];
  //
  ssp.num_selected_points_recv = num_selected_points_recv;
  //
  std::vector<Long> n_points_selected_points_recv(ssp.num_selected_points_recv,
                                                  0);
  std::vector<std::vector<std::array<Long, 2>>> idx_arr_vec_vec(
      ssp.num_selected_points_recv);
  qfor(idx, spc.n_points, {
    const ConstVector<Long> v = spc.get_elems_const(idx);
    const Int idx_selected_points_recv = v[0];
    const Long rank_within_field_recv = v[1];
    if (idx_selected_points_recv >= ssp.num_selected_points_recv) {
      ssp.num_selected_points_recv = idx_selected_points_recv + 1;
      n_points_selected_points_recv.resize(ssp.num_selected_points_recv);
      idx_arr_vec_vec.resize(ssp.num_selected_points_recv);
    }
    n_points_selected_points_recv[idx_selected_points_recv] += 1;
    std::array<Long, 2> arr;
    arr[0] = rank_within_field_recv;
    arr[1] = idx;
    idx_arr_vec_vec[idx_selected_points_recv].push_back(arr);
  });
  ssp.n_points_selected_points_recv = n_points_selected_points_recv;
  qassert(ssp.n_points_selected_points_recv.size() ==
          ssp.num_selected_points_recv);
  Long n_points = 0;
  qfor(i, ssp.num_selected_points_recv, {
    qassert((Long)idx_arr_vec_vec[i].size() ==
            ssp.n_points_selected_points_recv[i]);
    n_points += ssp.n_points_selected_points_recv[i];
  });
  qassert(n_points == spc.n_points);
  qthread_for(i, ssp.num_selected_points_recv, {
    std::sort(idx_arr_vec_vec[i].begin(), idx_arr_vec_vec[i].end());
  });
  SelectedPointsT<Long> sp_idx;
  // Local metadata table read by the qmem_for plan passes: Both on CUDA/HIP
  // (Cpu label on CPU-only) with an explicit host->device sync.
  sp_idx.set_mem_type(selection_metadata_mem_type());
  sp_idx.init(spc.n_points, 2, PointsDistType::Local);
  set_zero(sp_idx);
  qfor(i, ssp.num_selected_points_recv, {
    const Int idx_selected_points_recv = i;
    const std::vector<std::array<Long, 2>>& idx_arr_vec = idx_arr_vec_vec[i];
    qthread_for(j, (Long)idx_arr_vec.size(), {
      const Long idx_within_field_recv = j;
      const std::array<Long, 2>& arr = idx_arr_vec[j];
      // const Long rank_within_field_recv = arr[0];
      const Long idx = arr[1];
      Vector<Long> v = sp_idx.get_elems(idx);
      v[0] = idx_selected_points_recv;
      v[1] = idx_within_field_recv;
    });
  });
  sp_idx.sync_to_acc();
  qmem_for(idx, spi_l.n_points, MemType::CommAcc, {
    Vector<Long> v = spi_l.get_elems(idx);
    qassert(v[2] == 0);
    const Long idx_init = v[3];
    const ConstVector<Long> v_idx = sp_idx.get_elems_const(idx_init);
    const Int idx_selected_points_recv = v_idx[0];
    const Long idx_within_field_recv = v_idx[1];
    v[2] = idx_selected_points_recv;
    v[3] = idx_within_field_recv;
  });
  qmem_for(idx, spi_r.n_points, MemType::CommAcc, {
    Vector<Long> v = spi_r.get_elems(idx);
    qassert(v[0] == 0);
    const Long idx_init = v[1];
    const ConstVector<Long> v_idx = sp_idx.get_elems_const(idx_init);
    const Int idx_selected_points_recv = v_idx[0];
    const Long idx_within_field_recv = v_idx[1];
    v[0] = idx_selected_points_recv;
    v[1] = idx_within_field_recv;
  });
}

void set_selected_shuffle_plan_fft_fields(SelectedShufflePlan& ssp,
                                          const Geometry& geo_src,
                                          const Long n_send_units,
                                          const std::vector<Int>& owner,
                                          const std::vector<Int>& n_recv_slots)
// Collective operation.
// Complete-field distribution for the FFT pipeline.  Every unit is a
// multiplicity-1 complex field on `geo_src`, so all send selected-points
// entries have the same `geo_src.local_volume()` points.  The source
// distributed geometry is `geo_src`; the receive geometry is the complete
// lattice on one node (size_node = (1,1,1,1), coor_node = (0,0,0,0)).
{
  TIMER("set_selected_shuffle_plan_fft_fields");
  const Int num_node = get_num_node();
  const Int id_node = get_id_node();
  qassert(geo_src.initialized);
  qassert(geo_src.is_only_local);
  qassert(geo_src.eo == 0);
  qassert(n_send_units >= 1);
  qassert(n_send_units <= (Long)std::numeric_limits<Int>::max());
  qassert((Long)owner.size() == n_send_units);
  qassert((Long)n_recv_slots.size() == (Long)num_node);
  const Long local_volume = geo_src.local_volume();
  qassert(local_volume >= 1);
  const Coordinate total_site = geo_src.total_site();
  std::vector<Int> slot_vec(static_cast<std::size_t>(n_send_units));
  std::vector<Int> next_slot(static_cast<std::size_t>(num_node), 0);
  Long recv_total = 0;
  for (Long u = 0; u < n_send_units; ++u) {
    const Int r = owner[u];
    qassert(r >= 0 && r < num_node);
    qassert(n_recv_slots[r] > 0);
    qassert(next_slot[r] < n_recv_slots[r]);
    slot_vec[u] = next_slot[r];
    next_slot[r] += 1;
  }
  for (Int r = 0; r < num_node; ++r) {
    qassert(next_slot[r] == n_recv_slots[r]);
    qassert(n_recv_slots[r] >= 0);
    recv_total += n_recv_slots[r];
  }
  qassert(recv_total == n_send_units);
  //
  const Long total_volume = volume(total_site);
  qassert(total_volume == local_volume * num_node);
  const Int n_recv = n_recv_slots[id_node];
  // Construct the complete-field block plan directly from the geometry and
  // owner map.  The FFT shuffle uses the block metadata below; building the
  // generic selected-point instruction/sample shuffle here would require a
  // temporary selected-point sample shuffle that the block path does not need.
  ssp.init();
  ssp.points_dist_type_send = PointsDistType::Full;
  ssp.points_dist_type_recv = PointsDistType::Full;
  ssp.num_selected_points_send = n_send_units;
  ssp.num_selected_points_recv = n_recv;
  ssp.total_site = total_site;
  ssp.n_points_selected_points_send.resize(n_send_units);
  for (Long i = 0; i < n_send_units; ++i) {
    ssp.n_points_selected_points_send[i] = local_volume;
  }
  ssp.n_points_selected_points_recv.resize(n_recv);
  for (Int i = 0; i < n_recv; ++i) {
    ssp.n_points_selected_points_recv[i] = total_volume;
  }
  ssp.sendcounts.resize(num_node);
  ssp.recvcounts.resize(num_node);
  ssp.sdispls.resize(num_node);
  ssp.rdispls.resize(num_node);
  Long send_total_points = 0;
  Long recv_total_points = 0;
  for (Int r = 0; r < num_node; ++r) {
    const Long send_sc =
        (r == id_node) ? 0 : (Long)n_recv_slots[r] * local_volume;
    const Long recv_sc = (r == id_node) ? 0 : (Long)n_recv * local_volume;
    ssp.sendcounts[r] = send_sc;
    ssp.recvcounts[r] = recv_sc;
    ssp.sdispls[r] = send_total_points;
    ssp.rdispls[r] = recv_total_points;
    send_total_points += send_sc;
    recv_total_points += recv_sc;
  }
  qassert(send_total_points == (n_send_units - n_recv) * local_volume);
  qassert(recv_total_points == (Long)n_recv * (num_node - 1) * local_volume);
  ssp.total_count_local = (Long)n_recv * local_volume;
  ssp.total_count_send = send_total_points;
  ssp.total_count_recv = recv_total_points;
  //
  ssp.size_node_send.resize(n_send_units);
  ssp.coor_node_send.resize(n_send_units);
  for (Long i = 0; i < n_send_units; ++i) {
    ssp.size_node_send[i] = geo_src.geon.size_node;
    ssp.coor_node_send[i] = geo_src.geon.coor_node;
  }
  ssp.size_node_recv.resize(n_recv);
  ssp.coor_node_recv.resize(n_recv);
  const Coordinate size_node_full(1, 1, 1, 1);
  const Coordinate coor_node_full(0, 0, 0, 0);
  for (Int i = 0; i < n_recv; ++i) {
    ssp.size_node_recv[i] = size_node_full;
    ssp.coor_node_recv[i] = coor_node_full;
  }
  // Fill the complete-field contiguous block/range metadata.
  const Coordinate size_node = geo_src.geon.size_node;
  const Coordinate node_site = geo_src.node_site;
  qassert(volume(size_node) == num_node);
  qassert(size_node * node_site == total_site);
  // Local points form runs of equal length: the leading axes packed up to and
  // including the first distributed axis are contiguous in both the local and
  // complete-field layouts.
  Long run_len = 1;
  for (Int d = 0; d < 4; ++d) {
    run_len *= node_site[d];
    if (node_site[d] < total_site[d]) {
      break;
    }
  }
  qassert(run_len >= 1);
  qassert(local_volume % run_len == 0);
  const Long run_count = local_volume / run_len;
  qassert(run_count >= 1);
  std::vector<Long> run_starts(static_cast<std::size_t>(num_node) * run_count);
  for (Int rnk = 0; rnk < num_node; ++rnk) {
    const Coordinate coor_node = coordinate_from_index(rnk, size_node);
    const Coordinate offset = coor_node * node_site;
    for (Long run = 0; run < run_count; ++run) {
      const Coordinate xl = geo_src.coordinate_from_index(run * run_len);
      const Coordinate xg = xl + offset;
      const Long start = index_from_coordinate(xg, total_site);
      qassert(start >= 0 and start + run_len <= total_volume);
      run_starts[static_cast<std::size_t>(rnk) * run_count + run] = start;
    }
  }
  const Long self_base = static_cast<Long>(id_node) * run_count;
  for (Long li = 0; li < local_volume; ++li) {
    const Long run = li / run_len;
    const Long within = li % run_len;
    const Coordinate xl = geo_src.coordinate_from_index(li);
    const Coordinate xg = geo_src.coordinate_g_from_l(xl);
    const Long full_idx = index_from_coordinate(xg, total_site);
    qassert(full_idx ==
            run_starts[static_cast<std::size_t>(self_base + run)] + within);
  }
  ssp.fft_fields_block = true;
  ssp.fft_local_volume = local_volume;
  ssp.fft_total_volume = total_volume;
  ssp.fft_run_len = run_len;
  ssp.fft_run_count = run_count;
  ssp.fft_owner.resize(n_send_units);
  ssp.fft_slot.resize(n_send_units);
  for (Long u = 0; u < n_send_units; ++u) {
    ssp.fft_owner[u] = owner[u];
    ssp.fft_slot[u] = slot_vec[u];
  }
  ssp.fft_n_recv_slots.resize(num_node);
  for (Int r = 0; r < num_node; ++r) {
    ssp.fft_n_recv_slots[r] = n_recv_slots[r];
  }
  ssp.fft_recv_units.clear();
  ssp.fft_recv_units.reserve(static_cast<std::size_t>(n_recv));
  for (Long u = 0; u < n_send_units; ++u) {
    if (owner[u] == id_node) {
      ssp.fft_recv_units.push_back(u);
    }
  }
  qassert(static_cast<Long>(ssp.fft_recv_units.size()) ==
          static_cast<Long>(n_recv));
  ssp.fft_run_starts.assign(run_starts.begin(), run_starts.end());
}

// ------------------------------

void set_selected_shuffle_instruction_l_from_g(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec)
//
// psel_vec: the vector of global PointsSelection should exist on all nodes, but
// only needs to have data on the nodes specified by root_vec.
//
// root_vec: the vector of the node id where the global SelectedPointsT is
// stored. we only send data from the node specified by root_vec, even if other
// nodes also have data.
//
// geo_vec: the geo of the shuffled vector of local SelectedPointsT.
//
// Shuffle the data to all nodes.
//
// n_points_selected_points_send.size() == psel_vec.size()
// n_points_selected_points_send[idx_selected_points_send] ==
// psel_vec[idx_selected_points_send].size()
// only if ``root_vec[idx_selected_points_send] == id_node``
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_l_from_g(sp_inst,vec,pdt,psel_vec,root_"
      "vec)");
  Qassert(f_bcast((Long)psel_vec.size()) == (Long)psel_vec.size());
  Qassert((Long)psel_vec.size() > 0);
  Qassert(psel_vec.size() == root_vec.size());
  const Int id_node = get_id_node();
  const Int num_node = get_num_node();
  const Coordinate size_node = get_size_node();
  const Coordinate coor_node = get_coor_node();
  Qassert(volume(size_node) == num_node);
  Qassert(index_from_coordinate(coor_node, size_node) == id_node);
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(psel_vec.size());
  points_dist_type_send = static_cast<PointsDistType>(
      f_bcast(static_cast<Int>(psel_vec[0].points_dist_type), root_vec[0]));
  Long n_points = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    n_points_selected_points_send[i] = 0;
    if (id_node != root_vec[i]) {
      continue;
    }
    qassert(points_dist_type_send == psel_vec[i].points_dist_type);
    n_points_selected_points_send[i] = psel_vec[i].size();
    n_points += psel_vec[i].size();
  }
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(n_points, 5, PointsDistType::Local);
  Long n_points_processed = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    if (id_node != root_vec[i]) {
      continue;
    }
    const PointsSelection& psel = psel_vec[i];
    const Coordinate node_site = psel.total_site / size_node;
    Qassert(size_node * node_site == psel.total_site);
    const Int idx_selected_points_send = i;
    const Int idx_selected_points_recv = i;
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    qthread_for(idx, psel.size(), {
      const Long idx_within_send_field = idx;
      const Coordinate& xg = psel_xgs[idx];
      const Long gindex = index_from_coordinate(xg, psel.total_site);
      const Long rank_within_field_recv = gindex;
      const Coordinate coor_node = xg / node_site;
      const Int id_node_send_to = index_from_coordinate(coor_node, size_node);
      qassert(0 <= id_node_send_to);
      qassert(id_node_send_to < num_node);
      Vector<Long> v = sp_instruction.get_elems(n_points_processed + idx);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = id_node_send_to;
      v[3] = idx_selected_points_recv;
      v[4] = rank_within_field_recv;
    });
    n_points_processed += psel.size();
  }
  qassert(n_points_processed == n_points);
}

void set_selected_shuffle_plan_l_from_g(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Local
// psel_vec[i].points_dist_type == PointsDistType::Global
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_l_from_g(ssp,psel_vec,root_vec)");
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_l_from_g(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel_vec, root_vec);
  const PointsDistType points_dist_type_recv = PointsDistType::Local;
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv,
                            psel_vec.size());
  ssp.total_site = f_bcast(psel_vec[0].total_site, root_vec[0]);
  ssp.size_node_recv.resize(psel_vec.size());
  ssp.coor_node_recv.resize(psel_vec.size());
  const Coordinate size_node = get_size_node();
  const Coordinate coor_node = get_coor_node();
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    qassert(ssp.total_site == f_bcast(psel_vec[i].total_site, root_vec[i]));
    ssp.size_node_recv[i] = size_node;
    ssp.coor_node_recv[i] = coor_node;
  }
}

void set_selected_shuffle_plan_l_from_g(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Int root)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Local
// psel.points_dist_type == PointsDistType::Global
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_l_from_g(ssp,psel,root)");
  std::vector<PointsSelection> psel_vec(1);
  std::vector<Int> root_vec(1);
  psel_vec[0] = psel;
  root_vec[0] = root;
  set_selected_shuffle_plan_l_from_g(ssp, psel_vec, root_vec);
}

// ------------------------------

void set_selected_shuffle_instruction_g_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec)
//
// psel_vec: the vector of local PointsSelection should exist on all nodes.
//
// root_vec: the vector of the node id where the shuffled global SelectedPointsT
// is stored.
//
// Shuffle the data to all nodes.
//
// n_points_selected_points_send.size() == psel_vec.size()
//
// n_points_selected_points_send[idx_selected_points_send] ==
// psel_vec[idx_selected_points_send].size()
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_g_from_l(sp_inst,vec,pdt,psel_vec,root_"
      "vec)");
  Qassert(f_bcast((Long)psel_vec.size()) == (Long)psel_vec.size());
  Qassert((Long)psel_vec.size() > 0);
  Qassert(psel_vec.size() == root_vec.size());
  const Int num_node = get_num_node();
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(psel_vec.size());
  points_dist_type_send = static_cast<PointsDistType>(f_bcast_any(
      psel_vec.size() > 0 ? static_cast<Int>(psel_vec[0].points_dist_type) : 0,
      psel_vec.size() > 0));
  Long n_points = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    qassert(points_dist_type_send == psel_vec[i].points_dist_type);
    n_points_selected_points_send[i] = psel_vec[i].size();
    n_points += psel_vec[i].size();
  }
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(n_points, 5, PointsDistType::Local);
  Long n_points_processed = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    const PointsSelection& psel = psel_vec[i];
    const Int idx_selected_points_send = i;
    const Int idx_selected_points_recv = i;
    const Int id_node_send_to = root_vec[i];
    qassert(0 <= id_node_send_to);
    qassert(id_node_send_to < num_node);
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    qthread_for(idx, psel.size(), {
      const Long idx_within_send_field = idx;
      const Coordinate& xg = psel_xgs[idx];
      const Long gindex = index_from_coordinate(xg, psel.total_site);
      const Long rank_within_field_recv = gindex;
      Vector<Long> v = sp_instruction.get_elems(n_points_processed + idx);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = id_node_send_to;
      v[3] = idx_selected_points_recv;
      v[4] = rank_within_field_recv;
    });
    n_points_processed += psel.size();
  }
  qassert(n_points_processed == n_points);
}

void set_selected_shuffle_plan_g_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec, const std::vector<Geometry>& geo_vec)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Global
// psel_vec[i].points_dist_type == PointsDistType::Local (or other types)
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_g_from_l(ssp,psel_vec,root_vec,geo_vec)");
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_g_from_l(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel_vec, root_vec);
  const PointsDistType points_dist_type_recv = PointsDistType::Global;
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv,
                            psel_vec.size());
  Qassert(psel_vec.size() > 0);
  ssp.total_site = f_bcast(psel_vec[0].total_site);
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    Qassert(psel_vec[i].total_site == ssp.total_site);
  }
  ssp.size_node_send.resize(geo_vec.size());
  ssp.coor_node_send.resize(geo_vec.size());
  for (Int i = 0; i < (Int)geo_vec.size(); ++i) {
    const Geometry& geo = geo_vec[i];
    qassert(ssp.total_site == geo.total_site());
    ssp.size_node_send[i] = geo.geon.size_node;
    ssp.coor_node_send[i] = geo.geon.coor_node;
  }
}

void set_selected_shuffle_plan_g_from_l(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Int root, const Geometry& geo)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Global
// psel.points_dist_type == PointsDistType::Local (or other types)
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_g_from_l(ssp,psel,geo)");
  std::vector<PointsSelection> psel_vec(1);
  std::vector<Int> root_vec(1);
  psel_vec[0] = psel;
  root_vec[0] = root;
  std::vector<Geometry> geo_vec;
  if (geo.initialized) {
    geo_vec.resize(1);
    geo_vec[0] = geo;
  }
  set_selected_shuffle_plan_g_from_l(ssp, psel_vec, root_vec, geo_vec);
}

// ------------------------------

void set_selected_shuffle_instruction_r_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec, const RngState& rs)
//
// Shuffle the data randomly based on `gindex` and `rs`.
//
// n_points_selected_points_send.size() == psel_vec.size()
// n_points_selected_points_send[idx_selected_points_send] ==
// psel_vec[idx_selected_points_send].size()
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_r_from_l(sp_inst,vec,pdt,psel_vec,rs)");
  qassert(f_glb_sum((Long)psel_vec.size()) > 0);
  const Int num_node = get_num_node();
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(psel_vec.size());
  points_dist_type_send = static_cast<PointsDistType>(f_bcast_any(
      psel_vec.size() > 0 ? static_cast<Int>(psel_vec[0].points_dist_type) : 0,
      psel_vec.size() > 0));
  Long n_points = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    qassert(points_dist_type_send == psel_vec[i].points_dist_type);
    n_points_selected_points_send[i] = psel_vec[i].size();
    n_points += psel_vec[i].size();
  }
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(n_points, 5, PointsDistType::Local);
  const RngState rs_shuffle = rs.split("shuffle_r_from_l");
  Long n_points_processed = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    const PointsSelection& psel = psel_vec[i];
    const Int idx_selected_points_send = i;
    const Int idx_selected_points_recv = i;
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    qthread_for(idx, psel.size(), {
      const Long idx_within_send_field = idx;
      const Coordinate& xg = psel_xgs[idx];
      const Long gindex = index_from_coordinate(xg, psel.total_site);
      RngState rsi = rs_shuffle.newtype(gindex);
      const Int id_node_send_to = rand_gen(rsi) % num_node;
      const Long rank_within_field_recv = gindex;
      qassert(0 <= id_node_send_to);
      qassert(id_node_send_to < num_node);
      Vector<Long> v = sp_instruction.get_elems(n_points_processed + idx);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = id_node_send_to;
      v[3] = idx_selected_points_recv;
      v[4] = rank_within_field_recv;
    });
    n_points_processed += psel.size();
  }
  qassert(n_points_processed == n_points);
}

void set_selected_shuffle_plan_r_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Geometry>& geo_vec, const RngState& rs)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Random
// psel_vec[i].points_dist_type == PointsDistType::Local (or other types)
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_r_from_l(ssp,psel_vec,geo_vec,rs)");
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_r_from_l(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel_vec, rs);
  const PointsDistType points_dist_type_recv = PointsDistType::Random;
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv,
                            psel_vec.size());
  ssp.total_site =
      f_bcast_any(psel_vec.size() > 0 ? psel_vec[0].total_site : Coordinate(),
                  psel_vec.size() > 0);
  ssp.size_node_send.resize(geo_vec.size());
  ssp.coor_node_send.resize(geo_vec.size());
  for (Int i = 0; i < (Int)geo_vec.size(); ++i) {
    const Geometry& geo = geo_vec[i];
    qassert(ssp.total_site == geo.total_site());
    ssp.size_node_send[i] = geo.geon.size_node;
    ssp.coor_node_send[i] = geo.geon.coor_node;
  }
}

void set_selected_shuffle_plan_r_from_l(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Geometry& geo, const RngState& rs)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Random
// psel.points_dist_type == PointsDistType::Local (or other types)
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_r_from_l(ssp,psel,geo,rs)");
  std::vector<PointsSelection> psel_vec(1);
  psel_vec[0] = psel;
  std::vector<Geometry> geo_vec;
  if (geo.initialized) {
    geo_vec.resize(1);
    geo_vec[0] = geo;
  }
  set_selected_shuffle_plan_r_from_l(ssp, psel_vec, geo_vec, rs);
}

// ------------------------------

void set_selected_shuffle_instruction_dist_r_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send, const PointsSelection& psel,
    const RngState& rs, const std::vector<Int>& id_node_vec)
//
// id_node_vec: vector of id_node that the data will shuffle to. default is
// empty vector, which means all the nodes. This behavior will be the same as
// ``set_selected_shuffle_instruction_r_from_l``
//
// Shuffle the data randomly based on `gindex` and `rs`.
//
// n_points_selected_points_send.size() == 1
// n_points_selected_points_send[0] == psel.size()
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_dist_r_from_l"
      "(sp_inst,vec,pdt,psel,rs,idn_vec)");
  const Int num_node = get_num_node();
  vector<Int> id_node_vec_(MemType::Cpu);
  vector<Int> idx_sp_r(MemType::Cpu);
  if (id_node_vec.size() == 0) {
    id_node_vec_.resize(num_node);
    idx_sp_r.resize(num_node);
    qfor(i, num_node, {
      id_node_vec_[i] = i;
      idx_sp_r[i] = 0;
    });
  } else {
    vector<Int> node_count(num_node, MemType::Cpu);
    set_zero(node_count);
    id_node_vec_.resize(id_node_vec.size());
    idx_sp_r.resize(id_node_vec_.size());
    qfor(i, (Long)id_node_vec_.size(), {
      id_node_vec_[i] = id_node_vec[i];
      qassert(id_node_vec_[i] >= 0);
      qassert(id_node_vec_[i] < num_node);
      idx_sp_r[i] = node_count[id_node_vec_[i]];
      node_count[id_node_vec_[i]] += 1;
    });
  }
  Int max_idx_sp_r = 1;
  qfor(i, (Long)idx_sp_r.size(),
       { max_idx_sp_r = std::max(max_idx_sp_r, idx_sp_r[i] + 1); });
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(1);
  points_dist_type_send = static_cast<PointsDistType>(
      f_bcast_any(static_cast<Int>(psel.points_dist_type), true));
  const Long n_points = psel.size();
  n_points_selected_points_send[0] = psel.size();
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(n_points, 5, PointsDistType::Local);
  const RngState rs_shuffle = rs.split("shuffle_r_from_l");
  const Int idx_selected_points_send = 0;
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  qthread_for(idx, psel.size(), {
    const Long idx_within_send_field = idx;
    const Coordinate& xg = psel_xgs[idx];
    const Long gindex = index_from_coordinate(xg, psel.total_site);
    RngState rsi = rs_shuffle.newtype(gindex);
    const Int id_node_send_to_idx = rand_gen(rsi) % id_node_vec_.size();
    const Int id_node_send_to = id_node_vec_[id_node_send_to_idx];
    const Int idx_selected_points_recv = idx_sp_r[id_node_send_to_idx];
    const Long rank_within_field_recv = gindex;
    qassert(0 <= id_node_send_to);
    qassert(id_node_send_to < num_node);
    Vector<Long> v = sp_instruction.get_elems(idx);
    v[0] = idx_selected_points_send;
    v[1] = idx_within_send_field;
    v[2] = id_node_send_to;
    v[3] = idx_selected_points_recv;
    v[4] = rank_within_field_recv;
  });
}

void set_selected_shuffle_plan_dist_r_from_l(
    SelectedShufflePlan& ssp, const PointsSelection& psel, const Geometry& geo,
    const RngState& rs, const std::vector<Int>& id_node_vec)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Random
// psel_vec[i].points_dist_type == PointsDistType::Local (or other types)
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_dist_r_from_l(ssp,psel,geo,rs,idn_vec)");
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_dist_r_from_l(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel, rs, id_node_vec);
  const PointsDistType points_dist_type_recv = PointsDistType::Random;
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv);
  ssp.total_site = f_bcast_any(psel.total_site, true);
  if (geo.initialized) {
    ssp.size_node_send.resize(1);
    ssp.coor_node_send.resize(1);
    qassert(ssp.total_site == geo.total_site());
    ssp.size_node_send[0] = geo.geon.size_node;
    ssp.coor_node_send[0] = geo.geon.coor_node;
  }
}

// ------------------------------

Long id_node_from_t_slice_id_field(const Int t_slice, const Int t_size,
                                   const Int id_field, const Int num_field,
                                   const Int num_node)
{
  const Int n_t_slice_per_node = (t_size * num_field - 1) / num_node + 1;
  const Int index = t_slice * num_field + id_field;
  const Int id_node = index / n_t_slice_per_node;
  qassert(0 <= id_node);
  qassert(id_node < num_node);
  return id_node;
}

Long idx_sp_from_t_slice_id_field(const Int t_slice, const Int t_size,
                                  const Int id_field, const Int num_field,
                                  const Int num_node)
{
  const Int n_t_slice_per_node = (t_size * num_field - 1) / num_node + 1;
  const Int index = t_slice * num_field + id_field;
  const Int idx_sp = index % n_t_slice_per_node;
  qassert(0 <= idx_sp);
  qassert(idx_sp < n_t_slice_per_node);
  return idx_sp;
}

void set_selected_shuffle_instruction_t_slice_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec)
// n_points_selected_points_send.size() == psel_vec.size()
// n_points_selected_points_send[idx_selected_points_send] ==
// psel_vec[idx_selected_points_send].size()
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_t_slice_from_l(sp_inst,vec,pdt,psel_"
      "vec)");
  qassert(f_glb_sum((Long)psel_vec.size()) > 0);
  const Int num_field = psel_vec.size();
  const Int num_node = get_num_node();
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(psel_vec.size());
  points_dist_type_send = static_cast<PointsDistType>(f_bcast_any(
      psel_vec.size() > 0 ? static_cast<Int>(psel_vec[0].points_dist_type) : 0,
      psel_vec.size() > 0));
  const Coordinate total_site = f_bcast_any(
      psel_vec[0].size() > 0 ? psel_vec[0].total_site : Coordinate(),
      psel_vec[0].size() > 0);
  const Int t_size = total_site[3];
  Long n_points = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    qassert(points_dist_type_send == psel_vec[i].points_dist_type);
    qassert(total_site == psel_vec[i].total_site);
    n_points_selected_points_send[i] = psel_vec[i].size();
    n_points += psel_vec[i].size();
  }
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(n_points, 5, PointsDistType::Local);
  Long n_points_processed = 0;
  for (Int i = 0; i < (Int)psel_vec.size(); ++i) {
    const Int id_field = i;
    const PointsSelection& psel = psel_vec[i];
    const Int idx_selected_points_send = i;
    HostReadView<Coordinate> psel_xgs(psel.xgs);
    qthread_for(idx, psel.size(), {
      const Long idx_within_send_field = idx;
      const Coordinate& xg = psel_xgs[idx];
      const Int t_slice = xg[3];
      const Long gindex = index_from_coordinate(xg, psel.total_site);
      const Int id_node_send_to = id_node_from_t_slice_id_field(
          t_slice, t_size, id_field, num_field, num_node);
      const Int idx_selected_points_recv = idx_sp_from_t_slice_id_field(
          t_slice, t_size, id_field, num_field, num_node);
      const Long rank_within_field_recv = gindex;
      qassert(0 <= id_node_send_to);
      qassert(id_node_send_to < num_node);
      Vector<Long> v = sp_instruction.get_elems(n_points_processed + idx);
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = id_node_send_to;
      v[3] = idx_selected_points_recv;
      v[4] = rank_within_field_recv;
    });
    n_points_processed += psel.size();
  }
  qassert(n_points_processed == n_points);
}

void set_selected_shuffle_plan_t_slice_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Geometry>& geo_vec)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Local
// psel_vec[i].points_dist_type == PointsDistType::Local
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_t_slice_from_l(ssp,psel_vec,geo_vec)");
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_t_slice_from_l(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel_vec);
  PointsDistType points_dist_type_recv = PointsDistType::Local;
  if (points_dist_type_send == PointsDistType::Full) {
    points_dist_type_recv = PointsDistType::Full;
  }
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv);
  ssp.total_site =
      f_bcast_any(psel_vec.size() > 0 ? psel_vec[0].total_site : Coordinate(),
                  psel_vec.size() > 0);
  ssp.size_node_send.resize(geo_vec.size());
  ssp.coor_node_send.resize(geo_vec.size());
  for (Int i = 0; i < (Int)geo_vec.size(); ++i) {
    const Geometry& geo = geo_vec[i];
    qassert(ssp.total_site == geo.total_site());
    ssp.size_node_send[i] = geo.geon.size_node;
    ssp.coor_node_send[i] = geo.geon.coor_node;
  }
  const Int num_field = psel_vec.size();
  const Int id_node = get_id_node();
  const Int num_node = get_num_node();
  const Int t_size = ssp.total_site[3];
  const Coordinate size_node = Coordinate(1, 1, 1, t_size);
  for (Int t_slice = 0; t_slice < t_size; ++t_slice) {
    const Coordinate coor_node = Coordinate(0, 0, 0, t_slice);
    for (Int id_field = 0; id_field < num_field; ++id_field) {
      if (id_node == id_node_from_t_slice_id_field(t_slice, t_size, id_field,
                                                   num_field, num_node)) {
        const Int idx_sp = idx_sp_from_t_slice_id_field(
            t_slice, t_size, id_field, num_field, num_node);
        const Int num_sp = std::max(idx_sp + 1, (Int)ssp.size_node_recv.size());
        ssp.size_node_recv.resize(num_sp);
        ssp.coor_node_recv.resize(num_sp);
        ssp.size_node_recv[idx_sp] = size_node;
        ssp.coor_node_recv[idx_sp] = coor_node;
      }
    }
  }
}

// ------------------------------

void set_selected_shuffle_instruction_dist_t_slice_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send, const PointsSelection& psel,
    const Int num_field)
// n_points_selected_points_send.size() == 1
// n_points_selected_points_send[0] == psel.size()
//
// v = sp_instruction.get_elems(idx)
// v[0] = idx_selected_points_send = 0
// v[1] = idx_within_field_send
// v[2] = id_node_send_to
// v[3] = idx_selected_points_recv
// v[4] = rank_within_field_recv
{
  TIMER(
      "set_selected_shuffle_instruction_dist_t_slice_from_l(sp_inst,vec,pdt,"
      "psel,num_field)");
  n_points_selected_points_send.clear();
  n_points_selected_points_send.set_mem_type(MemType::Cpu);
  n_points_selected_points_send.resize(1);
  n_points_selected_points_send[0] = psel.size();
  points_dist_type_send = psel.points_dist_type;
  const Coordinate total_site = psel.total_site;
  const Int t_size = total_site[3];
  const Int num_node = get_num_node();
  // id_node_vec_vec[t_slice] =>
  // vector of (id_node_send_to, idx_selected_points_recv,) that should contain
  // this t_slice
  std::vector<std::vector<std::array<Int, 2>>> id_node_vec_vec(t_size);
  // t_slice_vec_vec[id_node] =>
  // vector of t_slice that should be contained in this id_node
  std::vector<std::vector<Int>> t_slice_vec_vec(num_node);
  for (Int t_slice = 0; t_slice < t_size; ++t_slice) {
    for (Int id_field = 0; id_field < num_field; ++id_field) {
      const Int id_node = id_node_from_t_slice_id_field(
          t_slice, t_size, id_field, num_field, num_node);
      std::vector<Int>& t_slice_vec = t_slice_vec_vec[id_node];
      bool has_t_slice = false;
      for (Int i = 0; i < (Int)t_slice_vec.size(); ++i) {
        if (t_slice_vec[i] == t_slice) {
          has_t_slice = true;
          break;
        }
      }
      if (not has_t_slice) {
        std::vector<std::array<Int, 2>>& id_node_vec = id_node_vec_vec[t_slice];
        std::array<Int, 2> id_node_arr;
        id_node_arr[0] = id_node;
        id_node_arr[1] = t_slice_vec.size();
        t_slice_vec.push_back(t_slice);
        id_node_vec.push_back(id_node_arr);
      }
    }
  }
  const Int idx_selected_points_send = 0;
  std::vector<std::array<Long, 5>> instruction_vec;
  HostReadView<Coordinate> psel_xgs(psel.xgs);
  qfor(idx, psel.size(), {
    const Long idx_within_send_field = idx;
    const Coordinate& xg = psel_xgs[idx];
    const Int t_slice = xg[3];
    const Long gindex = index_from_coordinate(xg, psel.total_site);
    const std::vector<std::array<Int, 2>>& id_node_vec =
        id_node_vec_vec[t_slice];
    for (Int i = 0; i < (Int)id_node_vec.size(); ++i) {
      const Int id_node_send_to = id_node_vec[i][0];
      const Int idx_selected_points_recv = id_node_vec[i][1];
      const Long rank_within_field_recv = gindex;
      qassert(0 <= id_node_send_to);
      qassert(id_node_send_to < num_node);
      std::array<Long, 5> v;
      v[0] = idx_selected_points_send;
      v[1] = idx_within_send_field;
      v[2] = id_node_send_to;
      v[3] = idx_selected_points_recv;
      v[4] = rank_within_field_recv;
      instruction_vec.push_back(v);
    }
  });
  sp_instruction.init();
  sp_instruction.set_mem_type(MemType::Cpu);
  sp_instruction.init(instruction_vec.size(), 5, PointsDistType::Local);
  qthread_for(idx, sp_instruction.n_points, {
    Vector<Long> v = sp_instruction.get_elems(idx);
    assign(v, instruction_vec[idx]);
  });
}

void set_selected_shuffle_plan_dist_t_slice_from_l(SelectedShufflePlan& ssp,
                                                   const PointsSelection& psel,
                                                   const Geometry& geo,
                                                   const Int num_field)
// Collective operation.
// make shuffle plan
// ssp.points_dist_type_recv = PointsDistType::Local
// psel_vec[i].points_dist_type == PointsDistType::Local
// Sort the shuffled points by order of the gindex of points.
{
  TIMER("set_selected_shuffle_plan_dist_t_slice_from_l(ssp,psel,geo,num_field)")
  SelectedPointsT<Long> sp_instruction;
  vector<Long> n_points_selected_points_send;
  PointsDistType points_dist_type_send;
  set_selected_shuffle_instruction_dist_t_slice_from_l(
      sp_instruction, n_points_selected_points_send, points_dist_type_send,
      psel, num_field);
  PointsDistType points_dist_type_recv = PointsDistType::Local;
  if (points_dist_type_send == PointsDistType::Full) {
    points_dist_type_recv = PointsDistType::Full;
  }
  set_selected_shuffle_plan(ssp, sp_instruction, n_points_selected_points_send,
                            points_dist_type_send, points_dist_type_recv);
  ssp.total_site = psel.total_site;
  ssp.size_node_send.resize(1);
  ssp.coor_node_send.resize(1);
  ssp.size_node_send[0] = geo.geon.size_node;
  ssp.coor_node_send[0] = geo.geon.coor_node;
  const Int id_node = get_id_node();
  const Int num_node = get_num_node();
  const Int t_size = ssp.total_site[3];
  const Coordinate size_node = Coordinate(1, 1, 1, t_size);
  std::vector<bool> b_vec(t_size, false);
  Int num_sp = 0;
  for (Int t_slice = 0; t_slice < t_size; ++t_slice) {
    const Coordinate coor_node = Coordinate(0, 0, 0, t_slice);
    for (Int id_field = 0; id_field < num_field; ++id_field) {
      if (id_node == id_node_from_t_slice_id_field(t_slice, t_size, id_field,
                                                   num_field, num_node)) {
        if (b_vec[t_slice]) {
          continue;
        }
        b_vec[t_slice] = true;
        num_sp += 1;
        ssp.size_node_recv.resize(num_sp);
        ssp.coor_node_recv.resize(num_sp);
        ssp.size_node_recv[num_sp - 1] = size_node;
        ssp.coor_node_recv[num_sp - 1] = coor_node;
      }
    }
  }
}

// ------------------------------

void shuffle_field_selection(PointsSelection& psel, const FieldSelection& fsel0,
                             const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_field_selection(psel,fsel0,ssp)");
  PointsSelection psel0;
  set_psel_from_fsel(psel0, fsel0);
  shuffle_points_selection(psel, psel0, ssp);
}

}  // namespace qlat
