#pragma once

#include <qlat-utils/config.h>
#include <qlat-utils/env.h>
#include <qlat-utils/qacc.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/timer.h>

#include <cstddef>

namespace qlat
{  //

void clear_mem_cache();

void clear_all_caches();

// --------------------

API Long& get_alignment(const MemType mem_type);
// qlat parameter
//
// Should NOT change in the middle of the run.
//
// mem_type identified as same type by `is_same_mem_type` should have the same
// chunk_size.
//
// MemType::Both is not allowed and triggers the qassert.

API bool& get_mem_type_comm_use_acc();
// qlat parameter
//
// Should NOT change in the middle of the run.

API bool is_same_mem_type(const MemType t1, const MemType t2);

qacc bool is_both_dual_mem_type(const MemType mem_type);
// CUDA/HIP builds keep Both as a dual Cpu + Acc container.  CPU-only builds
// use a single Cpu allocation and treat Both as Cpu for storage.

qacc MemType get_storage_mem_type(const MemType mem_type);
// The single allocation/copy/free label for a container.  CPU-only Both uses
// Cpu storage; CUDA/HIP keep the caller's label (Both is handled by the
// dual-buffer branches).

API MemType get_eff_mem_type(const MemType mem_type);
// Return only Cpu, Acc, Uvm.
// Both is a container-only label.  In CUDA/HIP builds it is a dual-buffer
// label whose execution policy is Acc; in CPU-only builds it has a single
// Cpu buffer and behaves as Cpu.  Low-level allocation/copy/free/memset still
// reject Both itself; container code maps its storage via
// get_storage_mem_type().

API bool is_host_accessible(const MemType mem_type);
// True when the container has a live host-side pointer: Cpu, Uvm, Comm and
// Both (Both always has a host side, in both builds), plus CommAcc when its
// effective type is Cpu.  False for Acc and for CommAcc when communication
// uses Acc.

API bool is_device_accessible(const MemType mem_type);
// True when the container has a live accelerator-side pointer: in CUDA/HIP
// builds Acc, Uvm, Both (dual storage) and CommAcc when communication uses
// Acc.  Always false in CPU-only builds.

// assume always have Acc memeory to compare even on CPU
API MemType get_comm_mem_type(const MemType mem_type);

API bool is_same_comm_mem_type(const MemType t1, const MemType t2);

void* alloc_mem(const Long min_size, const MemType mem_type);

// Same, but guarantee that the returned memory is aligned to at least
// min_alignment bytes (normally alignof(M) of the element type); the
// configured q_alignment* value is raised to it when it is smaller.
void* alloc_mem(const Long min_size, const MemType mem_type,
                const Long min_alignment);

void free_mem(void* ptr, const Long min_size, const MemType mem_type);

void free_mem(void* ptr, const Long min_size, const MemType mem_type,
              const Long min_alignment);

void copy_mem(void* dst, const MemType mem_type_dst, const void* src,
              const MemType mem_type_src, const Long size);

void set_mem(void* ptr, const Int v, const Long size, const MemType mem_type);

// --------------------

// Host-counted handle to a memory slot.  p is the host-accessible pointer (NULL
// if the data has no host side).  p_acc (QLAT_USE_ACC builds only) is the
// accelerator-accessible pointer; CPU-only builds have no p_acc member and
// get_p_acc() returns NULL.  The special members maintain the slot map;
// device passes use raw/no-map copies.  Bank-facing operations are out-of-line
// so that Memory and the bank state stay internal.
struct API MemoryView {
  Long memory_index = -1;
  void* p = NULL;
#ifdef QLAT_USE_ACC
  void* p_acc = NULL;
#endif
  //
  // Device-pass special members are defined inline in memory-device.h; host
  // special members are defined out-of-line in lib/vector.cpp.
#ifdef QLAT_IN_ACC
  qacc MemoryView();
  qacc MemoryView(const MemoryView& other);
  qacc MemoryView(MemoryView&& other) noexcept;
  qacc MemoryView& operator=(const MemoryView& other);
  qacc MemoryView& operator=(MemoryView&& other) noexcept;
  qacc ~MemoryView();
  qacc void swap(MemoryView& other) noexcept;
#else
  API MemoryView();
  API MemoryView(const MemoryView& other);
  API MemoryView(MemoryView&& other) noexcept;
  API MemoryView& operator=(const MemoryView& other);
  API MemoryView& operator=(MemoryView&& other) noexcept;
  API ~MemoryView();
  API void swap(MemoryView& other) noexcept;
#endif
  API void clear();
  //
  qacc void* data() const;
  qacc void* data_acc() const;
  qacc void* get_p_acc() const;
  qacc bool null() const;
  //
  // Bank-facing metadata helpers, defined in lib/vector.cpp.
  API MemType get_slot_mem_type() const;
  // Entry point for changing a slot's memory type: uses memory_index, calls
  // the slot's Memory::set_mem_type(target), and refreshes p/p_acc for every
  // registered MemoryView handle of that slot.  Rejects unregistered/negative
  // indexes and external memory; shared owned slots are allowed.
  API void set_mem_type(const MemType mem_type) const;
  // Backward-compatible alias of set_mem_type.
  API void set_slot_mem_type(const MemType mem_type) const;
  API Long get_slot_size() const;
  API Long get_slot_ref_count() const;
  // Host-view pins.  Memory counts live explicit host views (Python buffer
  // exports and explicit C++ pins) on the shared slot; the count is shared by
  // every MemoryView handle of that slot and is independent of ref_count.
  // get_view_count() returns 0 for a slotless/unregistered handle;
  // acquire_view() increments the count (the slot must be registered);
  // release_view() decrements it; assert_no_host_views() throws a tagged
  // std::runtime_error "BufferError: ..." when the count is positive.
  // A positive count blocks any memory-type change or storage release so a
  // live host pointer cannot become dangling.
  API Long get_view_count() const;
  API void acquire_view() const;
  API void release_view() const;
  API void assert_no_host_views(const char* operation) const;
  // Preflight for set_mem_type without mutating the slot: throws the same
  // tagged errors that a type change would raise (external RuntimeError;
  // active host views BufferError).  A slotless handle and an owned
  // same-target request are accepted.
  API void check_set_mem_type(const MemType mem_type) const;
  API bool is_slot_owned() const;
  API bool is_slot_external() const;
  API bool is_slot_empty() const;
  API bool can_write_slot() const;
  API void* get_storage_p() const;
  API void* get_storage_p_acc() const;
  API void sync_to_acc(const Long offset = 0, const Long count = -1) const;
  API void sync_to_cpu(const Long offset = 0, const Long count = -1) const;
  API void clear_owned_storage(const MemType target);
  API void check_consistency(const Long bytes) const;
  API static void sync_bank();
  // Allocate and own a fresh slot through Memory's owned constructor.
  API static MemoryView adopt_owned(const Long size, const MemType mem_type,
                                    const Long alignment = 1);
  // Attach externally allocated storage (not freed on last release).
  API static MemoryView adopt_external(void* p, void* p_acc, const Long size,
                                       const MemType mem_type,
                                       const Long alignment);
};

// --------------------

API MemType get_copy_exec_mem_type(const MemType dst_mem_type,
                                   const MemType src_mem_type);
// Execution side for a host-loop copy into dst type from src type.

API void sync_after_write(MemoryView& dst, const MemType exec_mem_type);
// Refresh the other side of a dual `dst` after a loop on `exec_mem_type`.

API void displayln_malloc_stats();

}  // namespace qlat

#include <qlat-utils/memory-device.h>
