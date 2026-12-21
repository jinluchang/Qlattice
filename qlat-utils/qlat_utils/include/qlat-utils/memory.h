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

qacc bool is_both_dual_mem_type(const MemType mem_type)
// CUDA/HIP builds keep Both as a dual Cpu + Acc container.  CPU-only builds
// use a single Cpu allocation and treat Both as Cpu for storage.
{
#ifdef QLAT_USE_ACC
  return mem_type == MemType::Both;
#else
  (void)mem_type;
  return false;
#endif
}

qacc MemType get_storage_mem_type(const MemType mem_type)
// The single allocation/copy/free label for a container.  CPU-only Both uses
// Cpu storage; CUDA/HIP keep the caller's label (Both is handled by the
// dual-buffer branches).
{
#ifdef QLAT_USE_ACC
  return mem_type;
#else
  return mem_type == MemType::Both ? MemType::Cpu : mem_type;
#endif
}

API MemType get_eff_mem_type(const MemType mem_type);
// Return only Cpu, Acc, Uvm.
// Both is a container-only label.  In CUDA/HIP builds it is a dual-buffer
// label whose execution policy is Acc; in CPU-only builds it has a single
// Cpu buffer and behaves as Cpu.  Low-level allocation/copy/free/memset still
// reject Both itself; container code maps its storage via
// get_storage_mem_type().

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

// Host-counted view of a memory slot.  p is the host-accessible pointer (NULL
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
#ifdef QLAT_IN_ACC
  qacc_no_inline MemoryView() {}
  qacc_no_inline MemoryView(const MemoryView& other)
  {
    memory_index = other.memory_index;
    p = other.p;
#ifdef QLAT_USE_ACC
    p_acc = other.p_acc;
#endif
  }
  qacc_no_inline MemoryView(MemoryView&& other) noexcept
  {
    memory_index = other.memory_index;
    p = other.p;
#ifdef QLAT_USE_ACC
    p_acc = other.p_acc;
#endif
    other.memory_index = -1;
    other.p = NULL;
#ifdef QLAT_USE_ACC
    other.p_acc = NULL;
#endif
  }
  qacc_no_inline MemoryView& operator=(const MemoryView& other)
  {
    if (this != &other) {
      memory_index = other.memory_index;
      p = other.p;
#ifdef QLAT_USE_ACC
      p_acc = other.p_acc;
#endif
    }
    return *this;
  }
  qacc_no_inline MemoryView& operator=(MemoryView&& other) noexcept
  {
    if (this != &other) {
      memory_index = other.memory_index;
      p = other.p;
#ifdef QLAT_USE_ACC
      p_acc = other.p_acc;
#endif
      other.memory_index = -1;
      other.p = NULL;
#ifdef QLAT_USE_ACC
      other.p_acc = NULL;
#endif
    }
    return *this;
  }
  qacc_no_inline ~MemoryView() {}
  qacc_no_inline void swap(MemoryView& other) noexcept
  {
    if (this == &other) {
      return;
    }
    const Long tmp_memory_index = memory_index;
    memory_index = other.memory_index;
    other.memory_index = tmp_memory_index;
    void* tmp_p = p;
    p = other.p;
    other.p = tmp_p;
#ifdef QLAT_USE_ACC
    void* tmp_p_acc = p_acc;
    p_acc = other.p_acc;
    other.p_acc = tmp_p_acc;
#endif
  }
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
  qacc void* data() const
  {
#ifdef QLAT_IN_ACC
    void* ptr = get_p_acc();
    qassert(ptr != NULL);
    return ptr;
#else
    qassert(p != NULL);
    return p;
#endif
  }
  qacc void* data_acc() const
  {
#ifdef QLAT_USE_ACC
    qassert(p_acc != NULL);
    return p_acc;
#else
    qassert(false);
    return NULL;
#endif
  }
  qacc void* get_p_acc() const
  {
#ifdef QLAT_USE_ACC
    return p_acc;
#else
    return NULL;
#endif
  }
  qacc bool null() const { return p == NULL and get_p_acc() == NULL; }
  //
  // Bank-facing metadata helpers, defined in lib/vector.cpp.
  API MemType get_slot_mem_type() const;
  API void set_slot_mem_type(const MemType mem_type) const;
  API Long get_slot_size() const;
  API Long get_slot_ref_count() const;
  API bool is_slot_owned() const;
  API bool is_slot_borrowed() const;
  API bool is_slot_empty() const;
  API bool can_write_slot() const;
  API bool is_view() const;
  API void* get_storage_p() const;
  API void* get_storage_p_acc() const;
  API void sync_to_acc(const Long offset = 0, const Long count = -1) const;
  API void sync_to_cpu(const Long offset = 0, const Long count = -1) const;
  API void clear_owned_storage(const MemType target);
  API void check_consistency(const Long bytes) const;
  API static void sync_bank();
  API static MemoryView adopt_owned(void* p, void* p_acc, const Long size,
                                    const MemType mem_type,
                                    const Long alignment);
  API static MemoryView adopt_borrowed(void* p, const Long size,
                                       const MemType mem_type);
};

// --------------------

API MemType get_copy_exec_mem_type(const MemType dst_mem_type,
                                   const MemType src_mem_type);
// Execution side for a host-loop copy into dst type from src type.

API void sync_after_write(MemoryView& dst, const MemType exec_mem_type);
// Refresh the other side of a dual `dst` after a loop on `exec_mem_type`.

API void displayln_malloc_stats();

}  // namespace qlat
