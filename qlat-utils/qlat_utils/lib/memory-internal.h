// memory-internal.h
// Non-installed internal memory bank, cache and allocation state.
// Public installed API lives in <qlat-utils/memory.h>.

#pragma once

#include <qlat-utils/memory.h>

#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace qlat
{  //

API inline Long get_effective_alignment(const MemType mem_type,
                                        const Long min_alignment)
// Alignment actually used for an allocation: the configured alignment
// (get_alignment()) raised to at least min_alignment (usually alignof(M) of
// the element type), so no env setting can under-align over-aligned elements.
// Both values must be nonzero powers of two; min_alignment divides the result.
{
  qassert(min_alignment > 0);
  qassert((min_alignment & (min_alignment - 1)) == 0);
  const Long alignment = get_alignment(mem_type);
  qassert(alignment > 0);
  qassert((alignment & (alignment - 1)) == 0);
  if (alignment < min_alignment) {
    return min_alignment;
  }
  return alignment;
}

API inline Long& get_mem_chunk_size(const MemType mem_type)
// qlat parameter
//
// Should NOT change in the middle of the run.
//
// mem_type identified as same type by `is_same_mem_type` should have the same
// chunk_size.
{
#ifdef QLAT_USE_ACC
  qassert(mem_type != MemType::Both);
#else
  if (mem_type == MemType::Both) {
    return get_mem_chunk_size(MemType::Cpu);
  }
#endif
#ifdef QLAT_USE_ACC
  static Long v = get_env_long_default("q_mem_chunk_size", 512);
  static Long v_cpu = get_env_long_default("q_mem_chunk_size_cpu", v);
  static Long v_acc = get_env_long_default("q_mem_chunk_size_acc", 1);
  static Long v_uvm = get_env_long_default("q_mem_chunk_size_uvm", v);
  static Long v_comm = get_env_long_default("q_mem_chunk_size_comm", 1);
  static Long v_comm_acc = get_env_long_default("q_mem_chunk_size_comm_acc", 1);
  if (mem_type == MemType::Cpu) {
    return v_cpu;
  } else if (mem_type == MemType::Acc) {
    return v_acc;
  } else if (mem_type == MemType::Uvm) {
    return v_uvm;
  } else if (mem_type == MemType::Comm) {
    return v_comm;
  } else if (mem_type == MemType::CommAcc) {
    return v_comm_acc;
  } else {
    qassert(false);
    return v;
  }
#else
  static Long v = get_env_long_default("q_mem_chunk_size", 512);
  static Long v_comm = get_env_long_default("q_mem_chunk_size_comm", 1);
  if (mem_type == MemType::Cpu) {
    return v;
  } else if (mem_type == MemType::Acc) {
    return v;
  } else if (mem_type == MemType::Uvm) {
    return v;
  } else if (mem_type == MemType::Comm) {
    return v_comm;
  } else if (mem_type == MemType::CommAcc) {
    return v_comm;
  } else {
    qassert(false);
    return v;
  }
#endif
}

inline Long get_chunked_mem_size(const Long chunk_size, const Long min_size)
{
  const Long n_elem = 1 + (min_size - 1) / chunk_size;
  const Long size = n_elem * chunk_size;
  return size;
}

API inline Long& get_mem_cache_max_size(const MemType mem_type)
// qlat parameter
//
// environment variable in unit in MB
{
#ifdef QLAT_USE_ACC
  qassert(mem_type != MemType::Both);
#else
  if (mem_type == MemType::Both) {
    return get_mem_cache_max_size(MemType::Cpu);
  }
#endif
  static Long v = get_env_long_default("q_mem_cache_max_size", 512);
  static Long v_cpu =
      get_env_long_default("q_mem_cache_max_size_cpu", v) * 1024L * 1024L;
  static Long v_acc =
      get_env_long_default("q_mem_cache_max_size_acc", v) * 1024L * 1024L;
  static Long v_uvm =
      get_env_long_default("q_mem_cache_max_size_uvm", v) * 1024L * 1024L;
  static Long v_comm =
      get_env_long_default("q_mem_cache_max_size_comm", v) * 1024L * 1024L;
  static Long v_comm_acc =
      get_env_long_default("q_mem_cache_max_size_comm_acc", v) * 1024L * 1024L;
  if (mem_type == MemType::Cpu) {
    return v_cpu;
  } else if (mem_type == MemType::Acc) {
    return v_acc;
  } else if (mem_type == MemType::Uvm) {
    return v_uvm;
  } else if (mem_type == MemType::Comm) {
    return v_comm;
  } else if (mem_type == MemType::CommAcc) {
    return v_comm_acc;
  } else {
    qassert(false);
    return v;
  }
}

API inline Long& get_alloc_mem_max_size()
// qlat parameter
// unit in MB
{
  static Long max_size =
      get_env_long_default("q_alloc_mem_max_size", 256L * 1024L) * 1024L *
      1024L;
  return max_size;
}

struct MemoryStats {
  Long alloc[static_cast<Int>(MemType::SIZE)];
  Long cache[static_cast<Int>(MemType::SIZE)];
  //
  MemoryStats() { init(); }
  //
  void init()
  {
    for (Int i = 0; i < static_cast<Int>(MemType::SIZE); ++i) {
      alloc[i] = 0;
      cache[i] = 0;
    }
  }
  //
  Long total()
  // total memory include the size of the cache
  {
    Long total = 0;
    for (Int i = 0; i < static_cast<Int>(MemType::SIZE); ++i) {
      total += alloc[i] + cache[i];
    }
    return total;
  }
};

API inline MemoryStats& get_mem_stats()
{
  static MemoryStats ms;
  return ms;
}

void* alloc_mem_alloc(const Long size, const MemType mem_type);

void free_mem_free(void* ptr, const Long size, const MemType mem_type);

struct API MemCache {
  MemType mem_type;
  Long mem_cache_max_size;
  Long mem_cache_size;
  std::unordered_multimap<Long, void*> db;
  // Conservative lower bound of the alignment of each cached block, so a
  // block allocated for a weakly aligned type is never reused for an
  // over-aligned element type.
  std::unordered_map<void*, Long> db_alignment;
  //
  MemCache(const MemType mem_type_ = get_default_mem_type(),
           const Long mem_cache_max_size_ = -1)
  {
    init(mem_type_, mem_cache_max_size_);
  }
  ~MemCache() { gc(); }
  //
  void init(const MemType mem_type_ = get_default_mem_type(),
            const Long mem_cache_max_size_ = -1);
  void add(void* ptr, const Long size, const Long alignment = 1);
  void* del(const Long size, const Long min_alignment = 1);
  void gc();
};

std::vector<MemCache> mk_mem_cache_vec();

API inline MemCache& get_mem_cache(
    const MemType mem_type = get_default_mem_type())
{
#ifdef QLAT_USE_ACC
  qassert(mem_type != MemType::Both);
#else
  if (mem_type == MemType::Both) {
    return get_mem_cache(MemType::Cpu);
  }
#endif
  static std::vector<MemCache> cache_vec = mk_mem_cache_vec();
  return cache_vec[static_cast<Int>(mem_type)];
}

struct API Memory {
  void* p = NULL;
#ifdef QLAT_USE_ACC
  void* p_acc = NULL;
#endif
  Long size = 0;  // bytes per copy/side
  mutable MemType mem_type = get_default_mem_type();
  // Alignment in bytes (a positive power of two) used for the owned storage;
  // 1 for empty/borrowed slots and reset to 1 when owned storage is released.
  // Stored as Int (rather than a side vector<Long>) so it fits in the existing
  // padding after mem_type without changing the Memory layout.
  Int alignment = 1;
  //
  // Reference count helpers.  The private signed count is:
  //   > 0: bank-owned allocation, magnitude = live handle count
  //   < 0: borrowed external view, magnitude = live handle count
  //   0  : empty bank slot
  Long get_ref_count() const { return ref_count < 0 ? -ref_count : ref_count; }
  bool is_owned() const { return ref_count > 0; }
  bool is_borrowed() const { return ref_count < 0; }
  bool is_empty() const { return ref_count == 0; }
  //
  qacc Long data_size() const { return size; }
  //
  qacc void* get_p_acc() const
  {
#ifdef QLAT_USE_ACC
    return p_acc;
#else
    return NULL;
#endif
  }
  //
  // Byte offset and byte count (Memory has no element-size knowledge).
  Long check_sync_range(const Long offset, const Long count) const
  {
    qassert(0 <= offset and offset <= size);
    const Long count_ = count < 0 ? size - offset : count;
    qassert(0 <= count_ and count_ <= size - offset);
    return count_;
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    const Long count_ = check_sync_range(offset, count);
    if (count_ == 0) {
      return;
    }
#ifdef QLAT_USE_ACC
    if (not is_both_dual_mem_type(mem_type)) {
      return;
    }
    qassert(p != NULL and p_acc != NULL);
    const Long offset_bytes = offset;
    const Long bytes = count_;
    copy_mem((char*)p_acc + offset_bytes, MemType::Acc,
             (const char*)p + offset_bytes, MemType::Cpu, bytes);
#endif
  }
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    const Long count_ = check_sync_range(offset, count);
    if (count_ == 0) {
      return;
    }
#ifdef QLAT_USE_ACC
    if (not is_both_dual_mem_type(mem_type)) {
      return;
    }
    qassert(p != NULL and p_acc != NULL);
    const Long offset_bytes = offset;
    const Long bytes = count_;
    copy_mem((char*)p + offset_bytes, MemType::Cpu,
             (const char*)p_acc + offset_bytes, MemType::Acc, bytes);
#endif
  }

 private:
  // Signed live-handle count; see public helpers above.  This is the single
  // documented exception to the AGENTS all-public struct rule (task-254).
  Long ref_count = 0;
  void increase_ref_count()
  {
    qassert(ref_count != 0);
    if (ref_count > 0) {
      ++ref_count;
    } else {
      --ref_count;
    }
  }
  bool decrease_ref_count()
  // Returns true iff the count reached zero (slot is now empty).
  {
    qassert(ref_count != 0);
    if (ref_count > 0) {
      --ref_count;
      if (ref_count != 0) {
        return false;
      }
      const Long bytes = size;
      if (is_both_dual_mem_type(mem_type)) {
        if (p != NULL) {
          free_mem(p, bytes, MemType::Cpu, alignment);
        }
        if (get_p_acc() != NULL) {
          free_mem(get_p_acc(), bytes, MemType::Acc, alignment);
        }
      } else if (p != NULL) {
        free_mem(p, bytes, get_storage_mem_type(mem_type), alignment);
      }
      p = NULL;
#ifdef QLAT_USE_ACC
      p_acc = NULL;
#endif
      size = 0;
      alignment = 1;
      return true;
    }
    ++ref_count;
    if (ref_count != 0) {
      return false;
    }
    // Borrowed external storage is owned by the caller; only clear the record.
    p = NULL;
#ifdef QLAT_USE_ACC
    p_acc = NULL;
#endif
    size = 0;
    alignment = 1;
    return true;
  }
  friend struct MemoryView;
  friend void memory_view_copy_construct(MemoryView* self,
                                         const MemoryView& other);
  friend void memory_view_move_construct(MemoryView* self, MemoryView* other);
  friend void memory_view_swap_impl(MemoryView* self, MemoryView* other);
  friend void memory_view_clear_impl(MemoryView* self);
};

// One map entry per live bank slot; set size equals the magnitude of the
// slot's signed ref_count.  Entries are created/erased only by MemoryView
// lifecycle helpers.  Read-only accessor, host C++ only (not in Cython/PXD).
using MemoryViewMap = std::map<Long, std::set<MemoryView*>>;
API const MemoryViewMap& get_memory_view_map();

// --------------------

// Host memory bank.  Defined out-of-line in lib/vector.cpp so all libraries,
// Cython extensions and TUs share one instance.
API std::vector<Memory>& get_memory_bank();
API std::vector<Long>& get_memory_bank_empty_slot_index_list();
API Memory& get_memory(const Long memory_index);
API const Memory& get_memory_const(const Long memory_index);
API Long memory_bank_acquire_slot();
API void memory_bank_push_empty_slot(const Long memory_index);
API void memory_bank_set_mem_type(const Long memory_index,
                                  const MemType mem_type);
API void memory_bank_sync();
API void memory_bank_refresh_views(const Long memory_index);
API void memory_bank_clear_owned_storage(const Long memory_index,
                                         const MemType mem_type);

}  // namespace qlat
