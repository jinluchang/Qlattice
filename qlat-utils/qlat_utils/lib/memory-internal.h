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

API Long get_effective_alignment(const MemType mem_type,
                                 const Long min_alignment);
// Alignment actually used for an allocation: the configured alignment
// (get_alignment()) raised to at least min_alignment (usually alignof(M) of
// the element type), so no env setting can under-align over-aligned elements.
// Both values must be nonzero powers of two; min_alignment divides the result.

API Long& get_mem_chunk_size(const MemType mem_type);
// qlat parameter
//
// Should NOT change in the middle of the run.
//
// mem_type identified as same type by `is_same_mem_type` should have the same
// chunk_size.

inline Long get_chunked_mem_size(const Long chunk_size, const Long min_size)
{
  const Long n_elem = 1 + (min_size - 1) / chunk_size;
  const Long size = n_elem * chunk_size;
  return size;
}

API Long& get_mem_cache_max_size(const MemType mem_type);
// qlat parameter
//
// environment variable in unit in MB

API Long& get_alloc_mem_max_size();
// qlat parameter
// unit in MB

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

API MemoryStats& get_mem_stats();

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

API MemCache& get_mem_cache(const MemType mem_type = get_default_mem_type());

struct API Memory {
  void* p = NULL;
#ifdef QLAT_USE_ACC
  void* p_acc = NULL;
#endif
  Long size = 0;  // bytes per copy/side
  mutable MemType mem_type = get_default_mem_type();
  // Alignment in bytes (a positive power of two) used for the owned storage;
  // 1 for empty slots and reset to 1 when owned storage is released.
  // Stored as Int (rather than a side vector<Long>).
  Int alignment = 1;
  // True when p/p_acc are externally allocated and must never be freed by
  // qlat on the last MemoryView release.
  bool is_external_memory = false;
  //
  // Proper construction/special members.  A default-constructed Memory is an
  // empty bank record.  The parameterized constructor creates a live record
  // with the given storage ownership (is_external_memory=false frees on last
  // release; true never frees) and ref_count (default one live handle).
  Memory()
      : p(NULL),
#ifdef QLAT_USE_ACC
        p_acc(NULL),
#endif
        size(0),
        mem_type(get_default_mem_type()),
        alignment(1),
        is_external_memory(false),
        ref_count(0)
  {
  }
  Memory(void* p_, void* p_acc_, const Long size_, const MemType mem_type_,
         const Long alignment_, const bool is_external_memory_ = false,
         const Long ref_count_ = 1)
      : p(p_),
#ifdef QLAT_USE_ACC
        p_acc(p_acc_),
#endif
        size(size_),
        mem_type(mem_type_),
        alignment((Int)alignment_),
        is_external_memory(is_external_memory_),
        ref_count(ref_count_)
  {
#ifndef QLAT_USE_ACC
    qassert(p_acc_ == NULL);
#else
    (void)p_acc_;
#endif
    qassert(size_ >= 0);
    qassert(alignment_ > 0);
    qassert(alignment_ <= (Long)std::numeric_limits<Int>::max());
    qassert(ref_count_ > 0);
  }
  Memory(const Memory& other)
      : p(other.p),
#ifdef QLAT_USE_ACC
        p_acc(other.p_acc),
#endif
        size(other.size),
        mem_type(other.mem_type),
        alignment(other.alignment),
        is_external_memory(other.is_external_memory),
        ref_count(other.ref_count)
  {
  }
  Memory(Memory&& other) noexcept
      : p(other.p),
#ifdef QLAT_USE_ACC
        p_acc(other.p_acc),
#endif
        size(other.size),
        mem_type(other.mem_type),
        alignment(other.alignment),
        is_external_memory(other.is_external_memory),
        ref_count(other.ref_count)
  {
    other.clear();
  }
  Memory& operator=(const Memory& other)
  {
    if (this != &other) {
      Memory tmp(other);
      swap(tmp);
    }
    return *this;
  }
  Memory& operator=(Memory&& other) noexcept
  {
    if (this != &other) {
      Memory tmp(std::move(other));
      swap(tmp);
    }
    return *this;
  }
  ~Memory() = default;
  void swap(Memory& other) noexcept
  {
    if (this == &other) {
      return;
    }
    std::swap(p, other.p);
#ifdef QLAT_USE_ACC
    std::swap(p_acc, other.p_acc);
#endif
    std::swap(size, other.size);
    std::swap(mem_type, other.mem_type);
    std::swap(alignment, other.alignment);
    std::swap(is_external_memory, other.is_external_memory);
    std::swap(ref_count, other.ref_count);
  }
  void clear()
  {
    Memory tmp;
    swap(tmp);
  }
  //
  // Reference count helpers.  `ref_count` is the plain non-negative count of
  // live MemoryView handles; ownership is recorded by `is_external_memory`.
  Long get_ref_count() const { return ref_count; }
  bool is_owned() const { return ref_count > 0 and not is_external_memory; }
  bool is_external() const { return ref_count > 0 and is_external_memory; }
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
  // Non-negative live-handle count; see public helpers above.  This is the
  // single documented exception to the AGENTS all-public struct rule
  // (task-254).
  Long ref_count = 0;
  void increase_ref_count()
  {
    qassert(ref_count > 0);
    ++ref_count;
  }
  bool decrease_ref_count()
  // Returns true iff the count reached zero (slot is now empty).
  {
    qassert(ref_count > 0);
    --ref_count;
    if (ref_count != 0) {
      return false;
    }
    if (not is_external_memory) {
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
    }
    clear();
    return true;
  }
  friend struct MemoryView;
  friend void memory_view_copy_construct(MemoryView* self,
                                         const MemoryView& other);
  friend void memory_view_move_construct(MemoryView* self, MemoryView* other);
  friend void memory_view_swap_impl(MemoryView* self, MemoryView* other);
  friend void memory_view_clear_impl(MemoryView* self);
};

// One map entry per live bank slot; set size equals the slot's non-negative
// live-reference count.  Entries are created/erased only by MemoryView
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
