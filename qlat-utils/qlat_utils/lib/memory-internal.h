// memory-internal.h
// Non-installed internal memory bank, cache and allocation state.
// Public installed API lives in <qlat-utils/memory.h>.

#pragma once

#include <qlat-utils/memory.h>

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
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
  // Cached blocks keyed by (chunk-rounded size, conservative alignment lower
  // bound).  Keeping alignment in the key makes del() select the smallest
  // cached alignment that satisfies the request (best fit) instead of
  // scanning one bucket and letting a weakly-aligned request consume an
  // over-aligned block while a weakly-aligned block is available.  It also
  // makes add() and del() logarithmic in the number of size/alignment buckets.
  std::map<std::pair<Long, Long>, std::vector<void*>> db;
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
  // Number of live explicit host views (pins) on this slot's storage.  Shared
  // by every MemoryView handle of the slot and independent of ref_count.  Not
  // atomic (same as ref_count and the bank): Python buffer pinning happens
  // under the GIL and C++ callers must not concurrently change the type while
  // pinning.  A positive count blocks any memory-type change or storage
  // release (tagged BufferError).
  Long view_count = 0;
  //
  // Empty bank record: allocates nothing and owns nothing.
  Memory() = default;
  // Owned allocation constructor: allocates the storage (including both sides
  // for a dual Both slot) and owns it.  Size zero creates an owned zero-size
  // typed slot without allocating.
  explicit Memory(const Long size_, const MemType mem_type_,
                  const Long alignment_ = 1)
      : p(NULL),
#ifdef QLAT_USE_ACC
        p_acc(NULL),
#endif
        size(size_),
        mem_type(mem_type_),
        alignment((Int)alignment_),
        is_external_memory(false),
        ref_count(1)
  {
    check_metadata(size_, mem_type_, alignment_);
    if (size > 0) {
      allocate_owned_storage();
    }
  }
  // Explicit-pointer constructor: the pointer(s) always wrap external memory.
  // It never allocates and never frees; is_external_memory is unconditionally
  // true.
  Memory(void* p_, void* p_acc_, const Long size_, const MemType mem_type_,
         const Long alignment_ = 1)
      : p(p_),
#ifdef QLAT_USE_ACC
        p_acc(p_acc_),
#endif
        size(size_),
        mem_type(mem_type_),
        alignment((Int)alignment_),
        is_external_memory(true),
        ref_count(1)
  {
    check_metadata(size_, mem_type_, alignment_);
#ifndef QLAT_USE_ACC
    qassert(p_acc_ == NULL);
#else
    (void)p_acc_;
#endif
    qassert(size == 0 or p != NULL);
    qassert(get_p_acc() == NULL or is_both_dual_mem_type(mem_type));
    qassert(not is_both_dual_mem_type(mem_type) or size == 0 or
            (p != NULL and get_p_acc() != NULL));
  }
  // A Memory is the unique owner of its slot: copying would double-free.
  Memory(const Memory&) = delete;
  Memory& operator=(const Memory&) = delete;
  Memory(Memory&& other) noexcept
      : p(other.p),
#ifdef QLAT_USE_ACC
        p_acc(other.p_acc),
#endif
        size(other.size),
        mem_type(other.mem_type),
        alignment(other.alignment),
        is_external_memory(other.is_external_memory),
        view_count(other.view_count),
        ref_count(other.ref_count)
  {
    other.reset_moved_from();
  }
  Memory& operator=(Memory&& other) noexcept
  {
    if (this != &other) {
      Memory tmp(std::move(other));
      swap(tmp);
    }
    return *this;
  }
  ~Memory() { free_owned_storage(); }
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
    std::swap(view_count, other.view_count);
    std::swap(ref_count, other.ref_count);
  }
  // Release owned storage (if any) and return to the empty default record.
  void clear()
  {
    Memory tmp;
    swap(tmp);
  }
  void reset() { clear(); }
  // Release owned storage while keeping the live slot registration/refcount
  // as a zero-size typed slot.  External ownership is preserved, never freed.
  void clear_storage(const MemType target)
  {
    qassert(ref_count > 0);
    assert_no_host_views("Memory::clear_storage");
    Memory fresh(0, target, 1);
    fresh.ref_count = ref_count;
    fresh.is_external_memory = is_external_memory;
    swap(fresh);
  }
  //
  // Reference-count operations.  `ref_count` is the plain non-negative count
  // of live MemoryView handles; ownership is recorded by is_external_memory.
  // MemoryView copy/clear delegates to add_ref/release_ref; the last release
  // clears the slot through Memory's storage release path.
  void add_ref()
  {
    qassert(ref_count > 0);
    ++ref_count;
  }
  void increase_ref_count() { add_ref(); }
  bool release_ref()
  // Returns true iff the count reached zero (slot is now empty).
  {
    qassert(ref_count > 0);
    --ref_count;
    if (ref_count != 0) {
      return false;
    }
    qassert(view_count == 0);
    clear();
    return true;
  }
  bool decrease_ref_count() { return release_ref(); }
  Long get_ref_count() const { return ref_count; }
  //
  // Host-view pin operations; MemoryView delegates here.
  Long get_view_count() const { return view_count; }
  void add_view()
  {
    qassert(ref_count > 0);
    ++view_count;
  }
  void release_view()
  {
    qassert(ref_count > 0);
    qassert(view_count > 0);
    --view_count;
  }
  void assert_no_host_views(const char* operation) const
  {
    if (view_count > 0) {
      throw std::runtime_error(ssprintf(
          "BufferError: %s: cannot modify memory while %ld host view(s) are "
          "active",
          operation != NULL ? operation : "memory", view_count));
    }
  }
  //
  bool is_owned() const { return ref_count > 0 and not is_external_memory; }
  bool is_external() const { return ref_count > 0 and is_external_memory; }
  bool is_empty() const { return ref_count == 0; }
  //
  // Simple state accessors (the fields remain public for internal callers).
  void* get_p() const { return p; }
  qacc Long data_size() const { return size; }
  Long get_size() const { return size; }
  MemType get_mem_type() const { return mem_type; }
  Long get_alignment() const { return (Long)alignment; }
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
  // Raw storage helpers.  Higher-level execution policy (which side to use
  // for element loops) stays in get_copy_exec_mem_type/sync_after_write.
  void set_zero() const
  {
    if (size == 0) {
      return;
    }
    qassert(p != NULL);
#ifdef QLAT_USE_ACC
    if (is_both_dual_mem_type(mem_type)) {
      qassert(p_acc != NULL);
      set_mem(p, 0, size, MemType::Cpu);
      set_mem(p_acc, 0, size, MemType::Acc);
      return;
    }
#endif
    set_mem(p, 0, size, get_storage_mem_type(mem_type));
  }
  void copy_from(const Memory& src, const Long offset = 0,
                 const Long count = -1)
  {
    const Long count_ = src.check_sync_range(offset, count);
    qassert(0 <= offset and offset + count_ <= size);
    if (count_ == 0) {
      return;
    }
    qassert(p != NULL and src.p != NULL);
#ifdef QLAT_USE_ACC
    if (is_both_dual_mem_type(mem_type)) {
      qassert(p != NULL and p_acc != NULL);
      if (is_both_dual_mem_type(src.mem_type)) {
        qassert(src.p != NULL and src.get_p_acc() != NULL);
        copy_mem((char*)p + offset, MemType::Cpu, (const char*)src.p + offset,
                 MemType::Cpu, count_);
        copy_mem((char*)p_acc + offset, MemType::Acc,
                 (const char*)src.get_p_acc() + offset, MemType::Acc, count_);
      } else {
        const MemType src_type = get_storage_mem_type(src.mem_type);
        copy_mem((char*)p + offset, MemType::Cpu, (const char*)src.p + offset,
                 src_type, count_);
        copy_mem((char*)p_acc + offset, MemType::Acc,
                 (const char*)src.p + offset, src_type, count_);
      }
    } else {
      qassert(p != NULL);
      const MemType dst_type = get_storage_mem_type(mem_type);
      if (is_both_dual_mem_type(src.mem_type)) {
        qassert(src.p != NULL and src.get_p_acc() != NULL);
        if (get_eff_mem_type(mem_type) == MemType::Acc) {
          copy_mem((char*)p + offset, dst_type,
                   (const char*)src.get_p_acc() + offset, MemType::Acc, count_);
        } else {
          copy_mem((char*)p + offset, dst_type, (const char*)src.p + offset,
                   MemType::Cpu, count_);
        }
      } else {
        qassert(src.p != NULL);
        copy_mem((char*)p + offset, dst_type, (const char*)src.p + offset,
                 get_storage_mem_type(src.mem_type), count_);
      }
    }
#else
    std::memcpy((char*)p + offset, (const char*)src.p + offset, count_);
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
  static void check_metadata(const Long size_, const MemType mem_type_,
                             const Long alignment_)
  {
    (void)mem_type_;
    qassert(size_ >= 0);
    qassert(alignment_ > 0);
    qassert((alignment_ & (alignment_ - 1)) == 0);
    qassert(alignment_ <= (Long)std::numeric_limits<Int>::max());
  }
  void allocate_owned_storage()
  {
#ifdef QLAT_USE_ACC
    if (is_both_dual_mem_type(mem_type)) {
      p = alloc_mem(size, MemType::Cpu, alignment);
      qassert(p != NULL);
      try {
        p_acc = alloc_mem(size, MemType::Acc, alignment);
      } catch (...) {
        free_mem(p, size, MemType::Cpu, alignment);
        p = NULL;
        throw;
      }
      qassert(p_acc != NULL);
      qassert(((uintptr_t)p) % (uintptr_t)alignment == 0);
      qassert(((uintptr_t)p_acc) % (uintptr_t)alignment == 0);
      return;
    }
#endif
    p = alloc_mem(size, get_storage_mem_type(mem_type), alignment);
    qassert(p != NULL);
    qassert(((uintptr_t)p) % (uintptr_t)alignment == 0);
  }
  void free_owned_storage()
  {
    if (is_external_memory) {
      return;
    }
    if (size > 0) {
      if (is_both_dual_mem_type(mem_type)) {
        if (p != NULL) {
          free_mem(p, size, MemType::Cpu, alignment);
        }
        if (get_p_acc() != NULL) {
          free_mem(get_p_acc(), size, MemType::Acc, alignment);
        }
      } else if (p != NULL) {
        free_mem(p, size, get_storage_mem_type(mem_type), alignment);
      }
    }
    p = NULL;
#ifdef QLAT_USE_ACC
    p_acc = NULL;
#endif
  }
  void reset_moved_from() noexcept
  {
    p = NULL;
#ifdef QLAT_USE_ACC
    p_acc = NULL;
#endif
    size = 0;
    mem_type = get_default_mem_type();
    alignment = 1;
    is_external_memory = false;
    view_count = 0;
    ref_count = 0;
  }
  // Memory-owned type conversion: storage operation only (no bank index, no
  // view/map propagation).  External memory is immutable here: any call
  // rejects without allocation, free, copy or relabel.  Owned storage
  // (sole-owned or shared; refcount preserved) is reallocated in place when
  // the storage layout changes (data, size, alignment and refcount preserved)
  // and old storage is destroyed through the temporary's destructor;
  // zero-size/equivalence cases only relabel.  Only friend MemoryView (via
  // its set_mem_type entry point) may call this.
  void set_mem_type(const MemType target)
  {
    qassert(ref_count > 0);
    if (is_external_memory) {
      qerr("Memory::set_mem_type: external memory cannot change memory type");
    }
    if (mem_type == target) {
      return;
    }
    if (view_count > 0) {
      throw std::runtime_error(ssprintf(
          "BufferError: Memory::set_mem_type: cannot change memory type from "
          "%s to %s while %ld host view(s) are active",
          show(mem_type).c_str(), show(target).c_str(), view_count));
    }
    if (size == 0) {
      qassert(not is_both_dual_mem_type(target) or
              (p == NULL and get_p_acc() == NULL));
      mem_type = target;
      return;
    }
    if (is_same_mem_type(mem_type, target)) {
      mem_type = target;
      return;
    }
    Memory new_memory(size, target, alignment);
    new_memory.ref_count = ref_count;
    new_memory.copy_from(*this);
    swap(new_memory);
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
API void memory_bank_sync();
API void memory_bank_refresh_views(const Long memory_index);
API void memory_bank_clear_owned_storage(const Long memory_index,
                                         const MemType mem_type);

}  // namespace qlat
