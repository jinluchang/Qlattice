#include <qlat-utils/qacc-func.h>

#include <cinttypes>
#include <type_traits>

#include "memory-internal.h"

namespace qlat
{  //

Long& get_alignment(const MemType mem_type)
// qlat parameter
//
// Should NOT change in the middle of the run.
//
// mem_type identified as same type by `is_same_mem_type` should have the same
// chunk_size.
//
// MemType::Both is not allowed and triggers the qassert.
{
  qassert(mem_type != MemType::Both);
#ifdef QLAT_USE_ACC
  static Long v = get_env_long_default("q_alignment", 256);
  static Long v_cpu = get_env_long_default("q_alignment_cpu", v);
  static Long v_acc = get_env_long_default("q_alignment_acc", v);
  static Long v_uvm = get_env_long_default("q_alignment_uvm", v);
  static Long v_comm = get_env_long_default("q_alignment_comm", v);
  static Long v_comm_acc = get_env_long_default("q_alignment_comm_acc", v);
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
  static Long v = get_env_long_default("q_alignment", 256);
  static Long v_comm = get_env_long_default("q_alignment_comm", v);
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

bool& get_mem_type_comm_use_acc()
// qlat parameter
//
// Should NOT change in the middle of the run.
{
  static bool v = get_env_default("q_mem_type_comm_use_acc", "true") == "true";
  return v;
}

bool is_same_mem_type(const MemType t1, const MemType t2)
{
  if (is_both_dual_mem_type(t1) or is_both_dual_mem_type(t2)) {
    return t1 == t2;
  }
  if (t1 == t2) {
    return true;
  } else {
#ifdef QLAT_USE_ACC
    if (get_mem_type_comm_use_acc()) {
      return false;
    } else if (t1 == MemType::Comm) {
      return t2 == MemType::CommAcc;
    } else if (t1 == MemType::CommAcc) {
      return t2 == MemType::Comm;
    } else {
      return false;
    }
#else
    if (t1 == MemType::Comm or t1 == MemType::CommAcc) {
      return (t2 == MemType::Comm or t2 == MemType::CommAcc);
    } else if (t2 == MemType::Comm or t2 == MemType::CommAcc) {
      return (t1 == MemType::Comm or t1 == MemType::CommAcc);
    } else {
      return true;
    }
#endif
  }
}

MemType get_eff_mem_type(const MemType mem_type)
// Return only Cpu, Acc, Uvm.
// Both is a container-only label.  In CUDA/HIP builds it is a dual-buffer
// label whose execution policy is Acc; in CPU-only builds it has a single
// Cpu buffer and behaves as Cpu.  Low-level allocation/copy/free/memset still
// reject Both itself; container code maps its storage via
// get_storage_mem_type().
{
  if (mem_type == MemType::Both) {
    return is_both_dual_mem_type(mem_type) ? MemType::Acc : MemType::Cpu;
  } else if (mem_type == MemType::Comm) {
    return MemType::Cpu;
  } else if (mem_type == MemType::CommAcc) {
    if (get_mem_type_comm_use_acc()) {
      return MemType::Acc;
    } else {
      return MemType::Cpu;
    }
  }
  return mem_type;
}

bool is_host_accessible(const MemType mem_type)
{
  if (is_both_dual_mem_type(mem_type)) {
    return true;
  }
  return get_eff_mem_type(mem_type) != MemType::Acc;
}

bool is_device_accessible(const MemType mem_type)
{
#ifdef QLAT_USE_ACC
  if (is_both_dual_mem_type(mem_type)) {
    return true;
  }
  const MemType eff = get_eff_mem_type(mem_type);
  return eff == MemType::Acc or eff == MemType::Uvm;
#else
  (void)mem_type;
  return false;
#endif
}

// assume always have Acc memeory to compare even on CPU
MemType get_comm_mem_type(const MemType mem_type)
{
  if (!get_mem_type_comm_use_acc()) {
    return MemType::Cpu;
  } else {
    MemType b = get_eff_mem_type(mem_type);
    if (b == MemType::Cpu) {
      return MemType::Cpu;
    } else {
      return MemType::Acc;
    }
  }
}

bool is_same_comm_mem_type(const MemType t1, const MemType t2)
{
  if (get_comm_mem_type(t1) == get_comm_mem_type(t2)) {
    return true;
  }
  return false;
}

MemType get_copy_exec_mem_type(const MemType dst_mem_type,
                               const MemType src_mem_type)
// Execution side for a host-loop copy into dst type from src type.
{
  if (is_both_dual_mem_type(dst_mem_type)) {
    if (is_both_dual_mem_type(src_mem_type)) {
      return MemType::Acc;
    }
    const MemType eff_src = get_eff_mem_type(src_mem_type);
    if (eff_src == MemType::Cpu) {
      return MemType::Cpu;
    } else if (eff_src == MemType::Uvm) {
      return MemType::Uvm;
    } else {
      return MemType::Acc;
    }
  }
  const MemType eff_dst = get_eff_mem_type(dst_mem_type);
  if (eff_dst == MemType::Cpu) {
    return MemType::Cpu;
  } else if (eff_dst == MemType::Acc) {
    return MemType::Acc;
  }
  qassert(eff_dst == MemType::Uvm);
  if (is_both_dual_mem_type(src_mem_type)) {
    return MemType::Acc;
  }
  const MemType eff_src = get_eff_mem_type(src_mem_type);
  if (eff_src == MemType::Cpu) {
    return MemType::Cpu;
  } else if (eff_src == MemType::Acc) {
    return MemType::Acc;
  } else {
    return MemType::Uvm;
  }
}

void sync_after_write(MemoryView& dst, const MemType exec_mem_type)
// Refresh the other side of a dual `dst` after a loop on `exec_mem_type`.
{
  if (get_eff_mem_type(exec_mem_type) == MemType::Cpu) {
    dst.sync_to_acc();
  } else {
    dst.sync_to_cpu();
  }
}

static void* alloc_mem_aligned(const Long size, const MemType mem_type,
                               const Long min_alignment)
// Allocate `size` bytes aligned to at least `min_alignment` bytes (usually
// alignof(M) of the element type).  The configured alignment
// (get_alignment()) is raised to `min_alignment` when it is smaller, so an
// env override (q_alignment / q_alignment_comm) can never under-align an
// over-aligned element type.  std::aligned_alloc() also requires the size to
// be a multiple of the alignment, so the size is rounded up.
{
  void* ptr = NULL;
#if defined QLAT_NO_ALIGNED_ALLOC
  (void)min_alignment;
  ptr = malloc(size);
#else
  Long alignment = get_effective_alignment(mem_type, min_alignment);
  while (true) {
    const Long alloc_size = ((size + alignment - 1) / alignment) * alignment;
    ptr = std::aligned_alloc(alignment, alloc_size);
    if (ptr != NULL or alignment <= min_alignment) {
      break;
    }
    alignment /= 2;
    if (alignment < min_alignment) {
      alignment = min_alignment;
    }
  }
  if (ptr != NULL) {
    qassert(((uintptr_t)ptr) % min_alignment == 0);
  }
#endif
  return ptr;
}

static void* alloc_mem_alloc_impl(const Long size, const MemType mem_type,
                                  const Long min_alignment)
{
  qassert(mem_type != MemType::Both);
  TIMER_FLOPS("alloc_mem_alloc");
  timer.flops += size;
  if (size == 0) {
    return NULL;
  }
  static MemoryStats& ms = get_mem_stats();
  ms.alloc[static_cast<Int>(mem_type)] += size;
  void* ptr = NULL;
#ifdef QLAT_USE_ACC
  const MemType eff_mem_type = get_eff_mem_type(mem_type);
  if (eff_mem_type == MemType::Cpu) {
    TIMER_FLOPS("alloc_mem_alloc(MemType::Cpu)");
    timer.flops += size;
    ptr = alloc_mem_aligned(size, mem_type, min_alignment);
    qassert(ptr != NULL);
    set_mem(ptr, 0, size, mem_type);
  } else if (eff_mem_type == MemType::Acc) {
    TIMER_FLOPS("alloc_mem_alloc(MemType::Acc)");
    timer.flops += size;
    qacc_Error err = qacc_GetLastError();
    if (qacc_Success != err) {
      qerr(fname + ssprintf(": ACC error '%s' before qacc_MallocManaged.",
                            qacc_GetErrorString(err)));
    }
    err = qacc_Malloc(&ptr, size);
    if (qacc_Success != err) {
      qerr(fname + ssprintf(": ACC error '%s', size=%" PRId64 ", ptr=%" PRIX64
                            ".",
                            qacc_GetErrorString(err), size, (uint64_t)ptr));
    }
    qassert(ptr != NULL);
    set_mem(ptr, 0, size, mem_type);
  } else if (eff_mem_type == MemType::Uvm) {
    TIMER_FLOPS("alloc_mem_alloc(MemType::Uvm)");
    timer.flops += size;
    qacc_Error err = qacc_GetLastError();
    if (qacc_Success != err) {
      qerr(fname + ssprintf(": ACC error '%s' before qacc_MallocManaged.",
                            qacc_GetErrorString(err)));
    }
    err = qacc_MallocManaged(&ptr, size);
    if (qacc_Success != err) {
      qerr(fname + ssprintf(": ACC error '%s', size=%" PRId64 ", ptr=%" PRIX64
                            ".",
                            qacc_GetErrorString(err), size, (uint64_t)ptr));
    }
    qassert(ptr != NULL);
    set_mem(ptr, 0, size, mem_type);
  } else {
    qassert(false);
  }
#else
  ptr = alloc_mem_aligned(size, mem_type, min_alignment);
  qassert_info(ptr != NULL, {
    printf("alloc_mem_alloc: %" PRIX64 " %" PRId64 "\n", (uint64_t)ptr, size);
  });
  set_mem(ptr, 0, size, mem_type);
#endif
  if (ptr != NULL) {
    qassert(((uintptr_t)ptr) % min_alignment == 0);
  }
  return ptr;
}

void* alloc_mem_alloc(const Long size, const MemType mem_type)
{
  qassert(mem_type != MemType::Both);
  return alloc_mem_alloc_impl(size, mem_type, 1);
}

void free_mem_free(void* ptr, const Long size, const MemType mem_type)
{
  qassert(mem_type != MemType::Both);
  TIMER_FLOPS("free_mem_free");
  timer.flops += size;
  if (size == 0) {
    return;
  }
  static MemoryStats& ms = get_mem_stats();
  ms.alloc[static_cast<Int>(mem_type)] -= size;
#ifdef QLAT_USE_ACC
  const MemType eff_mem_type = get_eff_mem_type(mem_type);
  if (eff_mem_type == MemType::Cpu) {
    TIMER_FLOPS("free_mem_free(MemType::Cpu)");
    timer.flops += size;
    free(ptr);
  } else if (eff_mem_type == MemType::Acc) {
    TIMER_FLOPS("free_mem_free(MemType::Acc)");
    timer.flops += size;
    qacc_Error err = qacc_Free(ptr);
    if (qacc_Success != err) {
      if (qacc_ErrorUnloading != err) {
        qerr(fname + ssprintf(": ACC error '%s' (%d) after qacc_Free.",
                              qacc_GetErrorString(err), err));
      }
    }
  } else if (eff_mem_type == MemType::Uvm) {
    TIMER_FLOPS("free_mem_free(MemType::Uvm)");
    timer.flops += size;
    qacc_Error err = qacc_Free(ptr);
    if (qacc_Success != err) {
      if (qacc_ErrorUnloading != err) {
        qerr(fname + ssprintf(": ACC error '%s' (%d) after qacc_Free.",
                              qacc_GetErrorString(err), err));
      }
    }
  } else {
    qassert(false);
  }
#else
  free(ptr);
#endif
}

void MemCache::init(const MemType mem_type_, const Long mem_cache_max_size_)
{
  qassert(not is_both_dual_mem_type(mem_type_));
  mem_type = get_storage_mem_type(mem_type_);
  mem_cache_max_size = mem_cache_max_size_;
  if (mem_cache_max_size < 0) {
    mem_cache_max_size = get_mem_cache_max_size(mem_type);
  }
  mem_cache_size = 0;
}

void MemCache::add(void* ptr, const Long size, const Long alignment)
{
  qassert(mem_type != MemType::Both);
  qassert(size > 0);
  qassert(alignment > 0);
  qassert((alignment & (alignment - 1)) == 0);
  mem_cache_size += size;
  static MemoryStats& ms = get_mem_stats();
  ms.cache[static_cast<Int>(mem_type)] += size;
  db[std::pair<Long, Long>(size, alignment)].push_back(ptr);
  if (mem_cache_size > mem_cache_max_size) {
    gc();
  }
}

void* MemCache::del(const Long size, const Long min_alignment)
{
  qassert(mem_type != MemType::Both);
  qassert(size > 0);
  qassert(min_alignment > 0);
  qassert((min_alignment & (min_alignment - 1)) == 0);
  // Best fit: take the smallest cached alignment >= min_alignment in the exact
  // chunk-rounded size bucket.  No linear scan over cached blocks.
  auto iter = db.lower_bound(std::pair<Long, Long>(size, min_alignment));
  if (iter == db.end() or iter->first.first != size) {
    return NULL;
  }
  qassert(not iter->second.empty());
  void* ptr = iter->second.back();
  iter->second.pop_back();
  if (iter->second.empty()) {
    db.erase(iter);
  }
  mem_cache_size -= size;
  static MemoryStats& ms = get_mem_stats();
  ms.cache[static_cast<Int>(mem_type)] -= size;
  return ptr;
}

void MemCache::gc()
{
  if (mem_cache_size == 0) {
    return;
  }
  qassert(mem_type != MemType::Both);
  TIMER_FLOPS("MemCache::gc()");
  timer.flops += mem_cache_size;
  static MemoryStats& ms = get_mem_stats();
  ms.cache[static_cast<Int>(mem_type)] -= mem_cache_size;
  for (auto iter = db.cbegin(); iter != db.cend(); ++iter) {
    const Long size = iter->first.first;
    for (void* ptr : iter->second) {
      qassert(ptr != NULL);
      free_mem_free(ptr, size, mem_type);
      mem_cache_size -= size;
    }
  }
  qassert(mem_cache_size == 0);
  db.clear();
}

std::vector<MemCache> mk_mem_cache_vec()
{
  std::vector<MemCache> ret;
  const Int size = static_cast<Int>(MemType::SIZE);
  ret.resize(size);
  for (Int i = 0; i < size; ++i) {
    MemType mem_type = static_cast<MemType>(i);
    if (mem_type == MemType::Both) {
      ret[i].mem_type = MemType::Both;
      ret[i].mem_cache_max_size = 0;
      ret[i].mem_cache_size = 0;
    } else {
      ret[i].init(mem_type);
    }
  }
  return ret;
}

void* alloc_mem(const Long min_size, const MemType mem_type)
{
  return alloc_mem(min_size, mem_type, 1);
}

void* alloc_mem(const Long min_size, const MemType mem_type,
                const Long min_alignment)
{
  qassert(mem_type != MemType::Both);
  if (min_size <= 0) {
    return NULL;
  }
  TIMER_FLOPS("alloc_mem");
  timer.flops += min_size;
  const Long chunk_size = get_mem_chunk_size(mem_type);
  const Long size = get_chunked_mem_size(chunk_size, min_size);
  MemCache& cache = get_mem_cache(mem_type);
  void* ptr = cache.del(size, min_alignment);
  if (NULL != ptr) {
    return ptr;
  }
  if (size + cache.mem_cache_size > cache.mem_cache_max_size) {
    cache.gc();
  }
  static MemoryStats& ms = get_mem_stats();
  if (size + ms.total() > get_alloc_mem_max_size()) {
    displayln_info(
        fname + ssprintf(": alloc %.3lf (GB) memory (current total %.3lf (GB))",
                         (RealD)min_size / (1024.0 * 1024.0 * 1024.0),
                         (RealD)ms.total() / (1024.0 * 1024.0 * 1024.0)));
    clear_mem_cache();
    displayln_info(
        fname + ssprintf(": after clear mem_cache (current total %.3lf (GB))",
                         (RealD)ms.total() / (1024.0 * 1024.0 * 1024.0)));
  }
  {
    TIMER_FLOPS("alloc_mem-alloc");
    timer.flops += min_size;
    void* ptr = NULL;
    ptr = alloc_mem_alloc_impl(size, mem_type, min_alignment);
    qassert(ptr == NULL or ((uintptr_t)ptr) % min_alignment == 0);
    return ptr;
  }
}

void free_mem(void* ptr, const Long min_size, const MemType mem_type)
{
  free_mem(ptr, min_size, mem_type, 1);
}

void free_mem(void* ptr, const Long min_size, const MemType mem_type,
              const Long min_alignment)
{
  qassert(mem_type != MemType::Both);
  TIMER_FLOPS("free_mem");
  timer.flops += min_size;
  const Long chunk_size = get_mem_chunk_size(mem_type);
  const Long size = get_chunked_mem_size(chunk_size, min_size);
  MemCache& cache = get_mem_cache(mem_type);
  cache.add(ptr, size, min_alignment);
}

void copy_mem(void* dst, const MemType mem_type_dst, const void* src,
              const MemType mem_type_src, const Long size)
{
  qassert(mem_type_dst != MemType::Both);
  qassert(mem_type_src != MemType::Both);
#ifdef QLAT_USE_ACC
  const MemType eff_mem_type_dst = get_eff_mem_type(mem_type_dst);
  const MemType eff_mem_type_src = get_eff_mem_type(mem_type_src);
  qacc_Error err = qacc_ErrorUnknown;
  if (eff_mem_type_src == MemType::Uvm or eff_mem_type_dst == MemType::Uvm) {
    bool with_cpu = false;
    if (size < 4096) {
      if (eff_mem_type_src == MemType::Uvm and
          eff_mem_type_dst == MemType::Uvm) {
        with_cpu = true;
      }
      if (eff_mem_type_src == MemType::Cpu or
          eff_mem_type_dst == MemType::Cpu) {
        with_cpu = true;
      }
    }
    if (with_cpu == true) {
      TIMER_FLOPS("copy_mem(Cpu<-Cpu)");
      timer.flops += size;
      std::memcpy(dst, src, size);
      err = qacc_Success;
    }
    if (with_cpu == false) {
      TIMER_FLOPS("copy_mem(Uvm)");
      timer.flops += size;
      err = qacc_Memcpy(dst, src, size, qacc_MemcpyDefault);
    }
  } else if (eff_mem_type_src == MemType::Cpu) {
    if (eff_mem_type_dst == MemType::Cpu) {
      TIMER_FLOPS("copy_mem(Cpu<-Cpu)");
      timer.flops += size;
      std::memcpy(dst, src, size);
      err = qacc_Success;
    } else if (eff_mem_type_dst == MemType::Acc) {
      TIMER_FLOPS("copy_mem(Acc<-Cpu)");
      timer.flops += size;
      err = qacc_Memcpy(dst, src, size, qacc_MemcpyHostToDevice);
    } else {
      qassert(false);
    }
  } else if (eff_mem_type_src == MemType::Acc) {
    if (eff_mem_type_dst == MemType::Cpu) {
      TIMER_FLOPS("copy_mem(Cpu<-Acc)");
      timer.flops += size;
      err = qacc_Memcpy(dst, src, size, qacc_MemcpyDeviceToHost);
    } else if (eff_mem_type_dst == MemType::Acc) {
      TIMER_FLOPS("copy_mem(Acc<-Acc)");
      timer.flops += size;
      err = qacc_Memcpy(dst, src, size, qacc_MemcpyDeviceToDevice);
    } else {
      qassert(false);
    }
  } else {
    qassert(false);
  }
  qacc_ErrCheck(qacc_DeviceSynchronize());  // HIP XNACK need barrier...
  if (qacc_Success != err) {
    qerr(ssprintf("mem copy : ACC error '%s' (%d) after qacc_Malloc.",
                  qacc_GetErrorString(err), err));
  }
#else
  TIMER_FLOPS("copy_mem");
  timer.flops += size;
  (void)mem_type_dst;
  (void)mem_type_src;
  std::memcpy(dst, src, size);
#endif
}

void set_mem(void* ptr, const Int v, const Long size, const MemType mem_type)
{
  qassert(mem_type != MemType::Both);
#ifdef QLAT_USE_ACC
  const MemType eff_mem_type = get_eff_mem_type(mem_type);
  if (eff_mem_type == MemType::Cpu) {
    memset(ptr, v, size);
  } else {
    qacc_Error err = qacc_ErrorUnknown;
    err = qacc_Memset(ptr, v, size);
    if (qacc_Success != err) {
      qerr(ssprintf("set_zero(vector): ACC error '%s' (%d) after qacc_Memset.",
                    qacc_GetErrorString(err), err));
    }
  }
#else
  (void)mem_type;
  memset(ptr, v, size);
#endif
}

// --------------------
// Host memory bank and process-local MemoryView index map.

std::vector<Memory>& get_memory_bank()
{
  static std::vector<Memory> memory_bank;
  return memory_bank;
}

std::vector<Long>& get_memory_bank_empty_slot_index_list()
{
  static std::vector<Long> memory_bank_empty_slot_index_list;
  return memory_bank_empty_slot_index_list;
}

Memory& get_memory(const Long memory_index)
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory_bank()[memory_index];
}

const Memory& get_memory_const(const Long memory_index)
{
  return get_memory(memory_index);
}

// --------------------
// MemoryView index map, host lifecycle, and memory bank helpers.

static MemoryViewMap& get_memory_view_map_mut()
{
  static MemoryViewMap memory_view_map;
  return memory_view_map;
}

const MemoryViewMap& get_memory_view_map() { return get_memory_view_map_mut(); }

static void memory_view_mapping(const MemType mem_type, void* storage_p,
                                void* storage_p_acc, void*& host_p,
                                void*& acc_p)
// Storage convention (Memory.p primary; p_acc second side only for Both) to
// access-side pointers (host p; accelerator p_acc).  CPU-only builds never
// expose an accelerator pointer.
{
#ifdef QLAT_USE_ACC
  if (is_both_dual_mem_type(mem_type)) {
    host_p = storage_p;
    acc_p = storage_p_acc;
    return;
  }
  const MemType eff = get_eff_mem_type(mem_type);
  if (eff == MemType::Acc) {
    host_p = NULL;
    acc_p = storage_p;
  } else if (eff == MemType::Uvm) {
    host_p = storage_p;
    acc_p = storage_p;
  } else {
    host_p = storage_p;
    acc_p = NULL;
  }
#else
  (void)storage_p_acc;
  (void)mem_type;
  host_p = storage_p;
  acc_p = NULL;
#endif
}

static void memory_view_mapping(const Memory& m, void*& host_p, void*& acc_p)
{
  memory_view_mapping(m.get_mem_type(), m.get_p(), m.get_p_acc(), host_p,
                      acc_p);
}

static void memory_view_check_slot(const Long memory_index)
{
  const Memory& m = get_memory(memory_index);
  const MemoryViewMap& mp = get_memory_view_map();
  const auto it = mp.find(memory_index);
  if (m.is_empty()) {
    qassert(it == mp.end() or it->second.empty());
    return;
  }
  qassert(it != mp.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  void* hp = NULL;
  void* ap = NULL;
  memory_view_mapping(m, hp, ap);
  for (MemoryView* v : it->second) {
    qassert(v != NULL);
    qassert(v->memory_index == memory_index);
    qassert(v->p == hp);
    qassert(v->get_p_acc() == ap);
  }
}

static void memory_view_map_insert_new(MemoryView* view,
                                       const Long memory_index)
{
  MemoryViewMap& mp = get_memory_view_map_mut();
  qassert(mp.find(memory_index) == mp.end());
  auto inserted = mp.emplace(memory_index, std::set<MemoryView*>());
  qassert(inserted.second);
  auto it = inserted.first;
  try {
    auto result = it->second.insert(view);
    qassert(result.second);
  } catch (...) {
    if (it->second.empty()) {
      mp.erase(it);
    }
    throw;
  }
}

static void memory_view_map_replace_ptr(const Long memory_index,
                                        MemoryView* old_ptr,
                                        MemoryView* new_ptr)
{
  MemoryViewMap& mp = get_memory_view_map_mut();
  auto it = mp.find(memory_index);
  qassert(it != mp.end());
  auto node = it->second.extract(old_ptr);
  qassert(not node.empty());
  node.value() = new_ptr;
  auto result = it->second.insert(std::move(node));
  qassert(result.inserted);
}

void memory_view_copy_construct(MemoryView* self, const MemoryView& other)
{
  if (other.memory_index < 0) {
    self->memory_index = -1;
    self->p = NULL;
#ifdef QLAT_USE_ACC
    self->p_acc = NULL;
#endif
    return;
  }
  const Long memory_index = other.memory_index;
  Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  MemoryViewMap& mp = get_memory_view_map_mut();
  auto it = mp.find(memory_index);
  qassert(it != mp.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  auto inserted = it->second.insert(self);
  qassert(inserted.second);
  self->memory_index = memory_index;
  self->p = other.p;
#ifdef QLAT_USE_ACC
  self->p_acc = other.p_acc;
#endif
  m.add_ref();
  qassert((Long)it->second.size() == m.get_ref_count());
}

void memory_view_move_construct(MemoryView* self, MemoryView* other)
{
  if (other->memory_index < 0) {
    self->memory_index = -1;
    self->p = NULL;
#ifdef QLAT_USE_ACC
    self->p_acc = NULL;
#endif
    return;
  }
  const Long memory_index = other->memory_index;
  Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  MemoryViewMap& mp = get_memory_view_map_mut();
  auto it = mp.find(memory_index);
  qassert(it != mp.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  auto node = it->second.extract(other);
  qassert(not node.empty());
  node.value() = self;
  auto result = it->second.insert(std::move(node));
  qassert(result.inserted);
  self->memory_index = memory_index;
  self->p = other->p;
#ifdef QLAT_USE_ACC
  self->p_acc = other->p_acc;
#endif
  other->memory_index = -1;
  other->p = NULL;
#ifdef QLAT_USE_ACC
  other->p_acc = NULL;
#endif
}

void memory_view_swap_impl(MemoryView* self, MemoryView* other)
{
  if (self == other) {
    return;
  }
  const Long ia = self->memory_index;
  const Long ib = other->memory_index;
  if (ia >= 0 and ib >= 0 and ia != ib) {
    memory_view_map_replace_ptr(ia, self, other);
    memory_view_map_replace_ptr(ib, other, self);
  } else if (ia >= 0 and ib < 0) {
    memory_view_map_replace_ptr(ia, self, other);
  } else if (ia < 0 and ib >= 0) {
    memory_view_map_replace_ptr(ib, other, self);
  }
  std::swap(self->memory_index, other->memory_index);
  std::swap(self->p, other->p);
#ifdef QLAT_USE_ACC
  std::swap(self->p_acc, other->p_acc);
#endif
}

void memory_view_clear_impl(MemoryView* self)
{
  const Long memory_index = self->memory_index;
  if (memory_index < 0) {
    self->p = NULL;
#ifdef QLAT_USE_ACC
    self->p_acc = NULL;
#endif
    return;
  }
  Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  MemoryViewMap& mp = get_memory_view_map_mut();
  auto it = mp.find(memory_index);
  qassert(it != mp.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  const Long old_count = m.get_ref_count();
  auto node = it->second.extract(self);
  qassert(not node.empty());
  if (old_count == 1) {
    qassert(it->second.empty());
    mp.erase(it);
    memory_bank_sync();
    const bool emptied = m.release_ref();
    qassert(emptied);
    qassert(m.is_empty());
    get_memory_bank_empty_slot_index_list().push_back(memory_index);
    qassert(get_memory_view_map().find(memory_index) ==
            get_memory_view_map().end());
  } else {
    const bool emptied = m.release_ref();
    qassert(not emptied);
    qassert((Long)it->second.size() == old_count - 1);
    qassert((Long)it->second.size() == m.get_ref_count());
  }
  self->memory_index = -1;
  self->p = NULL;
#ifdef QLAT_USE_ACC
  self->p_acc = NULL;
#endif
}

void MemoryView::clear() { memory_view_clear_impl(this); }

#ifndef QLAT_IN_ACC

MemoryView::MemoryView() {}

MemoryView::MemoryView(const MemoryView& other)
{
  memory_view_copy_construct(this, other);
}

MemoryView::MemoryView(MemoryView&& other) noexcept
{
  memory_view_move_construct(this, &other);
}

MemoryView& MemoryView::operator=(const MemoryView& other)
{
  if (this != &other) {
    MemoryView tmp(other);
    swap(tmp);
  }
  return *this;
}

MemoryView& MemoryView::operator=(MemoryView&& other) noexcept
{
  if (this != &other) {
    MemoryView tmp(std::move(other));
    swap(tmp);
  }
  return *this;
}

MemoryView::~MemoryView() { memory_view_clear_impl(this); }

void MemoryView::swap(MemoryView& other) noexcept
{
  memory_view_swap_impl(this, &other);
}

#endif

static MemoryView memory_view_adopt_new_memory(Memory&& new_memory)
{
  const Long memory_index = memory_bank_acquire_slot();
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  MemoryView self;
  void* vp = NULL;
  void* va = NULL;
  memory_view_mapping(new_memory, vp, va);
  try {
    memory_view_map_insert_new(&self, memory_index);
  } catch (...) {
    memory_bank_push_empty_slot(memory_index);
    throw;
  }
  // Commit fields and bank state without further throwing operations.
  self.memory_index = memory_index;
  self.p = vp;
#ifdef QLAT_USE_ACC
  self.p_acc = va;
#endif
  Memory& m = get_memory(memory_index);
  qassert(m.is_empty());
  qassert(m.p == NULL and m.get_p_acc() == NULL and m.size == 0);
  qassert(m.get_view_count() == 0);
  m = std::move(new_memory);
  return self;
}

MemoryView MemoryView::adopt_owned(const Long size, const MemType mem_type,
                                   const Long alignment)
{
  Memory new_memory(size, mem_type, alignment);
  return memory_view_adopt_new_memory(std::move(new_memory));
}

MemoryView MemoryView::adopt_external(void* p, void* p_acc, const Long size,
                                      const MemType mem_type,
                                      const Long alignment)
{
  Memory new_memory(p, p_acc, size, mem_type, alignment);
  return memory_view_adopt_new_memory(std::move(new_memory));
}

MemoryView memory_view_find_bank_slot(void* p, const Long size,
                                      const MemType mem_type,
                                      const Long alignment)
{
  qassert(mem_type != MemType::Both);
  qassert(size >= 0);
  qassert(alignment > 0);
  qassert((alignment & (alignment - 1)) == 0);
  qassert(p != NULL);
  const std::vector<Memory>& bank = get_memory_bank();
  Long owned_found = -1;
  Long external_found = -1;
  bool pointer_seen = false;
  for (Long i = 0; i < (Long)bank.size(); ++i) {
    const Memory& m = bank[i];
    if (m.is_empty()) {
      continue;
    }
    if (m.get_p() != p) {
      continue;
    }
    pointer_seen = true;
    qassert(m.is_owned() or m.is_external());
    const Long m_alignment = m.get_alignment();
    if (m.get_mem_type() != mem_type or m.get_size() != size or
        not(m_alignment > 0 and (m_alignment & (m_alignment - 1)) == 0 and
            m_alignment >= alignment and
            ((uintptr_t)p % (uintptr_t)m_alignment) == 0 and
            ((uintptr_t)p % (uintptr_t)alignment) == 0)) {
      continue;
    }
    if (m.is_owned()) {
      qassert(owned_found < 0);
      owned_found = i;
    } else if (external_found < 0) {
      external_found = i;
    }
  }
  const Long found = owned_found >= 0 ? owned_found : external_found;
  if (found < 0) {
    if (pointer_seen) {
      qerr(
          ssprintf("memory_view_find_bank_slot: pointer %p (size=%ld, "
                   "mem_type=%d) matches only slots with different metadata",
                   p, size, (int)mem_type));
    }
    qerr(
        ssprintf("memory_view_find_bank_slot: pointer %p (size=%ld) is not "
                 "present in the memory bank",
                 p, size));
  }
  memory_view_check_slot(found);
  const MemoryViewMap& mp = get_memory_view_map();
  const auto it = mp.find(found);
  qassert(it != mp.end() and not it->second.empty());
  MemoryView self(*(*it->second.begin()));
  return self;
}

MemType MemoryView::get_slot_mem_type() const
{
  if (memory_index < 0) {
    return get_default_mem_type();
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_mem_type();
}

void MemoryView::set_mem_type(const MemType mem_type) const
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  const MemoryViewMap& mp = get_memory_view_map();
  const auto it = mp.find(memory_index);
  qassert(it != mp.end());
  qassert(it->second.find(const_cast<MemoryView*>(this)) != it->second.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  // Reject a storage-changing request while host views are pinned before any
  // synchronization or mutation.  External memory is left to Memory's own
  // qerr (RuntimeError) so its existing error order is unchanged.
  if (not m.is_external() and m.get_mem_type() != mem_type) {
    m.assert_no_host_views("MemoryView::set_mem_type");
  }
  memory_bank_sync();
  m.set_mem_type(mem_type);
  memory_bank_refresh_views(memory_index);
  memory_view_check_slot(memory_index);
}

void MemoryView::set_slot_mem_type(const MemType mem_type) const
{
  set_mem_type(mem_type);
}

Long MemoryView::get_view_count() const
{
  if (memory_index < 0) {
    return 0;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_view_count();
}

void MemoryView::acquire_view() const
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  Memory& m = get_memory(memory_index);
  m.add_view();
}

void MemoryView::release_view() const
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  Memory& m = get_memory(memory_index);
  m.release_view();
}

void MemoryView::assert_no_host_views(const char* operation) const
{
  if (memory_index < 0) {
    return;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  get_memory(memory_index).assert_no_host_views(operation);
}

void MemoryView::check_set_mem_type(const MemType mem_type) const
{
  if (memory_index < 0) {
    return;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  const Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  if (m.is_external()) {
    qerr("Memory::set_mem_type: external memory cannot change memory type");
  }
  if (m.get_mem_type() != mem_type) {
    m.assert_no_host_views("MemoryView::set_mem_type");
  }
}

Long MemoryView::get_slot_size() const
{
  if (memory_index < 0) {
    return 0;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_size();
}

Long MemoryView::get_slot_ref_count() const
{
  if (memory_index < 0) {
    return 0;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_ref_count();
}

bool MemoryView::is_slot_owned() const
{
  if (memory_index < 0) {
    return false;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).is_owned();
}

bool MemoryView::is_slot_external() const
{
  if (memory_index < 0) {
    return false;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).is_external();
}

bool MemoryView::is_slot_empty() const
{
  if (memory_index < 0) {
    return true;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).is_empty();
}

bool MemoryView::can_write_slot() const
{
  if (memory_index < 0) {
    return true;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  const Memory& m = get_memory(memory_index);
  return m.is_owned() and m.get_ref_count() == 1;
}

void* MemoryView::get_storage_p() const
{
  if (memory_index < 0) {
    return NULL;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_p();
}

void* MemoryView::get_storage_p_acc() const
{
  if (memory_index < 0) {
    return NULL;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  return get_memory(memory_index).get_p_acc();
}

void MemoryView::sync_to_acc(const Long offset, const Long count) const
{
  if (memory_index < 0) {
    return;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  get_memory(memory_index).sync_to_acc(offset, count);
}

void MemoryView::sync_to_cpu(const Long offset, const Long count) const
{
  if (memory_index < 0) {
    return;
  }
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  get_memory(memory_index).sync_to_cpu(offset, count);
}

void MemoryView::clear_owned_storage(const MemType target)
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  memory_bank_clear_owned_storage(memory_index, target);
}

void MemoryView::check_consistency(const Long bytes) const
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  const Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  qassert(m.get_size() == bytes);
  memory_view_check_slot(memory_index);
}

void MemoryView::sync_bank() { memory_bank_sync(); }

void memory_bank_sync()
// Wait-only device synchronization; no mirror exists anymore.
{
#ifdef QLAT_USE_ACC
  const qacc_Error err = qacc_DeviceSynchronize();
  if (err != qacc_Success and err != qacc_ErrorUnloading) {
    qerr(ssprintf("memory_bank_sync: ACC error '%s' (%d).",
                  qacc_GetErrorString(err), (int)err));
  }
#endif
}

void memory_bank_refresh_views(const Long memory_index)
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  const Memory& m = get_memory(memory_index);
  void* hp = NULL;
  void* ap = NULL;
  memory_view_mapping(m, hp, ap);
  const MemoryViewMap& mp = get_memory_view_map();
  const auto it = mp.find(memory_index);
  if (m.is_empty()) {
    qassert(it == mp.end() or it->second.empty());
    return;
  }
  qassert(it != mp.end());
  qassert((Long)it->second.size() == m.get_ref_count());
  for (MemoryView* v : it->second) {
    qassert(v != NULL);
    qassert(v->memory_index == memory_index);
    v->p = hp;
#ifdef QLAT_USE_ACC
    v->p_acc = ap;
#endif
  }
}

void memory_bank_clear_owned_storage(const Long memory_index,
                                     const MemType mem_type)
// Release the owned storage of a sole-owned slot while keeping its MemoryView
// registration, refcount and map entry as a zero-size typed slot.  External
// slots are never freed; their external ownership is preserved.
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  Memory& m = get_memory(memory_index);
  qassert(not m.is_empty());
  qassert(m.get_ref_count() == 1);
  MemoryViewMap& mp = get_memory_view_map_mut();
  auto it = mp.find(memory_index);
  qassert(it != mp.end());
  qassert(it->second.size() == 1);
  m.assert_no_host_views("MemoryView::clear_owned_storage");
  memory_bank_sync();
  m.clear_storage(mem_type);
  memory_bank_refresh_views(memory_index);
  memory_view_check_slot(memory_index);
}

Long memory_bank_acquire_slot()
{
  std::vector<Memory>& bank = get_memory_bank();
  std::vector<Long>& empty = get_memory_bank_empty_slot_index_list();
  if (not empty.empty()) {
    const Long memory_index = empty.back();
    qassert(0 <= memory_index and memory_index < (Long)bank.size());
    empty.pop_back();
    Memory& m = bank[memory_index];
    qassert(m.is_empty());
    qassert(m.p == NULL and m.get_p_acc() == NULL and m.size == 0);
    qassert(m.get_view_count() == 0);
    qassert(get_memory_view_map().find(memory_index) ==
            get_memory_view_map().end());
    m = Memory();
    return memory_index;
  }
  const Long memory_index = (Long)bank.size();
  bank.emplace_back();
  Memory& m = bank[memory_index];
  qassert(m.is_empty());
  qassert(get_memory_view_map().find(memory_index) ==
          get_memory_view_map().end());
  return memory_index;
}

void memory_bank_push_empty_slot(const Long memory_index)
{
  qassert(0 <= memory_index and memory_index < (Long)get_memory_bank().size());
  Memory& m = get_memory(memory_index);
  qassert(m.is_empty());
  qassert(m.p == NULL and m.get_p_acc() == NULL and m.size == 0);
  qassert(m.get_view_count() == 0);
  qassert(get_memory_view_map().find(memory_index) ==
          get_memory_view_map().end());
  m = Memory();
  get_memory_bank_empty_slot_index_list().push_back(memory_index);
}

Long get_effective_alignment(const MemType mem_type, const Long min_alignment)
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

Long& get_mem_chunk_size(const MemType mem_type)
{
  qassert(not is_both_dual_mem_type(mem_type));
  const MemType storage_mem_type = get_storage_mem_type(mem_type);
#ifdef QLAT_USE_ACC
  static Long v = get_env_long_default("q_mem_chunk_size", 512);
  static Long v_cpu = get_env_long_default("q_mem_chunk_size_cpu", v);
  static Long v_acc = get_env_long_default("q_mem_chunk_size_acc", 1);
  static Long v_uvm = get_env_long_default("q_mem_chunk_size_uvm", v);
  static Long v_comm = get_env_long_default("q_mem_chunk_size_comm", 1);
  static Long v_comm_acc = get_env_long_default("q_mem_chunk_size_comm_acc", 1);
  if (storage_mem_type == MemType::Cpu) {
    return v_cpu;
  } else if (storage_mem_type == MemType::Acc) {
    return v_acc;
  } else if (storage_mem_type == MemType::Uvm) {
    return v_uvm;
  } else if (storage_mem_type == MemType::Comm) {
    return v_comm;
  } else if (storage_mem_type == MemType::CommAcc) {
    return v_comm_acc;
  } else {
    qassert(false);
    return v;
  }
#else
  static Long v = get_env_long_default("q_mem_chunk_size", 512);
  static Long v_comm = get_env_long_default("q_mem_chunk_size_comm", 1);
  if (storage_mem_type == MemType::Cpu) {
    return v;
  } else if (storage_mem_type == MemType::Acc) {
    return v;
  } else if (storage_mem_type == MemType::Uvm) {
    return v;
  } else if (storage_mem_type == MemType::Comm) {
    return v_comm;
  } else if (storage_mem_type == MemType::CommAcc) {
    return v_comm;
  } else {
    qassert(false);
    return v;
  }
#endif
}

Long& get_mem_cache_max_size(const MemType mem_type)
{
  qassert(not is_both_dual_mem_type(mem_type));
  const MemType storage_mem_type = get_storage_mem_type(mem_type);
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
  if (storage_mem_type == MemType::Cpu) {
    return v_cpu;
  } else if (storage_mem_type == MemType::Acc) {
    return v_acc;
  } else if (storage_mem_type == MemType::Uvm) {
    return v_uvm;
  } else if (storage_mem_type == MemType::Comm) {
    return v_comm;
  } else if (storage_mem_type == MemType::CommAcc) {
    return v_comm_acc;
  } else {
    qassert(false);
    return v;
  }
}

Long& get_alloc_mem_max_size()
{
  static Long max_size =
      get_env_long_default("q_alloc_mem_max_size", 256L * 1024L) * 1024L *
      1024L;
  return max_size;
}

MemoryStats& get_mem_stats()
{
  static MemoryStats ms;
  return ms;
}

MemCache& get_mem_cache(const MemType mem_type)
{
  qassert(not is_both_dual_mem_type(mem_type));
  const MemType storage_mem_type = get_storage_mem_type(mem_type);
  static std::vector<MemCache> cache_vec = mk_mem_cache_vec();
  return cache_vec[static_cast<Int>(storage_mem_type)];
}

}  // namespace qlat
