#pragma once

// Internal installed header: inline device-access definitions for memory.h.
// Include memory.h (or any installed header that includes it) rather than
// relying on these implementation details as public API.

#include <qlat-utils/memory.h>

namespace qlat
{  //

// Internal helper used by qlat's set_field_from_pointer (not part of the
// stable public memory.h surface): find an existing live bank slot (owned or
// external) by storage pointer and return a new registered handle, incrementing
// ref_count normally.  Validates size, mem_type and alignment; errors if not
// found.
API MemoryView memory_view_find_bank_slot(void* p, const Long size,
                                          const MemType mem_type,
                                          const Long alignment);

qacc bool is_both_dual_mem_type(const MemType mem_type)
{
#ifdef QLAT_USE_ACC
  return mem_type == MemType::Both;
#else
  (void)mem_type;
  return false;
#endif
}

qacc MemType get_storage_mem_type(const MemType mem_type)
{
  return (mem_type == MemType::Both and not is_both_dual_mem_type(mem_type))
             ? MemType::Cpu
             : mem_type;
}

qacc void* MemoryView::data() const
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

qacc void* MemoryView::data_acc() const
{
  void* ptr = get_p_acc();
  qassert(ptr != NULL);
  return ptr;
}

qacc void* MemoryView::get_p_acc() const
{
#ifdef QLAT_USE_ACC
  return p_acc;
#else
  return NULL;
#endif
}

qacc bool MemoryView::null() const { return p == NULL and get_p_acc() == NULL; }

#ifdef QLAT_IN_ACC

qacc MemoryView::MemoryView() {}

qacc MemoryView::MemoryView(const MemoryView& other)
{
  memory_index = other.memory_index;
  p = other.p;
#ifdef QLAT_USE_ACC
  p_acc = other.p_acc;
#endif
}

qacc MemoryView::MemoryView(MemoryView&& other) noexcept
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

qacc MemoryView& MemoryView::operator=(const MemoryView& other)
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

qacc MemoryView& MemoryView::operator=(MemoryView&& other) noexcept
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

qacc MemoryView::~MemoryView() {}

qacc void MemoryView::swap(MemoryView& other) noexcept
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

#endif

}  // namespace qlat
