// utils_vector_ptr.h
// Shared host/device data-pointer helper for qlat::vector.

#pragma once

#include <qlat-utils/memory.h>
#include <qlat-utils/vector.h>

namespace qlat
{

template <typename T>
inline T* get_vector_data_ptr(vector<T>& v)
// Raw pointer for host-side MPI/kernel dispatch: Acc-only storage exposes its
// device pointer through data_acc(); dual storage exposes its device side;
// Cpu/Comm keep the host side.
{
#ifdef QLAT_USE_ACC
  if (v.size() == 0) {
    return NULL;
  }
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return (T*)v.data_acc();
  }
  if (is_both_dual_mem_type(v.get_mem_type())) {
    return (T*)v.memory_view.get_p_acc();
  }
#endif
  return (T*)v.data();
}

template <typename T>
inline const T* get_vector_data_ptr(const vector<T>& v)
{
#ifdef QLAT_USE_ACC
  if (v.size() == 0) {
    return NULL;
  }
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return (const T*)v.data_acc();
  }
  if (is_both_dual_mem_type(v.get_mem_type())) {
    return (const T*)v.memory_view.get_p_acc();
  }
#endif
  return (const T*)v.data();
}

}  // namespace qlat
