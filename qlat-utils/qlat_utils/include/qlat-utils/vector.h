#pragma once

#include <qlat-utils/config.h>
#include <qlat-utils/handle.h>
#include <qlat-utils/memory.h>
#include <qlat-utils/qacc-func.h>
#include <qlat-utils/utils.h>

#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace qlat
{  //

// --------------------

template <typename M>
struct is_plain_vector_element
    : std::integral_constant<bool,
                             std::is_trivially_copyable<M>::value and
                                 std::is_trivially_destructible<M>::value> {
};

template <typename M>
struct API vectorGeneric {
  static constexpr bool is_plain_element = is_plain_vector_element<M>::value;
  static MemType get_vector_storage_mem_type(const MemType type)
  // Non-plain containers hold host handle metadata and are host-only: only
  // Cpu, Comm (host communication storage) and legacy compatibility Uvm are
  // allowed.  Acc, CommAcc and Both are rejected with a tagged ValueError.
  {
    if constexpr (not is_plain_element) {
      if (type == MemType::Acc or type == MemType::CommAcc or
          type == MemType::Both) {
        throw std::invalid_argument(ssprintf(
            "ValueError: vector: non-plain element type is Cpu-only; MemType "
            "'%s' is not supported",
            show(type).c_str()));
      }
    }
    return type;
  }

  // The view owns the index-map registration; n is the only local metadata.
  // Copies share the slot, moves transfer the registration, copy assignment
  // is a deep copy.
  //
  MemoryView memory_view;
  Long n = 0;
  //
  vectorGeneric(const MemType mem_type_ = get_default_mem_type())
  {
    if (mem_type_ != get_default_mem_type()) {
      create_empty_typed_slot(get_vector_storage_mem_type(mem_type_));
    }
  }
  vectorGeneric(const Long size,
                const MemType mem_type_ = get_default_mem_type())
  {
    // TIMER("vector::vector(size)")
    if (size == 0) {
      const MemType target = get_vector_storage_mem_type(mem_type_);
      if (target != get_default_mem_type()) {
        create_empty_typed_slot(target);
      }
    } else {
      resize(size, mem_type_);
    }
  }
  vectorGeneric(const std::vector<M>& vp,
                const MemType mem_type_ = get_default_mem_type())
  {
    // TIMER("vector::vector(std::vector&)")
    set_mem_type(mem_type_);
    *this = vp;
  }
  qacc vectorGeneric(const vectorGeneric<M>& vp)
      : memory_view(vp.memory_view), n(vp.n)
  {
    // TIMER("vector::vector(&)")
  }
  qacc vectorGeneric(vectorGeneric<M>&& vp) noexcept
      : memory_view(std::move(vp.memory_view)), n(vp.n)
  {
    // TIMER("vector::vector(&&)")
    vp.n = 0;
  }
  //
  qacc ~vectorGeneric()
  {
    // TIMER("vector::~vector()")
#ifndef QLAT_IN_ACC
    release_memory();
#endif
  }
  //
  Long get_memory_index() const { return memory_view.memory_index; }
  Long get_view_count() const { return memory_view.get_view_count(); }
  void acquire_view() const
  // Pin a live host view on the shared slot.  A slotless empty vector first
  // registers a zero-size owned typed slot (n stays 0) so the pin has a
  // Memory slot to count on; release_view() leaves that typed slot in place.
  {
    if (memory_view.memory_index < 0) {
      vectorGeneric<M>* self = const_cast<vectorGeneric<M>*>(this);
      self->create_empty_typed_slot(
          get_vector_storage_mem_type(get_default_mem_type()));
    }
    memory_view.acquire_view();
  }
  void release_view() const { memory_view.release_view(); }
  void assert_no_host_views(const char* operation) const
  {
    memory_view.assert_no_host_views(operation);
  }
  bool can_write_memory() const
  {
    if (memory_view.memory_index < 0) {
      return true;
    }
    return memory_view.can_write_slot();
  }
  void release_memory()
  {
    if (memory_view.memory_index >= 0) {
      if constexpr (not is_plain_element) {
        if (memory_view.can_write_slot() and memory_view.get_slot_size() != 0) {
          MemoryView::sync_bank();
          const Long bytes = memory_view.get_slot_size();
          qassert(memory_view.get_storage_p() != NULL);
          qassert(bytes % (Long)sizeof(M) == 0);
          destroy_elements(memory_view.get_storage_p(),
                           bytes / (Long)sizeof(M));
        }
      }
      memory_view.clear();
    }
  }
  void create_empty_typed_slot(const MemType target)
  // `this` must be empty; a zero-size owned slot remembers the target type.
  {
    qassert(memory_view.memory_index < 0);
    memory_view = MemoryView::adopt_owned(0, target, 1);
    n = 0;
  }
  void clear_to_target_type(const MemType target)
  // Public clear/init/resize(0): does not lose the memory type.
  {
    if (memory_view.memory_index < 0) {
      if (target != get_default_mem_type()) {
        create_empty_typed_slot(target);
      }
      n = 0;
      return;
    }
    if (memory_view.can_write_slot()) {
      const Long bytes = memory_view.get_slot_size();
      const bool has_storage = bytes != 0 or
                               memory_view.get_storage_p() != NULL or
                               memory_view.get_storage_p_acc() != NULL;
      if (not has_storage and memory_view.get_slot_mem_type() == target) {
        n = 0;
        return;
      }
      // Releasing storage or changing the type would invalidate live host
      // pointers; reject before destroying any non-plain elements.
      memory_view.assert_no_host_views("vector::clear");
      if constexpr (not is_plain_element) {
        if (bytes != 0 and memory_view.get_storage_p() != NULL) {
          MemoryView::sync_bank();
          qassert(bytes % (Long)sizeof(M) == 0);
          destroy_elements(memory_view.get_storage_p(),
                           bytes / (Long)sizeof(M));
        }
      }
      memory_view.clear_owned_storage(target);
      n = 0;
    } else {
      memory_view.clear();
      n = 0;
      if (target != get_default_mem_type()) {
        create_empty_typed_slot(target);
      }
    }
  }
  void construct_elements(void* p, const Long count)
  {
    if constexpr (not is_plain_element) {
      M* ptr = (M*)p;
      Long constructed = 0;
      try {
        for (; constructed < count; ++constructed) {
          new (ptr + constructed) M();
        }
      } catch (...) {
        for (Long i = constructed; i > 0; --i) {
          ptr[i - 1].~M();
        }
        throw;
      }
    }
  }
  void destroy_elements(void* p, const Long count) const
  {
    if constexpr (not is_plain_element) {
      M* ptr = (M*)p;
      for (Long i = count; i > 0; --i) {
        ptr[i - 1].~M();
      }
    }
  }
  void copy_construct_elements(void* p, const M* src, const Long count)
  {
    if constexpr (not is_plain_element) {
      M* ptr = (M*)p;
      for (Long i = 0; i < count; ++i) {
        ptr[i].~M();
        new (ptr + i) M(src[i]);
      }
    }
  }
  void relocate_non_plain_elements(const MemType target)
  // Element-aware storage relocation inside the existing shared slot.
  // `MemoryView::set_mem_type` remains the only bank/memory-type entry: the
  // old elements are copied to a temporary Memory-owned buffer, destroyed,
  // the slot is reallocated through Memory (raw dead-storage relocation), and
  // the target objects are constructed in the new shared storage.  All
  // MemoryView handles of the slot are refreshed by MemoryView::set_mem_type.
  {
    qassert(n >= 0);
    const Long count = n;
    if (count == 0) {
      memory_view.set_mem_type(target);
      return;
    }
    const Long bytes = memory_view.get_slot_size();
    qassert(bytes == count * (Long)sizeof(M));
    const MemType old_type = memory_view.get_slot_mem_type();
    qassert(not is_same_mem_type(old_type, target));
    MemoryView::sync_bank();
    void* const old_p_void = memory_view.get_storage_p();
    qassert(old_p_void != NULL);
    M* const old_p = (M*)old_p_void;
    MemoryView temp_mv =
        MemoryView::adopt_owned(bytes, MemType::Cpu, alignof(M));
    M* const temp_p = (M*)temp_mv.get_storage_p();
    qassert(temp_p != NULL);
    Long temp_count = 0;
    try {
      for (; temp_count < count; ++temp_count) {
        new (temp_p + temp_count) M(old_p[temp_count]);
      }
    } catch (...) {
      for (Long i = temp_count; i > 0; --i) {
        temp_p[i - 1].~M();
      }
      temp_mv.clear();
      throw;
    }
    auto clear_temp = [&]() {
      for (Long i = count; i > 0; --i) {
        temp_p[i - 1].~M();
      }
      temp_mv.clear();
    };
    auto restore_old = [&]() {
      qassert(memory_view.get_slot_mem_type() == old_type);
      void* const p_void = memory_view.get_storage_p();
      qassert(p_void != NULL);
      M* const p = (M*)p_void;
      Long constructed = 0;
      try {
        for (; constructed < count; ++constructed) {
          new (p + constructed) M(temp_p[constructed]);
        }
      } catch (...) {
        for (Long i = constructed; i > 0; --i) {
          p[i - 1].~M();
        }
        throw;
      }
    };
    destroy_elements(old_p, count);
    try {
      memory_view.set_mem_type(target);
    } catch (...) {
      try {
        restore_old();
      } catch (...) {
        clear_temp();
        std::terminate();
      }
      clear_temp();
      throw;
    }
    void* const new_p_void = memory_view.get_storage_p();
    qassert(new_p_void != NULL);
    M* const new_p = (M*)new_p_void;
    Long new_count = 0;
    try {
      for (; new_count < count; ++new_count) {
        new (new_p + new_count) M(temp_p[new_count]);
      }
    } catch (...) {
      for (Long i = new_count; i > 0; --i) {
        new_p[i - 1].~M();
      }
      try {
        memory_view.set_mem_type(old_type);
        restore_old();
      } catch (...) {
        clear_temp();
        std::terminate();
      }
      clear_temp();
      throw;
    }
    clear_temp();
  }
  //
  void allocate_owned_storage(const Long bytes, const MemType type)
  // `this` must be empty; bytes > 0.
  {
    qassert(memory_view.memory_index < 0);
    qassert(bytes > 0);
    const MemType type_ = get_vector_storage_mem_type(type);
    if (is_both_dual_mem_type(type_)) {
      qassert(is_plain_element);
    }
    const Long count = bytes / (Long)sizeof(M);
    qassert(count * (Long)sizeof(M) == bytes);
    memory_view = MemoryView::adopt_owned(bytes, type_, alignof(M));
    if constexpr (not is_plain_element) {
      void* p = memory_view.get_storage_p();
      qassert(p != NULL);
      try {
        construct_elements(p, count);
      } catch (...) {
        memory_view.clear();
        throw;
      }
    }
  }
  //
  void init()
  // does not change mem_type
  {
    clear_to_target_type(get_mem_type());
  }
  //
  void clear()
  // does not change mem_type
  {
    clear_to_target_type(get_mem_type());
  }
  //
  void copy_prefix_from(const vectorGeneric<M>& src, const Long n_)
  // `this` must already own n_ elements on the target side(s).
  {
    qassert(can_write_memory());
    qassert(0 <= n_ and n_ <= size() and n_ <= src.size());
    if (n_ == 0) {
      return;
    }
    qassert(memory_view.memory_index >= 0);
    qassert(src.memory_view.memory_index >= 0);
    if constexpr (not is_plain_element) {
      void* dp = memory_view.get_storage_p();
      const void* sp = src.memory_view.get_storage_p();
      qassert(dp != NULL);
      qassert(sp != NULL);
      copy_construct_elements(dp, (const M*)sp, n_);
      return;
    }
    const MemType dst_type = memory_view.get_slot_mem_type();
    const MemType src_type = src.memory_view.get_slot_mem_type();
    void* const dp = memory_view.get_storage_p();
    void* const dpa = memory_view.get_storage_p_acc();
    void* const sp = src.memory_view.get_storage_p();
    void* const spa = src.memory_view.get_storage_p_acc();
    qassert(dp != NULL);
    const Long bytes = n_ * (Long)sizeof(M);
    if (is_both_dual_mem_type(dst_type)) {
      qassert(dpa != NULL);
      if (is_both_dual_mem_type(src_type)) {
        qassert(sp != NULL and spa != NULL);
        copy_mem(dp, MemType::Cpu, sp, MemType::Cpu, bytes);
        copy_mem(dpa, MemType::Acc, spa, MemType::Acc, bytes);
      } else {
        const MemType eff_src = get_eff_mem_type(src_type);
        if (eff_src == MemType::Cpu) {
          copy_mem(dp, MemType::Cpu, sp, MemType::Cpu, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Cpu, bytes);
        } else if (eff_src == MemType::Acc) {
          copy_mem(dp, MemType::Cpu, sp, MemType::Acc, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Acc, bytes);
        } else {
          qassert(eff_src == MemType::Uvm);
          copy_mem(dp, MemType::Cpu, sp, MemType::Uvm, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Uvm, bytes);
        }
      }
    } else {
      if (is_both_dual_mem_type(src_type)) {
        const MemType eff_dst = get_eff_mem_type(dst_type);
        if (eff_dst == MemType::Acc) {
          qassert(spa != NULL);
          copy_mem(dp, dst_type, spa, MemType::Acc, bytes);
        } else {
          copy_mem(dp, dst_type, sp, MemType::Cpu, bytes);
        }
      } else {
        copy_mem(dp, get_storage_mem_type(dst_type), sp,
                 get_storage_mem_type(src_type), bytes);
      }
    }
  }
  //
  void set_mem_type(const MemType mem_type_) const
  {
    // Shared owned slots may change type in place; external slots may not.
    qassert(memory_view.memory_index < 0 or memory_view.is_slot_owned());
    const MemType target = get_vector_storage_mem_type(mem_type_);
    if (target == MemType::Both) {
      qassert(is_plain_element);
    }
    vectorGeneric<M>* self = const_cast<vectorGeneric<M>*>(this);
    if (self->memory_view.memory_index < 0) {
      if (target != get_default_mem_type()) {
        self->create_empty_typed_slot(target);
      }
      return;
    }
    const Long slot_size = self->memory_view.get_slot_size();
    const MemType old_type = self->memory_view.get_slot_mem_type();
    if (slot_size == 0 and self->memory_view.get_storage_p() == NULL and
        self->memory_view.get_storage_p_acc() == NULL) {
      if (old_type != target) {
        self->memory_view.set_mem_type(target);
      }
      return;
    }
    if (old_type == target) {
      return;
    }
    if (is_same_mem_type(old_type, target)) {
      self->memory_view.set_mem_type(target);
      return;
    }
    if constexpr (is_plain_element) {
      self->memory_view.set_mem_type(target);
      return;
    } else {
      TIMER("vector::set_mem_type");
      self->relocate_non_plain_elements(target);
      return;
    }
  }
  MemType get_mem_type() const
  {
    if (memory_view.memory_index < 0) {
      return get_default_mem_type();
    }
    return memory_view.get_slot_mem_type();
  }
  void resize(const Long size) { resize(size, get_mem_type()); }
  void resize(const Long size, const MemType mem_type_)
  {
    qassert(can_write_memory());
    qassert(0 <= size);
    const MemType target = get_vector_storage_mem_type(mem_type_);
    if (target == MemType::Both) {
      qassert(is_plain_element);
    }
    if (size == 0) {
      clear_to_target_type(target);
      return;
    }
    if (memory_view.memory_index < 0) {
      allocate_owned_storage(size * (Long)sizeof(M), target);
      n = size;
      return;
    }
    if (size != n) {
      // Growing/shrinking replaces the slot storage, which would invalidate
      // live host pointers.  Same-size writes (below) remain allowed so a
      // view observes the update.
      memory_view.assert_no_host_views("vector::resize");
    }
    const Long slot_size = memory_view.get_slot_size();
    if (slot_size == 0 and memory_view.get_storage_p() == NULL and
        memory_view.get_storage_p_acc() == NULL) {
      release_memory();
      allocate_owned_storage(size * (Long)sizeof(M), target);
      n = size;
      return;
    }
    if (size == n) {
      if (memory_view.get_slot_mem_type() != target) {
        set_mem_type(target);
      }
      return;
    }
    {
      TIMER("vector::resize");
      vectorGeneric<M> vp(size, target);
      const Long n_min = std::min(size, n);
      vp.copy_prefix_from(*this, n_min);
      memory_view.swap(vp.memory_view);
      std::swap(n, vp.n);
    }
  }
  //
  void resize_zero(const Long size) { resize_zero(size, get_mem_type()); }
  void resize_zero(const Long size, const MemType mem_type_)
  {
    resize(0);
    if (size == 0) {
      return;
    }
    resize(size, mem_type_);
    if constexpr (is_plain_element) {
      set_zero(*this);
    }
  }
  //
  vectorGeneric<M>& operator=(const vectorGeneric<M>& vp)
  // does not change mem_type; deep copy
  {
    // TIMER("vector::operator=(&)");
    qassert(can_write_memory());
    if (this == &vp) {
      return *this;
    }
    const Long vp_size = vp.size();
    if (memory_view.memory_index < 0 or n != vp_size or
        is_both_dual_mem_type(get_mem_type()) or
        is_both_dual_mem_type(vp.get_mem_type())) {
      resize(vp_size);
    }
    copy_prefix_from(vp, vp_size);
    return *this;
  }
  vectorGeneric<M>& operator=(vectorGeneric<M>&& vp) noexcept
  {
    // TIMER("vector::operator=(&&)")
    if (this == &vp) {
      return *this;
    }
    release_memory();
    memory_view = std::move(vp.memory_view);
    n = vp.n;
    vp.n = 0;
    return *this;
  }
  vectorGeneric<M>& operator=(const std::vector<M>& vp)
  {
    // TIMER("vector::operator=(std::vector&)")
    qassert(can_write_memory());
    resize(vp.size());
    if constexpr (not is_plain_element) {
      if (vp.size() != 0) {
        void* p = memory_view.get_storage_p();
        qassert(p != NULL);
        copy_construct_elements(p, vp.data(), vp.size());
      }
      return *this;
    }
    if (vp.size() != 0) {
      const MemType mem_type = memory_view.get_slot_mem_type();
      void* p = memory_view.get_storage_p();
      qassert(p != NULL);
      if (is_both_dual_mem_type(mem_type)) {
        void* p_acc = memory_view.get_storage_p_acc();
        qassert(p_acc != NULL);
        copy_mem(p, MemType::Cpu, vp.data(), MemType::Cpu,
                 vp.size() * sizeof(M));
        copy_mem(p_acc, MemType::Acc, vp.data(), MemType::Cpu,
                 vp.size() * sizeof(M));
      } else {
        copy_mem(p, get_storage_mem_type(mem_type), vp.data(), MemType::Cpu,
                 vp.size() * sizeof(M));
      }
    }
    return *this;
  }
  //
  Long check_sync_range(const Long offset, const Long count) const
  {
    qassert(0 <= offset and offset <= n);
    const Long count_ = count < 0 ? n - offset : count;
    qassert(0 <= count_ and count_ <= n - offset);
    return count_;
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    const Long count_ = check_sync_range(offset, count);
    if (count_ == 0 or memory_view.memory_index < 0) {
      return;
    }
    memory_view.sync_to_acc(offset * (Long)sizeof(M), count_ * (Long)sizeof(M));
  }
  //
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    const Long count_ = check_sync_range(offset, count);
    if (count_ == 0 or memory_view.memory_index < 0) {
      return;
    }
    memory_view.sync_to_cpu(offset * (Long)sizeof(M), count_ * (Long)sizeof(M));
  }
  //
  qacc const M& operator[](const Long i) const { return data()[i]; }
  qacc M& operator[](const Long i) { return data()[i]; }
  //
  qacc Long size() const { return n; }
  qacc Long data_size() const { return n * (Long)sizeof(M); }
  qacc void check_consistency() const
  {
    qassert(0 <= n);
#ifdef QLAT_IN_ACC
    qassert(n == 0 or memory_view.p != NULL or memory_view.get_p_acc() != NULL);
#else
    if (memory_view.memory_index < 0) {
      qassert(n == 0);
      return;
    }
    memory_view.check_consistency(n * (Long)sizeof(M));
#endif
  }
  //
  qacc M* data() { return (M*)memory_view.data(); }
  qacc const M* data() const { return (const M*)memory_view.data(); }
  qacc M* data_acc() { return (M*)memory_view.data_acc(); }
  qacc const M* data_acc() const { return (const M*)memory_view.data_acc(); }
};

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API vector : vectorGeneric<M> {
  using Base = vectorGeneric<M>;
  using Base::Base;
  vector() = default;
  vector(const vector&) = default;
  vector(vector&&) noexcept = default;
  vector& operator=(const vector&) = default;
  vector& operator=(vector&&) noexcept = default;
  ~vector() = default;
  vector& operator=(const std::vector<M>& vp)
  {
    Base::operator=(vp);
    return *this;
  }
};

template <typename M>
void clear(vectorGeneric<M>& v)
{
  v.clear();
}

template <typename M>
void qswap(vectorGeneric<M>& v1, vectorGeneric<M>& v2)
{
  if (&v1 == &v2) {
    return;
  }
  v1.memory_view.swap(v2.memory_view);
  std::swap(v1.n, v2.n);
}

template <typename M, typename N>
void qswap_cast(vectorGeneric<M>& v1, vectorGeneric<N>& v2)
{
  if ((const void*)&v1 == (const void*)&v2) {
    return;
  }
  auto check_both = [](const auto& v) {
    if (v.memory_view.memory_index < 0) {
      return;
    }
    const MemType t = v.memory_view.get_slot_mem_type();
    if (is_both_dual_mem_type(t)) {
      qassert((v.memory_view.get_storage_p() == NULL) ==
              (v.memory_view.get_storage_p_acc() == NULL));
    } else {
      qassert(v.memory_view.get_storage_p_acc() == NULL);
    }
  };
  check_both(v1);
  check_both(v2);
  auto get_size = [](const auto& v) -> Long {
    if (v.memory_view.memory_index < 0) {
      return 0;
    }
    return v.memory_view.get_slot_size();
  };
  const Long data_size1 = get_size(v2);
  const Long data_size2 = get_size(v1);
  const Long size1 = data_size1 / (Long)sizeof(M);
  const Long size2 = data_size2 / (Long)sizeof(N);
  qassert(size1 * (Long)sizeof(M) == data_size1);
  qassert(size2 * (Long)sizeof(N) == data_size2);
  v1.memory_view.swap(v2.memory_view);
  v1.n = size1;
  v2.n = size2;
}

// --------------------

template <typename M>
qacc bool operator==(const vectorGeneric<M>& v1, const vectorGeneric<M>& v2)
{
  if (v1.size() != v2.size()) {
    return false;
  }
  if (v1.size() == 0) {
    return true;
  }
  const Int cmp = std::memcmp(v1.data(), v2.data(), v1.size() * sizeof(M));
  return cmp == 0;
}

template <typename M>
qacc bool operator!=(const vectorGeneric<M>& v1, const vectorGeneric<M>& v2)
{
  return not(v1 == v2);
}

// --------------------

template <typename M>
struct IsDataVectorType<vector<M>> {
  using DataType = M;
  using BasicDataType = typename IsDataValueType<DataType>::BasicDataType;
  using ElementaryType = typename IsDataValueType<DataType>::ElementaryType;
  static constexpr bool value = is_data_value_type<DataType>();
};

template <typename M>
qacc Vector<M> get_data(const vector<M>& v)
{
  if (v.n == 0) {
    return Vector<M>();
  }
  return Vector<M>((M*)v.data(), v.n);
}

template <typename M>
qacc ConstVector<M> get_data_const(const vector<M>& v)
{
  if (v.n == 0) {
    return ConstVector<M>();
  }
  return ConstVector<M>((const M*)v.data(), v.n);
}

template <typename M>
qacc Vector<Char> get_data_char(const vector<M>& v)
{
  if (v.n == 0) {
    return Vector<Char>();
  }
  return Vector<Char>((Char*)v.data(), v.n * (Long)sizeof(M));
}

template <typename M>
qacc Vector<Char> get_data_char(const vectorGeneric<M>& v)
{
  if (v.n == 0) {
    return Vector<Char>();
  }
  return Vector<Char>((Char*)v.data(), v.n * (Long)sizeof(M));
}

template <typename M>
qacc void set_zero(vectorGeneric<M>& xx)
{
  if constexpr (not is_plain_vector_element<M>::value) {
#ifndef QLAT_IN_ACC
    if (xx.memory_view.memory_index >= 0) {
      const Long bytes = xx.memory_view.get_slot_size();
      if (bytes != 0) {
        void* p = xx.memory_view.get_storage_p();
        qassert(p != NULL);
        M* ptr = (M*)p;
        const Long count = bytes / (Long)sizeof(M);
        for (Long i = 0; i < count; ++i) {
          ptr[i].~M();
          new (ptr + i) M();
        }
      }
    }
#endif
    return;
  }
#ifdef QLAT_IN_ACC
  if (xx.n == 0) {
    return;
  }
  Vector<Char> vec = get_data_char(xx);
  if (vec.size() != 0) {
    memset(vec.data(), 0, vec.size());
  }
#else
  if (xx.memory_view.memory_index < 0) {
    return;
  }
  const Long bytes = xx.memory_view.get_slot_size();
  if (bytes == 0) {
    return;
  }
  const MemType mem_type = xx.memory_view.get_slot_mem_type();
  void* p = xx.memory_view.get_storage_p();
  void* p_acc = xx.memory_view.get_storage_p_acc();
  if (is_both_dual_mem_type(mem_type)) {
    if (p != NULL) {
      set_mem((void*)p, 0, bytes, MemType::Cpu);
    }
    if (p_acc != NULL) {
      set_mem((void*)p_acc, 0, bytes, MemType::Acc);
    }
  } else if (p != NULL) {
    set_mem((void*)p, 0, bytes, get_storage_mem_type(mem_type));
  }
#endif
}

template <typename M>
qacc void set_zero(vector<M>& xx)
{
  set_zero(static_cast<vectorGeneric<M>&>(xx));
}

template <typename M>
qacc Vector<M> get_data_acc(const vector<M>& v)
{
  if (v.n == 0) {
    return Vector<M>();
  }
  return Vector<M>((M*)v.data_acc(), v.n);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const vector<M>& v)
{
  if (v.n == 0) {
    return ConstVector<M>();
  }
  return ConstVector<M>((const M*)v.data_acc(), v.n);
}

template <typename M>
qacc Vector<Char> get_data_char_acc(const vector<M>& v)
{
  if (v.n == 0) {
    return Vector<Char>();
  }
  return Vector<Char>((Char*)v.data_acc(), v.n * (Long)sizeof(M));
}

template <typename M>
void set_unit_no_acc(vector<M>& xx, const ComplexD& coef = 1.0)
{
  qmem_for(idx, xx.size(), xx.get_mem_type(), { set_unit(xx[idx], coef); });
  if (xx.memory_view.memory_index >= 0) {
    sync_after_write(xx.memory_view, xx.get_mem_type());
  }
}

template <typename M>
qacc void set_unit(vector<M>& xx, const ComplexD& coef = 1.0)
{
#ifdef QLAT_IN_ACC
  qfor(idx, xx.size(), { set_unit(xx[idx], coef); });
#else
  set_unit_no_acc(xx, coef);
#endif
}

// --------------------

template <typename M>
struct API boxGeneric {
  //
  // like a one element vector
  //
  static constexpr bool is_plain_element = is_plain_vector_element<M>::value;
  static MemType get_box_storage_mem_type(const MemType type)
  // Non-plain boxes are host-only: only Cpu, Comm and legacy Uvm are allowed.
  {
    if constexpr (not is_plain_element) {
      if (type == MemType::Acc or type == MemType::CommAcc or
          type == MemType::Both) {
        throw std::invalid_argument(ssprintf(
            "ValueError: box: non-plain element type is Cpu-only; MemType "
            "'%s' is not supported",
            show(type).c_str()));
      }
    }
    return type;
  }
  MemoryView memory_view;
  //
  boxGeneric() {}
  qacc boxGeneric(const boxGeneric<M>& vp) : memory_view(vp.memory_view)
  {
    // TIMER("box::box(&)")
  }
  qacc boxGeneric(boxGeneric<M>&& vp) noexcept
      : memory_view(std::move(vp.memory_view))
  {
    // TIMER("box::box(&&)")
  }
  boxGeneric(const M& x, MemType mem_type_ = MemType::Both)
  {
    // TIMER("box::box(x)")
    set_mem_type(mem_type_);
    set(x);
  }
  //
  qacc ~boxGeneric()
  {
    // TIMER("box::~box()")
  }
  //
  Long get_memory_index() const { return memory_view.memory_index; }
  Long get_view_count() const { return memory_view.get_view_count(); }
  void acquire_view() const
  // Pin a live host view; a slotless box first registers a zero-size owned
  // typed slot (Both for a plain box, Cpu for a non-plain box).
  {
    if (memory_view.memory_index < 0) {
      boxGeneric<M>* self = const_cast<boxGeneric<M>*>(this);
      self->create_empty_typed_slot(is_plain_element ? get_mem_type()
                                                     : MemType::Cpu);
    }
    memory_view.acquire_view();
  }
  void release_view() const { memory_view.release_view(); }
  void assert_no_host_views(const char* operation) const
  {
    memory_view.assert_no_host_views(operation);
  }
  bool can_write_memory() const
  {
    if (memory_view.memory_index < 0) {
      return true;
    }
    return memory_view.can_write_slot();
  }
  void release_memory() { memory_view.clear(); }
  void create_empty_typed_slot(const MemType target)
  // `this` must be empty; a zero-size owned slot remembers the target type.
  {
    qassert(memory_view.memory_index < 0);
    memory_view = MemoryView::adopt_owned(0, target, 1);
  }
  void clear_to_target_type(const MemType target)
  // Public clear/init: does not lose the memory type.
  {
    if (memory_view.memory_index < 0) {
      if (target != MemType::Both) {
        create_empty_typed_slot(target);
      }
      return;
    }
    if (memory_view.can_write_slot()) {
      const Long slot_size = memory_view.get_slot_size();
      const bool has_storage = slot_size != 0 or
                               memory_view.get_storage_p() != NULL or
                               memory_view.get_storage_p_acc() != NULL;
      if (not has_storage and memory_view.get_slot_mem_type() == target) {
        return;
      }
      memory_view.assert_no_host_views("box::clear");
      memory_view.clear_owned_storage(target);
    } else {
      memory_view.clear();
      if (target != MemType::Both) {
        create_empty_typed_slot(target);
      }
    }
  }
  void allocate_owned_storage(const MemType type)
  {
    qassert(memory_view.memory_index < 0);
    const MemType type_ = get_box_storage_mem_type(type);
    if (is_both_dual_mem_type(type_)) {
      qassert(is_plain_element);
    }
    memory_view = MemoryView::adopt_owned((Long)sizeof(M), type_, alignof(M));
  }
  //
  void init()
  // does not change mem_type
  {
    clear_to_target_type(get_mem_type());
  }
  //
  void clear()
  // does not change mem_type
  {
    clear_to_target_type(get_mem_type());
  }
  //
  void set_mem_type(const MemType mem_type_) const
  {
    // Shared owned slots may change type in place; external slots may not.
    qassert(memory_view.memory_index < 0 or memory_view.is_slot_owned());
    const MemType target = get_box_storage_mem_type(mem_type_);
    if (target == MemType::Both) {
      qassert(is_plain_element);
    }
    boxGeneric<M>* self = const_cast<boxGeneric<M>*>(this);
    if (self->memory_view.memory_index < 0) {
      if (target != MemType::Both) {
        self->create_empty_typed_slot(target);
      }
      return;
    }
    const Long slot_size = self->memory_view.get_slot_size();
    const MemType old_type = self->memory_view.get_slot_mem_type();
    if (slot_size == 0 and self->memory_view.get_storage_p() == NULL and
        self->memory_view.get_storage_p_acc() == NULL) {
      if (old_type != target) {
        self->memory_view.set_mem_type(target);
      }
      return;
    }
    if (old_type != target) {
      self->memory_view.set_mem_type(target);
    }
  }
  MemType get_mem_type() const
  {
    if (memory_view.memory_index < 0) {
      return MemType::Both;
    }
    return memory_view.get_slot_mem_type();
  }
  void alloc()
  {
    qassert(can_write_memory());
    if (memory_view.memory_index < 0) {
      allocate_owned_storage(get_mem_type());
      return;
    }
    void* p = memory_view.get_storage_p();
    void* p_acc = memory_view.get_storage_p_acc();
    if (p != NULL or p_acc != NULL) {
      qassert(memory_view.get_slot_size() == (Long)sizeof(M));
      const MemType mem_type = memory_view.get_slot_mem_type();
      if (is_both_dual_mem_type(mem_type)) {
        qassert((p == NULL) == (p_acc == NULL));
      } else {
        qassert(p_acc == NULL);
      }
      return;
    }
    // Typed empty owned slot: allocate storage with the same memory type.
    const MemType target = memory_view.get_slot_mem_type();
    memory_view.assert_no_host_views("box::alloc");
    memory_view.clear();
    allocate_owned_storage(target);
  }
  //
  void copy_value_from(const boxGeneric<M>& src)
  {
    qassert(can_write_memory());
    qassert(memory_view.memory_index >= 0);
    qassert(src.memory_view.memory_index >= 0);
    const MemType dst_type = memory_view.get_slot_mem_type();
    const MemType src_type = src.memory_view.get_slot_mem_type();
    void* const dp = memory_view.get_storage_p();
    void* const dpa = memory_view.get_storage_p_acc();
    void* const sp = src.memory_view.get_storage_p();
    void* const spa = src.memory_view.get_storage_p_acc();
    qassert(dp != NULL);
    const Long bytes = sizeof(M);
    if (is_both_dual_mem_type(dst_type)) {
      qassert(dpa != NULL);
      if (is_both_dual_mem_type(src_type)) {
        qassert(sp != NULL and spa != NULL);
        copy_mem(dp, MemType::Cpu, sp, MemType::Cpu, bytes);
        copy_mem(dpa, MemType::Acc, spa, MemType::Acc, bytes);
      } else {
        const MemType eff_src = get_eff_mem_type(src_type);
        if (eff_src == MemType::Cpu) {
          copy_mem(dp, MemType::Cpu, sp, MemType::Cpu, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Cpu, bytes);
        } else if (eff_src == MemType::Acc) {
          copy_mem(dp, MemType::Cpu, sp, MemType::Acc, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Acc, bytes);
        } else {
          qassert(eff_src == MemType::Uvm);
          copy_mem(dp, MemType::Cpu, sp, MemType::Uvm, bytes);
          copy_mem(dpa, MemType::Acc, sp, MemType::Uvm, bytes);
        }
      }
    } else {
      if (is_both_dual_mem_type(src_type)) {
        const MemType eff_dst = get_eff_mem_type(dst_type);
        if (eff_dst == MemType::Acc) {
          qassert(spa != NULL);
          copy_mem(dp, dst_type, spa, MemType::Acc, bytes);
        } else {
          copy_mem(dp, dst_type, sp, MemType::Cpu, bytes);
        }
      } else {
        copy_mem(dp, get_storage_mem_type(dst_type), sp,
                 get_storage_mem_type(src_type), bytes);
      }
    }
  }
  //
  void set(const M& x)
  {
    alloc();
    const MemType mem_type = memory_view.get_slot_mem_type();
    void* p = memory_view.get_storage_p();
    if (is_both_dual_mem_type(mem_type)) {
      void* p_acc = memory_view.get_storage_p_acc();
      copy_mem(p, MemType::Cpu, &x, MemType::Cpu, sizeof(M));
      copy_mem(p_acc, MemType::Acc, &x, MemType::Cpu, sizeof(M));
    } else {
      copy_mem(p, get_storage_mem_type(mem_type), &x, MemType::Cpu, sizeof(M));
    }
  }
  //
  qacc M get() const
  {
    qassert(not null());
    return *((const M*)memory_view.data());
  }
  //
  void sync_to_acc() const
  {
    if (memory_view.memory_index >= 0) {
      memory_view.sync_to_acc();
    }
  }
  void sync_to_cpu() const
  {
    if (memory_view.memory_index >= 0) {
      memory_view.sync_to_cpu();
    }
  }
  //
  qacc M* data_acc() { return (M*)memory_view.data_acc(); }
  qacc const M* data_acc() const { return (const M*)memory_view.data_acc(); }
  //
  boxGeneric<M>& operator=(const boxGeneric<M>& vp)
  {
    // TIMER("box::operator=(&)")
    qassert(can_write_memory());
    if (this == &vp) {
      return *this;
    }
    if (vp.null()) {
      const MemType target = get_mem_type();
      release_memory();
      if (target != MemType::Both) {
        create_empty_typed_slot(target);
      }
      return *this;
    }
    alloc();
    copy_value_from(vp);
    return *this;
  }
  boxGeneric<M>& operator=(boxGeneric<M>&& vp) noexcept
  {
    // TIMER("box::operator=(&&)")
    if (this == &vp) {
      return *this;
    }
    release_memory();
    memory_view = std::move(vp.memory_view);
    return *this;
  }
  //
  qacc const M& operator()() const
  {
    qassert(not null());
    return *((const M*)memory_view.data());
  }
  qacc M& operator()()
  {
    qassert(not null());
    return *((M*)memory_view.data());
  }
  //
  qacc bool null() const { return memory_view.null(); }
};

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API box : boxGeneric<M> {
  using Base = boxGeneric<M>;
  using Base::Base;
  box() = default;
  box(const box&) = default;
  box(box&&) noexcept = default;
  box& operator=(const box&) = default;
  box& operator=(box&&) noexcept = default;
  ~box() = default;
};

template <typename M>
void clear(boxGeneric<M>& v)
{
  v.clear();
}

template <typename M>
void qswap(boxGeneric<M>& v1, boxGeneric<M>& v2)
{
  if (&v1 == &v2) {
    return;
  }
  v1.memory_view.swap(v2.memory_view);
}

template <typename M>
void swap_box_handles(box<M>& v1, box<M>& v2)
// Exchange box handles without writing any boxed value.  Works for owning
// boxes, views and any mixture; move-transfer leaves moved-from handles empty.
{
  if (&v1 == &v2) {
    return;
  }
  box<M> tmp = std::move(v1);
  v1 = std::move(v2);
  v2 = std::move(tmp);
}

// --------------------

template <typename M>
struct IsDataVectorType<box<M>> {
  using DataType = M;
  using BasicDataType = typename IsDataValueType<DataType>::BasicDataType;
  using ElementaryType = typename IsDataValueType<DataType>::ElementaryType;
  static constexpr bool value = is_data_value_type<DataType>();
};

template <typename M>
qacc Vector<M> get_data(const box<M>& v)
{
  if (not v.null()) {
    return Vector<M>((M*)v.memory_view.data(), 1);
  } else {
    return Vector<M>();
  }
}

template <typename M>
qacc ConstVector<M> get_data_const(const box<M>& v)
{
  if (not v.null()) {
    return ConstVector<M>((const M*)v.memory_view.data(), 1);
  } else {
    return ConstVector<M>();
  }
}

template <typename M>
qacc Vector<M> get_data_acc(const box<M>& v)
{
  if (not v.null()) {
    return Vector<M>((M*)v.memory_view.data_acc(), 1);
  } else {
    return Vector<M>();
  }
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const box<M>& v)
{
  if (not v.null()) {
    return ConstVector<M>((const M*)v.memory_view.data_acc(), 1);
  } else {
    return ConstVector<M>();
  }
}

template <typename M>
qacc Vector<Char> get_data_char_acc(const box<M>& v)
{
  if (not v.null()) {
    return Vector<Char>((Char*)v.memory_view.data_acc(), (Long)sizeof(M));
  } else {
    return Vector<Char>();
  }
}

template <typename M>
qacc void set_zero(boxGeneric<M>& xx)
{
#ifdef QLAT_IN_ACC
  if (not xx.null()) {
    void* ptr = xx.memory_view.data();
    if (ptr != NULL) {
      memset(ptr, 0, sizeof(M));
    }
  }
#else
  if (xx.memory_view.memory_index < 0) {
    return;
  }
  const Long bytes = xx.memory_view.get_slot_size();
  if (bytes == 0) {
    return;
  }
  const MemType mem_type = xx.memory_view.get_slot_mem_type();
  void* p = xx.memory_view.get_storage_p();
  void* p_acc = xx.memory_view.get_storage_p_acc();
  if (is_both_dual_mem_type(mem_type)) {
    if (p != NULL) {
      set_mem((void*)p, 0, bytes, MemType::Cpu);
    }
    if (p_acc != NULL) {
      set_mem((void*)p_acc, 0, bytes, MemType::Acc);
    }
  } else if (p != NULL) {
    set_mem((void*)p, 0, bytes, get_storage_mem_type(mem_type));
  }
#endif
}

template <typename M>
qacc void set_zero(box<M>& xx)
{
  set_zero(static_cast<boxGeneric<M>&>(xx));
}

template <typename M, typename N>
inline MemType get_copy_exec_mem_type(const vectorGeneric<M>& dst,
                                      const vectorGeneric<N>& src)
{
  return get_copy_exec_mem_type(dst.get_mem_type(), src.get_mem_type());
}

template <typename M>
inline void sync_after_write(vectorGeneric<M>& dst, const MemType exec_mem_type)
{
  if (dst.memory_view.memory_index >= 0) {
    sync_after_write(dst.memory_view, exec_mem_type);
  }
}

template <typename M>
inline void sync_after_write(boxGeneric<M>& dst, const MemType exec_mem_type)
{
  if (dst.memory_view.memory_index >= 0) {
    sync_after_write(dst.memory_view, exec_mem_type);
  }
}

// --------------------
// Host/device accessibility and staging helpers.  These are host-side
// templates over the container types; they follow the same policy as the
// MemType overloads in memory.h.  CUDA/HIP builds convert with
// set_mem_type (which copies data and rejects active host views with a tagged
// BufferError); CPU-only builds treat ensure_acc/ensure_cpu as no-ops and
// never select Acc labels.

template <typename M>
inline bool is_host_accessible(const vectorGeneric<M>& v)
{
  return is_host_accessible(v.get_mem_type());
}

template <typename M>
inline bool is_device_accessible(const vectorGeneric<M>& v)
{
  return is_device_accessible(v.get_mem_type());
}

template <typename M>
inline bool is_host_accessible(const boxGeneric<M>& v)
{
  return is_host_accessible(v.get_mem_type());
}

template <typename M>
inline bool is_device_accessible(const boxGeneric<M>& v)
{
  return is_device_accessible(v.get_mem_type());
}

template <typename M>
void ensure_acc(vectorGeneric<M>& v)
// Make `v` device-accessible for a compute output / in-place target.  Acc,
// Both, Uvm (and CommAcc when communication uses Acc) are already
// device-accessible and are left unchanged; Cpu/Comm/other CommAcc are
// converted with set_mem_type(Acc).  Read-only inputs should not be converted
// in place (use stage_acc_copy instead).
{
#ifdef QLAT_USE_ACC
  if (not is_device_accessible(v.get_mem_type())) {
    v.set_mem_type(MemType::Acc);
  }
#else
  (void)v;
#endif
}

template <typename M>
void ensure_acc(boxGeneric<M>& v)
{
#ifdef QLAT_USE_ACC
  if (not is_device_accessible(v.get_mem_type())) {
    v.set_mem_type(MemType::Acc);
  }
#else
  (void)v;
#endif
}

template <typename M>
void ensure_cpu(vectorGeneric<M>& v)
// Make `v` host-accessible.  Both is synced to its Cpu side (the dual label
// is preserved); Acc/Acc-side CommAcc are converted to Cpu with set_mem_type
// (copies data, keeps host views safe); Cpu/Comm/Uvm are unchanged.
{
#ifdef QLAT_USE_ACC
  const MemType mem_type = v.get_mem_type();
  if (is_both_dual_mem_type(mem_type)) {
    v.sync_to_cpu();
  } else if (not is_host_accessible(mem_type)) {
    v.set_mem_type(MemType::Cpu);
  }
#else
  (void)v;
#endif
}

template <typename M>
void ensure_cpu(boxGeneric<M>& v)
{
#ifdef QLAT_USE_ACC
  const MemType mem_type = v.get_mem_type();
  if (is_both_dual_mem_type(mem_type)) {
    v.sync_to_cpu();
  } else if (not is_host_accessible(mem_type)) {
    v.set_mem_type(MemType::Cpu);
  }
#else
  (void)v;
#endif
}

template <typename M>
M* get_device_ptr(const vectorGeneric<M>& v)
// Device pointer of a device-accessible vector, or NULL when the vector is
// empty or not device-accessible.
{
  if (v.size() == 0 or not is_device_accessible(v.get_mem_type())) {
    return NULL;
  }
  return (M*)v.data_acc();
}

namespace memory_access_detail
{  //

template <typename V, typename M>
V stage_copy_with_type(const vectorGeneric<M>& src, const MemType target)
// Construct an owned container of type `V` (vector<M> or vectorGeneric<M>)
// with the given memory type and copy `src`'s elements into it.
{
  V out;
  const Long n = src.size();
  out.resize(n, target);
  if (n != 0) {
    out.copy_prefix_from(src, n);
  }
  return out;
}

template <typename V, typename M, typename Fn>
void with_host_write_impl(V& v, Fn&& fn)
{
  static_assert(std::is_base_of<vectorGeneric<M>, V>::value,
                "with_host_write requires a vectorGeneric container");
  const MemType mem_type = v.get_mem_type();
  if (is_host_accessible(mem_type)) {
    if (is_both_dual_mem_type(mem_type)) {
      v.sync_to_cpu();
      fn(v);
      v.sync_to_acc();
    } else {
      fn(v);
    }
    return;
  }
  V tmp = stage_copy_with_type<V>(v, MemType::Cpu);
  fn(tmp);
  const Long n = v.size();
  if (n != 0) {
    v.copy_prefix_from(tmp, n);
  }
}

template <typename M, bool IsData = IsDataValueType<M>::value>
struct HostReadViewCopyType;

template <typename M>
struct HostReadViewCopyType<M, true> {
  using type = vector<M>;
};

template <typename M>
struct HostReadViewCopyType<M, false> {
  using type = vectorGeneric<M>;
};

}  // namespace memory_access_detail

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
vector<M> stage_acc_copy(const vectorGeneric<M>& src)
// Owned copy of `src` usable as a compute input without mutating `src`: on
// CUDA/HIP builds it is Acc when `src` is not already device-accessible
// (otherwise it keeps the device-accessible source type); CPU-only builds
// keep the source type.
{
  const MemType src_type = src.get_mem_type();
#ifdef QLAT_USE_ACC
  const MemType target =
      is_device_accessible(src_type) ? src_type : MemType::Acc;
#else
  const MemType target = src_type;
#endif
  return memory_access_detail::stage_copy_with_type<vector<M>>(src, target);
}

template <typename M, QLAT_ENABLE_IF(not IsDataValueType<M>::value)>
vectorGeneric<M> stage_acc_copy(const vectorGeneric<M>& src)
{
  const MemType src_type = src.get_mem_type();
#ifdef QLAT_USE_ACC
  const MemType target =
      is_device_accessible(src_type) ? src_type : MemType::Acc;
#else
  const MemType target = src_type;
#endif
  return memory_access_detail::stage_copy_with_type<vectorGeneric<M>>(src,
                                                                      target);
}

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
vector<M> stage_cpu_copy(const vectorGeneric<M>& src)
// Owned Cpu copy of `src` for a host-only read; a dual Both source is synced
// to its Cpu side first.
{
  if (is_both_dual_mem_type(src.get_mem_type())) {
    src.sync_to_cpu();
  }
  return memory_access_detail::stage_copy_with_type<vector<M>>(src,
                                                               MemType::Cpu);
}

template <typename M, QLAT_ENABLE_IF(not IsDataValueType<M>::value)>
vectorGeneric<M> stage_cpu_copy(const vectorGeneric<M>& src)
{
  if (is_both_dual_mem_type(src.get_mem_type())) {
    src.sync_to_cpu();
  }
  return memory_access_detail::stage_copy_with_type<vectorGeneric<M>>(
      src, MemType::Cpu);
}

template <typename M>
struct HostReadView {
  // Read-only host view of `src`: aliases a host-accessible source (syncing
  // Both to Cpu first) and otherwise owns a staged Cpu copy.
  using CopyType = typename memory_access_detail::HostReadViewCopyType<M>::type;
  const vectorGeneric<M>* alias = NULL;
  CopyType copy;
  HostReadView() {}
  explicit HostReadView(const vectorGeneric<M>& src) { init(src); }
  void init(const vectorGeneric<M>& src)
  {
    alias = NULL;
    copy.clear();
    if (is_host_accessible(src.get_mem_type())) {
      alias = &src;
      if (is_both_dual_mem_type(src.get_mem_type())) {
        src.sync_to_cpu();
      }
      return;
    }
    copy = stage_cpu_copy(src);
  }
  const M* data() const
  // Empty views return NULL without touching storage (a zero-length source may
  // have no host-accessible pointer at all).
  {
    if (size() == 0) {
      return NULL;
    }
    return alias != NULL ? alias->data() : copy.data();
  }
  Long size() const { return alias != NULL ? alias->size() : copy.size(); }
  const M& operator[](const Long i) const { return data()[i]; }
};

template <typename M, typename Fn>
void with_host_write(vectorGeneric<M>& v, Fn&& fn)
// Run a host-side write functor on `v` while preserving its memory type.
// Both: sync_to_cpu, run on the host side, sync_to_acc.  Cpu/Uvm/Comm: run
// directly.  Acc/Acc-side CommAcc: run on an owned Cpu copy and copy the bytes
// back into `v`'s storage (the type stays unchanged).  The functor receives a
// vectorGeneric<M>& (a vector<M> argument uses the overload below, so a
// functor taking either vector<M>&, vectorGeneric<M>& or auto& works).
{
  memory_access_detail::with_host_write_impl<vectorGeneric<M>, M>(v, fn);
}

template <typename M, typename Fn>
void with_host_write(vector<M>& v, Fn&& fn)
{
  memory_access_detail::with_host_write_impl<vector<M>, M>(v, fn);
}

}  // namespace qlat
