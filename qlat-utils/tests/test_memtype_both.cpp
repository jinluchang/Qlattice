#include <qlat-utils/memory.h>
#include <qlat-utils/vector.h>
#ifdef QLAT_USE_ACC
#include <qlat-utils/qacc-func.h>
#endif

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace qlat;

static int n_fail = 0;

#define CHECK(x)                                                          \
  do {                                                                    \
    if (!(x)) {                                                           \
      std::printf("CHECK failed at %s:%d: %s\n", __FILE__, __LINE__, #x); \
      ++n_fail;                                                           \
    }                                                                     \
  } while (0)

template <typename T, typename = void>
struct has_p_acc : std::false_type {
};

template <typename T>
struct has_p_acc<T, std::void_t<decltype(std::declval<T>().p_acc)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_n : std::false_type {
};

template <typename T>
struct has_n<T, std::void_t<decltype(std::declval<T>().n)>> : std::true_type {
};

template <typename T, typename = void>
struct has_size : std::false_type {
};

template <typename T>
struct has_size<T, std::void_t<decltype(std::declval<T>().size)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_size_of_dtype : std::false_type {
};

template <typename T>
struct has_size_of_dtype<T,
                         std::void_t<decltype(std::declval<T>().size_of_dtype)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_memory_index : std::false_type {
};

template <typename T>
struct has_memory_index<T,
                        std::void_t<decltype(std::declval<T>().memory_index)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_memory_value : std::false_type {
};

template <typename T>
struct has_memory_value<T, std::void_t<decltype(std::declval<T>().memory_view)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_mem_type : std::false_type {
};

template <typename T>
struct has_mem_type<T, std::void_t<decltype(std::declval<T>().mem_type)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_alignment : std::false_type {
};

template <typename T>
struct has_alignment<T, std::void_t<decltype(std::declval<T>().alignment)>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_is_view : std::false_type {
};

template <typename T>
struct has_is_view<T, std::void_t<decltype(std::declval<T>().is_view())>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_set_view : std::false_type {
};

template <typename T>
struct has_set_view<T, std::void_t<decltype(std::declval<T&>().set_view(
                           std::declval<const T&>()))>> : std::true_type {
};

template <typename T, typename = void>
struct has_set_view_cast : std::false_type {
};

template <typename T>
struct has_set_view_cast<T,
                         std::void_t<decltype(std::declval<T&>().set_view_cast(
                             std::declval<const T&>()))>> : std::true_type {
};

template <typename T, typename = void>
struct has_set_view_owned : std::false_type {
};

template <typename T>
struct has_set_view_owned<
    T, std::void_t<decltype(std::declval<T&>().set_view_owned(
           std::declval<const T&>()))>> : std::true_type {
};

template <typename T, typename = void>
struct has_adopt_borrowed : std::false_type {
};

template <typename T>
struct has_adopt_borrowed<T, std::void_t<decltype(T::adopt_borrowed(
                                 (void*)nullptr, 0L, MemType::Cpu))>>
    : std::true_type {
};

template <typename T, typename = void>
struct has_is_slot_borrowed : std::false_type {
};

template <typename T>
struct has_is_slot_borrowed<
    T, std::void_t<decltype(std::declval<const T&>().is_slot_borrowed())>>
    : std::true_type {
};

#ifdef QLAT_USE_ACC
static_assert(sizeof(MemoryView) == 24, "CUDA/HIP MemoryView layout changed");
static_assert(sizeof(vector<int>) == 32, "CUDA/HIP vector layout changed");
static_assert(sizeof(box<int>) == 24, "CUDA/HIP box layout changed");
#else
static_assert(sizeof(MemoryView) == 16, "CPU-only MemoryView layout changed");
static_assert(sizeof(vector<int>) == 24, "CPU-only vector layout changed");
static_assert(sizeof(box<int>) == 16, "CPU-only box layout changed");
#endif
static_assert(offsetof(MemoryView, memory_index) == 0,
              "MemoryView memory_index first");
static_assert(offsetof(MemoryView, p) == sizeof(Long), "MemoryView p second");
#ifdef QLAT_USE_ACC
static_assert(offsetof(MemoryView, p_acc) == 2 * sizeof(Long),
              "MemoryView p_acc third");
#endif
static_assert(offsetof(vectorGeneric<int>, memory_view) == 0,
              "vectorGeneric memory_view first");
static_assert(offsetof(vectorGeneric<int>, n) == sizeof(MemoryView),
              "vectorGeneric n second");
static_assert(offsetof(boxGeneric<int>, memory_view) == 0,
              "boxGeneric memory_view first");
static_assert(has_memory_value<vectorGeneric<int>>::value,
              "vectorGeneric has memory_view");
static_assert(has_memory_value<boxGeneric<int>>::value,
              "boxGeneric has memory_view");
static_assert(has_memory_index<MemoryView>::value,
              "MemoryView has memory_index");
static_assert(has_memory_index<vectorGeneric<int>>::value == false,
              "vectorGeneric has no memory_index");
static_assert(has_memory_index<boxGeneric<int>>::value == false,
              "boxGeneric has no memory_index");
static_assert(has_mem_type<MemoryView>::value == false,
              "MemoryView has no mem_type member");
static_assert(has_mem_type<vectorGeneric<int>>::value == false,
              "vectorGeneric has no mem_type member");
static_assert(has_mem_type<boxGeneric<int>>::value == false,
              "boxGeneric has no mem_type member");
static_assert(has_alignment<MemoryView>::value == false,
              "MemoryView has no alignment member");
static_assert(has_size<MemoryView>::value == false,
              "MemoryView has no size member");
static_assert(has_size_of_dtype<MemoryView>::value == false,
              "MemoryView has no size_of_dtype member");
static_assert(has_n<vectorGeneric<int>>::value, "vectorGeneric has n");
static_assert(not has_n<boxGeneric<int>>::value, "boxGeneric has no n");
static_assert(not has_size<box<int>>::value, "box has no size accessor");
#ifdef QLAT_USE_ACC
static_assert(has_p_acc<MemoryView>::value, "CUDA/HIP MemoryView has p_acc");
#else
static_assert(not has_p_acc<MemoryView>::value,
              "CPU-only MemoryView has no p_acc");
#endif
static_assert(std::is_standard_layout<MemoryView>::value,
              "MemoryView must have standard layout");
static_assert(not std::is_trivially_copyable<MemoryView>::value,
              "MemoryView must maintain the slot map");
static_assert(not has_is_view<MemoryView>::value,
              "MemoryView has no is_view query");
static_assert(not has_is_view<vectorGeneric<int>>::value,
              "vectorGeneric has no is_view query");
static_assert(not has_is_view<boxGeneric<int>>::value,
              "boxGeneric has no is_view query");
static_assert(not has_is_view<vector<int>>::value,
              "vector has no is_view query");
static_assert(not has_is_view<box<int>>::value, "box has no is_view query");
static_assert(not has_set_view<MemoryView>::value,
              "MemoryView has no set_view");
static_assert(not has_set_view<vectorGeneric<int>>::value,
              "vectorGeneric has no set_view");
static_assert(not has_set_view<boxGeneric<int>>::value,
              "boxGeneric has no set_view");
static_assert(not has_set_view<vector<int>>::value, "vector has no set_view");
static_assert(not has_set_view<box<int>>::value, "box has no set_view");
static_assert(not has_set_view_cast<vector<int>>::value,
              "vector has no set_view_cast");
static_assert(not has_set_view_owned<vector<int>>::value,
              "vector has no set_view_owned");
static_assert(not has_adopt_borrowed<MemoryView>::value,
              "MemoryView has no adopt_borrowed");
static_assert(not has_is_slot_borrowed<MemoryView>::value,
              "MemoryView has no is_slot_borrowed");

template <typename F>
static bool throws(F f)
{
  try {
    f();
  } catch (...) {
    return true;
  }
  return false;
}

static MemType typed_cpu_target()
{
  return get_default_mem_type() == MemType::Cpu ? MemType::Comm : MemType::Cpu;
}

static void expected_view_ptrs(const MemoryView& mv, void*& hp, void*& ap)
{
#ifdef QLAT_USE_ACC
  const MemType mt = mv.get_slot_mem_type();
  const void* sp = mv.get_storage_p();
  const void* spa = mv.get_storage_p_acc();
  if (is_both_dual_mem_type(mt)) {
    hp = (void*)sp;
    ap = (void*)spa;
    return;
  }
  const MemType eff = get_eff_mem_type(mt);
  if (eff == MemType::Acc) {
    hp = NULL;
    ap = (void*)sp;
  } else if (eff == MemType::Uvm) {
    hp = (void*)sp;
    ap = (void*)sp;
  } else {
    hp = (void*)sp;
    ap = NULL;
  }
#else
  (void)mv;
  hp = NULL;
  ap = NULL;
#endif
}

template <typename M>
static void check_vector_contract(const vector<M>& v, const Long n)
{
  CHECK(v.n == n);
  CHECK(v.size() == n);
  CHECK(v.data_size() == n * (Long)sizeof(M));
  const MemoryView& mv = v.memory_view;
  if (n == 0) {
    CHECK(mv.null());
    if (mv.memory_index >= 0) {
      CHECK(mv.is_slot_owned());
      CHECK(mv.get_slot_ref_count() == 1);
      CHECK(mv.get_slot_size() == 0);
      CHECK(mv.get_storage_p() == NULL and mv.get_storage_p_acc() == NULL);
    } else {
      CHECK(mv.is_slot_empty());
      CHECK(mv.get_slot_ref_count() == 0);
      CHECK(mv.get_slot_size() == 0);
      CHECK(mv.get_storage_p() == NULL and mv.get_storage_p_acc() == NULL);
    }
    return;
  }
  CHECK(mv.memory_index >= 0);
  CHECK(not mv.is_slot_empty());
  CHECK(mv.get_slot_size() == n * (Long)sizeof(M));
  CHECK(mv.get_slot_ref_count() >= 1);
  if (mv.is_slot_owned()) {
    CHECK(mv.get_storage_p() != NULL);
  }
  CHECK(mv.get_slot_ref_count() >= 1);
#ifdef QLAT_USE_ACC
  void* hp = NULL;
  void* ap = NULL;
  expected_view_ptrs(mv, hp, ap);
  CHECK(mv.p == hp and mv.get_p_acc() == ap);
#else
  CHECK(mv.p == mv.get_storage_p());
  CHECK(mv.get_p_acc() == NULL);
#endif
  v.check_consistency();
}

static void check_cleared_vector(const vector<int>& v, const MemType target)
{
  CHECK(v.n == 0);
  CHECK(v.get_mem_type() == target);
  CHECK(v.memory_view.null());
  if (v.get_memory_index() < 0) {
    CHECK(target == get_default_mem_type());
    CHECK(v.memory_view.is_slot_empty());
  } else {
    const MemoryView& mv = v.memory_view;
    CHECK(mv.is_slot_owned());
    CHECK(mv.get_slot_ref_count() == 1);
    CHECK(mv.get_slot_size() == 0);
    CHECK(mv.get_slot_mem_type() == target);
    CHECK(mv.get_storage_p() == NULL and mv.get_storage_p_acc() == NULL);
  }
}

static void check_cleared_box(const box<int>& v, const MemType target)
{
  CHECK(v.get_mem_type() == target);
  CHECK(v.memory_view.null());
  if (v.get_memory_index() < 0) {
    CHECK(target == MemType::Both or target == get_default_mem_type());
    CHECK(v.memory_view.is_slot_empty());
  } else {
    const MemoryView& mv = v.memory_view;
    CHECK(mv.is_slot_owned());
    CHECK(mv.get_slot_ref_count() == 1);
    CHECK(mv.get_slot_size() == 0);
    CHECK(mv.get_slot_mem_type() == target);
    CHECK(mv.get_storage_p() == NULL and mv.get_storage_p_acc() == NULL);
  }
}

template <typename M>
static void write_acc(vector<M>& v, const std::vector<M>& in)
{
  if (!in.empty()) {
    copy_mem(v.data_acc(), MemType::Acc, in.data(), MemType::Cpu,
             (Long)in.size() * (Long)sizeof(M));
  }
}

template <typename M>
static std::vector<M> read_acc(const vector<M>& v)
{
  std::vector<M> out(v.size());
  if (!out.empty()) {
    copy_mem(out.data(), MemType::Cpu, v.data_acc(), MemType::Acc,
             (Long)out.size() * (Long)sizeof(M));
  }
  return out;
}

template <typename M>
static std::vector<M> read_vector_any(const vector<M>& v)
{
  std::vector<M> out(v.size());
  if (out.empty()) {
    return out;
  }
  const Long bytes = v.size() * (Long)sizeof(M);
#ifdef QLAT_USE_ACC
  const MemType mt = v.get_mem_type();
  if (is_both_dual_mem_type(mt)) {
    copy_mem(out.data(), MemType::Cpu, v.data(), MemType::Cpu, bytes);
  } else if (get_eff_mem_type(mt) == MemType::Acc) {
    copy_mem(out.data(), MemType::Cpu, v.data_acc(), MemType::Acc, bytes);
  } else {
    copy_mem(out.data(), MemType::Cpu, v.data(), get_storage_mem_type(mt),
             bytes);
  }
#else
  copy_mem(out.data(), MemType::Cpu, v.data(),
           get_storage_mem_type(v.get_mem_type()), bytes);
#endif
  return out;
}

template <typename M>
static void write_vector_any(vector<M>& v, const std::vector<M>& in)
{
  const Long bytes = (Long)in.size() * (Long)sizeof(M);
  if (in.empty()) {
    return;
  }
#ifdef QLAT_USE_ACC
  const MemType mt = v.get_mem_type();
  if (is_both_dual_mem_type(mt)) {
    copy_mem(v.data(), MemType::Cpu, in.data(), MemType::Cpu, bytes);
    v.sync_to_acc();
  } else if (get_eff_mem_type(mt) == MemType::Acc) {
    copy_mem(v.data_acc(), MemType::Acc, in.data(), MemType::Cpu, bytes);
  } else {
    copy_mem(v.data(), get_storage_mem_type(mt), in.data(), MemType::Cpu,
             bytes);
  }
#else
  copy_mem(v.data(), get_storage_mem_type(v.get_mem_type()), in.data(),
           MemType::Cpu, bytes);
#endif
}

static int read_box_any(const box<int>& b)
{
#ifdef QLAT_USE_ACC
  const MemType mt = b.get_mem_type();
  if (is_both_dual_mem_type(mt)) {
    return b.get();
  }
  if (get_eff_mem_type(mt) == MemType::Acc) {
    int value = 0;
    copy_mem(&value, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
    return value;
  }
  return b.get();
#else
  return b.get();
#endif
}

// --------------------

static void test_basic_lifecycle()
{
  const MemType default_mt = get_default_mem_type();
  {
    vector<int> v;
    CHECK(v.n == 0 and v.size() == 0 and v.data_size() == 0);
    CHECK(v.get_memory_index() == -1);
    CHECK(v.get_mem_type() == default_mt);
    CHECK(v.memory_view.is_slot_empty());
    CHECK(v.memory_view.null());
    CHECK(throws([&]() { v.data(); }));
    v.set_mem_type(default_mt);
    CHECK(v.get_memory_index() == -1);
    v.clear();
    CHECK(v.get_memory_index() == -1);
    v.init();
    CHECK(v.get_memory_index() == -1);
  }
  {
    vector<int> a(5);
    for (int i = 0; i < 5; ++i) {
      a[i] = i + 1;
    }
    check_vector_contract(a, 5);
    CHECK(a.memory_view.can_write_slot());
    CHECK(a.memory_view.is_slot_owned());
    CHECK(a.memory_view.get_slot_ref_count() == 1);
    vector<int> b = a;
    CHECK(b.get_memory_index() == a.get_memory_index());
    CHECK(b.memory_view.get_slot_ref_count() == 2);
    CHECK(a.memory_view.is_slot_owned() and b.memory_view.is_slot_owned());
    CHECK(not a.memory_view.can_write_slot() and
          not b.memory_view.can_write_slot());
    CHECK(b[0] == 1 and b[4] == 5);
    b.clear();
    CHECK(b.get_memory_index() == -1);
    check_cleared_vector(b, default_mt);
    CHECK(a.get_memory_index() >= 0);
    CHECK(a.memory_view.get_slot_ref_count() == 1);
    CHECK(a.memory_view.can_write_slot());
    CHECK(a[0] == 1 and a[4] == 5);
  }
  {
    vector<int> a(3);
    a[0] = 1;
    a[1] = 2;
    a[2] = 3;
    vector<int> b(3);
    b[0] = 9;
    b = a;
    CHECK(b.get_memory_index() != a.get_memory_index());
    CHECK(b[0] == 1 and b[1] == 2 and b[2] == 3);
    b[0] = 8;
    CHECK(a[0] == 1 and b[0] == 8);
    vector<int> c = std::move(b);
    CHECK(c.size() == 3 and c[0] == 8);
    CHECK(b.size() == 0 and b.get_memory_index() == -1);
    CHECK(b.memory_view.null());
  }
  {
    box<int> b;
    CHECK(b.null());
    CHECK(b.get_memory_index() == -1);
    // box/boxGeneric default to MemType::Both; vectors keep the default.
    CHECK(b.get_mem_type() == MemType::Both);
    CHECK(throws([&]() { b.get(); }));
    CHECK(get_data(b).size() == 0);
    box<int> c(7);
    CHECK(not c.null());
    CHECK(c.get() == 7 and c() == 7);
    CHECK(c.get_mem_type() == MemType::Both);
    CHECK(c.get_memory_index() >= 0);
    CHECK(c.memory_view.get_slot_size() == (Long)sizeof(int));
    CHECK(c.memory_view.is_slot_owned());
    CHECK(c.memory_view.get_slot_ref_count() == 1);
    box<int> d = c;
    CHECK(d.get_memory_index() == c.get_memory_index());
    CHECK(d.memory_view.get_slot_ref_count() == 2);
    CHECK(d.memory_view.is_slot_owned() and c.memory_view.is_slot_owned());
    CHECK(not d.memory_view.can_write_slot() and
          not c.memory_view.can_write_slot());
    d.clear();
    CHECK(d.null());
    CHECK(d.get_memory_index() == -1);
    check_cleared_box(d, MemType::Both);
    CHECK(c.get() == 7);
    CHECK(c.memory_view.get_slot_ref_count() == 1);
    box<int> e = std::move(c);
    CHECK(e.get() == 7);
    CHECK(c.null());
    CHECK(c.get_memory_index() == -1);
    CHECK(c.memory_view.null());
  }
}

static void test_typed_empty_and_clear()
{
  const MemType default_mt = get_default_mem_type();
  const MemType target = typed_cpu_target();
  CHECK(target != default_mt);
  {
    vector<int> v;
    v.set_mem_type(target);
    CHECK(v.get_mem_type() == target);
    CHECK(v.n == 0 and v.size() == 0 and v.data_size() == 0);
    const Long idx = v.get_memory_index();
    CHECK(idx >= 0);
    CHECK(v.memory_view.is_slot_owned());
    CHECK(v.memory_view.is_slot_owned());
    CHECK(v.memory_view.get_slot_ref_count() == 1);
    CHECK(v.memory_view.get_slot_size() == 0);
    CHECK(v.memory_view.get_slot_mem_type() == target);
    CHECK(v.memory_view.get_storage_p() == NULL);
    CHECK(v.memory_view.get_storage_p_acc() == NULL);
    CHECK(v.memory_view.null());
    CHECK(throws([&]() { v.data(); }));
    CHECK(throws([&]() { v.data_acc(); }));
    CHECK(get_data(v).size() == 0);
    CHECK(get_data_const(v).size() == 0);
    CHECK(get_data_acc(v).size() == 0);
    CHECK(get_data_char(v).size() == 0);
    v.clear();
    CHECK(v.get_memory_index() == idx);
    CHECK(v.get_mem_type() == target);
    CHECK(v.memory_view.null());
    CHECK(v.memory_view.get_slot_ref_count() == 1);
    CHECK(v.memory_view.get_slot_size() == 0);
    v.init();
    CHECK(v.get_memory_index() == idx);
    CHECK(v.get_mem_type() == target);
    v.resize(2);
    CHECK(v.size() == 2);
    CHECK(v.get_memory_index() == idx);
    CHECK(v.memory_view.get_slot_size() == 2 * (Long)sizeof(int));
    CHECK(v.get_mem_type() == target);
    if (get_eff_mem_type(target) == MemType::Cpu) {
      v[0] = 4;
      v[1] = 5;
      CHECK(v[0] == 4 and v[1] == 5);
    } else {
      write_vector_any(v, std::vector<int>{4, 5});
      CHECK(read_vector_any(v) == (std::vector<int>{4, 5}));
    }
    v.clear();
    CHECK(v.get_memory_index() == idx);
    CHECK(v.get_mem_type() == target);
    CHECK(v.n == 0);
    CHECK(v.memory_view.get_slot_size() == 0);
    CHECK(v.memory_view.get_storage_p() == NULL);
    CHECK(v.memory_view.get_storage_p_acc() == NULL);
    CHECK(v.memory_view.null());
    v.set_mem_type(default_mt);
    CHECK(v.get_memory_index() == idx);
    CHECK(v.get_mem_type() == default_mt);
    CHECK(v.memory_view.get_slot_mem_type() == default_mt);
    v.clear();
    CHECK(v.get_memory_index() == idx);
    CHECK(v.get_mem_type() == default_mt);
  }
  {
    vector<int> a(2, default_mt);
    vector<int> b = a;
    b.clear();
    CHECK(b.get_memory_index() == -1);
    check_cleared_vector(b, default_mt);
    CHECK(a.get_memory_index() >= 0);
    CHECK(a.memory_view.get_slot_ref_count() == 1);
    CHECK(b.memory_view.is_slot_empty());
  }
  {
    vector<int> a;
    a.set_mem_type(MemType::Both);
    const Long idx = a.get_memory_index();
    CHECK(idx >= 0);
    CHECK(a.get_mem_type() == MemType::Both);
    CHECK(a.memory_view.get_slot_mem_type() == MemType::Both);
    CHECK(a.memory_view.get_slot_size() == 0);
    CHECK(a.memory_view.null());
    CHECK(throws([&]() { a.data(); }));
    CHECK(throws([&]() { a.data_acc(); }));
    a.clear();
    CHECK(a.get_memory_index() == idx);
    CHECK(a.get_mem_type() == MemType::Both);
    CHECK(a.memory_view.get_slot_size() == 0);
    CHECK(a.memory_view.get_storage_p() == NULL);
    CHECK(a.memory_view.get_storage_p_acc() == NULL);
  }
  {
    vector<int> a;
    a.set_mem_type(MemType::Both);
    const Long idx = a.get_memory_index();
    vector<int> b = a;
    CHECK(b.get_memory_index() == idx);
    CHECK(a.memory_view.get_slot_ref_count() == 2);
    b.clear();
    CHECK(a.get_memory_index() == idx);
    CHECK(a.memory_view.get_slot_ref_count() == 1);
    CHECK(b.get_memory_index() >= 0);
    CHECK(b.get_memory_index() != idx);
    CHECK(b.get_mem_type() == MemType::Both);
    CHECK(b.memory_view.is_slot_owned());
    CHECK(b.memory_view.get_slot_size() == 0);
    CHECK(b.memory_view.null());
    CHECK(a.memory_view.null());
    a.resize(2);
    CHECK(a.size() == 2 and a.n == 2);
    CHECK(b.n == 0);
    CHECK(a.get_memory_index() == idx);
    CHECK(a.memory_view.get_slot_size() == 2 * (Long)sizeof(int));
    write_vector_any(a, std::vector<int>{21, 22});
    CHECK(read_vector_any(a) == (std::vector<int>{21, 22}));
  }
  {
    box<int> b;
    b.set_mem_type(target);
    CHECK(b.get_memory_index() >= 0);
    CHECK(b.get_mem_type() == target);
    const Long idx = b.get_memory_index();
    CHECK(b.memory_view.is_slot_owned());
    CHECK(b.memory_view.get_slot_size() == 0);
    CHECK(b.memory_view.null() and b.null());
    CHECK(throws([&]() { b.get(); }));
    CHECK(throws([&]() { b(); }));
    CHECK(throws([&]() { b.data_acc(); }));
    CHECK(get_data(b).size() == 0);
    CHECK(get_data_const(b).size() == 0);
    CHECK(get_data_acc(b).size() == 0);
    CHECK(get_data_char_acc(b).size() == 0);
    b.clear();
    CHECK(b.get_memory_index() == idx);
    CHECK(b.get_mem_type() == target);
    CHECK(b.memory_view.get_slot_size() == 0);
    CHECK(b.null() and b.memory_view.null());
    b.set_mem_type(default_mt);
    CHECK(b.get_memory_index() == idx);
    CHECK(b.get_mem_type() == default_mt);
    b.init();
    CHECK(b.get_memory_index() == idx);
    CHECK(b.get_mem_type() == default_mt);
    b.set_mem_type(MemType::Both);
    CHECK(b.get_memory_index() == idx);
    CHECK(b.get_mem_type() == MemType::Both);
    CHECK(b.memory_view.get_slot_mem_type() == MemType::Both);
    b.clear();
    CHECK(b.get_memory_index() == idx);
    CHECK(b.get_mem_type() == MemType::Both);
    box<int> empty;
    b = empty;
    CHECK(b.null());
    check_cleared_box(b, MemType::Both);
    b.set_mem_type(default_mt);
    CHECK(b.get_mem_type() == default_mt);
    CHECK(b.get_memory_index() >= 0);
    b.clear();
    CHECK(b.get_memory_index() >= 0);
    b = empty;
    CHECK(b.null());
    check_cleared_box(b, default_mt);
  }
}

static void test_strict_access_and_null()
{
  {
    vector<int> v;
    CHECK(throws([&]() { v.data(); }));
    CHECK(throws([&]() { v.data_acc(); }));
    box<int> b;
    CHECK(throws([&]() { b.get(); }));
    CHECK(throws([&]() { b(); }));
    CHECK(throws([&]() { b.data_acc(); }));
    MemoryView mv;
    CHECK(throws([&]() { mv.data(); }));
    CHECK(throws([&]() { mv.data_acc(); }));
    CHECK(mv.get_p_acc() == NULL);
  }
  {
    vector<int> v(3, MemType::Cpu);
    v[0] = 7;
    CHECK(v.memory_view.p != NULL);
    CHECK(v.memory_view.get_p_acc() == NULL);
    CHECK(v.data() == (int*)v.memory_view.p);
    CHECK(v.data()[0] == 7);
    CHECK(throws([&]() { v.data_acc(); }));
    box<int> b(8, MemType::Cpu);
    CHECK(b.memory_view.p != NULL and b.memory_view.get_p_acc() == NULL);
    CHECK(b.get() == 8 and b() == 8);
    CHECK(throws([&]() { b.data_acc(); }));
    CHECK(not b.null());
    CHECK(get_data(b).data() == (int*)b.memory_view.p);
    CHECK(throws([&]() { get_data_acc(b); }));
  }
  {
    vector<int> v(3, MemType::Uvm);
    v[0] = 12;
    CHECK(v.memory_view.p != NULL);
#ifdef QLAT_USE_ACC
    CHECK(v.memory_view.get_p_acc() == v.memory_view.p);
    CHECK(v.data() == v.data_acc());
    CHECK(v.data_acc()[0] == 12);
#else
    CHECK(v.memory_view.get_p_acc() == NULL);
    CHECK(throws([&]() { v.data_acc(); }));
#endif
    box<int> b(13, MemType::Uvm);
    CHECK(b.get() == 13);
#ifdef QLAT_USE_ACC
    CHECK(b.data_acc() == (int*)b.memory_view.get_p_acc());
    CHECK(*b.data_acc() == 13);
#else
    CHECK(throws([&]() { b.data_acc(); }));
#endif
  }
  {
    vector<int> v(3, MemType::Acc);
    box<int> b(14, MemType::Acc);
#ifdef QLAT_USE_ACC
    CHECK(v.memory_view.p == NULL);
    CHECK(v.memory_view.get_p_acc() != NULL);
    CHECK(throws([&]() { v.data(); }));
    CHECK(v.data_acc() == v.memory_view.get_p_acc());
    write_acc(v, std::vector<int>{1, 2, 3});
    CHECK(read_acc(v) == (std::vector<int>{1, 2, 3}));
    CHECK(b.memory_view.p == NULL);
    CHECK(b.memory_view.get_p_acc() != NULL);
    CHECK(not b.null());
    CHECK(throws([&]() { b.get(); }));
    CHECK(throws([&]() { b(); }));
    int value = 0;
    copy_mem(&value, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
    CHECK(value == 14);
#else
    CHECK(v.memory_view.p != NULL);
    CHECK(v.memory_view.get_p_acc() == NULL);
    CHECK(v.data() == (int*)v.memory_view.p);
    CHECK(throws([&]() { v.data_acc(); }));
    CHECK(b.memory_view.p != NULL);
    CHECK(b.memory_view.get_p_acc() == NULL);
    CHECK(b.get() == 14);
    CHECK(throws([&]() { b.data_acc(); }));
#endif
  }
  {
    vector<int> vc(2, MemType::Comm);
    vc[0] = 3;
    CHECK(vc.data()[0] == 3);
    CHECK(throws([&]() { vc.data_acc(); }));
    vector<int> vca(2, MemType::CommAcc);
#ifdef QLAT_USE_ACC
    if (get_mem_type_comm_use_acc()) {
      CHECK(vca.memory_view.p == NULL);
      CHECK(vca.memory_view.get_p_acc() != NULL);
      CHECK(throws([&]() { vca.data(); }));
      CHECK(vca.data_acc() != NULL);
    } else {
      CHECK(vca.memory_view.p != NULL);
      CHECK(vca.memory_view.get_p_acc() == NULL);
      CHECK(vca.data() != NULL);
      CHECK(throws([&]() { vca.data_acc(); }));
    }
#else
    CHECK(vca.memory_view.p != NULL);
    CHECK(vca.memory_view.get_p_acc() == NULL);
    CHECK(vca.data() != NULL);
    CHECK(throws([&]() { vca.data_acc(); }));
#endif
  }
  {
    vector<int> v(3, MemType::Both);
    box<int> b(15, MemType::Both);
    CHECK(v.memory_view.p != NULL);
    CHECK(v.data() == (int*)v.memory_view.p);
    CHECK(b.get() == 15);
    CHECK(b.memory_view.p != NULL);
#ifdef QLAT_USE_ACC
    CHECK(v.memory_view.get_p_acc() != NULL);
    CHECK(v.memory_view.get_p_acc() != v.memory_view.p);
    CHECK(v.data_acc() == (int*)v.memory_view.get_p_acc());
    CHECK(b.data_acc() != NULL);
    int both_val = 0;
    copy_mem(&both_val, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
    CHECK(both_val == 15);
#else
    CHECK(v.memory_view.get_p_acc() == NULL);
    CHECK(throws([&]() { v.data_acc(); }));
    CHECK(b.memory_view.get_p_acc() == NULL);
    CHECK(throws([&]() { b.data_acc(); }));
#endif
  }
}

static void test_get_data_contracts()
{
  {
    vector<int> v;
    CHECK(get_data(v).size() == 0);
    CHECK(get_data_const(v).size() == 0);
    CHECK(get_data_acc(v).size() == 0);
    CHECK(get_data_acc_const(v).size() == 0);
    CHECK(get_data_char(v).size() == 0);
    CHECK(get_data_char_acc(v).size() == 0);
    CHECK(throws([&]() { v.data(); }));
    CHECK(throws([&]() { v.data_acc(); }));
    v.set_mem_type(typed_cpu_target());
    CHECK(get_data(v).size() == 0);
    CHECK(get_data_acc(v).size() == 0);
    CHECK(throws([&]() { v.data(); }));
    v.clear();
  }
  {
    vector<int> v(3, MemType::Cpu);
    v[0] = 1;
    v[1] = 2;
    v[2] = 3;
    CHECK(get_data(v).size() == 3);
    CHECK(get_data(v).data() == v.data());
    CHECK(get_data_const(v).size() == 3);
    CHECK(get_data_char(v).size() == 3 * (Long)sizeof(int));
    CHECK(get_data_char(v).data() == (Char*)v.data());
    CHECK(throws([&]() { get_data_acc(v); }));
    CHECK(throws([&]() { get_data_acc_const(v); }));
    CHECK(throws([&]() { get_data_char_acc(v); }));
    vector<int> u(2, MemType::Uvm);
    u[0] = 4;
    u[1] = 5;
    CHECK(get_data(u).size() == 2);
    CHECK(get_data_char(u).size() == 2 * (Long)sizeof(int));
#ifdef QLAT_USE_ACC
    CHECK(get_data_acc(u).size() == 2);
    CHECK(get_data_acc_const(u).data() == u.data_acc());
    CHECK(get_data_char_acc(u).data() == (Char*)u.data_acc());
#else
    CHECK(throws([&]() { get_data_acc(u); }));
    CHECK(throws([&]() { get_data_acc_const(u); }));
    CHECK(throws([&]() { get_data_char_acc(u); }));
#endif
    vector<int> a(2, MemType::Acc);
#ifdef QLAT_USE_ACC
    write_acc(a, std::vector<int>{6, 7});
    CHECK(get_data_acc(a).size() == 2);
    CHECK(get_data_acc(a).data() == a.data_acc());
    CHECK(get_data_acc_const(a).data() == a.data_acc());
    CHECK(get_data_char_acc(a).size() == 2 * (Long)sizeof(int));
    CHECK(throws([&]() { get_data(a); }));
    CHECK(throws([&]() { get_data_const(a); }));
    CHECK(throws([&]() { get_data_char(a); }));
#else
    a[0] = 6;
    a[1] = 7;
    CHECK(get_data(a).size() == 2);
    CHECK(get_data(a).data() == a.data());
    CHECK(throws([&]() { get_data_acc(a); }));
    CHECK(throws([&]() { get_data_acc_const(a); }));
    CHECK(throws([&]() { get_data_char_acc(a); }));
#endif
    vector<int> b(2, MemType::Both);
#ifdef QLAT_USE_ACC
    b[0] = 8;
    b[1] = 9;
    b.sync_to_acc();
    CHECK(get_data(b).data() == b.data());
    CHECK(get_data_acc(b).data() == b.data_acc());
    CHECK(get_data_const(b).data() == b.data());
    CHECK(get_data_acc_const(b).data() == b.data_acc());
    CHECK(get_data_char(b).data() == (Char*)b.data());
    CHECK(get_data_char_acc(b).data() == (Char*)b.data_acc());
#else
    b[0] = 8;
    b[1] = 9;
    CHECK(get_data(b).data() == b.data());
    CHECK(get_data_char(b).data() == (Char*)b.data());
    CHECK(throws([&]() { get_data_acc(b); }));
    CHECK(throws([&]() { get_data_acc_const(b); }));
    CHECK(throws([&]() { get_data_char_acc(b); }));
#endif
  }
  {
    box<int> empty;
    CHECK(get_data(empty).size() == 0);
    CHECK(get_data_const(empty).size() == 0);
    CHECK(get_data_acc(empty).size() == 0);
    CHECK(get_data_acc_const(empty).size() == 0);
    CHECK(get_data_char_acc(empty).size() == 0);
    box<int> cpu(17, MemType::Cpu);
    CHECK(get_data(cpu).size() == 1);
    CHECK(get_data(cpu).data() == (int*)cpu.memory_view.p);
    CHECK(throws([&]() { get_data_acc(cpu); }));
    CHECK(throws([&]() { get_data_acc_const(cpu); }));
    CHECK(throws([&]() { get_data_char_acc(cpu); }));
#ifdef QLAT_USE_ACC
    box<int> acc(18, MemType::Acc);
    CHECK(get_data_acc(acc).size() == 1);
    CHECK(get_data_acc_const(acc).data() == acc.data_acc());
    CHECK(get_data_char_acc(acc).size() == (Long)sizeof(int));
    int val = 0;
    copy_mem(&val, MemType::Cpu, get_data_acc(acc).data(), MemType::Acc,
             sizeof(int));
    CHECK(val == 18);
    CHECK(throws([&]() { get_data(acc); }));
    CHECK(throws([&]() { get_data_const(acc); }));
#else
    box<int> acc(18, MemType::Acc);
    CHECK(get_data(acc).size() == 1);
    CHECK(throws([&]() { get_data_acc(acc); }));
#endif
  }
}

static void test_memtype_conversions_and_both()
{
  const MemType mem_types[] = {MemType::Cpu,  MemType::Acc,     MemType::Uvm,
                               MemType::Comm, MemType::CommAcc, MemType::Both};
  for (const MemType old_mt : mem_types) {
    vector<int> src(3, old_mt);
    write_vector_any(src, std::vector<int>{11, 12, 13});
    const std::vector<int> expected = {11, 12, 13};
    CHECK(read_vector_any(src) == expected);
    check_vector_contract(src, 3);
    for (const MemType target : mem_types) {
      vector<int> v(3, old_mt);
      write_vector_any(v, expected);
      const Long old_idx = v.get_memory_index();
      v.set_mem_type(target);
      CHECK(v.get_mem_type() == target);
      // Memory::set_mem_type reallocates inside the same bank slot.
      CHECK(v.get_memory_index() == old_idx);
      CHECK(v.memory_view.get_slot_mem_type() == target);
      CHECK(v.memory_view.is_slot_owned());
      CHECK(v.memory_view.get_slot_ref_count() == 1);
      CHECK(read_vector_any(v) == expected);
      check_vector_contract(v, 3);
    }
    CHECK(read_box_any(box<int>(15, old_mt)) == 15);
    for (const MemType target : mem_types) {
      box<int> b(15, old_mt);
      const Long old_idx = b.get_memory_index();
      b.set_mem_type(target);
      CHECK(b.get_mem_type() == target);
      CHECK(b.get_memory_index() == old_idx);
      CHECK(b.memory_view.get_slot_mem_type() == target);
      CHECK(read_box_any(b) == 15);
      if (get_eff_mem_type(target) == MemType::Cpu) {
        CHECK(b.get() == 15);
      }
      CHECK(b.memory_view.is_slot_owned());
      CHECK(b.memory_view.get_slot_ref_count() == 1);
    }
  }
  {
    vector<int> both(4, MemType::Both);
    for (int i = 0; i < 4; ++i) {
      both[i] = i + 1;
    }
    both.sync_to_acc();
    CHECK(both.memory_view.can_write_slot());
    CHECK(both.memory_view.is_slot_owned());
    vector<int> copy = both;
    CHECK(copy.memory_view.get_slot_ref_count() == 2);
    CHECK(both.memory_view.is_slot_owned() and
          copy.memory_view.is_slot_owned());
    CHECK(not both.memory_view.can_write_slot() and
          not copy.memory_view.can_write_slot());
    copy.clear();
    CHECK(both.memory_view.get_slot_ref_count() == 1);
    CHECK(both[0] == 1 and both[3] == 4);
#ifdef QLAT_USE_ACC
    CHECK(both.memory_view.get_storage_p() != NULL);
    CHECK(both.memory_view.get_storage_p_acc() != NULL);
    CHECK(both.memory_view.get_storage_p() !=
          both.memory_view.get_storage_p_acc());
#endif
  }
}

static void test_sync_and_mutations()
{
  const MemType mem_types[] = {MemType::Cpu,  MemType::Acc,     MemType::Uvm,
                               MemType::Comm, MemType::CommAcc, MemType::Both};
  for (const MemType mt : mem_types) {
    vector<int> v;
    v.set_mem_type(mt);
    v.resize(2);
    CHECK(v.size() == 2);
    CHECK(v.get_mem_type() == mt);
    const int input[2] = {17, 23};
#ifdef QLAT_USE_ACC
    const MemType eff = get_eff_mem_type(mt);
    if (is_both_dual_mem_type(mt)) {
      v[0] = input[0];
      v[1] = input[1];
      v.sync_to_acc();
      int output[2] = {0, 0};
      copy_mem(output, MemType::Cpu, v.data_acc(), MemType::Acc,
               2 * (Long)sizeof(int));
      CHECK(output[0] == 17 and output[1] == 23);
      const int input2[2] = {29, 31};
      copy_mem(v.data_acc(), MemType::Acc, input2, MemType::Cpu,
               2 * (Long)sizeof(int));
      v.sync_to_cpu();
      CHECK(v[0] == 29 and v[1] == 31);
      v.sync_to_acc(1, 1);
      v.sync_to_cpu(1, 1);
      v.sync_to_acc(2, 0);
      v.sync_to_cpu(2, 0);
      CHECK(v[0] == 29 and v[1] == 31);
    } else if (eff == MemType::Acc) {
      write_acc(v, std::vector<int>{17, 23});
      CHECK(read_acc(v) == (std::vector<int>{17, 23}));
      v.sync_to_acc();
      v.sync_to_cpu();
      v.sync_to_acc(1, 1);
      v.sync_to_cpu(1, 1);
      v.sync_to_acc(2, 0);
      v.sync_to_cpu(2, 0);
      CHECK(read_acc(v) == (std::vector<int>{17, 23}));
    } else {
      copy_mem(v.data(), get_storage_mem_type(mt), input, MemType::Cpu,
               2 * (Long)sizeof(int));
      v.sync_to_acc();
      v.sync_to_cpu();
      v.sync_to_acc(1, 1);
      v.sync_to_cpu(1, 1);
      v.sync_to_acc(2, 0);
      v.sync_to_cpu(2, 0);
      int output[2] = {0, 0};
      copy_mem(output, MemType::Cpu, v.data(), get_storage_mem_type(mt),
               2 * (Long)sizeof(int));
      CHECK(output[0] == 17 and output[1] == 23);
    }
#else
    copy_mem(v.data(), get_storage_mem_type(mt), input, MemType::Cpu,
             2 * (Long)sizeof(int));
    v.sync_to_acc();
    v.sync_to_cpu();
    v.sync_to_acc(1, 1);
    v.sync_to_cpu(1, 1);
    v.sync_to_acc(2, 0);
    v.sync_to_cpu(2, 0);
    int output[2] = {0, 0};
    copy_mem(output, MemType::Cpu, v.data(), get_storage_mem_type(mt),
             2 * (Long)sizeof(int));
    CHECK(output[0] == 17 and output[1] == 23);
#endif
    box<int> b(5, mt);
    CHECK(b.get_mem_type() == mt);
    b.sync_to_acc();
    b.sync_to_cpu();
#ifdef QLAT_USE_ACC
    const MemType beff = get_eff_mem_type(mt);
    if (is_both_dual_mem_type(mt)) {
      CHECK(b.get() == 5);
      int val = 0;
      copy_mem(&val, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
      CHECK(val == 5);
      b() = 9;
      b.sync_to_acc();
      copy_mem(&val, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
      CHECK(val == 9);
    } else if (beff == MemType::Acc) {
      CHECK(throws([&]() { b.get(); }));
      int val = 0;
      copy_mem(&val, MemType::Cpu, b.data_acc(), MemType::Acc, sizeof(int));
      CHECK(val == 5);
    } else {
      CHECK(b.get() == 5);
      if (mt == MemType::Uvm) {
        CHECK(*b.data_acc() == 5);
      } else {
        CHECK(throws([&]() { b.data_acc(); }));
      }
    }
#else
    CHECK(b.get() == 5);
    CHECK(throws([&]() { b.data_acc(); }));
#endif
    v.check_consistency();
  }
  {
    vector<int> a(2, MemType::Cpu);
    a[0] = 1;
    a[1] = 2;
    vector<int> shared = a;
    const Long old_idx = a.get_memory_index();
    a.set_mem_type(MemType::Comm);
    CHECK(a.get_memory_index() == old_idx);
    CHECK(shared.get_memory_index() == old_idx);
    CHECK(a.memory_view.get_slot_ref_count() == 2);
    CHECK(a.get_mem_type() == MemType::Comm);
    CHECK(shared.get_mem_type() == MemType::Comm);
    CHECK(a[0] == 1 and a[1] == 2 and shared[0] == 1 and shared[1] == 2);
    CHECK(throws([&]() { a.resize(4); }));
    CHECK(throws([&]() { a.resize_zero(4); }));
    CHECK(throws([&]() { a.operator=(std::vector<int>{3, 4}); }));
    CHECK(a.get_memory_index() == shared.get_memory_index());
    CHECK(a[0] == 1);
    box<int> b(5, MemType::Cpu);
    box<int> bshared = b;
    const Long old_b_idx = b.get_memory_index();
    b.set_mem_type(MemType::Comm);
    CHECK(b.get_memory_index() == old_b_idx);
    CHECK(bshared.get_memory_index() == old_b_idx);
    CHECK(b.memory_view.get_slot_ref_count() == 2);
    CHECK(b.get_mem_type() == MemType::Comm);
    CHECK(bshared.get_mem_type() == MemType::Comm);
    CHECK(b.get() == 5 and bshared.get() == 5);
    CHECK(throws([&]() { b.set(7); }));
    CHECK(throws([&]() { b = bshared; }));
    CHECK(b.get() == 5);
    box<int> typed;
    typed.set_mem_type(MemType::Both);
    box<int> empty;
    typed = empty;
    CHECK(typed.null());
    check_cleared_box(typed, MemType::Both);
  }
}

static void test_qacc_closures()
{
  {
    vector<int> v(4, MemType::Uvm);
    for (int i = 0; i < 4; ++i) {
      v[i] = i + 1;
    }
    qacc_for(k, 4, { v[k] += 10; });
    CHECK(v.memory_view.get_slot_ref_count() == 1);
    CHECK(v[0] == 11 and v[1] == 12 and v[2] == 13 and v[3] == 14);
    box<int> b(7, MemType::Uvm);
    qacc_for(k, 1, { b() += 1; });
    CHECK(b.get() == 8);
    CHECK(b.memory_view.get_slot_ref_count() == 1);
    MemoryView mv = v.memory_view;
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    qacc_for(k, 1, {
      int* ptr = (int*)mv.data();
      ptr[0] += 100;
    });
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    CHECK(v[0] == 111);
    mv.clear();
    CHECK(v.memory_view.get_slot_ref_count() == 1);
  }
  {
    vector<int> out(4, MemType::Uvm);
    for (int i = 0; i < 4; ++i) {
      out[i] = 0;
    }
    {
      vector<int> in(4, MemType::Uvm);
      for (int i = 0; i < 4; ++i) {
        in[i] = 3 * (i + 1);
      }
      CHECK(in.memory_view.get_slot_ref_count() == 1);
      qacc_forNB(k, 4, { out[k] = in[k] + 1; });
      CHECK(in.memory_view.get_slot_ref_count() == 1);
#ifdef QLAT_USE_ACC
      qacc_ErrCheck(qacc_DeviceSynchronize());
#endif
      CHECK(out[0] == 4 and out[1] == 7 and out[2] == 10 and out[3] == 13);
    }
    CHECK(out.memory_view.get_slot_ref_count() == 1);
  }
#ifdef QLAT_USE_ACC
  {
    vector<int> in(4, MemType::Acc);
    write_acc(in, std::vector<int>{1, 2, 3, 4});
    vector<int> out(4, MemType::Acc);
    qacc_for(k, 4, { out[k] = in[k] * 2; });
    CHECK(in.memory_view.get_slot_ref_count() == 1);
    CHECK(out.memory_view.get_slot_ref_count() == 1);
    CHECK(read_acc(out) == (std::vector<int>{2, 4, 6, 8}));
    vector<int> both(4, MemType::Both);
    for (int i = 0; i < 4; ++i) {
      both[i] = i + 5;
    }
    both.sync_to_acc();
    vector<int> both_out(4, MemType::Acc);
    qacc_for(k, 4, { both_out[k] = both[k] + 1; });
    CHECK(both.memory_view.get_slot_ref_count() == 1);
    CHECK(read_acc(both_out) == (std::vector<int>{6, 7, 8, 9}));
    box<int> bacc(9, MemType::Acc);
    vector<int> bout(1, MemType::Acc);
    qacc_for(k, 1, { bout[0] = bacc.get(); });
    CHECK(bacc.memory_view.get_slot_ref_count() == 1);
    CHECK(read_acc(bout) == (std::vector<int>{9}));
    box<int> bboth(12, MemType::Both);
    box<int> bboth_out(0, MemType::Both);
    qacc_for(k, 1, { bboth_out() = bboth.get() + 1; });
    bboth_out.sync_to_cpu();
    CHECK(bboth_out.get() == 13);
    vector<int> mv_src(2, MemType::Acc);
    write_acc(mv_src, std::vector<int>{21, 22});
    MemoryView mv = mv_src.memory_view;
    vector<int> mv_out(2, MemType::Acc);
    CHECK(mv_src.memory_view.get_slot_ref_count() == 2);
    qacc_for(k, 2, {
      const int* src = (const int*)mv.data_acc();
      ((int*)mv_out.data_acc())[k] = src[k] + 1;
    });
    CHECK(mv_src.memory_view.get_slot_ref_count() == 2);
    CHECK(read_acc(mv_out) == (std::vector<int>{22, 23}));
    MemoryView mv_both = both.memory_view;
    vector<int> mv_both_out(4, MemType::Acc);
    qacc_for(k, 4, {
      const int* src = (const int*)mv_both.data();
      ((int*)mv_both_out.data_acc())[k] = src[k] + 2;
    });
    CHECK(read_acc(mv_both_out) == (std::vector<int>{7, 8, 9, 10}));
    mv_both.clear();
    mv.clear();
    CHECK(mv_src.memory_view.get_slot_ref_count() == 1);
  }
  {
    vector<int> async_out(1, MemType::Acc);
    {
      vector<int> av(1, MemType::Acc);
      write_acc(av, std::vector<int>{55});
      qacc_forNB(k, 1, { async_out[0] = av[0]; });
    }
    CHECK(read_acc(async_out) == (std::vector<int>{55}));
  }
#endif
  MemoryView::sync_bank();
}

static void test_alloc_alignment_and_low_level_api()
{
  {
    CHECK(throws([]() { get_alignment(MemType::Both); }));
    CHECK(get_alignment(MemType::Cpu) > 0);
    CHECK(get_alignment(MemType::Acc) > 0);
    CHECK(get_alignment(MemType::Uvm) > 0);
    CHECK(get_alignment(MemType::Comm) > 0);
    CHECK(get_alignment(MemType::CommAcc) > 0);
    CHECK(is_same_mem_type(MemType::Cpu, MemType::Cpu));
    CHECK(is_same_mem_type(MemType::Acc, MemType::Acc));
    CHECK(is_same_mem_type(MemType::Uvm, MemType::Uvm));
    CHECK(get_eff_mem_type(MemType::Comm) == MemType::Cpu);
    CHECK(get_comm_mem_type(MemType::Cpu) == MemType::Cpu);
    CHECK(is_same_comm_mem_type(MemType::Cpu, MemType::Cpu));
    CHECK(get_copy_exec_mem_type(MemType::Cpu, MemType::Cpu) == MemType::Cpu);
    (void)get_mem_type_comm_use_acc();
    void* p = alloc_mem(100, MemType::Cpu, 64);
    CHECK(p != NULL);
    CHECK(((std::uintptr_t)p % 64) == 0);
    set_mem(p, 7, 100, MemType::Cpu);
    CHECK(((unsigned char*)p)[0] == 7 and ((unsigned char*)p)[99] == 7);
    int src[4] = {1, 2, 3, 4};
    int dst[4] = {0, 0, 0, 0};
    copy_mem(dst, MemType::Cpu, src, MemType::Cpu, sizeof(src));
    CHECK(dst[0] == 1 and dst[3] == 4);
    free_mem(p, 100, MemType::Cpu, 64);
  }
  {
    vector<ComplexD> v(3);
    CHECK(v.size() == 3);
    CHECK(((std::uintptr_t)v.data() % alignof(ComplexD)) == 0);
    v[2] = ComplexD(1, 2);
    CHECK(v[2] == ComplexD(1, 2));
  }
  {
    MemoryView mv;
    CHECK(mv.memory_index == -1);
    CHECK(mv.p == NULL);
    CHECK(mv.get_p_acc() == NULL);
    CHECK(mv.null());
    CHECK(mv.is_slot_empty());
    CHECK(not mv.is_slot_owned());
    CHECK(mv.get_slot_size() == 0);
    CHECK(mv.get_slot_ref_count() == 0);
    CHECK(mv.get_storage_p() == NULL);
    CHECK(mv.get_storage_p_acc() == NULL);
  }
}

static void test_mem_cache_alignment_reuse()
// Regression: weakly-aligned and over-aligned allocations whose sizes round to
// the same cache bucket must not steal each other's blocks.  In particular a
// 16-byte align-4 request followed by a 32-byte align-8 request (both chunk to
// 512 bytes by default) must reuse both freed blocks instead of taking the
// align-8 block for the align-4 request and allocating an extra block every
// cycle (which makes hmc-pions' get_xg grow memory and slow down over time).
{
  clear_mem_cache();
  for (int cycle = 0; cycle < 8; ++cycle) {
    void* p_weak = alloc_mem(16, MemType::Cpu, 4);
    void* p_strong = alloc_mem(32, MemType::Cpu, 8);
    CHECK(p_weak != NULL);
    CHECK(p_strong != NULL);
    CHECK(((std::uintptr_t)p_weak) % 4 == 0);
    CHECK(((std::uintptr_t)p_strong) % 8 == 0);
    free_mem(p_weak, 16, MemType::Cpu, 4);
    free_mem(p_strong, 32, MemType::Cpu, 8);
    void* q_weak = alloc_mem(16, MemType::Cpu, 4);
    void* q_strong = alloc_mem(32, MemType::Cpu, 8);
    CHECK(q_weak == p_weak);
    CHECK(q_strong == p_strong);
    free_mem(q_weak, 16, MemType::Cpu, 4);
    free_mem(q_strong, 32, MemType::Cpu, 8);
  }
  clear_mem_cache();
}

static void test_external_memory()
{
  alignas(64) unsigned char raw[64];
  for (int i = 0; i < 64; ++i) {
    raw[i] = (unsigned char)i;
  }
  {
    MemoryView mv = MemoryView::adopt_external(raw, NULL, 64, MemType::Cpu, 64);
    CHECK(mv.is_slot_external());
    CHECK(not mv.is_slot_owned());
    CHECK(not mv.is_slot_empty());
    CHECK(mv.get_slot_ref_count() == 1);
    CHECK(not mv.can_write_slot());
    CHECK(mv.get_storage_p() == (void*)raw);
    CHECK(mv.data() == (void*)raw);
    CHECK(mv.get_slot_size() == 64);
    CHECK(mv.get_slot_mem_type() == MemType::Cpu);
    MemoryView copy(mv);
    CHECK(copy.is_slot_external());
    CHECK(not copy.is_slot_owned());
    CHECK(copy.get_slot_ref_count() == 2);
    CHECK(mv.get_slot_ref_count() == 2);
    raw[0] = 123;
    CHECK(((unsigned char*)copy.data())[0] == 123);
    mv.clear();
    CHECK(mv.is_slot_empty());
    CHECK(not mv.is_slot_external());
    CHECK(not mv.is_slot_owned());
    CHECK(copy.is_slot_external());
    CHECK(copy.get_slot_ref_count() == 1);
    copy.clear();
    CHECK(copy.is_slot_empty());
  }
  CHECK(raw[0] == 123 and raw[63] == 63);
  {
    MemoryView mv = MemoryView::adopt_external(NULL, NULL, 0, MemType::Acc, 1);
    CHECK(mv.is_slot_external());
    CHECK(not mv.is_slot_owned());
    CHECK(mv.get_slot_ref_count() == 1);
    CHECK(mv.get_storage_p() == NULL);
    CHECK(mv.get_slot_size() == 0);
    CHECK(mv.get_slot_mem_type() == MemType::Acc);
    mv.clear();
  }
}

static void test_memory_type_change_ownership_rules()
{
  alignas(64) unsigned char raw[64];
  for (int i = 0; i < 64; ++i) {
    raw[i] = (unsigned char)i;
  }
  {
    MemoryView mv = MemoryView::adopt_external(raw, NULL, 64, MemType::Cpu, 64);
    MemoryView copy(mv);
    CHECK(mv.get_slot_ref_count() == 2);
    // External memory rejects set_mem_type entirely, including relabel,
    // same-type calls, and dual Both requests.
    CHECK(throws([&]() { mv.set_mem_type(MemType::Cpu); }));
    CHECK(throws([&]() { mv.set_mem_type(MemType::Comm); }));
    CHECK(throws([&]() { mv.set_mem_type(MemType::Both); }));
    CHECK(mv.get_slot_mem_type() == MemType::Cpu);
    CHECK(copy.get_slot_mem_type() == MemType::Cpu);
    CHECK(mv.is_slot_external() and copy.is_slot_external());
    CHECK(mv.get_storage_p() == (void*)raw);
    CHECK(mv.data() == (void*)raw);
    CHECK(mv.get_slot_ref_count() == 2);
    raw[1] = 77;
    CHECK(((unsigned char*)copy.data())[1] == 77);
#ifdef QLAT_USE_ACC
    alignas(64) unsigned char raw_acc[64] = {};
    MemoryView both =
        MemoryView::adopt_external(raw, raw_acc, 64, MemType::Both, 64);
    CHECK(both.is_slot_external());
    CHECK(both.get_storage_p() == (void*)raw);
    CHECK(both.get_storage_p_acc() == (void*)raw_acc);
    // External dual Both storage also rejects conversion and same-type calls.
    CHECK(throws([&]() { both.set_mem_type(MemType::Cpu); }));
    CHECK(throws([&]() { both.set_mem_type(MemType::Both); }));
    CHECK(both.get_slot_mem_type() == MemType::Both);
    CHECK(both.is_slot_external());
    both.clear();
    CHECK(raw[1] == 77);
#endif
    mv.clear();
    copy.clear();
  }
  CHECK(raw[0] == 0 and raw[1] == 77);
  {
    MemoryView mv = MemoryView::adopt_external(NULL, NULL, 0, MemType::Acc, 1);
    CHECK(throws([&]() { mv.set_mem_type(MemType::Cpu); }));
    CHECK(throws([&]() { mv.set_mem_type(MemType::Acc); }));
    CHECK(mv.is_slot_external());
    CHECK(mv.get_slot_mem_type() == MemType::Acc);
    CHECK(mv.get_storage_p() == NULL);
    mv.clear();
  }
  {
    MemoryView mv;
    CHECK(mv.memory_index < 0);
    CHECK(throws([&]() { mv.set_mem_type(MemType::Cpu); }));
  }
  {
    vector<int> v(2, MemType::Cpu);
    v[0] = 5;
    v[1] = 6;
    const Long old_idx = v.get_memory_index();
    MemoryView copy(v.memory_view);
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    // A view with a live slot index but no registration must be rejected
    // before mutating the slot.
    MemoryView unregistered;
    unregistered.memory_index = old_idx;
    CHECK(throws([&]() { unregistered.set_mem_type(MemType::Uvm); }));
    unregistered.memory_index = -1;
    CHECK(v.memory_view.get_slot_mem_type() == MemType::Cpu);
    CHECK(v[0] == 5 and v[1] == 6);
    // Shared owned storage converts in place; all views see the new type,
    // pointer(s), data, index and refcount.
    v.memory_view.set_mem_type(MemType::Uvm);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_mem_type() == MemType::Uvm);
    CHECK(copy.get_slot_mem_type() == MemType::Uvm);
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    CHECK(copy.get_slot_ref_count() == 2);
    CHECK(copy.p == v.memory_view.p);
    CHECK(v[0] == 5 and v[1] == 6);
    CHECK(((int*)copy.data())[0] == 5);
    copy.set_mem_type(MemType::Both);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_mem_type() == MemType::Both);
    CHECK(copy.get_slot_mem_type() == MemType::Both);
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    CHECK(copy.get_slot_ref_count() == 2);
    CHECK(copy.p == v.memory_view.p);
    CHECK(v[0] == 5 and v[1] == 6);
#ifdef QLAT_USE_ACC
    CHECK(v.memory_view.get_p_acc() != NULL);
    CHECK(copy.get_p_acc() == v.memory_view.get_p_acc());
    int acc_val = 0;
    copy_mem(&acc_val, MemType::Cpu, copy.get_p_acc(), MemType::Acc,
             sizeof(int));
    CHECK(acc_val == 5);
#endif
    v.memory_view.set_mem_type(MemType::Cpu);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_mem_type() == MemType::Cpu);
    CHECK(copy.get_slot_mem_type() == MemType::Cpu);
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    CHECK(copy.p == v.memory_view.p);
    CHECK(v[0] == 5 and v[1] == 6);
    CHECK(((int*)copy.data())[0] == 5);
    v.memory_view.set_slot_mem_type(MemType::Comm);
    CHECK(v.memory_view.get_slot_mem_type() == MemType::Comm);
    CHECK(copy.get_slot_mem_type() == MemType::Comm);
    CHECK(v[0] == 5 and v[1] == 6);
    copy.clear();
    CHECK(v.memory_view.get_slot_ref_count() == 1);
    CHECK(v[0] == 5);
  }
}

struct NonPlainElement {
  static inline Long live_count = 0;
  static inline int copies_until_throw = -1;
  Long value = 0;
  NonPlainElement() { ++live_count; }
  explicit NonPlainElement(const Long value_) : value(value_) { ++live_count; }
  NonPlainElement(const NonPlainElement& other) : value(other.value)
  {
    if (copies_until_throw == 0) {
      copies_until_throw = -1;
      throw std::runtime_error("planned non-plain copy failure");
    }
    if (copies_until_throw > 0) {
      --copies_until_throw;
    }
    ++live_count;
  }
  NonPlainElement(NonPlainElement&& other) noexcept : value(other.value)
  {
    other.value = -1;
    ++live_count;
  }
  NonPlainElement& operator=(const NonPlainElement& other)
  {
    value = other.value;
    return *this;
  }
  ~NonPlainElement()
  {
    --live_count;
    value = -1;
  }
};

static_assert(!is_plain_vector_element<NonPlainElement>::value);

static void test_non_plain_vector_shared_type_change()
{
  CHECK(!is_plain_vector_element<NonPlainElement>::value);
  NonPlainElement::live_count = 0;
  NonPlainElement::copies_until_throw = -1;
  {
    vectorGeneric<NonPlainElement> v(3, MemType::Cpu);
    v[0].value = 11;
    v[1].value = 22;
    v[2].value = 33;
    CHECK(NonPlainElement::live_count == 3);
    const Long old_idx = v.get_memory_index();
    MemoryView copy(v.memory_view);
    vectorGeneric<NonPlainElement> other(v);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    // Shared non-plain vectors relocate element-aware inside the same slot;
    // all handles must see the new storage/type and live elements.
    other.set_mem_type(MemType::Comm);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(other.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    CHECK(copy.get_slot_ref_count() == 3);
    CHECK(v.get_mem_type() == MemType::Comm);
    CHECK(other.get_mem_type() == MemType::Comm);
    CHECK(copy.get_slot_mem_type() == MemType::Comm);
    CHECK(copy.get_storage_p() == v.memory_view.get_storage_p());
    CHECK(v[0].value == 11 and v[1].value == 22 and v[2].value == 33);
    CHECK(other[1].value == 22);
    CHECK(((NonPlainElement*)copy.data())[1].value == 22);
    CHECK(NonPlainElement::live_count == 3);
    // Conversion through another registered handle updates every view.
    v.set_mem_type(MemType::Uvm);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    CHECK(copy.get_slot_ref_count() == 3);
    CHECK(v.get_mem_type() == MemType::Uvm);
    CHECK(other.get_mem_type() == MemType::Uvm);
    CHECK(copy.get_slot_mem_type() == MemType::Uvm);
    CHECK(copy.get_storage_p() == v.memory_view.get_storage_p());
    CHECK(v[0].value == 11 and v[1].value == 22 and v[2].value == 33);
    CHECK(other[2].value == 33);
    CHECK(((NonPlainElement*)copy.data())[2].value == 33);
    CHECK(NonPlainElement::live_count == 3);
    other.set_mem_type(MemType::Cpu);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    CHECK(copy.get_slot_ref_count() == 3);
    CHECK(v.get_mem_type() == MemType::Cpu);
    CHECK(other.get_mem_type() == MemType::Cpu);
    CHECK(copy.get_slot_mem_type() == MemType::Cpu);
    CHECK(copy.get_storage_p() == v.memory_view.get_storage_p());
    CHECK(v[0].value == 11 and v[1].value == 22 and v[2].value == 33);
    CHECK(other[0].value == 11);
    CHECK(((NonPlainElement*)copy.data())[0].value == 11);
    CHECK(NonPlainElement::live_count == 3);
    // A copy failure while filling the temporary buffer leaves the old slot
    // untouched (type, pointer, data and refcount).
    NonPlainElement::copies_until_throw = 1;
    CHECK(throws([&]() { other.set_mem_type(MemType::Comm); }));
    CHECK(NonPlainElement::copies_until_throw == -1);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    CHECK(v.get_mem_type() == MemType::Cpu);
    CHECK(other.get_mem_type() == MemType::Cpu);
    CHECK(copy.get_slot_mem_type() == MemType::Cpu);
    CHECK(copy.get_storage_p() == v.memory_view.get_storage_p());
    CHECK(v[0].value == 11 and v[1].value == 22 and v[2].value == 33);
    CHECK(NonPlainElement::live_count == 3);
    // A copy failure while constructing the target elements restores the old
    // type and data in the same shared slot.
    NonPlainElement::copies_until_throw = 3;
    CHECK(throws([&]() { v.set_mem_type(MemType::Comm); }));
    CHECK(NonPlainElement::copies_until_throw == -1);
    CHECK(v.get_memory_index() == old_idx);
    CHECK(v.memory_view.get_slot_ref_count() == 3);
    CHECK(v.get_mem_type() == MemType::Cpu);
    CHECK(other.get_mem_type() == MemType::Cpu);
    CHECK(copy.get_slot_mem_type() == MemType::Cpu);
    CHECK(copy.get_storage_p() == v.memory_view.get_storage_p());
    CHECK(v[0].value == 11 and v[1].value == 22 and v[2].value == 33);
    CHECK(NonPlainElement::live_count == 3);
    copy.clear();
    CHECK(v.memory_view.get_slot_ref_count() == 2);
    CHECK(v[0].value == 11);
  }
  CHECK(NonPlainElement::live_count == 0);
}

int main()
{
  const MemType default_mt = get_default_mem_type();
  CHECK(default_mt != MemType::Both);
  CHECK(show(MemType::Both) == "both");
  CHECK(read_mem_type("both") == MemType::Both);
  setenv("q_default_mem_type", "both", 1);
  CHECK(throws([]() { read_default_mem_type(); }));
  unsetenv("q_default_mem_type");
  bool test_ok = false;
  try {
    test_basic_lifecycle();
    test_typed_empty_and_clear();
    test_strict_access_and_null();
    test_get_data_contracts();
    test_memtype_conversions_and_both();
    test_sync_and_mutations();
    test_qacc_closures();
    test_alloc_alignment_and_low_level_api();
    test_mem_cache_alignment_reuse();
    test_external_memory();
    test_memory_type_change_ownership_rules();
    test_non_plain_vector_shared_type_change();
    test_ok = true;
  } catch (const std::exception& e) {
    std::printf("Unexpected exception: %s\n", e.what());
  }
  if (n_fail == 0 and test_ok) {
    std::printf("Both C++ contract checks passed\n");
    return 0;
  }
  std::printf("Both C++ contract checks failed: %d failures\n", n_fail);
  return 1;
}
