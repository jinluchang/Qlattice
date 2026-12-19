#include <qlat-utils/crc32.h>
#include <qlat-utils/handle.h>
#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/mat-vec.h>
#include <qlat-utils/matrix.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>
#include <qlat-utils/vector.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using qlat::ConstVector;
using qlat::Int;
using qlat::LatDataT;
using qlat::Long;
using qlat::Vector;

using V = Vector<int>;
using C = ConstVector<int>;
using A = qlat::Array<int, 3>;
using CA = qlat::ConstArray<int, 3>;

struct VectorTestNonData {
  int value;
};

// Layout / ABI facts: Vector is unchanged and ConstVector is a 16-byte view.
static_assert(std::is_standard_layout_v<V>);
static_assert(std::is_standard_layout_v<C>);
static_assert(sizeof(V) == sizeof(C));
static_assert(alignof(V) == alignof(C));
static_assert(offsetof(V, p) == 0);
static_assert(offsetof(V, n) == sizeof(int*));
static_assert(offsetof(C, p) == 0);
static_assert(offsetof(C, n) == sizeof(int*));
static_assert(sizeof(V) == sizeof(int*) + sizeof(Long));

// Vector keeps mutable access; ConstVector exposes only const access.
static_assert(std::is_same_v<decltype(std::declval<V&>().p), int*>);
static_assert(std::is_same_v<decltype(std::declval<const V&>().p), int*>);
static_assert(std::is_same_v<decltype(std::declval<V&>().data()), int*>);
static_assert(
    std::is_same_v<decltype(std::declval<const V&>().data()), const int*>);
static_assert(std::is_same_v<decltype(std::declval<V&>()[0]), int&>);
static_assert(
    std::is_same_v<decltype(std::declval<const V&>()[0]), const int&>);
static_assert(std::is_same_v<decltype(std::declval<C&>().p), const int*>);
static_assert(std::is_same_v<decltype(std::declval<const C&>().p), const int*>);
static_assert(std::is_same_v<decltype(std::declval<C&>().data()), const int*>);
static_assert(
    std::is_same_v<decltype(std::declval<const C&>().data()), const int*>);
static_assert(std::is_same_v<decltype(std::declval<C&>()[0]), const int&>);
static_assert(
    std::is_same_v<decltype(std::declval<const C&>()[0]), const int&>);
static_assert(!std::is_assignable_v<decltype(std::declval<C&>()[0]), int>);
static_assert(
    !std::is_assignable_v<decltype(std::declval<const C&>()[0]), int>);

// Vector -> ConstVector conversion works for mutable/const/rvalue sources.
static_assert(std::is_convertible_v<V&, C>);
static_assert(std::is_convertible_v<const V&, C>);
static_assert(std::is_convertible_v<V&&, C>);
static_assert(std::is_convertible_v<const V&&, C>);
static_assert(std::is_convertible_v<V, C>);
static_assert(std::is_constructible_v<C, V&>);
static_assert(std::is_constructible_v<C, const V&>);
static_assert(std::is_constructible_v<C, V&&>);
static_assert(std::is_assignable_v<C&, V&>);
static_assert(std::is_assignable_v<C&, const V&>);
static_assert(std::is_assignable_v<C&, V&&>);
static_assert(std::is_assignable_v<C&, const V&&>);

// Reverse conversion/assignment is forbidden.
static_assert(!std::is_convertible_v<C, V>);
static_assert(!std::is_convertible_v<C&, V>);
static_assert(!std::is_convertible_v<const C&, V>);
static_assert(!std::is_convertible_v<C&&, V>);
static_assert(!std::is_constructible_v<V, C&>);
static_assert(!std::is_constructible_v<V, const C&>);
static_assert(!std::is_constructible_v<V, C&&>);
static_assert(!std::is_assignable_v<V&, C&>);
static_assert(!std::is_assignable_v<V&, const C&>);
static_assert(!std::is_assignable_v<V&, C&&>);

// ConstVector's own copy/move/assignment and pointer+size traits.
static_assert(std::is_default_constructible_v<C>);
static_assert(std::is_copy_constructible_v<C>);
static_assert(std::is_move_constructible_v<C>);
static_assert(std::is_copy_assignable_v<C>);
static_assert(std::is_move_assignable_v<C>);
static_assert(std::is_constructible_v<C, const int*, Long>);
static_assert(std::is_constructible_v<C, int*, Long>);

// Both types have the same member as_const signature/return type.
static_assert(std::is_same_v<decltype(std::declval<V&>().as_const()), C>);
static_assert(std::is_same_v<decltype(std::declval<const V&>().as_const()), C>);
static_assert(std::is_same_v<decltype(std::declval<V&&>().as_const()), C>);
static_assert(std::is_same_v<decltype(std::declval<C&>().as_const()), C>);
static_assert(std::is_same_v<decltype(std::declval<const C&>().as_const()), C>);
static_assert(std::is_same_v<decltype(std::declval<C&&>().as_const()), C>);

// Template argument deduction works through v.as_const().
template <typename M>
Long take_by_value(ConstVector<M> v)
{
  return v.size();
}

template <typename M>
Long take_by_ref(const ConstVector<M>& v)
{
  return v.size();
}

template <typename T, typename = void>
struct CanTakeByValue : std::false_type {
};

template <typename T>
struct CanTakeByValue<T,
                      std::void_t<decltype(take_by_value(std::declval<T>()))>>
    : std::true_type {
};

template <typename T, typename = void>
struct CanTakeByRef : std::false_type {
};

template <typename T>
struct CanTakeByRef<T, std::void_t<decltype(take_by_ref(std::declval<T>()))>>
    : std::true_type {
};

static_assert(!CanTakeByValue<V&>::value);
static_assert(!CanTakeByValue<const V&>::value);
static_assert(!CanTakeByValue<V&&>::value);
static_assert(!CanTakeByValue<V>::value);
static_assert(CanTakeByValue<C&>::value);
static_assert(CanTakeByValue<const C&>::value);
static_assert(CanTakeByValue<C&&>::value);
static_assert(!CanTakeByRef<V&>::value);
static_assert(!CanTakeByRef<const V&>::value);
static_assert(CanTakeByRef<C&>::value);
static_assert(CanTakeByRef<const C&>::value);
static_assert(CanTakeByValue<decltype(std::declval<V&>().as_const())>::value);
static_assert(
    CanTakeByValue<decltype(std::declval<const V&>().as_const())>::value);
static_assert(CanTakeByValue<decltype(std::declval<V&&>().as_const())>::value);
static_assert(CanTakeByRef<decltype(std::declval<V&>().as_const())>::value);

// LatData read-only helpers return ConstVector; mutable helpers stay Vector.
using LD = LatDataT<Int>;
using CInt = ConstVector<Int>;
using VInt = Vector<Int>;
using Idx = decltype(qlat::make_array<qlat::Int>(0));
static_assert(
    std::is_same_v<
        decltype(qlat::lat_data_get_const(std::declval<const LD&>())), CInt>);
static_assert(
    std::is_same_v<decltype(qlat::lat_data_get_const(
                       std::declval<const LD&>(), std::declval<const Idx&>())),
                   CInt>);
static_assert(std::is_same_v<
              decltype(qlat::lat_data_get_const(std::declval<const LD&>())[0]),
              const Int&>);
static_assert(
    !std::is_assignable_v<
        decltype(qlat::lat_data_get_const(std::declval<const LD&>())[0]), Int>);
static_assert(std::is_same_v<
              decltype(qlat::lat_data_get_const(std::declval<const LD&>(),
                                                std::declval<const Idx&>())[0]),
              const Int&>);
static_assert(!std::is_assignable_v<
              decltype(qlat::lat_data_get_const(std::declval<const LD&>(),
                                                std::declval<const Idx&>())[0]),
              Int>);
static_assert(
    std::is_same_v<
        decltype(qlat::lat_data_get_const(std::declval<const LD&>()).data()),
        const Int*>);
static_assert(
    !std::is_convertible_v<
        decltype(qlat::lat_data_get_const(std::declval<const LD&>())), VInt>);
static_assert(
    std::is_same_v<decltype(qlat::lat_data_get(std::declval<LD&>())), VInt>);
static_assert(
    std::is_same_v<decltype(qlat::lat_data_get(std::declval<LD&>(),
                                               std::declval<const Idx&>())),
                   VInt>);
static_assert(std::is_same_v<
              decltype(qlat::get_data_const(std::declval<const LD&>())), CInt>);
static_assert(!std::is_convertible_v<
              decltype(qlat::get_data_const(std::declval<const LD&>())), VInt>);
static_assert(
    std::is_same_v<decltype(qlat::get_data(std::declval<const LD&>())), VInt>);

// Read-only helper overloads accept ConstVector without a mutable view.
static_assert(std::is_same_v<decltype(qlat::qnorm(std::declval<const CInt&>())),
                             qlat::RealD>);
static_assert(
    std::is_same_v<decltype(qlat::qnorm_double(
                       std::declval<const ConstVector<qlat::RealD>&>(),
                       std::declval<const ConstVector<qlat::RealD>&>())),
                   qlat::RealD>);
static_assert(
    std::is_same_v<
        decltype(qlat::qnorm(std::declval<const ConstVector<qlat::RealD>&>(),
                             std::declval<const ConstVector<qlat::RealD>&>())),
        qlat::RealD>);
static_assert(
    std::is_same_v<decltype(qlat::assign(std::declval<VInt>(),
                                         std::declval<const CInt&>())),
                   void>);
static_assert(
    std::is_same_v<
        decltype(std::declval<VInt>() += std::declval<const CInt&>()), VInt>);
static_assert(
    std::is_same_v<
        decltype(std::declval<VInt>() -= std::declval<const CInt&>()), VInt>);
static_assert(std::is_same_v<decltype(qlat::vec_plusm(
                                 std::declval<VInt>(), std::declval<Int>(),
                                 std::declval<const CInt&>())),
                             void>);

// get_data_const returns read-only views for all const get_data inputs.
static_assert(
    std::is_same_v<decltype(qlat::get_data_const(std::declval<const int&>())),
                   ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const std::array<int, 3>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::array<int, 3>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::Array<int, 3>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const std::vector<int>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const Vector<int>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::vector<int>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::Handle<int>&>())),
                             ConstVector<int>>);
static_assert(
    std::is_same_v<decltype(qlat::get_data_const(
                       std::declval<const qlat::ConstHandle<int>&>())),
                   ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::box<int>&>())),
                             ConstVector<int>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const std::string&>())),
                             ConstVector<char>>);
static_assert(std::is_same_v<decltype(qlat::get_data_const(
                                 std::declval<const qlat::DataView&>())),
                             ConstVector<qlat::Char>>);

// Array / ConstArray layout, access, one-way conversion, and as_const.
static_assert(std::is_standard_layout_v<A>);
static_assert(std::is_standard_layout_v<CA>);
static_assert(sizeof(A) == sizeof(int*));
static_assert(sizeof(CA) == sizeof(int*));
static_assert(alignof(A) == alignof(int*));
static_assert(alignof(CA) == alignof(int*));
static_assert(offsetof(A, p) == 0);
static_assert(offsetof(CA, p) == 0);
static_assert(std::is_same_v<decltype(std::declval<A&>()[0]), int&>);
static_assert(
    std::is_same_v<decltype(std::declval<const A&>()[0]), const int&>);
static_assert(std::is_same_v<decltype(std::declval<CA&>()[0]), const int&>);
static_assert(
    std::is_same_v<decltype(std::declval<const CA&>()[0]), const int&>);
static_assert(std::is_same_v<decltype(std::declval<A&>().data()), int*>);
static_assert(
    std::is_same_v<decltype(std::declval<const A&>().data()), const int*>);
static_assert(std::is_same_v<decltype(std::declval<CA&>().data()), const int*>);
static_assert(!std::is_assignable_v<decltype(std::declval<CA&>()[0]), int>);
static_assert(std::is_convertible_v<A, CA>);
static_assert(std::is_convertible_v<A&, CA>);
static_assert(std::is_convertible_v<const A&, CA>);
static_assert(!std::is_convertible_v<CA, A>);
static_assert(!std::is_convertible_v<CA&, A>);
static_assert(!std::is_constructible_v<A, CA>);
static_assert(std::is_assignable_v<CA&, A&>);
static_assert(std::is_assignable_v<CA&, const A&>);
static_assert(std::is_constructible_v<A, const int*>);
static_assert(std::is_constructible_v<A, const qlat::array<int, 3>&>);
static_assert(std::is_constructible_v<A, V>);
static_assert(std::is_constructible_v<CA, const int*>);
static_assert(std::is_constructible_v<CA, const qlat::array<int, 3>&>);
static_assert(std::is_constructible_v<CA, A>);
static_assert(std::is_default_constructible_v<A>);
static_assert(std::is_default_constructible_v<CA>);
static_assert(std::is_copy_constructible_v<A>);
static_assert(std::is_copy_constructible_v<CA>);
static_assert(std::is_same_v<decltype(std::declval<A&>().as_const()), CA>);
static_assert(
    std::is_same_v<decltype(std::declval<const A&>().as_const()), CA>);
static_assert(std::is_same_v<decltype(std::declval<A&&>().as_const()), CA>);
static_assert(std::is_same_v<decltype(std::declval<CA&>().as_const()), CA>);
static_assert(
    std::is_same_v<decltype(std::declval<const CA&>().as_const()), CA>);

// ConstVector/ConstArray are recognized read-only data vector types.
static_assert(qlat::IsDataVectorType<ConstVector<int>>::value);
static_assert(qlat::IsDataVectorType<qlat::ConstArray<int, 3>>::value);
static_assert(qlat::IsGetDataType<ConstVector<int>>::value);
static_assert(qlat::IsGetDataType<qlat::ConstArray<int, 3>>::value);

// MatrixT/MvectorT class-head guards accept data values and reject non-data.
template <typename M>
auto can_matrix(int)
    -> decltype(static_cast<qlat::MatrixT<4, M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_matrix(...);
template <typename M>
auto can_mvector(int)
    -> decltype(static_cast<qlat::MvectorT<4, M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_mvector(...);
static_assert(decltype(can_matrix<qlat::RealD>(0))::value);
static_assert(decltype(can_matrix<qlat::RealF>(0))::value);
static_assert(decltype(can_matrix<qlat::ComplexD>(0))::value);
static_assert(decltype(can_matrix<qlat::ComplexF>(0))::value);
static_assert(!decltype(can_matrix<qlat::RealDD>(0))::value);
static_assert(!decltype(can_matrix<VectorTestNonData>(0))::value);
static_assert(decltype(can_mvector<qlat::RealD>(0))::value);
static_assert(decltype(can_mvector<qlat::RealF>(0))::value);
static_assert(decltype(can_mvector<qlat::ComplexD>(0))::value);
static_assert(decltype(can_mvector<qlat::ComplexF>(0))::value);
static_assert(!decltype(can_mvector<qlat::RealDD>(0))::value);
static_assert(!decltype(can_mvector<VectorTestNonData>(0))::value);

// WilsonVectorT<RealD/RealF> is data-valued and the public
// ConstHandle<WilsonVectorT<T>> remains valid and SFINAE-safe.
static_assert(qlat::IsDataValueType<qlat::WilsonVectorT<qlat::RealD>>::value);
static_assert(qlat::IsDataValueType<qlat::WilsonVectorT<qlat::RealF>>::value);
static_assert(
    std::is_constructible_v<qlat::ConstHandle<qlat::WilsonVectorT<qlat::RealD>>,
                            qlat::WilsonVectorT<qlat::RealD>&>);
static_assert(
    std::is_constructible_v<qlat::ConstHandle<qlat::WilsonVectorT<qlat::RealF>>,
                            qlat::WilsonVectorT<qlat::RealF>&>);

// Guarded public classes are SFINAE-rejected for non-data M; generic bases
// remain available for object/non-data storage.
template <typename M>
auto can_public_handle(int)
    -> decltype(static_cast<qlat::Handle<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_handle(...);
template <typename M>
auto can_public_consthandle(int)
    -> decltype(static_cast<qlat::ConstHandle<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_consthandle(...);
template <typename M>
auto can_public_vector(int)
    -> decltype(static_cast<qlat::Vector<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_vector(...);
template <typename M>
auto can_public_constvector(int)
    -> decltype(static_cast<qlat::ConstVector<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_constvector(...);
template <typename M>
auto can_public_array(int)
    -> decltype(static_cast<qlat::Array<M, 3>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_array(...);
template <typename M>
auto can_public_constarray(int)
    -> decltype(static_cast<qlat::ConstArray<M, 3>*>(nullptr),
                std::true_type{});
template <typename M>
std::false_type can_public_constarray(...);
template <typename M>
auto can_public_qvector(int)
    -> decltype(static_cast<qlat::vector<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_qvector(...);
template <typename M>
auto can_public_box(int)
    -> decltype(static_cast<qlat::box<M>*>(nullptr), std::true_type{});
template <typename M>
std::false_type can_public_box(...);
template <typename M>
auto can_get_data_one_elem(int)
    -> decltype(qlat::get_data_one_elem(std::declval<const M&>()),
                std::true_type{});
template <typename M>
std::false_type can_get_data_one_elem(...);
static_assert(decltype(can_public_handle<int>(0))::value);
static_assert(!decltype(can_public_handle<VectorTestNonData>(0))::value);
static_assert(!decltype(can_public_consthandle<VectorTestNonData>(0))::value);
static_assert(decltype(can_public_vector<int>(0))::value);
static_assert(!decltype(can_public_vector<VectorTestNonData>(0))::value);
static_assert(!decltype(can_public_constvector<VectorTestNonData>(0))::value);
static_assert(decltype(can_public_array<int>(0))::value);
static_assert(!decltype(can_public_array<VectorTestNonData>(0))::value);
static_assert(!decltype(can_public_constarray<VectorTestNonData>(0))::value);
static_assert(decltype(can_public_qvector<int>(0))::value);
static_assert(!decltype(can_public_qvector<VectorTestNonData>(0))::value);
static_assert(decltype(can_public_box<int>(0))::value);
static_assert(!decltype(can_public_box<VectorTestNonData>(0))::value);
static_assert(decltype(can_get_data_one_elem<int>(0))::value);
static_assert(!decltype(can_get_data_one_elem<VectorTestNonData>(0))::value);
static_assert(
    std::is_default_constructible_v<qlat::HandleGeneric<VectorTestNonData>>);
static_assert(std::is_default_constructible_v<
              qlat::ConstHandleGeneric<VectorTestNonData>>);
static_assert(
    std::is_default_constructible_v<qlat::VectorGeneric<VectorTestNonData>>);
static_assert(std::is_default_constructible_v<
              qlat::ConstVectorGeneric<VectorTestNonData>>);
static_assert(
    std::is_default_constructible_v<qlat::ArrayGeneric<VectorTestNonData, 3>>);
static_assert(std::is_default_constructible_v<
              qlat::ConstArrayGeneric<VectorTestNonData, 3>>);
static_assert(
    std::is_default_constructible_v<qlat::vectorGeneric<VectorTestNonData>>);
static_assert(
    std::is_default_constructible_v<qlat::boxGeneric<VectorTestNonData>>);
static_assert(std::is_standard_layout_v<qlat::vector<int>>);
static_assert(std::is_standard_layout_v<qlat::box<int>>);
static_assert(sizeof(qlat::vector<int>) == sizeof(qlat::vectorGeneric<int>));
static_assert(sizeof(qlat::box<int>) == sizeof(qlat::boxGeneric<int>));

int failures = 0;

static void check(const bool ok, const char* what)
{
  if (not ok) {
    ++failures;
    std::fprintf(stderr, "FAIL: %s\n", what);
  }
}

int main()
{
  int data[] = {1, 2, 3, 4};
  V v(data, 4);
  check(v.data() == data and v.size() == 4 and v[2] == 3, "Vector baseline");
  check(v.data_size() == (Long)(4 * sizeof(int)), "Vector data_size");
  //
  C cv = v;
  C cdir(v);
  const V vconst(data, 4);
  C cconst = vconst;
  C crvalue = V(data, 4);
  C cbrace{v};
  C cfromptr(data, 4);
  C cfromconstptr(static_cast<const int*>(data), 4);
  check(cv.data() == data and cv.size() == 4 and cv[0] == 1 and cv[3] == 4,
        "copy-init mutable Vector view");
  check(cdir.data() == data and cdir.size() == 4, "direct-init view");
  check(cconst.data() == data and cconst.size() == 4, "const Vector source");
  check(crvalue.data() == data and crvalue.size() == 4, "rvalue Vector source");
  check(cbrace.data() == data and cbrace.size() == 4, "brace-init view");
  check(cfromptr.data() == data and cfromconstptr.data() == data,
        "pointer+size/const-pointer constructor");
  //
  // Member as_const on both Vector (mutable/const/rvalue) and ConstVector.
  C cmember = v.as_const();
  C cconstmember = vconst.as_const();
  C crvaluemember = V(data, 4).as_const();
  C cself = cv.as_const();
  const C ccv = cv;
  C cconstself = ccv.as_const();
  check(cmember.data() == data and cmember.size() == 4,
        "Vector::as_const mutable view");
  check(cconstmember.data() == data and cconstmember.size() == 4,
        "Vector::as_const const view");
  check(crvaluemember.data() == data and crvaluemember.size() == 4,
        "Vector::as_const rvalue view");
  check(cself.data() == data and cself.size() == 4,
        "ConstVector::as_const on non-const view");
  check(cconstself.data() == data and cconstself.size() == 4,
        "ConstVector::as_const on const view");
  //
  // Template deduction through the member helper.
  check(take_by_value(v.as_const()) == 4, "deduce via mutable v.as_const()");
  check(take_by_value(vconst.as_const()) == 4, "deduce via const v.as_const()");
  check(take_by_value(V(data, 4).as_const()) == 4,
        "deduce via rvalue v.as_const()");
  check(take_by_ref(v.as_const()) == 4, "deduce const-ref via v.as_const()");
  check(take_by_value(cv.as_const()) == 4,
        "deduce via ConstVector::as_const()");
  check(take_by_ref(ccv.as_const()) == 4,
        "deduce const-ref via const ConstVector::as_const()");
  //
  // View reassignment (from Vector and ConstVector).
  int data2[] = {5, 6, 7, 8};
  V v2(data2, 4);
  C cassign;
  cassign = v2;
  C cassignmove;
  cassignmove = std::move(v2);
  C cassigncv;
  cassigncv = cassign;
  check(cassign.data() == data2 and cassign.size() == 4,
        "ConstVector assignment from Vector");
  check(cassignmove.data() == data2 and cassignmove.size() == 4,
        "ConstVector assignment from rvalue Vector");
  check(cassigncv.data() == data2 and cassigncv.size() == 4,
        "ConstVector assignment from ConstVector");
  //
  // A view is non-owning and shares storage with the mutable Vector.
  C cv2 = v2.as_const();
  v2[0] = 50;
  check(cv2[0] == 50, "ConstVector shares storage with Vector");
  v2.p[1] = 60;
  check(cv2[1] == 60, "mutable Vector.p mutation visible through view");
  const V& rv2 = v2;
  rv2.p[2] = 70;
  check(cv2[2] == 70, "const Vector& still exposes mutable p");
  //
  // Empty/null views and default construction.
  V empty;
  C ce = empty;
  C cnull;
  C cnullcopy(cnull);
  C cnullas = cnull.as_const();
  C cnullptr(static_cast<const int*>(nullptr), 0);
  check(ce.data() == nullptr and ce.size() == 0 and ce.data_size() == 0,
        "empty Vector to ConstVector");
  check(cnull.data() == nullptr and cnull.size() == 0, "default ConstVector");
  check(cnullcopy.data() == nullptr and cnullcopy.size() == 0,
        "copy empty ConstVector");
  check(cnullas.data() == nullptr and cnullas.size() == 0,
        "as_const on empty ConstVector");
  check(cnullptr.data() == nullptr and cnullptr.size() == 0,
        "pointer+size empty ConstVector");
  //
  // data_size matches Vector's element byte count.
  check(cv.data_size() == (Long)(4 * sizeof(int)), "ConstVector data_size");
  //
  // LatData read-only helper returns a ConstVector view; mutable helper
  // returns a writable Vector view.
  LD ld;
  ld.info.push_back(qlat::lat_dim_number("t", 0, 3));
  qlat::lat_data_alloc(ld);
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[i] = (Int)(i + 10);
  }
  const LD& cld = ld;
  const CInt c_all = qlat::lat_data_get_const(cld);
  const Idx idx0 = qlat::make_array<qlat::Int>(0);
  const CInt c_idx = qlat::lat_data_get_const(cld, idx0);
  check(c_all.data() == ld.res.data() and c_all.size() == 4 and
            c_all[0] == 10 and c_all[3] == 13,
        "lat_data_get_const full read-only view");
  check(c_idx.data() == ld.res.data() and c_idx.size() == 1 and c_idx[0] == 10,
        "lat_data_get_const indexed read-only view");
  check(take_by_value(qlat::lat_data_get_const(cld)) == 4,
        "deduce lat_data_get_const return as ConstVector");
  VInt v_all = qlat::lat_data_get(ld);
  VInt v_idx = qlat::lat_data_get(ld, idx0);
  check(v_all.data() == ld.res.data() and v_all.size() == 4 and
            v_idx.data() == ld.res.data() and v_idx.size() == 1,
        "lat_data_get remains mutable Vector view");
  v_all[1] = 77;
  v_idx[0] = 99;
  check(ld.res[0] == 99 and ld.res[1] == 77,
        "lat_data_get mutations reach LatData storage");
  //
  ConstVector<Int> gd_const = qlat::get_data_const(ld);
  check(gd_const.data() == ld.res.data() and gd_const.size() == 4 and
            gd_const[0] == 99 and gd_const[1] == 77 and gd_const[2] == 12 and
            gd_const[3] == 13,
        "get_data_const(LatDataT) read-only view");
  VInt gd_mutable = qlat::get_data(ld);
  check(gd_mutable.data() == ld.res.data() and gd_mutable.size() == 4,
        "get_data(LatDataT) remains a mutable Vector view");
  gd_mutable[2] = 120;
  check(ld.res[2] == 120, "get_data(LatDataT) mutations reach LatData storage");
  //
  // Read-only helper overloads consume ConstVector views.
  int idata[] = {1, 2, 3, 4};
  CInt icv(idata, 4);
  check(qlat::qnorm(icv) == 30.0, "qnorm(ConstVector)");
  qlat::RealD rdata[] = {1.0, 2.0, 3.0, 4.0};
  ConstVector<qlat::RealD> rcv(rdata, 4);
  check(qlat::qnorm(rcv, rcv) == 30.0, "qnorm(ConstVector, ConstVector)");
  check(qlat::qnorm_double(rcv, rcv) == 30.0,
        "qnorm_double(ConstVector, ConstVector)");
  int ddata[] = {0, 0, 0, 0};
  VInt vd(ddata, 4);
  qlat::assign(vd, icv);
  check(vd[0] == 1 and vd[1] == 2 and vd[2] == 3 and vd[3] == 4,
        "assign(Vector, ConstVector)");
  std::vector<int> sd(4, 0);
  qlat::assign(sd, icv);
  check(sd[0] == 1 and sd[1] == 2 and sd[2] == 3 and sd[3] == 4,
        "assign(std::vector, ConstVector)");
  int ddata2[] = {10, 20, 30, 40};
  VInt vplus(ddata2, 4);
  vplus += icv;
  check(vplus[0] == 11 and vplus[1] == 22 and vplus[2] == 33 and vplus[3] == 44,
        "operator+=(Vector, ConstVector)");
  vplus -= icv;
  check(vplus[0] == 10 and vplus[1] == 20 and vplus[2] == 30 and vplus[3] == 40,
        "operator-=(Vector, ConstVector)");
  qlat::vec_plusm(vplus, 2, icv);
  check(vplus[0] == 12 and vplus[1] == 24 and vplus[2] == 36 and vplus[3] == 48,
        "vec_plusm(Vector, coef, ConstVector)");
  //
  // get_data_const: read-only views over const inputs.
  int scalar_data = 7;
  ConstVector<int> scalar_view = qlat::get_data_const(scalar_data);
  check(scalar_view.size() == 1 and scalar_view[0] == 7 and
            scalar_view.data() == &scalar_data,
        "get_data_const scalar view");
  std::array<int, 3> std_array_data = {5, 6, 7};
  ConstVector<int> std_array_view = qlat::get_data_const(std_array_data);
  check(std_array_view.size() == 3 and std_array_view[0] == 5 and
            std_array_view[2] == 7,
        "get_data_const std::array view");
  qlat::array<int, 3> qlat_array_data;
  qlat_array_data[0] = 1;
  qlat_array_data[1] = 2;
  qlat_array_data[2] = 3;
  ConstVector<int> qlat_array_view = qlat::get_data_const(qlat_array_data);
  check(qlat_array_view.size() == 3 and qlat_array_view[1] == 2,
        "get_data_const qlat::array view");
  std::vector<int> std_vec_data = {8, 9};
  ConstVector<int> std_vec_view = qlat::get_data_const(std_vec_data);
  check(std_vec_view.size() == 2 and std_vec_view[1] == 9,
        "get_data_const std::vector view");
  ConstVector<int> vector_view = qlat::get_data_const(vd);
  check(vector_view.data() == vd.data() and vector_view.size() == 4,
        "get_data_const Vector view");
  qlat::vector<int> qvec_data(4);
  for (Long i = 0; i < 4; ++i) {
    qvec_data[i] = (int)(i + 1);
  }
  ConstVector<int> qvec_view = qlat::get_data_const(qvec_data);
  check(qvec_view.data() == qvec_data.data() and qvec_view.size() == 4 and
            qvec_view[3] == 4,
        "get_data_const qlat::vector view");
  const std::string str_data = "abc";
  ConstVector<char> str_view = qlat::get_data_const(str_data);
  check(str_view.size() == 3 and str_view[0] == 'a' and str_view[2] == 'c',
        "get_data_const string view");
  alignas(16) std::uint64_t data_view_storage[8] = {1, 2, 3, 4, 5, 6, 7, 8};
  const void* data_view_ptr = data_view_storage;
  const qlat::DataView data_view(data_view_ptr, qlat::DataType::Int,
                                 std::vector<qlat::Long>{2, 3});
  ConstVector<qlat::Char> bytes_view = qlat::get_data_const(data_view);
  check(bytes_view.size() == 24 and
            bytes_view.data() == static_cast<const qlat::Char*>(data_view.data),
        "get_data_const DataView raw bytes");
  check(qlat::get_data_size(scalar_data) == 4,
        "get_data_size uses the read-only path");
  check(qlat::crc32_par(icv) == qlat::crc32(icv),
        "crc32 helpers accept ConstVector views");
  //
  // Array/ConstArray runtime conversion, as_const, and assignment.
  int adata[] = {11, 12, 13};
  A arr(adata);
  CA carr = arr;
  CA carr_as = arr.as_const();
  const A& carr_const = arr;
  CA carr_from_const = carr_const.as_const();
  check(arr.data() == adata and arr.size() == 3 and arr[1] == 12,
        "Array baseline");
  check(carr.data() == adata and carr.size() == 3 and carr[2] == 13,
        "Array to ConstArray conversion");
  check(carr_as.data() == adata and carr_as.size() == 3,
        "Array::as_const mutable view");
  check(carr_from_const.data() == adata and carr_from_const.size() == 3,
        "Array::as_const const view");
  int adata2[] = {21, 22, 23};
  Vector<int> av(adata2, 3);
  A arr_from_vector(av);
  CA carr_assign;
  check(arr_from_vector.data() == adata2 and arr_from_vector.size() == 3 and
            arr_from_vector[2] == 23,
        "Array from Vector");
  carr_assign = arr;
  check(carr_assign.data() == adata and carr_assign.size() == 3,
        "ConstArray assignment from Array");
  //
  // Generic bases accept non-data storage; public classes do not (checked by
  // the static SFINAE assertions above).
  VectorTestNonData nd{42};
  qlat::HandleGeneric<VectorTestNonData> hg(nd);
  qlat::ConstHandleGeneric<VectorTestNonData> chg(nd);
  qlat::VectorGeneric<VectorTestNonData> vg(&nd, 1);
  qlat::ConstVectorGeneric<VectorTestNonData> cvg(vg);
  qlat::ArrayGeneric<VectorTestNonData, 1> ag(nd);
  qlat::ConstArrayGeneric<VectorTestNonData, 1> cag(ag);
  qlat::vectorGeneric<VectorTestNonData*> vp;
  qlat::boxGeneric<VectorTestNonData> bg;
  check(hg.val().value == 42 and chg.val().value == 42,
        "HandleGeneric/ConstHandleGeneric non-data storage");
  check(vg.data() == &nd and vg.size() == 1 and cvg.data() == &nd and
            cvg.size() == 1,
        "VectorGeneric/ConstVectorGeneric non-data storage");
  check(ag.data() == &nd and ag.size() == 1 and cag.data() == &nd and
            cag.size() == 1,
        "ArrayGeneric/ConstArrayGeneric non-data storage");
  check(vp.size() == 0 and bg.null(),
        "vectorGeneric/boxGeneric non-data default construction");
  //
  if (failures == 0) {
    std::printf("Vector C++ contract checks passed\n");
    return 0;
  }
  std::fprintf(stderr, "%d check(s) failed\n", failures);
  return 1;
}
