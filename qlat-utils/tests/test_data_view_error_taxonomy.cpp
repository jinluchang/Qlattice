#include <qlat-utils/data-type.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/types.h>
#include <qlat-utils/utils.h>

#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace qlat;

static_assert(
    std::is_same_v<std::underlying_type<DataType>::type, std::uint32_t>,
    "DataType must use std::uint32_t as its underlying type.");
static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6,
              "DataType member values must stay stable.");

static_assert(
    IsBasicLatDataType<ComplexD>::value &&
        IsBasicLatDataType<ComplexD>::dtype == DataType::ComplexD &&
        std::is_same_v<IsBasicLatDataType<ComplexD>::ElementaryType, RealD>,
    "IsBasicLatDataType<ComplexD> must be true, ComplexD, and RealD.");
static_assert(
    IsBasicLatDataType<RealD>::value &&
        IsBasicLatDataType<RealD>::dtype == DataType::RealD &&
        std::is_same_v<IsBasicLatDataType<RealD>::ElementaryType, RealD>,
    "IsBasicLatDataType<RealD> must be true, RealD, and RealD.");
static_assert(
    IsBasicLatDataType<ComplexF>::value &&
        IsBasicLatDataType<ComplexF>::dtype == DataType::ComplexF &&
        std::is_same_v<IsBasicLatDataType<ComplexF>::ElementaryType, RealF>,
    "IsBasicLatDataType<ComplexF> must be true, ComplexF, and RealF.");
static_assert(
    IsBasicLatDataType<RealF>::value &&
        IsBasicLatDataType<RealF>::dtype == DataType::RealF &&
        std::is_same_v<IsBasicLatDataType<RealF>::ElementaryType, RealF>,
    "IsBasicLatDataType<RealF> must be true, RealF, and RealF.");
static_assert(
    IsBasicLatDataType<Long>::value &&
        IsBasicLatDataType<Long>::dtype == DataType::Long &&
        std::is_same_v<IsBasicLatDataType<Long>::ElementaryType, Long>,
    "IsBasicLatDataType<Long> must be true, Long, and Long.");
static_assert(IsBasicLatDataType<Int>::value &&
                  IsBasicLatDataType<Int>::dtype == DataType::Int &&
                  std::is_same_v<IsBasicLatDataType<Int>::ElementaryType, Int>,
              "IsBasicLatDataType<Int> must be true, Int, and Int.");
static_assert(
    std::is_same_v<IsBasicLatDataType<ComplexD>::ElementaryType,
                   typename IsBasicDataType<ComplexD>::ElementaryType> &&
        std::is_same_v<IsBasicLatDataType<RealD>::ElementaryType,
                       typename IsBasicDataType<RealD>::ElementaryType> &&
        std::is_same_v<IsBasicLatDataType<ComplexF>::ElementaryType,
                       typename IsBasicDataType<ComplexF>::ElementaryType> &&
        std::is_same_v<IsBasicLatDataType<RealF>::ElementaryType,
                       typename IsBasicDataType<RealF>::ElementaryType> &&
        std::is_same_v<IsBasicLatDataType<Long>::ElementaryType,
                       typename IsBasicDataType<Long>::ElementaryType> &&
        std::is_same_v<IsBasicLatDataType<Int>::ElementaryType,
                       typename IsBasicDataType<Int>::ElementaryType>,
    "ElementaryType must match IsBasicDataType for all six valid elements.");
static_assert(
    IsBasicLatDataType<ComplexD>::is_complex &&
        IsBasicLatDataType<ComplexF>::is_complex &&
        !IsBasicLatDataType<RealD>::is_complex &&
        !IsBasicLatDataType<RealF>::is_complex &&
        !IsBasicLatDataType<Long>::is_complex &&
        !IsBasicLatDataType<Int>::is_complex &&
        !IsBasicLatDataType<char>::is_complex &&
        !IsBasicLatDataType<RealDD>::is_complex &&
        !IsBasicLatDataType<const ComplexD>::is_complex,
    "is_complex must match the six valid elements and default false.");
static_assert(
    !IsBasicLatDataType<char>::value &&
        IsBasicLatDataType<char>::dtype == DataType::None &&
        std::is_same_v<IsBasicLatDataType<char>::ElementaryType,
                       typename IsBasicDataType<char>::ElementaryType>,
    "Unsupported char must be false/None with ElementaryType derived from "
    "IsBasicDataType.");
static_assert(
    !IsBasicLatDataType<RealDD>::value &&
        IsBasicLatDataType<RealDD>::dtype == DataType::None &&
        std::is_same_v<IsBasicLatDataType<RealDD>::ElementaryType,
                       typename IsBasicDataType<RealDD>::ElementaryType>,
    "Unsupported RealDD must be false/None with ElementaryType derived from "
    "IsBasicDataType.");
static_assert(
    !IsBasicLatDataType<const ComplexD>::value &&
        IsBasicLatDataType<const ComplexD>::dtype == DataType::None &&
        std::is_same_v<
            IsBasicLatDataType<const ComplexD>::ElementaryType,
            typename IsBasicDataType<const ComplexD>::ElementaryType>,
    "Unsupported const ComplexD must be false/None with ElementaryType "
    "derived from IsBasicDataType.");

static_assert(
    std::is_same_v<decltype(get_data(std::declval<const DataView&>())),
                   Vector<Char>>,
    "get_data(DataView) must return a raw byte Vector.");

namespace
{  //

int failures = 0;

void fail(const std::string& name, const std::string& message)
{
  std::cerr << "FAIL: " << name << ": " << message << std::endl;
  ++failures;
}

void expect(const std::string& name, const bool condition,
            const std::string& message = "")
{
  if (not condition) {
    fail(name, message.empty() ? "condition is false" : message);
  }
}

template <typename Exception, typename Function>
void expect_throw(const std::string& name, Function function,
                  const std::string& expected_what = "")
{
  try {
    function();
    fail(name, "did not throw");
  } catch (const Exception& error) {
    if (not expected_what.empty() and expected_what != error.what()) {
      fail(name, std::string("unexpected what: ") + error.what());
    }
  } catch (const std::exception& error) {
    fail(name, std::string("wrong exception: ") + error.what());
  } catch (...) {
    fail(name, "wrong non-std exception");
  }
}

void test_constructor_validation()
{
  alignas(16) std::uint64_t storage[8] = {};
  const void* const_data = storage;
  void* mutable_data = storage;
  const Long max_dim = 2147483647L;
  const std::vector<Long> shape = {2, 3};
  expect_throw<std::invalid_argument>(
      "invalid dtype const",
      [&] {
        const DataView view(const_data, static_cast<DataType>(0), shape);
        (void)view;
      },
      "ValueError: DataView: invalid dtype");
  expect_throw<std::invalid_argument>(
      "invalid dtype mutable",
      [&] {
        const DataView view(mutable_data, static_cast<DataType>(7), shape);
        (void)view;
      },
      "ValueError: DataView: invalid dtype");
  expect_throw<std::invalid_argument>(
      "negative dimension",
      [&] {
        const DataView view(const_data, DataType::Int,
                            std::vector<Long>{2, -1});
        (void)view;
      },
      "ValueError: DataView: dimension size is negative");
  expect_throw<std::invalid_argument>(
      "dimension exceeds 2^31-1",
      [&] {
        const DataView view(mutable_data, DataType::Int,
                            std::vector<Long>{max_dim + 1});
        (void)view;
      },
      "ValueError: DataView: dimension size exceeds the LatData limit of "
      "2^31-1");
  expect_throw<std::invalid_argument>(
      "ndim exceeds 32",
      [&] {
        const DataView view(const_data, DataType::Int,
                            std::vector<Long>(33, 1));
        (void)view;
      },
      "ValueError: DataView: shape ndim exceeds the LatData limit of 32");
  expect_throw<std::invalid_argument>(
      "shape product overflow",
      [&] {
        const DataView view(mutable_data, DataType::Int,
                            std::vector<Long>{max_dim, max_dim, max_dim});
        (void)view;
      },
      "ValueError: DataView: shape product overflows signed Long");
  expect_throw<std::invalid_argument>(
      "overflow before trailing zero",
      [&] {
        const DataView view(const_data, DataType::ComplexD,
                            std::vector<Long>{max_dim, max_dim, max_dim, 0});
        (void)view;
      },
      "ValueError: DataView: shape product overflows signed Long");
}

void test_legal_constructor_shapes()
{
  alignas(16) std::uint64_t storage[8] = {};
  const void* const_data = storage;
  const Long max_dim = 2147483647L;
  {
    const DataView view(const_data, DataType::ComplexD, std::vector<Long>{});
    expect("scalar dtype", view.dtype == DataType::ComplexD);
    expect("scalar count", view.element_count == 1);
    expect("scalar itemsize", view.itemsize == 16);
    expect("scalar ndim", view.shape.size() == 0);
    expect("scalar shape empty", view.shape.empty());
    expect("scalar strides empty", view.strides.empty());
    expect("scalar data", view.data == const_data);
    expect("scalar data_mut", view.data_mut == nullptr);
  }
  {
    const DataView view(const_data, DataType::Int, std::vector<Long>{2, 3});
    expect("normal dtype", view.dtype == DataType::Int);
    expect("normal count", view.element_count == 6);
    expect("normal itemsize", view.itemsize == 4);
    expect("normal ndim", view.shape.size() == 2);
    expect("normal shape", view.shape == std::vector<Long>({2, 3}));
    expect("normal strides", view.strides == std::vector<Long>({12, 4}));
    expect("normal data", view.data == const_data);
    expect("normal data_mut", view.data_mut == nullptr);
  }
  for (const std::vector<Long>& shape :
       {std::vector<Long>{0, max_dim, max_dim},
        std::vector<Long>{max_dim, max_dim, 0}}) {
    const DataView view(const_data, DataType::ComplexD, shape);
    expect("huge empty count", view.element_count == 0);
    expect("huge empty data", view.data == const_data);
    expect("huge empty mut", view.data_mut == nullptr);
    expect("huge empty ndim", view.shape.size() == 3);
    expect("huge empty strides size", view.strides.size() == 3);
    for (std::size_t axis = 0; axis < 3; ++axis) {
      expect("huge empty dim nonnegative", view.shape[axis] >= 0);
      expect("huge empty stride nonnegative", view.strides[axis] >= 0);
    }
  }
}

void test_pointer_semantics()
{
  alignas(16) std::uint64_t storage[8] = {};
  const void* const_data = storage;
  void* mutable_data = storage;
  {
    const DataView view(const_data, DataType::Int, std::vector<Long>{2, 3});
    expect("const data", view.data == const_data);
    expect("const data_mut", view.data_mut == nullptr);
  }
  {
    const DataView view(mutable_data, DataType::Int, std::vector<Long>{2, 3});
    expect("mutable data", view.data == mutable_data);
    expect("mutable data_mut", view.data_mut == mutable_data);
  }
  {
    void* null_mutable = nullptr;
    const void* null_const = nullptr;
    const DataView null_mutable_view(null_mutable, DataType::Int,
                                     std::vector<Long>{2});
    const DataView null_const_view(null_const, DataType::Int,
                                   std::vector<Long>{2});
    expect("null mutable data", null_mutable_view.data == nullptr);
    expect("null mutable data_mut", null_mutable_view.data_mut == nullptr);
    expect("null const data", null_const_view.data == nullptr);
    expect("null const data_mut", null_const_view.data_mut == nullptr);
    expect("null mutable count", null_mutable_view.element_count == 2);
    expect("null mutable shape",
           null_mutable_view.shape == std::vector<Long>({2}));
  }
}

template <typename M>
void test_raw_get_data()
{
  alignas(16) M storage[2] = {M(3), M(4)};
  const std::vector<Long> shape = {2};
  const DataType dtype = IsBasicLatDataType<M>::dtype;
  const std::string tag = std::to_string(static_cast<std::uint32_t>(dtype));
  DataView mutable_view(static_cast<void*>(storage), dtype, shape);
  const DataView const_view(static_cast<const void*>(storage), dtype, shape);
  const Vector<Char> mutable_bytes = get_data(mutable_view);
  expect("raw get_data size " + tag,
         mutable_bytes.size() == static_cast<Long>(2 * sizeof(M)));
  expect("raw get_data data " + tag,
         mutable_bytes.data() == reinterpret_cast<const Char*>(storage));
  const Vector<Char> const_bytes = get_data(const_view);
  expect("const raw get_data size " + tag,
         const_bytes.size() == static_cast<Long>(2 * sizeof(M)));
  expect("const raw get_data data " + tag,
         const_bytes.data() == reinterpret_cast<const Char*>(storage));
  const DataView scalar_view(static_cast<const void*>(storage), dtype,
                             std::vector<Long>{});
  const Vector<Char> scalar_bytes = get_data(scalar_view);
  expect("scalar raw get_data size " + tag,
         scalar_bytes.size() == static_cast<Long>(sizeof(M)));
  expect("scalar raw get_data data " + tag,
         scalar_bytes.data() == reinterpret_cast<const Char*>(storage));
}

void test_get_data_empty()
{
  {
    const DataView empty;
    expect("default raw get_data size", get_data(empty).size() == 0);
  }
  {
    const DataView empty(static_cast<const void*>(nullptr), DataType::Int,
                         std::vector<Long>{0, 3});
    expect("empty raw get_data size", get_data(empty).size() == 0);
  }
}

void test_get_data_errors()
{
  alignas(16) std::uint64_t storage[8] = {};
  const std::vector<Long> shape = {2};
  {
    DataView view(static_cast<void*>(storage), DataType::Int, shape);
    view.dtype = static_cast<DataType>(0);
    expect_throw<std::invalid_argument>("raw invalid dtype",
                                        [&] { (void)get_data(view); });
    view.dtype = DataType::Int;
    view.itemsize = 8;
    expect_throw<std::invalid_argument>("raw itemsize mismatch",
                                        [&] { (void)get_data(view); });
  }
  {
    DataView view(static_cast<void*>(storage), DataType::Int, shape);
    view.element_count =
        static_cast<std::size_t>(std::numeric_limits<Long>::max()) /
            view.itemsize +
        1;
    expect_throw<std::invalid_argument>("raw byte count too large",
                                        [&] { (void)get_data(view); });
  }
  {
    const DataView null_view(static_cast<const void*>(nullptr), DataType::Int,
                             shape);
    expect_throw<std::invalid_argument>("raw null data",
                                        [&] { (void)get_data(null_view); });
  }
  {
    const Long max_dim = 2147483647L;
    const DataView huge_view(static_cast<const void*>(storage),
                             DataType::ComplexD,
                             std::vector<Long>{max_dim, max_dim});
    expect_throw<std::invalid_argument>("raw huge byte count",
                                        [&] { (void)get_data(huge_view); });
  }
  {
    DataView invalid_empty;
    invalid_empty.dtype = static_cast<DataType>(0);
    expect_throw<std::invalid_argument>("raw invalid dtype empty",
                                        [&] { (void)get_data(invalid_empty); });
  }
}

void test_basic_lat_data_type_trait()
{
  expect("basic lat data type name ComplexD",
         IsBasicLatDataType<ComplexD>::get_type_name() == "ComplexD");
  expect("basic lat data type name RealD",
         IsBasicLatDataType<RealD>::get_type_name() == "RealD");
  expect("basic lat data type name ComplexF",
         IsBasicLatDataType<ComplexF>::get_type_name() == "ComplexF");
  expect("basic lat data type name RealF",
         IsBasicLatDataType<RealF>::get_type_name() == "RealF");
  expect("basic lat data type name Long",
         IsBasicLatDataType<Long>::get_type_name() == "Long");
  expect("basic lat data type name Int",
         IsBasicLatDataType<Int>::get_type_name() == "Int");
  expect("basic lat data type name char",
         IsBasicLatDataType<char>::get_type_name() == "unknown_type");
  expect("basic lat data type name RealDD",
         IsBasicLatDataType<RealDD>::get_type_name() == "unknown_type");
}

}  // namespace

int main()
{
  test_constructor_validation();
  test_legal_constructor_shapes();
  test_pointer_semantics();
  test_raw_get_data<ComplexD>();
  test_raw_get_data<RealD>();
  test_raw_get_data<ComplexF>();
  test_raw_get_data<RealF>();
  test_raw_get_data<Long>();
  test_raw_get_data<Int>();
  test_basic_lat_data_type_trait();
  test_get_data_empty();
  test_get_data_errors();
  if (failures != 0) {
    std::cerr << failures << " DataView C++ contract check(s) failed"
              << std::endl;
    return 1;
  }
  std::cout << "DataView C++ contract checks passed" << std::endl;
  return 0;
}
