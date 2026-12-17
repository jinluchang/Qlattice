#include <qlat-utils/data-view.h>

#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

using namespace qlat;

static_assert(
    std::is_same<std::underlying_type<DataType>::type, std::uint32_t>::value,
    "DataType must use std::uint32_t as its underlying type.");
static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6,
              "DataType member values must stay stable.");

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

template <class Exception, class Function>
void expect_throw(const std::string& name, Function function)
{
  try {
    function();
    fail(name, "did not throw");
  } catch (const Exception&) {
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
  expect_throw<std::invalid_argument>("invalid dtype const", [&] {
    const DataView view(const_data, static_cast<DataType>(0), shape);
    (void)view;
  });
  expect_throw<std::invalid_argument>("invalid dtype mutable", [&] {
    const DataView view(mutable_data, static_cast<DataType>(7), shape);
    (void)view;
  });
  expect_throw<std::invalid_argument>("negative dimension", [&] {
    const DataView view(const_data, DataType::Int, std::vector<Long>{2, -1});
    (void)view;
  });
  expect_throw<std::invalid_argument>("dimension exceeds 2^31-1", [&] {
    const DataView view(mutable_data, DataType::Int,
                        std::vector<Long>{max_dim + 1});
    (void)view;
  });
  expect_throw<std::invalid_argument>("ndim exceeds 32", [&] {
    const DataView view(const_data, DataType::Int, std::vector<Long>(33, 1));
    (void)view;
  });
  expect_throw<std::invalid_argument>("shape product overflow", [&] {
    const DataView view(mutable_data, DataType::Int,
                        std::vector<Long>{max_dim, max_dim, max_dim});
    (void)view;
  });
  expect_throw<std::invalid_argument>("overflow before trailing zero", [&] {
    const DataView view(const_data, DataType::ComplexD,
                        std::vector<Long>{max_dim, max_dim, max_dim, 0});
    (void)view;
  });
}

void test_legal_constructor_shapes()
{
  alignas(16) std::uint64_t storage[8] = {};
  const void* const_data = storage;
  const Long max_dim = 2147483647L;
  {
    const DataView scalar(const_data, DataType::ComplexD, std::vector<Long>{});
    expect("scalar count", scalar.element_count() == 1);
    expect("scalar itemsize", scalar.itemsize() == 16);
    expect("scalar ndim", scalar.ndim() == 0);
    expect("scalar shape empty", scalar.shape().empty());
    expect("scalar strides empty", scalar.strides().empty());
    expect_throw<std::out_of_range>("scalar dim(0)",
                                    [&] { (void)scalar.dim(0); });
    expect_throw<std::out_of_range>("scalar stride(0)",
                                    [&] { (void)scalar.stride(0); });
  }
  {
    const DataView view(const_data, DataType::Int, std::vector<Long>{2, 3});
    expect("normal count", view.element_count() == 6);
    expect("normal size alias", view.size() == 6);
    expect("normal itemsize", view.itemsize() == 4);
    expect("normal ndim", view.ndim() == 2);
    expect("normal dim0", view.dim(0) == 2);
    expect("normal dim1", view.dim(1) == 3);
    expect("normal stride0", view.stride(0) == 12);
    expect("normal stride1", view.stride(1) == 4);
    expect("normal shape", view.shape() == std::vector<Long>({2, 3}));
    expect("normal strides", view.strides() == std::vector<Long>({12, 4}));
    expect_throw<std::out_of_range>("dim(-1)", [&] { (void)view.dim(-1); });
    expect_throw<std::out_of_range>("dim(2)", [&] { (void)view.dim(2); });
    expect_throw<std::out_of_range>("stride(-1)",
                                    [&] { (void)view.stride(-1); });
    expect_throw<std::out_of_range>("stride(2)", [&] { (void)view.stride(2); });
  }
  for (const std::vector<Long>& shape :
       {std::vector<Long>{0, max_dim, max_dim},
        std::vector<Long>{max_dim, max_dim, 0}}) {
    DataView view(const_data, DataType::ComplexD, shape);
    expect("huge empty count", view.element_count() == 0);
    expect("huge empty data", view.data() == const_data);
    expect("huge empty mut", view.data_mut() == nullptr);
    expect("huge empty ndim", view.ndim() == 3);
    for (int axis = 0; axis < 3; ++axis) {
      expect("huge empty dim nonnegative", view.dim(axis) >= 0);
      expect("huge empty stride nonnegative", view.stride(axis) >= 0);
    }
  }
}

void test_const_and_mismatch_errors()
{
  alignas(16) std::uint64_t storage[8] = {};
  const void* const_data = storage;
  void* mutable_data = storage;
  {
    DataView view(const_data, DataType::Int, std::vector<Long>{2, 3});
    expect("const data", view.data() == const_data);
    expect("const data_mut", view.data_mut() == nullptr);
    expect_throw<std::logic_error>("const zero", [&] { view.zero_in_place(); });
    expect_throw<std::logic_error>("const neg", [&] { view.neg_in_place(); });
    expect_throw<std::logic_error>("const mul int",
                                   [&] { view.mul_in_place_int(2); });
    DataView other(mutable_data, DataType::Int, std::vector<Long>{2, 3});
    expect_throw<std::logic_error>("const add",
                                   [&] { view.add_in_place(other); });
    expect_throw<std::logic_error>("const sub",
                                   [&] { view.sub_in_place(other); });
  }
  {
    DataView destination(mutable_data, DataType::Int, std::vector<Long>{2, 3});
    DataView same_shape_other(mutable_data, DataType::Long,
                              std::vector<Long>{2, 3});
    DataView different_shape(mutable_data, DataType::Int,
                             std::vector<Long>{3, 2});
    expect_throw<std::invalid_argument>("add dtype mismatch", [&] {
      destination.add_in_place(same_shape_other);
    });
    expect_throw<std::invalid_argument>("sub dtype mismatch", [&] {
      destination.sub_in_place(same_shape_other);
    });
    expect_throw<std::invalid_argument>("add shape mismatch", [&] {
      destination.add_in_place(different_shape);
    });
    expect_throw<std::invalid_argument>("sub shape mismatch", [&] {
      destination.sub_in_place(different_shape);
    });
  }
  {
    void* null_mutable = nullptr;
    const void* null_const = nullptr;
    DataView null_mutable_view(null_mutable, DataType::Int,
                               std::vector<Long>{2});
    DataView null_const_view(null_const, DataType::Int, std::vector<Long>{2});
    expect("null mutable data_mut", null_mutable_view.data_mut() == nullptr);
    expect("null const data_mut", null_const_view.data_mut() == nullptr);
    expect_throw<std::logic_error>("null mutable zero",
                                   [&] { null_mutable_view.zero_in_place(); });
    DataView destination(mutable_data, DataType::Int, std::vector<Long>{2});
    expect_throw<std::invalid_argument>(
        "add null source", [&] { destination.add_in_place(null_const_view); });
    expect_throw<std::invalid_argument>(
        "sub null source", [&] { destination.sub_in_place(null_const_view); });
  }
}

void test_mul_dtype_errors()
{
  alignas(16) std::uint64_t storage[8] = {};
  void* mutable_data = storage;
  DataView int_view(mutable_data, DataType::Int, std::vector<Long>{2});
  DataView real_view(mutable_data, DataType::RealD, std::vector<Long>{2});
  DataView complex_view(mutable_data, DataType::ComplexD, std::vector<Long>{2});
  expect_throw<std::logic_error>("mul real on int",
                                 [&] { int_view.mul_in_place_real(2.0); });
  expect_throw<std::logic_error>(
      "mul complex on int", [&] { int_view.mul_in_place_complex(2.0, 3.0); });
  expect_throw<std::logic_error>("mul int on real",
                                 [&] { real_view.mul_in_place_int(2); });
  expect_throw<std::logic_error>(
      "mul complex on real", [&] { real_view.mul_in_place_complex(2.0, 3.0); });
  expect_throw<std::logic_error>("mul int on complex",
                                 [&] { complex_view.mul_in_place_int(2); });
  expect_throw<std::logic_error>("mul real on complex",
                                 [&] { complex_view.mul_in_place_real(2.0); });
}

void test_mutable_happy_path()
{
  alignas(16) std::uint64_t storage[8] = {};
  alignas(16) std::uint64_t other_storage[8] = {};
  void* mutable_data = storage;
  void* other_mutable_data = other_storage;
  DataView view(mutable_data, DataType::Int, std::vector<Long>{2, 3});
  Int* data = static_cast<Int*>(view.data_mut());
  data[0] = 7;
  data[5] = -3;
  view.zero_in_place();
  expect("zero clears data", data[0] == 0 and data[5] == 0);
  data[0] = 5;
  DataView other(other_mutable_data, DataType::Int, std::vector<Long>{2, 3});
  Int* other_data = static_cast<Int*>(other.data_mut());
  other_data[0] = 2;
  view.add_in_place(other);
  expect("add values", data[0] == 7);
  view.mul_in_place_int(3);
  expect("mul int values", data[0] == 21);
}

}  // namespace

int main()
{
  test_constructor_validation();
  test_legal_constructor_shapes();
  test_const_and_mismatch_errors();
  test_mul_dtype_errors();
  test_mutable_happy_path();
  if (failures != 0) {
    std::cerr << failures << " DataView C++ contract check(s) failed"
              << std::endl;
    return 1;
  }
  std::cout << "DataView C++ contract checks passed" << std::endl;
  return 0;
}
