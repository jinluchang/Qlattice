#include <qlat-utils/data-type.h>
#include <qlat-utils/lat-data.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/types.h>
#include <qlat-utils/utils.h>

#include <array>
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

static_assert(
    IsBasicFieldType<ColorMatrix>::value &&
        IsBasicFieldType<ColorMatrix>::dtype == DataType::ColorMatrix &&
        IsBasicFieldType<WilsonMatrix>::value &&
        IsBasicFieldType<WilsonMatrix>::dtype == DataType::WilsonMatrix &&
        IsBasicFieldType<NonRelWilsonMatrix>::value &&
        IsBasicFieldType<NonRelWilsonMatrix>::dtype ==
            DataType::NonRelWilsonMatrix &&
        IsBasicFieldType<IsospinMatrix>::value &&
        IsBasicFieldType<IsospinMatrix>::dtype == DataType::IsospinMatrix &&
        IsBasicFieldType<SpinMatrix>::value &&
        IsBasicFieldType<SpinMatrix>::dtype == DataType::SpinMatrix &&
        IsBasicFieldType<WilsonVector>::value &&
        IsBasicFieldType<WilsonVector>::dtype == DataType::WilsonVector &&
        IsBasicFieldType<Char>::value &&
        IsBasicFieldType<Char>::dtype == DataType::Char &&
        IsBasicFieldType<Coordinate>::value &&
        IsBasicFieldType<Coordinate>::dtype == DataType::Coordinate &&
        IsBasicFieldType<CoordinateD>::value &&
        IsBasicFieldType<CoordinateD>::dtype == DataType::CoordinateD &&
        IsBasicFieldType<ComplexD>::value &&
        IsBasicFieldType<ComplexD>::is_complex &&
        IsBasicFieldType<AdjointColorMatrix>::value &&
        IsBasicFieldType<AdjointColorMatrix>::dtype ==
            DataType::AdjointColorMatrix &&
        !IsBasicFieldType<AdjointColorMatrix>::is_complex &&
        IsBasicFieldType<ColorMatrixF>::value &&
        IsBasicFieldType<ColorMatrixF>::dtype == DataType::ColorMatrixF &&
        IsBasicFieldType<ColorMatrixF>::is_complex &&
        IsBasicFieldType<WilsonMatrixF>::value &&
        IsBasicFieldType<WilsonMatrixF>::dtype == DataType::WilsonMatrixF &&
        IsBasicFieldType<NonRelWilsonMatrixF>::value &&
        IsBasicFieldType<NonRelWilsonMatrixF>::dtype ==
            DataType::NonRelWilsonMatrixF &&
        IsBasicFieldType<IsospinMatrixF>::value &&
        IsBasicFieldType<IsospinMatrixF>::dtype == DataType::IsospinMatrixF &&
        IsBasicFieldType<SpinMatrixF>::value &&
        IsBasicFieldType<SpinMatrixF>::dtype == DataType::SpinMatrixF &&
        IsBasicFieldType<WilsonVectorF>::value &&
        IsBasicFieldType<WilsonVectorF>::dtype == DataType::WilsonVectorF &&
        IsBasicFieldType<AdjointColorMatrixF>::value &&
        IsBasicFieldType<AdjointColorMatrixF>::dtype ==
            DataType::AdjointColorMatrixF &&
        !IsBasicFieldType<AdjointColorMatrixF>::is_complex &&
        !IsBasicFieldType<Coordinate>::is_complex &&
        !IsBasicFieldType<Char>::is_complex,
    "IsBasicFieldType must cover all public field element types.");

static_assert(
    !IsBasicFieldType<std::array<RealD, 8>>::value &&
        IsBasicFieldType<std::array<RealD, 8>>::dtype == DataType::None,
    "std::array is no longer an IsBasicFieldType specialization; array "
    "fields use FieldM<M, N> instead.");
static_assert(!IsBasicFieldType<std::array<ColorMatrix, 2>>::value,
              "std::array<ColorMatrix, N> must not be an IsBasicFieldType.");

static_assert(
    !IsBasicFieldType<RealDD>::value &&
        IsBasicFieldType<RealDD>::dtype == DataType::None,
    "IsBasicFieldType primary must remain false/None for unsupported types.");

static_assert(
    IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value &&
        IsBasicFieldType<uint8_t>::dtype == DataType::None,
    "uint8_t remains a raw byte data type, not a field element type.");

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
        const DataView view(const_data, DataType::None, shape);
        (void)view;
      },
      "ValueError: DataView: invalid dtype");
  expect_throw<std::invalid_argument>(
      "invalid dtype mutable",
      [&] {
        const DataView view(mutable_data, static_cast<DataType>(99), shape);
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
    view.dtype = DataType::None;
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
    invalid_empty.dtype = DataType::None;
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

void test_extended_dtype_helpers()
{
  expect("color matrix shape",
         dtype_shape(DataType::ColorMatrix) == std::vector<Long>({3, 3}));
  expect("wilson matrix shape",
         dtype_shape(DataType::WilsonMatrix) == std::vector<Long>({12, 12}));
  expect("nonrel matrix shape", dtype_shape(DataType::NonRelWilsonMatrix) ==
                                    std::vector<Long>({6, 6}));
  expect("isospin matrix shape",
         dtype_shape(DataType::IsospinMatrix) == std::vector<Long>({2, 2}));
  expect("spin matrix shape",
         dtype_shape(DataType::SpinMatrix) == std::vector<Long>({4, 4}));
  expect("wilson vector shape",
         dtype_shape(DataType::WilsonVector) == std::vector<Long>({12}));
  expect("coordinate shape",
         dtype_shape(DataType::Coordinate) == std::vector<Long>({4}));
  expect("coordinateD shape",
         dtype_shape(DataType::CoordinateD) == std::vector<Long>({4}));
  expect("char shape", dtype_shape(DataType::Char).empty());
  expect("color matrix itemsize",
         dtype_itemsize(DataType::ColorMatrix) == sizeof(ComplexD));
  expect("wilson matrix itemsize",
         dtype_itemsize(DataType::WilsonMatrix) == sizeof(ComplexD));
  expect("char itemsize", dtype_itemsize(DataType::Char) == sizeof(Char));
  expect("coordinate itemsize",
         dtype_itemsize(DataType::Coordinate) == sizeof(Int));
  expect("coordinateD itemsize",
         dtype_itemsize(DataType::CoordinateD) == sizeof(RealD));
  expect("color matrix format", dtype_format(DataType::ColorMatrix) == "Zd");
  expect("wilson vector format", dtype_format(DataType::WilsonVector) == "Zd");
  expect("char format", dtype_format(DataType::Char) == "b");
  expect("coordinate format", dtype_format(DataType::Coordinate) == "i");
  expect("coordinateD format", dtype_format(DataType::CoordinateD) == "d");
  expect(
      "adjoint color matrix shape",
      dtype_shape(DataType::AdjointColorMatrix) == std::vector<Long>({8, 8}));
  expect("adjoint color matrix format",
         dtype_format(DataType::AdjointColorMatrix) == "d");
  expect("adjoint color matrix itemsize",
         dtype_itemsize(DataType::AdjointColorMatrix) == sizeof(RealD));
  expect("adjoint color matrix byte size",
         dtype_byte_size(DataType::AdjointColorMatrix) ==
             sizeof(AdjointColorMatrix));
  expect("adjoint color matrix not complex",
         !dtype_is_complex(DataType::AdjointColorMatrix));
  expect("color matrix F shape",
         dtype_shape(DataType::ColorMatrixF) == std::vector<Long>({3, 3}));
  expect("color matrix F format", dtype_format(DataType::ColorMatrixF) == "Zf");
  expect("color matrix F itemsize",
         dtype_itemsize(DataType::ColorMatrixF) == sizeof(ComplexF));
  expect("color matrix F complex", dtype_is_complex(DataType::ColorMatrixF));
  expect("color matrix F byte size",
         dtype_byte_size(DataType::ColorMatrixF) == sizeof(ColorMatrixF));
  expect("wilson matrix F shape",
         dtype_shape(DataType::WilsonMatrixF) == std::vector<Long>({12, 12}));
  expect("nonrel matrix F shape", dtype_shape(DataType::NonRelWilsonMatrixF) ==
                                      std::vector<Long>({6, 6}));
  expect("isospin matrix F shape",
         dtype_shape(DataType::IsospinMatrixF) == std::vector<Long>({2, 2}));
  expect("spin matrix F shape",
         dtype_shape(DataType::SpinMatrixF) == std::vector<Long>({4, 4}));
  expect("wilson vector F shape",
         dtype_shape(DataType::WilsonVectorF) == std::vector<Long>({12}));
  expect(
      "adjoint color matrix F shape",
      dtype_shape(DataType::AdjointColorMatrixF) == std::vector<Long>({8, 8}));
  expect("adjoint color matrix F format",
         dtype_format(DataType::AdjointColorMatrixF) == "f");
  expect("adjoint color matrix F not complex",
         !dtype_is_complex(DataType::AdjointColorMatrixF));
  expect("adjoint color matrix F byte size",
         dtype_byte_size(DataType::AdjointColorMatrixF) ==
             sizeof(AdjointColorMatrixF));
  expect(
      "new field names",
      dtype_name(DataType::AdjointColorMatrix) == "AdjointColorMatrix" &&
          dtype_name(DataType::ColorMatrixF) == "ColorMatrixF" &&
          dtype_name(DataType::WilsonMatrixF) == "WilsonMatrixF" &&
          dtype_name(DataType::NonRelWilsonMatrixF) == "NonRelWilsonMatrixF" &&
          dtype_name(DataType::IsospinMatrixF) == "IsospinMatrixF" &&
          dtype_name(DataType::SpinMatrixF) == "SpinMatrixF" &&
          dtype_name(DataType::WilsonVectorF) == "WilsonVectorF" &&
          dtype_name(DataType::AdjointColorMatrixF) == "AdjointColorMatrixF");
  expect(
      "new field from_name roundtrip",
      dtype_from_name("AdjointColorMatrix") == DataType::AdjointColorMatrix &&
          dtype_from_name("ColorMatrixF") == DataType::ColorMatrixF &&
          dtype_from_name("WilsonMatrixF") == DataType::WilsonMatrixF &&
          dtype_from_name("NonRelWilsonMatrixF") ==
              DataType::NonRelWilsonMatrixF &&
          dtype_from_name("IsospinMatrixF") == DataType::IsospinMatrixF &&
          dtype_from_name("SpinMatrixF") == DataType::SpinMatrixF &&
          dtype_from_name("WilsonVectorF") == DataType::WilsonVectorF &&
          dtype_from_name("AdjointColorMatrixF") ==
              DataType::AdjointColorMatrixF);
  expect("new field dtypes are not LatData payloads",
         !is_lat_data_dtype(DataType::AdjointColorMatrix) &&
             !is_lat_data_dtype(DataType::ColorMatrixF) &&
             !is_lat_data_dtype(DataType::AdjointColorMatrixF));
  expect("color matrix byte size",
         dtype_byte_size(DataType::ColorMatrix) == sizeof(ColorMatrix));
  expect("wilson matrix byte size",
         dtype_byte_size(DataType::WilsonMatrix) == sizeof(WilsonMatrix));
  expect("nonrel matrix byte size",
         dtype_byte_size(DataType::NonRelWilsonMatrix) ==
             sizeof(NonRelWilsonMatrix));
  expect("isospin matrix byte size",
         dtype_byte_size(DataType::IsospinMatrix) == sizeof(IsospinMatrix));
  expect("spin matrix byte size",
         dtype_byte_size(DataType::SpinMatrix) == sizeof(SpinMatrix));
  expect("wilson vector byte size",
         dtype_byte_size(DataType::WilsonVector) == sizeof(WilsonVector));
  expect("coordinate byte size",
         dtype_byte_size(DataType::Coordinate) == sizeof(Coordinate));
  expect("coordinateD byte size",
         dtype_byte_size(DataType::CoordinateD) == sizeof(CoordinateD));
  expect("char byte size", dtype_byte_size(DataType::Char) == sizeof(Char));
  expect("color matrix complex", dtype_is_complex(DataType::ColorMatrix));
  expect("wilson vector complex", dtype_is_complex(DataType::WilsonVector));
  expect("char not complex", !dtype_is_complex(DataType::Char));
  expect("coordinate integer", dtype_is_integer(DataType::Coordinate));
  expect("coordinateD not integer", !dtype_is_integer(DataType::CoordinateD));
  expect("scalar lat data dtype", is_lat_data_dtype(DataType::ComplexD));
  expect("matrix not lat data dtype",
         !is_lat_data_dtype(DataType::ColorMatrix));
  expect("char is lat data dtype", is_lat_data_dtype(DataType::Char));
  expect("coordinate not lat data dtype",
         !is_lat_data_dtype(DataType::Coordinate));
  expect("int8 alias", dtype_from_name("Int8t") == DataType::Char);
  expect("int64 alias", dtype_from_name("Int64t") == DataType::Long);
  expect("int32 alias", dtype_from_name("Int32t") == DataType::Int);
  expect("color matrix name",
         dtype_name(DataType::ColorMatrix) == "ColorMatrix");
  expect("coordinateD name",
         dtype_name(DataType::CoordinateD) == "CoordinateD");
  expect("field type name",
         IsBasicFieldType<Coordinate>::get_type_name() == "Coordinate");
  expect("color matrix field type name",
         IsBasicFieldType<ColorMatrix>::get_type_name() == "ColorMatrix");
  expect("unsupported field type name",
         IsBasicFieldType<RealDD>::get_type_name() == "unknown_type");
  const std::vector<Long> logical_shape = {2};
  DataView color_view(static_cast<const void*>(nullptr), DataType::ColorMatrix,
                      logical_shape);
  expect("color view expanded shape",
         color_view.shape == std::vector<Long>({2, 3, 3}));
  expect("color view element count", color_view.element_count == 18);
  expect("color view itemsize", color_view.itemsize == 16);
  expect("color view format", color_view.format == "Zd");
  expect("color view strides",
         color_view.strides == std::vector<Long>({144, 48, 16}));
  DataView coordinate_view(static_cast<const void*>(nullptr),
                           DataType::Coordinate, std::vector<Long>{2});
  expect("coordinate view shape",
         coordinate_view.shape == std::vector<Long>({2, 4}));
  expect("coordinate view itemsize", coordinate_view.itemsize == 4);
  expect("coordinate view format", coordinate_view.format == "i");
  DataView char_view(static_cast<const void*>(nullptr), DataType::Char,
                     std::vector<Long>{2});
  expect("char view shape", char_view.shape == std::vector<Long>({2}));
  expect("char view format", char_view.format == "b");
}

void test_lat_data_view_cpu_policy()
{
  {
    LatDataT<ComplexD> ld;
    ld.init();
    expect("LatDataT default mem type", ld.res.get_mem_type() == MemType::Cpu);
    const DataView view = ld.view();
    expect("LatDataT default view dtype", view.dtype == DataType::ComplexD);
    expect("LatDataT default view itemsize", view.itemsize == 16);
    expect("LatDataT default view count", view.element_count == 1);
  }
  {
    LatDataT<ComplexD> ld;
    ld.init();
    ld.res.set_mem_type(MemType::Acc);
    expect("LatDataT explicit Acc preserved",
           ld.res.get_mem_type() == MemType::Acc);
    const std::string expected =
        "ValueError: DataView: memory type must be Cpu or Both; got acc";
    expect_throw<std::invalid_argument>(
        "LatDataT Acc view rejected", [&] { (void)ld.view(); }, expected);
    const LatDataT<ComplexD>& cld = ld;
    expect_throw<std::invalid_argument>(
        "LatDataT Acc const view rejected", [&] { (void)cld.view(); },
        expected);
  }
  {
    LatDataT<ComplexD> ld;
    ld.res.resize(1, MemType::Both);
    ld.init();
    expect("LatDataT explicit Both preserved",
           ld.res.get_mem_type() == MemType::Both);
    const DataView view = ld.view();
    expect("LatDataT Both view allowed", view.dtype == DataType::ComplexD);
  }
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
  test_extended_dtype_helpers();
  test_lat_data_view_cpu_policy();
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
