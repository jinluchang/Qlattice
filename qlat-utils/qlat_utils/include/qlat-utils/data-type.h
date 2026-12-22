#pragma once

#include <qlat-utils/complex.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/types.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

namespace qlat
{  //

// General element/data type selector and the six LatData element-type trait
// specializations (the IsBasicLatDataType primary lives in type-traits.h).
// This header is independent of LatData and self-contained; it includes
// complex.h so the six element-tag aliases are visible and types.h so the
// IsBasicDataType specializations used by the ElementaryType aliases are
// visible.
enum class DataType : std::uint32_t {
  None = 0,
  ComplexD = 1,
  RealD = 2,
  ComplexF = 3,
  RealF = 4,
  Long = 5,
  Int = 6,
  ColorMatrix = 7,
  WilsonMatrix = 8,
  NonRelWilsonMatrix = 9,
  IsospinMatrix = 10,
  SpinMatrix = 11,
  WilsonVector = 12,
  Char = 13,
  Coordinate = 14,
  CoordinateD = 15,
};

static_assert(
    std::is_same_v<std::underlying_type<DataType>::type, std::uint32_t>,
    "DataType must have std::uint32_t as its underlying type.");

static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6 &&
                  static_cast<std::uint32_t>(DataType::ColorMatrix) == 7 &&
                  static_cast<std::uint32_t>(DataType::WilsonMatrix) == 8 &&
                  static_cast<std::uint32_t>(DataType::NonRelWilsonMatrix) ==
                      9 &&
                  static_cast<std::uint32_t>(DataType::IsospinMatrix) == 10 &&
                  static_cast<std::uint32_t>(DataType::SpinMatrix) == 11 &&
                  static_cast<std::uint32_t>(DataType::WilsonVector) == 12 &&
                  static_cast<std::uint32_t>(DataType::Char) == 13 &&
                  static_cast<std::uint32_t>(DataType::Coordinate) == 14 &&
                  static_cast<std::uint32_t>(DataType::CoordinateD) == 15,
              "DataType member values must stay stable.");

static_assert(static_cast<std::uint32_t>(DataType::None) == 0,
              "DataType::None must be the invalid/absent sentinel.");

template <>
struct IsBasicLatDataType<ComplexD> {
  static constexpr bool value = true;
  static constexpr bool is_complex = true;
  static constexpr DataType dtype = DataType::ComplexD;
  using ElementaryType = typename IsBasicDataType<ComplexD>::ElementaryType;
  static std::string get_type_name() { return "ComplexD"; }
};

template <>
struct IsBasicLatDataType<RealD> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::RealD;
  using ElementaryType = typename IsBasicDataType<RealD>::ElementaryType;
  static std::string get_type_name() { return "RealD"; }
};

template <>
struct IsBasicLatDataType<ComplexF> {
  static constexpr bool value = true;
  static constexpr bool is_complex = true;
  static constexpr DataType dtype = DataType::ComplexF;
  using ElementaryType = typename IsBasicDataType<ComplexF>::ElementaryType;
  static std::string get_type_name() { return "ComplexF"; }
};

template <>
struct IsBasicLatDataType<RealF> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::RealF;
  using ElementaryType = typename IsBasicDataType<RealF>::ElementaryType;
  static std::string get_type_name() { return "RealF"; }
};

template <>
struct IsBasicLatDataType<Long> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::Long;
  using ElementaryType = typename IsBasicDataType<Long>::ElementaryType;
  static std::string get_type_name() { return "Long"; }
};

template <>
struct IsBasicLatDataType<Int> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::Int;
  using ElementaryType = typename IsBasicDataType<Int>::ElementaryType;
  static std::string get_type_name() { return "Int"; }
};

#define QLAT_BASIC_FIELD_TYPE(M, NAME)                                  \
  template <>                                                           \
  struct IsBasicFieldType<M> {                                          \
    static constexpr bool value = true;                                 \
    static constexpr bool is_complex = IsBasicDataType<M>::is_complex;  \
    static constexpr DataType dtype = DataType::NAME;                   \
    using ElementaryType = typename IsBasicDataType<M>::ElementaryType; \
    static std::string get_type_name() { return #NAME; }                \
  }

QLAT_BASIC_FIELD_TYPE(ColorMatrix, ColorMatrix);
QLAT_BASIC_FIELD_TYPE(WilsonMatrix, WilsonMatrix);
QLAT_BASIC_FIELD_TYPE(NonRelWilsonMatrix, NonRelWilsonMatrix);
QLAT_BASIC_FIELD_TYPE(IsospinMatrix, IsospinMatrix);
QLAT_BASIC_FIELD_TYPE(SpinMatrix, SpinMatrix);
QLAT_BASIC_FIELD_TYPE(WilsonVector, WilsonVector);
QLAT_BASIC_FIELD_TYPE(ComplexD, ComplexD);
QLAT_BASIC_FIELD_TYPE(ComplexF, ComplexF);
QLAT_BASIC_FIELD_TYPE(RealD, RealD);
QLAT_BASIC_FIELD_TYPE(RealF, RealF);
QLAT_BASIC_FIELD_TYPE(Long, Long);
QLAT_BASIC_FIELD_TYPE(Int, Int);
QLAT_BASIC_FIELD_TYPE(Char, Char);
QLAT_BASIC_FIELD_TYPE(Coordinate, Coordinate);
QLAT_BASIC_FIELD_TYPE(CoordinateD, CoordinateD);

// Internal compatibility for raw array field elements used by qlat (for
// example FieldM<array<RealD, 8>, 1> in flowed-hmc.cpp).  These are not public
// DataType values; the trait only keeps the container instantiations valid.
template <typename M, std::size_t N>
struct IsBasicFieldType<array<M, N>> {
  static constexpr bool value = IsDataValueType<M>::value;
  static constexpr bool is_complex = IsDataValueType<M>::is_complex;
  static constexpr DataType dtype = DataType::None;
  using ElementaryType = typename IsBasicDataType<M>::ElementaryType;
  static std::string get_type_name() { return "array"; }
};

// Internal container compatibility types.  These are instantiated by existing
// qlat code (AdjointColorMatrix forces in flowed-hmc.cpp; uint8_t storage in
// compressed-eigen-io.h) but are not part of the public DataType/type-erased
// field element set; they therefore carry DataType::None.
template <>
struct IsBasicFieldType<AdjointColorMatrix> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::None;
  using ElementaryType = RealD;
  static std::string get_type_name() { return "AdjointColorMatrix"; }
};

template <>
struct IsBasicFieldType<uint8_t> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::None;
  using ElementaryType = uint8_t;
  static std::string get_type_name() { return "UInt8t"; }
};

// Single-precision matrix/vector variants are not part of the public DataType
// set (Python exposes the double-precision ColorMatrix/WilsonMatrix/...
// types), but qlat's templated field wrappers (GaugeFieldT<float>,
// Propagator4dT<float>, FermionField4dT<float>) instantiate FieldT for them.
#define QLAT_INTERNAL_FLOAT_FIELD_TYPE(M, NAME)                         \
  template <>                                                           \
  struct IsBasicFieldType<M> {                                          \
    static constexpr bool value = true;                                 \
    static constexpr bool is_complex = IsBasicDataType<M>::is_complex;  \
    static constexpr DataType dtype = DataType::None;                   \
    using ElementaryType = typename IsBasicDataType<M>::ElementaryType; \
    static std::string get_type_name() { return NAME; }                 \
  }

QLAT_INTERNAL_FLOAT_FIELD_TYPE(ColorMatrixF, "ColorMatrixF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(WilsonMatrixF, "WilsonMatrixF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(NonRelWilsonMatrixF, "NonRelWilsonMatrixF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(IsospinMatrixF, "IsospinMatrixF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(SpinMatrixF, "SpinMatrixF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(WilsonVectorF, "WilsonVectorF");
QLAT_INTERNAL_FLOAT_FIELD_TYPE(AdjointColorMatrixF, "AdjointColorMatrixF");

#undef QLAT_INTERNAL_FLOAT_FIELD_TYPE

#undef QLAT_BASIC_FIELD_TYPE

// DataType validity/name/conversion and cast predicates.  None (0) is an
// invalid/absent sentinel: it is never valid payload and dtype_name() rejects
// it.  dtype_from_name() returns None for an unknown name.
//
// `is_valid_dtype` accepts every DataType enum value used by Field /
// SelectedField / SelectedPoints / DataView; `is_lat_data_dtype` accepts only
// the six scalar LatData payload dtypes.  LatData validation uses
// `is_lat_data_dtype`; DataView uses `is_valid_dtype`.
API bool is_valid_dtype(const DataType dtype) noexcept;
//
API bool is_lat_data_dtype(const DataType dtype) noexcept;
//
API bool dtype_is_complex(const DataType dtype) noexcept;
//
API bool dtype_is_integer(const DataType dtype) noexcept;
//
API std::string dtype_name(const DataType dtype);
//
API DataType dtype_from_name(const std::string& name) noexcept;
//
// Leaf element metadata for the Python buffer protocol / DataView layout.
// `dtype_itemsize` is the leaf item size (e.g. sizeof(ComplexD) for
// ColorMatrix), `dtype_format` the leaf struct format, `dtype_shape` the
// component shape appended after the logical field shape, and
// `dtype_byte_size` the total bytes per logical element.
API std::size_t dtype_itemsize(const DataType dtype) noexcept;
//
API std::string dtype_format(const DataType dtype);
//
API std::vector<Long> dtype_shape(const DataType dtype);
//
API std::size_t dtype_byte_size(const DataType dtype) noexcept;
//
API bool can_cast(const DataType from, const DataType to,
                  const bool is_unsafe) noexcept;

}  // namespace qlat
