#pragma once

#include <qlat-utils/complex.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/types.h>

#include <cstdint>
#include <string>
#include <type_traits>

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
};

static_assert(
    std::is_same_v<std::underlying_type<DataType>::type, std::uint32_t>,
    "DataType must have std::uint32_t as its underlying type.");

static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6,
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

// DataType validity/name/conversion and cast predicates.  None (0) is an
// invalid/absent sentinel: it is never valid payload and dtype_name() rejects
// it.  dtype_from_name() returns None for an unknown name.
API bool is_valid_dtype(const DataType dtype) noexcept;
//
API bool dtype_is_complex(const DataType dtype) noexcept;
//
API bool dtype_is_integer(const DataType dtype) noexcept;
//
API std::string dtype_name(const DataType dtype);
//
API DataType dtype_from_name(const std::string& name) noexcept;
//
API bool can_cast(const DataType from, const DataType to,
                  const bool is_unsafe) noexcept;

}  // namespace qlat
