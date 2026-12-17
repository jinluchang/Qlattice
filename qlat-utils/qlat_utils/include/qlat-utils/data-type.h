#pragma once

#include <qlat-utils/complex.h>
#include <qlat-utils/type-traits.h>

#include <cstdint>
#include <type_traits>

namespace qlat
{  //

// General element/data type selector and the independent element-to-DataType
// mapping.  This header is independent of LatData and self-contained; it
// includes complex.h so the six element-tag aliases are visible.
enum class DataType : std::uint32_t {
  ComplexD = 1,
  RealD = 2,
  ComplexF = 3,
  RealF = 4,
  Long = 5,
  Int = 6,
};

static_assert(
    qlat::is_same<std::underlying_type<DataType>::type, std::uint32_t>(),
    "DataType must have std::uint32_t as its underlying type.");

static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6,
              "DataType member values must stay stable.");

template <typename T>
constexpr bool is_supported_element_by_lat_data() noexcept
{
  return std::is_same_v<T, ComplexD> || std::is_same_v<T, RealD> ||
         std::is_same_v<T, ComplexF> || std::is_same_v<T, RealF> ||
         std::is_same_v<T, Long> || std::is_same_v<T, Int>;
}

template <typename T>
constexpr DataType element_to_data_type() noexcept
{
  if constexpr (std::is_same_v<T, ComplexD>) {
    return DataType::ComplexD;
  } else if constexpr (std::is_same_v<T, RealD>) {
    return DataType::RealD;
  } else if constexpr (std::is_same_v<T, ComplexF>) {
    return DataType::ComplexF;
  } else if constexpr (std::is_same_v<T, RealF>) {
    return DataType::RealF;
  } else if constexpr (std::is_same_v<T, Long>) {
    return DataType::Long;
  } else if constexpr (std::is_same_v<T, Int>) {
    return DataType::Int;
  } else {
    static_assert(is_supported_element_by_lat_data<T>(),
                  "element_to_data_type<T> requires T to be ComplexD, RealD, "
                  "ComplexF, RealF, Long, or Int");
    return DataType::ComplexD;
  }
}

}  // namespace qlat
