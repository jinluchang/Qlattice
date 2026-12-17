#pragma once

#include <cstdint>
#include <type_traits>

namespace qlat
{  //

// General element/data type selector.  This header deliberately depends on no
// other qlat header: it is the seed for a future qlat-wide type system.
enum class DataType : std::uint32_t {
  ComplexD = 1,
  RealD = 2,
  ComplexF = 3,
  RealF = 4,
  Long = 5,
  Int = 6,
};

static_assert(
    std::is_same<std::underlying_type<DataType>::type, std::uint32_t>::value,
    "DataType must have std::uint32_t as its underlying type.");

static_assert(static_cast<std::uint32_t>(DataType::ComplexD) == 1 &&
                  static_cast<std::uint32_t>(DataType::RealD) == 2 &&
                  static_cast<std::uint32_t>(DataType::ComplexF) == 3 &&
                  static_cast<std::uint32_t>(DataType::RealF) == 4 &&
                  static_cast<std::uint32_t>(DataType::Long) == 5 &&
                  static_cast<std::uint32_t>(DataType::Int) == 6,
              "DataType member values must stay stable.");

}  // namespace qlat
