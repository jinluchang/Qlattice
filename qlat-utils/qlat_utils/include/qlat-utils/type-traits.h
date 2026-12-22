#pragma once

#include <qlat-utils/qacc.h>

#include <cstdint>
#include <string>
#include <type_traits>

// SFINAE guard macros and the generic primary type-trait structs.
#define QLAT_ENABLE_IF(X) std::enable_if_t<(X), bool> = true
#define QLAT_ENABLE_IF_ND(X) std::enable_if_t<(X), bool>

namespace qlat
{  //

enum class DataType : std::uint32_t;

template <typename M>
struct IsBasicDataType {
  static constexpr bool value = false;
  static constexpr bool is_complex = false;
  using ElementaryType = M;
  static const std::string get_type_name() { return "unknown_type"; }
};

template <typename M>
struct IsDataValueType {
  using DataType = M;
  using BasicDataType = DataType;
  using ElementaryType =
      typename IsBasicDataType<BasicDataType>::ElementaryType;
  static constexpr bool value = IsBasicDataType<BasicDataType>::value;
  static constexpr bool is_complex = IsBasicDataType<BasicDataType>::is_complex;
};

template <typename M>
struct IsDataVectorType {
  using DataType = typename IsDataValueType<M>::DataType;
  using BasicDataType = typename IsDataValueType<DataType>::BasicDataType;
  using ElementaryType = typename IsDataValueType<DataType>::ElementaryType;
  static constexpr bool value = IsDataValueType<DataType>::value;
};

template <typename M>
struct IsGetDataType {
  using DataType = typename IsDataVectorType<M>::DataType;
  using BasicDataType = typename IsDataValueType<DataType>::BasicDataType;
  using ElementaryType = typename IsDataValueType<DataType>::ElementaryType;
  static constexpr bool value = IsDataVectorType<M>::value;
};

template <typename M>
struct IsDataContainerType {
  static constexpr bool value = false;
  using ElementaryType = M;
  static const std::string get_type_name() { return "unknown_type"; }
};

template <typename M>
struct IsBasicLatDataType {
  static constexpr bool value = false;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType{};
  using ElementaryType = typename IsBasicDataType<M>::ElementaryType;
  static std::string get_type_name() { return "unknown_type"; }
};

template <typename M>
struct IsBasicFieldType {
  static constexpr bool value = false;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType{};
  using ElementaryType = typename IsBasicDataType<M>::ElementaryType;
  static std::string get_type_name() { return "unknown_type"; }
};

}  // namespace qlat
