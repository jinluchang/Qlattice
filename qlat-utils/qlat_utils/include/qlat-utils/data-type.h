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

// General element/data type selector and the seven LatData element-type trait
// specializations (the IsBasicLatDataType primary lives in type-traits.h).
// This header is independent of LatData and self-contained; it includes
// complex.h so the element-tag aliases are visible and types.h so the
// IsBasicDataType specializations used by the ElementaryType aliases are
// visible.
// Canonical DataType name list and ordering.  This macro is the single source
// of truth for the C++ enum order; names/metadata are authoritative, while the
// numeric enum values are internal ordering only and are NOT a format/API code.
// Keep this list append-only for internal/ABI stability; None is always the
// first member and is the semantic invalid/absent sentinel.
#define QLAT_DATA_TYPE_SEP_NONE
#define QLAT_DATA_TYPE_TUPLE(X, SEP) \
  X(RealD)                           \
  SEP X(RealF)                       \
  SEP X(ComplexD)                    \
  SEP X(ComplexF)                    \
  SEP X(Long)                        \
  SEP X(Int)                         \
  SEP X(Char)                        \
  SEP X(CoordinateD)                 \
  SEP X(Coordinate)                  \
  SEP X(ColorMatrix)                 \
  SEP X(ColorMatrixF)                \
  SEP X(AdjointColorMatrix)          \
  SEP X(AdjointColorMatrixF)         \
  SEP X(WilsonMatrix)                \
  SEP X(WilsonMatrixF)               \
  SEP X(NonRelWilsonMatrix)          \
  SEP X(NonRelWilsonMatrixF)         \
  SEP X(IsospinMatrix)               \
  SEP X(IsospinMatrixF)              \
  SEP X(SpinMatrix)                  \
  SEP X(SpinMatrixF)                 \
  SEP X(WilsonVector)                \
  SEP X(WilsonVectorF)

#define QLAT_DATA_TYPE_ENUM_MEMBER(NAME) NAME,
enum class DataType : std::uint32_t {
  None,
  QLAT_DATA_TYPE_TUPLE(QLAT_DATA_TYPE_ENUM_MEMBER, QLAT_DATA_TYPE_SEP_NONE)
};
#undef QLAT_DATA_TYPE_ENUM_MEMBER

#define QLAT_BASIC_LAT_DATA_TYPE(M, NAME)                               \
  template <>                                                           \
  struct IsBasicLatDataType<M> {                                        \
    static constexpr bool value = true;                                 \
    static constexpr bool is_complex = IsBasicDataType<M>::is_complex;  \
    static constexpr DataType dtype = DataType::NAME;                   \
    using ElementaryType = typename IsBasicDataType<M>::ElementaryType; \
    static std::string get_type_name() { return #NAME; }                \
  }

QLAT_BASIC_LAT_DATA_TYPE(RealD, RealD);
QLAT_BASIC_LAT_DATA_TYPE(RealF, RealF);
QLAT_BASIC_LAT_DATA_TYPE(ComplexD, ComplexD);
QLAT_BASIC_LAT_DATA_TYPE(ComplexF, ComplexF);
QLAT_BASIC_LAT_DATA_TYPE(Long, Long);
QLAT_BASIC_LAT_DATA_TYPE(Int, Int);
QLAT_BASIC_LAT_DATA_TYPE(Char, Char);

#define QLAT_BASIC_FIELD_TYPE(M, NAME)                                  \
  template <>                                                           \
  struct IsBasicFieldType<M> {                                          \
    static constexpr bool value = true;                                 \
    static constexpr bool is_complex = IsBasicDataType<M>::is_complex;  \
    static constexpr DataType dtype = DataType::NAME;                   \
    using ElementaryType = typename IsBasicDataType<M>::ElementaryType; \
    static std::string get_type_name() { return #NAME; }                \
  }

#define QLAT_BASIC_FIELD_TYPE_MEMBER(NAME) QLAT_BASIC_FIELD_TYPE(NAME, NAME);
QLAT_DATA_TYPE_TUPLE(QLAT_BASIC_FIELD_TYPE_MEMBER, QLAT_DATA_TYPE_SEP_NONE)
#undef QLAT_BASIC_FIELD_TYPE_MEMBER
#undef QLAT_BASIC_FIELD_TYPE
#undef QLAT_BASIC_LAT_DATA_TYPE

// DataType validity/name/conversion and cast predicates.  None is an
// invalid/absent sentinel: it is never valid payload and dtype_name() rejects
// it.  dtype_from_name() returns None for an unknown name.
//
// `is_valid_dtype` accepts every DataType enum value used by Field /
// SelectedField / SelectedPoints / DataView; `is_lat_data_dtype` accepts only
// the seven scalar LatData payload dtypes.  LatData validation uses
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
