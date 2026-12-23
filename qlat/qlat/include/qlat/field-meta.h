#pragma once

#include <qlat-utils/data-type.h>
#include <qlat-utils/show.h>
#include <qlat-utils/types.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace qlat
{  //

// Canonical field element type tuple.  Every qlat field handle element type is
// generated from this one list.  `DataType::None` is never a valid element
// type and is intentionally absent.
#define QLAT_FIELD_TUPLE_SEP_NONE
#define QLAT_FIELD_TUPLE_SEP_COMMA ,
#define QLAT_FIELD_ELEM_TYPE_TUPLE(X, SEP) \
  X(RealD)                                 \
  SEP X(RealF)                             \
  SEP X(ComplexD)                          \
  SEP X(ComplexF)                          \
  SEP X(Long)                              \
  SEP X(Int)                               \
  SEP X(Char)                              \
  SEP X(CoordinateD)                       \
  SEP X(Coordinate)                        \
  SEP X(ColorMatrix)                       \
  SEP X(ColorMatrixF)                      \
  SEP X(AdjointColorMatrix)                \
  SEP X(AdjointColorMatrixF)               \
  SEP X(WilsonMatrix)                      \
  SEP X(WilsonMatrixF)                     \
  SEP X(NonRelWilsonMatrix)                \
  SEP X(NonRelWilsonMatrixF)               \
  SEP X(IsospinMatrix)                     \
  SEP X(IsospinMatrixF)                    \
  SEP X(SpinMatrix)                        \
  SEP X(SpinMatrixF)                       \
  SEP X(WilsonVector)                      \
  SEP X(WilsonVectorF)

// Single canonical field-element -> LatData base-dtype mapping for all 23
// canonical field element types.  `X(FIELD, BASE)` supplies the field element
// type and the LatData base dtype used to serialize/round-trip it.  The
// LatData base dtype is always one of the seven scalar payload dtypes; every
// field type uses the generic mapping m=multiplicity, v=sizeof(FIELD)/
// itemsize(BASE) (so Coordinate/CoordinateD have shape m=mult, v=4).
#define QLAT_FIELD_LAT_DATA_TYPE_TUPLE(X, SEP) \
  X(RealD, RealD)                              \
  SEP X(RealF, RealF)                          \
  SEP X(ComplexD, ComplexD)                    \
  SEP X(ComplexF, ComplexF)                    \
  SEP X(Long, Long)                            \
  SEP X(Int, Int)                              \
  SEP X(Char, Char)                            \
  SEP X(CoordinateD, RealD)                    \
  SEP X(Coordinate, Int)                       \
  SEP X(ColorMatrix, ComplexD)                 \
  SEP X(ColorMatrixF, ComplexF)                \
  SEP X(AdjointColorMatrix, RealD)             \
  SEP X(AdjointColorMatrixF, RealF)            \
  SEP X(WilsonMatrix, ComplexD)                \
  SEP X(WilsonMatrixF, ComplexF)               \
  SEP X(NonRelWilsonMatrix, ComplexD)          \
  SEP X(NonRelWilsonMatrixF, ComplexF)         \
  SEP X(IsospinMatrix, ComplexD)               \
  SEP X(IsospinMatrixF, ComplexF)              \
  SEP X(SpinMatrix, ComplexD)                  \
  SEP X(SpinMatrixF, ComplexF)                 \
  SEP X(WilsonVector, ComplexD)                \
  SEP X(WilsonVectorF, ComplexF)

// Single qlat metadata/capability description per canonical field element
// type.  The leaf name/complexity/integer/shape/itemsize/byte-size values come
// from qlat-utils dtype_* metadata; this table only adds field-level facts.
struct API FieldElemTypeInfo {
  DataType dtype = DataType::None;
  std::string name;
  bool is_complex = false;
  bool is_integer = false;
  bool is_coordinate = false;
  bool is_arithmetic = false;
  bool supports_lat_data = false;
  bool supports_sqrt = false;
  bool supports_glb_max_min = false;
  bool supports_precision_io = false;
  std::size_t sizeof_m = 0;
  std::size_t itemsize = 0;
  std::size_t byte_size = 0;
  std::size_t storage_word_size = 0;
  DataType lat_data_dtype = DataType::None;
  std::size_t lat_data_m_factor = 1;
  DataType data_sig_view_dtype = DataType::None;
  std::vector<Long> shape;
};

API const FieldElemTypeInfo& field_elem_type_info(const DataType elem_type);

API bool is_valid_field_elem_type(const DataType elem_type) noexcept;

API std::string field_elem_type_name(const DataType elem_type);

API DataType
field_elem_type_from_name(const std::string& elem_type_name) noexcept;

// Scalar LatData dtype for a field element type: the seven scalar types map
// to themselves, the matrix/vector composite types map to their scalar complex
// dtype, Char maps to LatData Char, Coordinate maps to Int, and CoordinateD
// maps to RealD.
API DataType field_elem_type_data_type(const DataType elem_type) noexcept;

// Element dtype used for the deterministic get_data_sig transform.  This is
// the only C++ helper for get_data_sig; weights/sums/RNG stay in Python.
API DataType field_data_sig_view_dtype(const DataType elem_type);

}  // namespace qlat
