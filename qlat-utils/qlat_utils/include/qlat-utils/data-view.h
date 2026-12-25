#pragma once

#include <qlat-utils/data-type.h>
#include <qlat-utils/qacc.h>
#include <qlat-utils/show.h>

#include <cstddef>
#include <string>
#include <vector>

namespace qlat
{  //

// Non-owning, runtime-typed view of a contiguous row-major data buffer.
//
// `DataView` carries no owner and no lifetime guard: the caller must keep the
// owning `LatData` (or another buffer owner) alive while the view is used.
// The Python buffer protocol keeps that guard in Cython's `Buffer` helper.
//
// The public fields are plain data: `shape` is the full Python buffer shape
// (the supplied logical shape followed by the dtype's component shape) and
// `strides` is in bytes.  A scalar dtype with shape-() has `element_count ==
// 1` and empty shape/strides vectors.  Empty data has
// `data == nullptr`, `data_mut == nullptr`, and the shape's zero dimension
// is retained.  `data` is the const pointer and `data_mut` is null for a
// const-only view (in particular `LatData::view() const`) and non-null for a
// mutable view.
//
// `format` is the derived Python buffer-protocol leaf format of `dtype`.
//
// The validating constructors derive `itemsize`, `element_count` and
// `strides` and check the dtype/shape limits.  Direct writes to the public
// fields bypass validation; treat the fields as read-only after construction.
struct API DataView {
  DataType dtype;
  const void* data;
  void* data_mut;
  std::size_t element_count;
  std::size_t itemsize;
  std::vector<Long> shape;
  std::vector<Long> strides;
  std::string format;
  //
  // Default view: no data, `element_count == 0`, `itemsize == 0`.
  DataView() noexcept;
  //
  // Const and mutable raw-pointer constructors.  `shape_` is the logical
  // element shape; the dtype's component shape is appended to form the full
  // buffer shape.  `itemsize`, `format`, `element_count` and byte strides are
  // derived from the dtype and full shape.  The constructors validate the
  // dtype and shape against the LatData metadata limits and throw
  // std::invalid_argument when `dtype` is not a valid DataType, the full
  // shape exceeds 32 dimensions, a dimension is negative or greater than
  // 2^31-1, or the shape product overflows signed `Long` (a zero dimension
  // encountered before overflow makes the product zero).  A null data
  // pointer is allowed; the const-only constructor leaves `data_mut ==
  // nullptr`.
  DataView(const void* data, const DataType dtype,
           const std::vector<Long>& shape_);
  //
  DataView(void* data, const DataType dtype, const std::vector<Long>& shape_);
};

// DataView is only available for CPU-accessible memory.  `MemType::Cpu`,
// `MemType::Both` (via its CPU side) and legacy compatibility `MemType::Uvm`
// are accepted; `Acc`, `Comm`, `CommAcc` and invalid types throw a tagged
// std::invalid_argument "ValueError: DataView: ...".
API void check_dataview_mem_type(const MemType mem_type);

}  // namespace qlat
