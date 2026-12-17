#pragma once

#include <qlat-utils/data-type.h>
#include <qlat-utils/show.h>

#include <cstddef>
#include <vector>

namespace qlat
{  //

// Non-owning, runtime-typed view of a contiguous row-major data buffer.
//
// `DataView` carries no owner and no lifetime guard: the caller must keep the
// owning `LatData` (or another buffer owner) alive while the view is used.
// The Python buffer protocol keeps that guard in Cython's `Buffer` helper.
//
// The public fields are plain data: `shape` is in elements and `strides` in
// bytes, matching the Python buffer-protocol layout.  A shape-() scalar has
// `element_count == 1` and empty shape/strides vectors.  Empty data has
// `data == nullptr`, `data_mut == nullptr`, and the shape's zero dimension
// is retained.  `data` is the const pointer and `data_mut` is null for a
// const-only view (in particular `LatData::view() const`) and non-null for a
// mutable view.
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
  //
  // Default view: no data, `element_count == 0`, `itemsize == 0`.
  DataView() noexcept;
  //
  // Const and mutable raw-pointer constructors.  `itemsize` and the byte
  // strides are derived from the dtype and shape.  The constructors validate
  // the shape against the LatData metadata limits and throw
  // std::invalid_argument when `dtype` is not one of the six supported
  // dtypes, `shape.size()` exceeds 32, a dimension is negative or greater
  // than 2^31-1, or the shape product overflows signed `Long` under the
  // LatData metadata validation rules (a zero dimension encountered before
  // overflow makes the product zero).  A null data pointer is allowed; the
  // const-only constructor leaves `data_mut == nullptr`.
  DataView(const void* data, const DataType dtype,
           const std::vector<Long>& shape_);
  //
  DataView(void* data, const DataType dtype, const std::vector<Long>& shape_);
};

}  // namespace qlat
