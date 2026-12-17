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
// `shape()` and `strides()` are in elements and bytes respectively, matching
// the Python buffer-protocol layout.  A shape-() scalar has `ndim() == 0`,
// `element_count() == 1`, and empty shape/strides vectors.  Empty data has
// `data() == nullptr`, `data_mut() == nullptr`, and the shape's zero dimension
// is retained.
class API DataView
{
  DataType dtype_;
  const void* data_;
  void* data_mut_;
  std::size_t element_count_;
  std::size_t itemsize_;
  std::vector<Long> shape_;
  std::vector<Long> strides_;
  //
 public:
  // Default view: no data, `element_count() == 0`, `itemsize() == 0`.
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
  // mutating kernels on a non-empty view then throw std::logic_error.
  DataView(const void* data, const DataType dtype,
           const std::vector<Long>& shape);
  //
  DataView(void* data, const DataType dtype, const std::vector<Long>& shape);
  //
  DataType dtype() const noexcept { return dtype_; }
  //
  const void* data() const noexcept { return data_; }
  //
  void* data_mut() noexcept { return data_mut_; }
  //
  std::size_t element_count() const noexcept { return element_count_; }
  //
  std::size_t size() const noexcept { return element_count_; }
  //
  std::size_t itemsize() const noexcept { return itemsize_; }
  //
  Int ndim() const noexcept { return static_cast<Int>(shape_.size()); }
  //
  // Throws std::out_of_range for an axis outside [0, ndim()).
  Long dim(const Int axis) const;
  //
  // Throws std::out_of_range for an axis outside [0, ndim()).
  Long stride(const Int axis) const;
  //
  const std::vector<Long>& shape() const noexcept { return shape_; }
  //
  const std::vector<Long>& strides() const noexcept { return strides_; }
  //
  // In-place kernels used by the Cython LatData binding.  Integer arithmetic
  // uses ordinary C++ Int/Long operations; overflow behavior follows standard
  // C++ (signed overflow is undefined behavior) and is not pinned or wrapped.
  // They never replace metadata and never use the C++ `LatDataT` `is_zero`
  // short-cut.  A const-only view's
  // `data_mut()` is null, so the mutating kernels throw std::logic_error
  // instead of writing through a null pointer on a non-empty view.  For
  // non-empty views, add/sub throw std::invalid_argument for mismatched
  // dtype/shape or a null source; the mul_* kernels throw std::logic_error
  // for a dtype outside their family.
  void zero_in_place();
  //
  void add_in_place(const DataView& other);
  //
  void sub_in_place(const DataView& other);
  //
  void neg_in_place();
  //
  // Scalar multiplication: integer dtypes use ordinary C++ Int/Long
  // multiplication (no wraparound guarantee), real dtypes use double (cast to
  // RealF), and complex dtypes use double real/imag (cast to ComplexF).
  void mul_in_place_int(const Long factor);
  //
  void mul_in_place_real(const double factor);
  //
  void mul_in_place_complex(const double real, const double imag);
};

}  // namespace qlat
