#include <qlat-utils/data-view.h>
#include <qlat-utils/lat-data-func.h>

#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "lat-data-internal.h"

namespace qlat
{  //

namespace
{  //

std::size_t dtype_itemsize(const DataType dtype)
{
  switch (dtype) {
    case DataType::ComplexD:
      return sizeof(ComplexD);
    case DataType::RealD:
      return sizeof(RealD);
    case DataType::ComplexF:
      return sizeof(ComplexF);
    case DataType::RealF:
      return sizeof(RealF);
    case DataType::Int:
      return sizeof(Int);
    case DataType::Long:
      return sizeof(Long);
    default:
      return 0;
  }
}

void validate_dtype(const DataType dtype)
{
  if (dtype_itemsize(dtype) == 0) {
    throw std::invalid_argument("ValueError: DataView: invalid dtype");
  }
}

void validate_shape(const std::vector<Long>& shape)
{
  if ((Long)shape.size() > LATDATA_MAX_NDIM) {
    throw std::invalid_argument(
        "ValueError: DataView: shape ndim exceeds the LatData limit of 32");
  }
  Long count = 1;
  for (const Long n : shape) {
    if (n < 0) {
      throw std::invalid_argument(
          "ValueError: DataView: dimension size is negative");
    }
    if (n > LATDATA_MAX_DIM_SIZE) {
      throw std::invalid_argument(
          "ValueError: DataView: dimension size exceeds the LatData limit of "
          "2^31-1");
    }
    if (n == 0) {
      count = 0;
    } else if (count != 0) {
      if (count > std::numeric_limits<Long>::max() / n) {
        throw std::invalid_argument(
            "ValueError: DataView: shape product overflows signed Long");
      }
      count *= n;
    }
  }
}

std::size_t shape_count(const std::vector<Long>& shape)
{
  std::size_t count = 1;
  for (const Long n : shape) {
    if (n <= 0) {
      return 0;
    }
    const std::uint64_t un = static_cast<std::uint64_t>(n);
    if (count > (std::numeric_limits<std::size_t>::max() / un)) {
      return std::numeric_limits<std::size_t>::max();
    }
    count *= static_cast<std::size_t>(un);
  }
  return count;
}

std::vector<Long> shape_strides(const std::vector<Long>& shape,
                                const std::size_t itemsize)
{
  std::vector<Long> strides(shape.size(), 0);
  Long stride = static_cast<Long>(itemsize);
  const Long max = std::numeric_limits<Long>::max();
  for (std::size_t i = shape.size(); i-- > 0;) {
    strides[i] = stride;
    const Long n = shape[i];
    if (n <= 0) {
      stride = 0;
    } else if (stride > max / n) {
      stride = max;
    } else {
      stride *= n;
    }
  }
  return strides;
}

}  // namespace

DataView::DataView() noexcept
    : dtype(DataType::ComplexD),
      data(nullptr),
      data_mut(nullptr),
      element_count(0),
      itemsize(0),
      shape(),
      strides()
{
}

DataView::DataView(const void* data, const DataType dtype,
                   const std::vector<Long>& shape_)
    : dtype(dtype),
      data(data),
      data_mut(nullptr),
      element_count(shape_count(shape_)),
      itemsize(dtype_itemsize(dtype)),
      shape(shape_),
      strides(shape_strides(shape_, itemsize))
{
  validate_dtype(dtype);
  validate_shape(shape_);
}

DataView::DataView(void* data, const DataType dtype,
                   const std::vector<Long>& shape_)
    : dtype(dtype),
      data(data),
      data_mut(data),
      element_count(shape_count(shape_)),
      itemsize(dtype_itemsize(dtype)),
      shape(shape_),
      strides(shape_strides(shape_, itemsize))
{
  validate_dtype(dtype);
  validate_shape(shape_);
}

DataView LatData::view()
{
  std::vector<Long> shape;
  const LatInfo& info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data);
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  void* p = std::visit(
      [](auto& x) -> void* {
        return x.res.empty() ? nullptr : static_cast<void*>(x.res.data());
      },
      data);
  return DataView(p, dtype, shape);
}

DataView LatData::view() const
{
  std::vector<Long> shape;
  const LatInfo& info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data);
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  const void* p = std::visit(
      [](const auto& x) -> const void* {
        return x.res.empty() ? nullptr : static_cast<const void*>(x.res.data());
      },
      data);
  return DataView(p, dtype, shape);
}

void LatData::set_info_in_place(const LatInfo& info)
{
  const std::string error_message = check_consistency(info, dtype);
  if (not error_message.empty()) {
    detail::throw_runtime(
        LatDataErrorKind::InvalidMetadata,
        "LatData::set_info_in_place: invalid metadata: " + error_message + ".");
  }
  const LatInfo& old_info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data);
  if (old_info.size() != info.size()) {
    detail::throw_runtime(
        LatDataErrorKind::InvalidMetadata,
        "LatData::set_info_in_place: changing the number of dimensions is "
        "not view-safe.");
  }
  for (std::size_t i = 0; i < old_info.size(); ++i) {
    if (old_info[i].size != info[i].size) {
      detail::throw_runtime(
          LatDataErrorKind::InvalidMetadata,
          "LatData::set_info_in_place: changing dimension sizes is not "
          "view-safe.");
    }
  }
  const std::uint64_t expected =
      static_cast<std::uint64_t>(lat_info_size(info));
  const std::uint64_t actual = std::visit(
      [](const auto& x) -> std::uint64_t {
        return static_cast<std::uint64_t>(x.res.size());
      },
      data);
  if (expected != actual) {
    detail::throw_runtime(
        LatDataErrorKind::InvalidState,
        "LatData::set_info_in_place: metadata element count does not match "
        "the payload.");
  }
  std::visit([&info](auto& x) { x.info = info; }, data);
}

}  // namespace qlat
