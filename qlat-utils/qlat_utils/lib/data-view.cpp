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

void validate_dtype(const DataType dtype)
{
  if (not is_valid_dtype(dtype)) {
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

std::vector<Long> make_full_shape(const DataType dtype,
                                  const std::vector<Long>& logical_shape)
{
  validate_dtype(dtype);
  std::vector<Long> shape = logical_shape;
  const std::vector<Long> elem_shape = dtype_shape(dtype);
  shape.insert(shape.end(), elem_shape.begin(), elem_shape.end());
  validate_shape(shape);
  return shape;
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
      strides(),
      format()
{
}

DataView::DataView(const void* data, const DataType dtype,
                   const std::vector<Long>& shape_)
    : dtype(dtype),
      data(data),
      data_mut(nullptr),
      element_count(shape_count(make_full_shape(dtype, shape_))),
      itemsize(dtype_itemsize(dtype)),
      shape(make_full_shape(dtype, shape_)),
      strides(
          shape_strides(make_full_shape(dtype, shape_), dtype_itemsize(dtype))),
      format(dtype_format(dtype))
{
}

DataView::DataView(void* data, const DataType dtype,
                   const std::vector<Long>& shape_)
    : dtype(dtype),
      data(data),
      data_mut(data),
      element_count(shape_count(make_full_shape(dtype, shape_))),
      itemsize(dtype_itemsize(dtype)),
      shape(make_full_shape(dtype, shape_)),
      strides(
          shape_strides(make_full_shape(dtype, shape_), dtype_itemsize(dtype))),
      format(dtype_format(dtype))
{
}

void check_dataview_mem_type(const MemType mem_type)
{
  if (mem_type != MemType::Cpu and mem_type != MemType::Both and
      mem_type != MemType::Uvm) {
    throw std::invalid_argument(
        std::string("ValueError: DataView: memory type must be Cpu, Both or "
                    "Uvm; got ") +
        show(mem_type));
  }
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
        check_dataview_mem_type(x.res.get_mem_type());
        return x.res.size() == 0 ? nullptr : static_cast<void*>(x.res.data());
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
        check_dataview_mem_type(x.res.get_mem_type());
        return x.res.size() == 0 ? nullptr
                                 : static_cast<const void*>(x.res.data());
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
