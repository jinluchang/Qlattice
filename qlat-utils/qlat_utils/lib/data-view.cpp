#include <qlat-utils/lat-io.h>

#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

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
    throw std::invalid_argument("DataView: invalid dtype");
  }
}

void validate_shape(const std::vector<Long>& shape)
{
  if ((Long)shape.size() > LATDATA_MAX_NDIM) {
    throw std::invalid_argument(
        "DataView: shape ndim exceeds the LatData limit of 32");
  }
  Long count = 1;
  for (const Long n : shape) {
    if (n < 0) {
      throw std::invalid_argument("DataView: dimension size is negative");
    }
    if (n > LATDATA_MAX_DIM_SIZE) {
      throw std::invalid_argument(
          "DataView: dimension size exceeds the LatData limit of 2^31-1");
    }
    if (n == 0) {
      count = 0;
    } else if (count != 0) {
      if (count > std::numeric_limits<Long>::max() / n) {
        throw std::invalid_argument(
            "DataView: shape product overflows signed Long");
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

void require_mutable(DataView& view)
{
  if (view.element_count() != 0 and view.data_mut() == nullptr) {
    throw std::logic_error("DataView: mutable data is not available");
  }
}

template <class T>
void add_sub_typed(void* dst, const void* src, const std::size_t n,
                   const bool is_sub)
{
  T* d = static_cast<T*>(dst);
  const T* s = static_cast<const T*>(src);
  for (std::size_t i = 0; i < n; ++i) {
    if (is_sub) {
      d[i] -= s[i];
    } else {
      d[i] += s[i];
    }
  }
}

template <class T>
void neg_typed(void* data, const std::size_t n)
{
  T* p = static_cast<T*>(data);
  for (std::size_t i = 0; i < n; ++i) {
    p[i] = -p[i];
  }
}

template <class T>
void mul_int_typed(void* data, const std::size_t n, const Long factor)
{
  T* p = static_cast<T*>(data);
  for (std::size_t i = 0; i < n; ++i) {
    p[i] *= static_cast<T>(factor);
  }
}

template <class T>
void mul_real_typed(void* data, const std::size_t n, const double factor)
{
  T* p = static_cast<T*>(data);
  const T f = static_cast<T>(factor);
  for (std::size_t i = 0; i < n; ++i) {
    p[i] *= f;
  }
}

void mul_complex_typed_complexd(void* data, const std::size_t n,
                                const double real, const double imag)
{
  ComplexD* p = static_cast<ComplexD*>(data);
  const ComplexD f(real, imag);
  for (std::size_t i = 0; i < n; ++i) {
    p[i] *= f;
  }
}

void mul_complex_typed_complexf(void* data, const std::size_t n,
                                const double real, const double imag)
{
  ComplexF* p = static_cast<ComplexF*>(data);
  const ComplexF f(static_cast<RealF>(real), static_cast<RealF>(imag));
  for (std::size_t i = 0; i < n; ++i) {
    p[i] *= f;
  }
}

}  // namespace

DataView::DataView() noexcept
    : dtype_(DataType::ComplexD),
      data_(nullptr),
      data_mut_(nullptr),
      element_count_(0),
      itemsize_(0),
      shape_(),
      strides_()
{
}

DataView::DataView(const void* data, const DataType dtype,
                   const std::vector<Long>& shape)
    : dtype_(dtype),
      data_(data),
      data_mut_(nullptr),
      element_count_(shape_count(shape)),
      itemsize_(dtype_itemsize(dtype)),
      shape_(shape),
      strides_(shape_strides(shape, itemsize_))
{
  validate_dtype(dtype);
  validate_shape(shape);
}

DataView::DataView(void* data, const DataType dtype,
                   const std::vector<Long>& shape)
    : dtype_(dtype),
      data_(data),
      data_mut_(data),
      element_count_(shape_count(shape)),
      itemsize_(dtype_itemsize(dtype)),
      shape_(shape),
      strides_(shape_strides(shape, itemsize_))
{
  validate_dtype(dtype);
  validate_shape(shape);
}

Long DataView::dim(const Int axis) const
{
  if (axis < 0 or axis >= ndim()) {
    throw std::out_of_range("DataView::dim: axis out of range");
  }
  return shape_[static_cast<std::size_t>(axis)];
}

Long DataView::stride(const Int axis) const
{
  if (axis < 0 or axis >= ndim()) {
    throw std::out_of_range("DataView::stride: axis out of range");
  }
  return strides_[static_cast<std::size_t>(axis)];
}

void DataView::zero_in_place()
{
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  void* p = data_mut();
  if (p == nullptr) {
    throw std::logic_error("DataView::zero_in_place: no mutable data");
  }
  std::memset(p, 0, element_count_ * itemsize_);
}

void DataView::add_in_place(const DataView& other)
{
  if (dtype_ != other.dtype_ or shape_ != other.shape_ or
      element_count_ != other.element_count_) {
    throw std::invalid_argument("DataView::add_in_place: views do not match");
  }
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  if (other.data() == nullptr) {
    throw std::invalid_argument("DataView::add_in_place: source has no data");
  }
  void* dst = data_mut();
  const void* src = other.data();
  if (dst == nullptr) {
    throw std::logic_error("DataView::add_in_place: no mutable data");
  }
  switch (dtype_) {
    case DataType::ComplexD:
      add_sub_typed<ComplexD>(dst, src, element_count_, false);
      break;
    case DataType::RealD:
      add_sub_typed<RealD>(dst, src, element_count_, false);
      break;
    case DataType::ComplexF:
      add_sub_typed<ComplexF>(dst, src, element_count_, false);
      break;
    case DataType::RealF:
      add_sub_typed<RealF>(dst, src, element_count_, false);
      break;
    case DataType::Int:
      add_sub_typed<Int>(dst, src, element_count_, false);
      break;
    case DataType::Long:
      add_sub_typed<Long>(dst, src, element_count_, false);
      break;
    default:
      throw std::logic_error("DataView::add_in_place: invalid dtype");
  }
}

void DataView::sub_in_place(const DataView& other)
{
  if (dtype_ != other.dtype_ or shape_ != other.shape_ or
      element_count_ != other.element_count_) {
    throw std::invalid_argument("DataView::sub_in_place: views do not match");
  }
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  if (other.data() == nullptr) {
    throw std::invalid_argument("DataView::sub_in_place: source has no data");
  }
  void* dst = data_mut();
  const void* src = other.data();
  if (dst == nullptr) {
    throw std::logic_error("DataView::sub_in_place: no mutable data");
  }
  switch (dtype_) {
    case DataType::ComplexD:
      add_sub_typed<ComplexD>(dst, src, element_count_, true);
      break;
    case DataType::RealD:
      add_sub_typed<RealD>(dst, src, element_count_, true);
      break;
    case DataType::ComplexF:
      add_sub_typed<ComplexF>(dst, src, element_count_, true);
      break;
    case DataType::RealF:
      add_sub_typed<RealF>(dst, src, element_count_, true);
      break;
    case DataType::Int:
      add_sub_typed<Int>(dst, src, element_count_, true);
      break;
    case DataType::Long:
      add_sub_typed<Long>(dst, src, element_count_, true);
      break;
    default:
      throw std::logic_error("DataView::sub_in_place: invalid dtype");
  }
}

void DataView::neg_in_place()
{
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  void* p = data_mut();
  if (p == nullptr) {
    throw std::logic_error("DataView::neg_in_place: no mutable data");
  }
  switch (dtype_) {
    case DataType::ComplexD:
      neg_typed<ComplexD>(p, element_count_);
      break;
    case DataType::RealD:
      neg_typed<RealD>(p, element_count_);
      break;
    case DataType::ComplexF:
      neg_typed<ComplexF>(p, element_count_);
      break;
    case DataType::RealF:
      neg_typed<RealF>(p, element_count_);
      break;
    case DataType::Int:
      neg_typed<Int>(p, element_count_);
      break;
    case DataType::Long:
      neg_typed<Long>(p, element_count_);
      break;
    default:
      throw std::logic_error("DataView::neg_in_place: invalid dtype");
  }
}

void DataView::mul_in_place_int(const Long factor)
{
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  void* p = data_mut();
  if (p == nullptr) {
    throw std::logic_error("DataView::mul_in_place_int: no mutable data");
  }
  switch (dtype_) {
    case DataType::Int:
      mul_int_typed<Int>(p, element_count_, factor);
      break;
    case DataType::Long:
      mul_int_typed<Long>(p, element_count_, factor);
      break;
    default:
      throw std::logic_error(
          "DataView::mul_in_place_int: requires an integer dtype");
  }
}

void DataView::mul_in_place_real(const double factor)
{
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  void* p = data_mut();
  if (p == nullptr) {
    throw std::logic_error("DataView::mul_in_place_real: no mutable data");
  }
  switch (dtype_) {
    case DataType::RealD:
      mul_real_typed<RealD>(p, element_count_, factor);
      break;
    case DataType::RealF:
      mul_real_typed<RealF>(p, element_count_, factor);
      break;
    default:
      throw std::logic_error(
          "DataView::mul_in_place_real: requires a real dtype");
  }
}

void DataView::mul_in_place_complex(const double real, const double imag)
{
  if (element_count_ == 0) {
    return;
  }
  require_mutable(*this);
  void* p = data_mut();
  if (p == nullptr) {
    throw std::logic_error("DataView::mul_in_place_complex: no mutable data");
  }
  switch (dtype_) {
    case DataType::ComplexD:
      mul_complex_typed_complexd(p, element_count_, real, imag);
      break;
    case DataType::ComplexF:
      mul_complex_typed_complexf(p, element_count_, real, imag);
      break;
    default:
      throw std::logic_error(
          "DataView::mul_in_place_complex: requires a complex dtype");
  }
}

DataView LatData::view()
{
  std::vector<Long> shape;
  const LatInfo& info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data_);
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  void* p = std::visit(
      [](auto& x) -> void* {
        return x.res.empty() ? nullptr : static_cast<void*>(x.res.data());
      },
      data_);
  return DataView(p, dtype_, shape);
}

DataView LatData::view() const
{
  std::vector<Long> shape;
  const LatInfo& info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data_);
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  const void* p = std::visit(
      [](const auto& x) -> const void* {
        return x.res.empty() ? nullptr : static_cast<const void*>(x.res.data());
      },
      data_);
  return DataView(p, dtype_, shape);
}

void LatData::set_info_in_place(const LatInfo& info)
{
  std::string error_message;
  if (not latdata::check_logical_metadata(info, dtype_, &error_message)) {
    throw LatDataRuntimeError(
        LatDataErrorKind::InvalidMetadata,
        "LatData::set_info_in_place: invalid metadata: " + error_message + ".");
  }
  const LatInfo& old_info =
      std::visit([](const auto& x) -> const LatInfo& { return x.info; }, data_);
  if (old_info.size() != info.size()) {
    throw LatDataRuntimeError(
        LatDataErrorKind::InvalidMetadata,
        "LatData::set_info_in_place: changing the number of dimensions is "
        "not view-safe.");
  }
  for (std::size_t i = 0; i < old_info.size(); ++i) {
    if (old_info[i].size != info[i].size) {
      throw LatDataRuntimeError(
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
      data_);
  if (expected != actual) {
    throw LatDataRuntimeError(
        LatDataErrorKind::InvalidState,
        "LatData::set_info_in_place: metadata element count does not match "
        "the payload.");
  }
  std::visit([&info](auto& x) { x.info = info; }, data_);
}

}  // namespace qlat
