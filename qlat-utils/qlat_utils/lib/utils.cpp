#include <qlat-utils/utils-extra.h>
#include <qlat-utils/utils.h>

#include <limits>
#include <stdexcept>

namespace qlat
{  //

DisplayPtr& get_display_ptr()
{
  static DisplayPtr ptr = display_c_stdout;
  return ptr;
}

Int adaptive_simpson_min_level()
{
  static Int level = 6;
  return level;
}

Int adaptive_simpson_max_level()
{
  static Int level = 20;
  return level;
}

namespace
{  //
//
inline std::size_t data_view_dtype_itemsize(const DataType dtype) noexcept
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
    case DataType::Long:
      return sizeof(Long);
    case DataType::Int:
      return sizeof(Int);
    default:
      return 0;
  }
}
//
}  // namespace

Vector<char> get_data(const std::string& str)
{
  return Vector<char>(&str[0], str.length());
}

ConstVector<char> get_data_const(const std::string& str)
{
  return ConstVector<char>(str.data(), str.length());
}

Vector<Char> get_data(const DataView& view)
{
  const std::size_t dtype_itemsize = data_view_dtype_itemsize(view.dtype);
  if (dtype_itemsize == 0) {
    throw std::invalid_argument("get_data(DataView): invalid dtype");
  }
  if (view.element_count == 0) {
    return Vector<Char>();
  }
  if (view.itemsize != dtype_itemsize) {
    throw std::invalid_argument("get_data(DataView): itemsize mismatch");
  }
  if (view.data == nullptr) {
    throw std::invalid_argument("get_data(DataView): null data pointer");
  }
  const std::size_t max =
      static_cast<std::size_t>(std::numeric_limits<Long>::max());
  if (view.element_count > max / view.itemsize) {
    throw std::invalid_argument("get_data(DataView): byte count too large");
  }
  return Vector<Char>(static_cast<const Char*>(view.data),
                      static_cast<Long>(view.element_count * view.itemsize));
}

ConstVector<Char> get_data_const(const DataView& view)
{
  const std::size_t dtype_itemsize = data_view_dtype_itemsize(view.dtype);
  if (dtype_itemsize == 0) {
    throw std::invalid_argument("get_data_const(DataView): invalid dtype");
  }
  if (view.element_count == 0) {
    return ConstVector<Char>();
  }
  if (view.itemsize != dtype_itemsize) {
    throw std::invalid_argument("get_data_const(DataView): itemsize mismatch");
  }
  if (view.data == nullptr) {
    throw std::invalid_argument("get_data_const(DataView): null data pointer");
  }
  const std::size_t max =
      static_cast<std::size_t>(std::numeric_limits<Long>::max());
  if (view.element_count > max / view.itemsize) {
    throw std::invalid_argument(
        "get_data_const(DataView): byte count too large");
  }
  return ConstVector<Char>(
      static_cast<const Char*>(view.data),
      static_cast<Long>(view.element_count * view.itemsize));
}

}  // namespace qlat
