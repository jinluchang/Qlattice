#pragma once

#include <qlat/core.h>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace qlat
{  //

namespace field_detail
{  //

template <typename M>
struct FieldElemTypeTag {
  using type = M;
};

template <typename T>
struct PayloadFieldType;

template <typename M>
struct PayloadFieldType<FieldT<M>> {
  using type = M;
};

template <typename M>
struct PayloadFieldType<SelectedFieldT<M>> {
  using type = M;
};

template <typename M>
struct PayloadFieldType<SelectedPointsT<M>> {
  using type = M;
};

inline std::string invalid_field_elem_type_message(const DataType dtype)
{
  const std::string name =
      is_valid_dtype(dtype) ? dtype_name(dtype) : std::string("invalid");
  return "ValueError: Field: invalid field element type '" + name + "'";
}

// Single target-type visit.  The case labels are generated from the canonical
// element-type tuple; callers use `if constexpr` on the tag type for
// capability checks rather than maintaining their own switches.
template <typename Fn>
decltype(auto) visit_field_elem_type(const DataType dtype, Fn&& fn)
{
  switch (dtype) {
#define QLAT_FIELD_DISPATCH_CASE(NAME) \
  case DataType::NAME:                 \
    return fn(FieldElemTypeTag<NAME>{});
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_FIELD_DISPATCH_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
#undef QLAT_FIELD_DISPATCH_CASE
    default:
      break;
  }
  throw std::invalid_argument(invalid_field_elem_type_message(dtype));
}

template <typename Payload>
DataType payload_dtype(const Payload& payload)
{
  return std::visit(
      [](const auto& value) {
        using T = std::decay_t<decltype(value)>;
        using M = typename PayloadFieldType<T>::type;
        return FieldElemTypeOf<M>::elem_type;
      },
      payload);
}

template <typename Payload, typename Fn>
decltype(auto) visit_payload(Payload&& payload, Fn&& fn)
{
  return std::visit(
      [&](auto&& value) -> decltype(auto) {
        using T = std::decay_t<decltype(value)>;
        using M = typename PayloadFieldType<T>::type;
        return fn(std::forward<decltype(value)>(value), FieldElemTypeTag<M>{});
      },
      std::forward<Payload>(payload));
}

template <typename Handle>
void check_handle_metadata(const Handle& handle, const char* op)
{
  const DataType active = payload_dtype(handle.data);
  if (handle.elem_type != active) {
    throw std::invalid_argument(
        std::string("ValueError: ") + op +
        ": handle element type does not match its active payload");
  }
  (void)field_elem_type_info(active);
}

template <typename Handle>
DataType checked_handle_dtype(const Handle& handle, const char* op)
{
  check_handle_metadata(handle, op);
  return handle.elem_type;
}

}  // namespace field_detail

}  // namespace qlat
