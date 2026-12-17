#pragma once

#include <qlat-utils/qacc.h>

#include <type_traits>

#define QLAT_ENABLE_IF(X) std::enable_if_t<(X), bool> = true
#define QLAT_ENABLE_IF_ND(X) std::enable_if_t<(X), bool>

namespace qlat
{  //

template <typename M, typename N>
qacc constexpr bool is_same()
{
  return std::is_same<M, N>::value;
}

}  // namespace qlat
