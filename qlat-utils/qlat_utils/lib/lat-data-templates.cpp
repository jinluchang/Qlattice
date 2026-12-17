#include "lat-data-templates-impl.h"

namespace qlat
{  //

#define QLAT_LAT_DATA_INSTANTIATE(T)                                          \
  template void lat_data_alloc<T>(LatDataT<T>&);                              \
  template Int glb_sum<T>(LatDataT<T>&);                                      \
  template Int bcast<T>(LatDataT<T>&, const Int);                             \
  template std::string show<T>(const LatDataT<T>&);                           \
  template void print<T>(const LatDataT<T>&);                                 \
  template RealD qnorm<T>(const LatDataT<T>&);                                \
  template const LatDataT<T>& operator*= <T>(LatDataT<T>&, const RealD);      \
  template LatDataT<T> operator* <T>(const LatDataT<T>&, const RealD);        \
  template LatDataT<T> operator* <T>(const RealD, const LatDataT<T>&);        \
  template const LatDataT<T>& operator+=                                      \
      <T>(LatDataT<T>&, const LatDataT<T>&);                                  \
  template const LatDataT<T>& operator-=                                      \
      <T>(LatDataT<T>&, const LatDataT<T>&);                                  \
  template LatDataT<T> operator+ <T>(const LatDataT<T>&, const LatDataT<T>&); \
  template LatDataT<T> operator- <T>(const LatDataT<T>&, const LatDataT<T>&); \
  template LatDataT<T> operator- <T>(const LatDataT<T>&)

QLAT_LAT_DATA_INSTANTIATE(ComplexD);
QLAT_LAT_DATA_INSTANTIATE(RealD);
QLAT_LAT_DATA_INSTANTIATE(ComplexF);
QLAT_LAT_DATA_INSTANTIATE(RealF);
QLAT_LAT_DATA_INSTANTIATE(Long);
QLAT_LAT_DATA_INSTANTIATE(Int);

#undef QLAT_LAT_DATA_INSTANTIATE

}  // namespace qlat
