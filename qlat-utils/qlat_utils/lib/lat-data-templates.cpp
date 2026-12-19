#include "lat-data-templates-impl.h"

namespace qlat
{  //

#define QLAT_LAT_DATA_INSTANTIATE(T)                                          \
  template void lat_data_alloc<T>(LatDataT<T>&);                              \
  template Int glb_sum_in_place<T>(LatDataT<T>&);                             \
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

#define QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE(T)   \
  template const LatDataT<T>& operator*=              \
      <T, true>(LatDataT<T>&, const ComplexD&);       \
  template LatDataT<T> operator*                      \
      <T, true>(const LatDataT<T>&, const ComplexD&); \
  template LatDataT<T> operator* <T, true>(const ComplexD&, const LatDataT<T>&)

QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE(ComplexD);
QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE(ComplexF);

#undef QLAT_LAT_DATA_COMPLEX_FACTOR_INSTANTIATE

#define QLAT_LAT_DATA_MOVED_INSTANTIATE(T)                              \
  template struct LatDataT<T>;                                          \
  template bool is_initialized<T>(const LatDataT<T>&);                  \
  template void clear<T>(LatDataT<T>&);                                 \
  template Long lat_data_size<T>(const LatDataT<T>&, const Int);        \
  template bool is_zero<T>(const LatDataT<T>&);                         \
  template Vector<T> get_data<T>(const LatDataT<T>&);                   \
  template ConstVector<T> get_data_const<T>(const LatDataT<T>&);        \
  template void set_zero<T>(LatDataT<T>&);                              \
  template bool is_matching<T>(const LatDataT<T>&, const LatDataT<T>&); \
  template Vector<T> lat_data_get<T>(LatDataT<T>&);                     \
  template ConstVector<T> lat_data_get_const<T>(const LatDataT<T>&);    \
  template LatDataT<T>& LatData::as_typed<T>();                         \
  template const LatDataT<T>& LatData::as_typed<T>() const;             \
  template LatData LatData::from_typed<T>(const LatDataT<T>&)

QLAT_LAT_DATA_MOVED_INSTANTIATE(ComplexD);
QLAT_LAT_DATA_MOVED_INSTANTIATE(RealD);
QLAT_LAT_DATA_MOVED_INSTANTIATE(ComplexF);
QLAT_LAT_DATA_MOVED_INSTANTIATE(RealF);
QLAT_LAT_DATA_MOVED_INSTANTIATE(Long);
QLAT_LAT_DATA_MOVED_INSTANTIATE(Int);

#undef QLAT_LAT_DATA_MOVED_INSTANTIATE

}  // namespace qlat
