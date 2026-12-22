#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/mpi-auto.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>

#include <algorithm>
#include <cstring>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "lat-data-internal.h"

namespace qlat
{  //

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
LatDataT<T, B>::LatDataT()
{
  init();
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
LatDataT<T, B>& LatDataT<T, B>::operator=(const LatDataT<T, B>& other)
{
  if (this != &other) {
    info = other.info;
    if (res.get_memory_index() < 0) {
      res.resize(other.res.size(), MemType::Cpu);
    }
    res = other.res;
  }
  return *this;
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
void LatDataT<T, B>::init()
{
  clear(info);
  if (res.get_memory_index() < 0) {
    res.resize(1, MemType::Cpu);
  } else {
    res.init();
    res.resize(1);
  }
  res[0] = T(0);
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
Int LatDataT<T, B>::ndim() const
{
  return info.size();
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
T* LatDataT<T, B>::data()
{
  return res.size() == 0 ? nullptr : res.data();
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
const T* LatDataT<T, B>::data() const
{
  return res.size() == 0 ? nullptr : res.data();
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
DataView LatDataT<T, B>::view()
{
  check_dataview_mem_type(res.get_mem_type());
  std::vector<Long> shape;
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  void* p = res.size() == 0 ? nullptr : static_cast<void*>(res.data());
  return DataView(p, IsBasicLatDataType<T>::dtype, shape);
}

template <typename T, QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B>
DataView LatDataT<T, B>::view() const
{
  check_dataview_mem_type(res.get_mem_type());
  std::vector<Long> shape;
  shape.reserve(info.size());
  for (const LatDim& dim : info) {
    shape.push_back(dim.size);
  }
  const void* p =
      res.size() == 0 ? nullptr : static_cast<const void*>(res.data());
  return DataView(p, IsBasicLatDataType<T>::dtype, shape);
}

template <typename T>
bool is_initialized(const LatDataT<T>& ld)
{
  return ld.res.size() > 0;
}

template <typename T>
void clear(LatDataT<T>& ld)
{
  ld.init();
}

template <typename T>
Long lat_data_size(const LatDataT<T>& ld, const Int level)
{
  return lat_info_size(ld.info, level);
}

template <typename T>
bool is_zero(const LatDataT<T>& ld)
{
  if (ld.info.size() > 0) {
    return false;
  }
  if (ld.res.size() > 1) {
    return false;
  }
  Qassert(ld.res.size() == 1);
  return ld.res[0] == T(0);
}

template <typename T>
Vector<T> get_data(const LatDataT<T>& ld)
{
  return get_data(ld.res);
}

template <typename T>
ConstVector<T> get_data_const(const LatDataT<T>& ld)
{
  return get_data_const(ld.res);
}

template <typename T>
void set_zero(LatDataT<T>& ld)
{
  if (ld.res.size() > 0) {
    std::fill_n(ld.res.data(), ld.res.size(), T{});
  }
}

template <typename T>
bool is_matching(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  return ld1.res.size() == ld2.res.size() and ld1.info == ld2.info;
}

template <typename T>
Vector<T> lat_data_get(LatDataT<T>& ld)
{
  array<Int, 0> idx;
  return lat_data_get(ld, idx);
}

template <typename T>
ConstVector<T> lat_data_get_const(const LatDataT<T>& ld)
{
  array<Int, 0> idx;
  return lat_data_get_const(ld, idx);
}

template <typename T>
void lat_data_alloc(LatDataT<T>& ld)
{
  if (ld.res.get_memory_index() < 0) {
    ld.res.resize(lat_data_size(ld), MemType::Cpu);
  } else {
    ld.res.resize(lat_data_size(ld));
  }
}

template <typename T>
Int glb_sum_in_place(LatDataT<T>& ld)
{
  return glb_sum_vec(get_data(ld.res));
}

template <typename T>
Int bcast(LatDataT<T>& ld, const Int root)
{
  TIMER("bcast(ld,root)");
  if (1 == get_num_node()) {
    return 0;
  }
  Int ret = 0;
  std::string info_str;
  if (get_id_node() == root) {
    info_str = show(ld.info);
  }
  ret = bcast_val(info_str, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    Qassert((Long)ld.res.size() == lat_data_size(ld));
  } else {
    ld.info = read_lat_info(info_str);
    lat_data_alloc(ld);
  }
  Long n = ld.res.size();
  ret = bcast_val(n, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    Qassert((Long)ld.res.size() == n);
  } else {
    ld.res.resize(n);
  }
  if (n > 0) {
    Vector<Char> vec((Char*)ld.res.data(), n * (Long)sizeof(T));
    ret = bcast_vec(vec, root);
  }
  return ret;
}

template <typename T>
std::string show(const LatDataT<T>& ld)
{
  std::ostringstream out;
  const LatInfo& info = ld.info;
  const Long ndim = (Long)info.size();
  out << "# ";
  for (Long a = 0; a < ndim; ++a) {
    if (0 == a) {
      out << ssprintf("%10s ", info[a].name.c_str());
    } else {
      out << ssprintf("%12s ", info[a].name.c_str());
    }
  }
  if constexpr (is_complex<T>()) {
    out << ssprintf("%24s %24s\n", "RE-VALUE", "IM-VALUE");
  } else {
    out << ssprintf("%24s\n", "VALUE");
  }
  std::vector<Long> idx(info.size(), 0);
  const Long size = lat_data_size(ld);
  for (Long k = 0; k < size; ++k) {
    for (Long a = 0; a < ndim; ++a) {
      out << ssprintf("%12s ", idx_name(info[a], idx[a]).c_str());
    }
    const T& value = ld.res[lat_data_offset(ld, idx)];
    if constexpr (is_complex<T>()) {
      out << ssprintf("%24.17E %24.17E\n", (double)value.real(),
                      (double)value.imag());
    } else if constexpr (std::is_integral<T>::value) {
      out << ssprintf("%24ld\n", (long)value);
    } else {
      out << ssprintf("%24.17E\n", (double)value);
    }
    if (ndim > 0) {
      idx[(size_t)(ndim - 1)] += 1;
      for (Long a = ndim - 1; a > 0; --a) {
        if (idx[(size_t)a] == info[(size_t)a].size) {
          idx[(size_t)a] = 0;
          idx[(size_t)(a - 1)] += 1;
        }
      }
    }
  }
  return out.str();
}

template <typename T>
void print(const LatDataT<T>& ld)
{
  const LatInfo& info = ld.info;
  display(ssprintf("%s", show(info).c_str()));
  std::vector<Long> idx(info.size(), 0);
  const Long size = lat_data_size(ld);
  for (Long k = 0; k < size; ++k) {
    for (Long a = 0; a < (Long)info.size(); ++a) {
      display(ssprintf("%s[%8s] ", info[(size_t)a].name.c_str(),
                       idx_name(info[(size_t)a], idx[(size_t)a]).c_str()));
    }
    const T& value = ld.res[lat_data_offset(ld, idx)];
    if constexpr (is_complex<T>()) {
      display(ssprintf("(%24.17E %24.17E)\n", (double)value.real(),
                       (double)value.imag()));
    } else if constexpr (std::is_integral<T>::value) {
      display(ssprintf("%24ld\n", (long)value));
    } else {
      display(ssprintf("%24.17E\n", (double)value));
    }
    if (not info.empty()) {
      idx.back() += 1;
      for (Long a = (Long)info.size() - 1; a > 0; --a) {
        if (idx[(size_t)a] == info[(size_t)a].size) {
          idx[(size_t)a] = 0;
          idx[(size_t)(a - 1)] += 1;
        }
      }
    }
  }
}

template <typename T>
RealD qnorm(const LatDataT<T>& ld)
{
  RealD sum = 0.0;
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    sum += qnorm(ld.res[(size_t)i]);
  }
  return sum;
}

template <typename T>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const RealD factor)
{
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= factor;
  }
  return ld;
}

template <typename T>
LatDataT<T> operator*(const LatDataT<T>& ld, const RealD factor)
{
  LatDataT<T> ret;
  ret.info = ld.info;
  ret.res = ld.res;
  for (Long i = 0; i < (Long)ret.res.size(); ++i) {
    ret.res[(size_t)i] *= factor;
  }
  return ret;
}

template <typename T>
LatDataT<T> operator*(const RealD factor, const LatDataT<T>& ld)
{
  return ld * factor;
}

template <typename T, QLAT_ENABLE_IF_ND(is_complex<T>()) B>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const ComplexD& factor)
{
  const T c_factor = static_cast<T>(factor);
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= c_factor;
  }
  return ld;
}

template <typename T, QLAT_ENABLE_IF_ND(is_complex<T>()) B>
LatDataT<T> operator*(const LatDataT<T>& ld, const ComplexD& factor)
{
  LatDataT<T> ret;
  ret.info = ld.info;
  ret.res = ld.res;
  const T c_factor = static_cast<T>(factor);
  for (Long i = 0; i < (Long)ret.res.size(); ++i) {
    ret.res[(size_t)i] *= c_factor;
  }
  return ret;
}

template <typename T, QLAT_ENABLE_IF_ND(is_complex<T>()) B>
LatDataT<T> operator*(const ComplexD& factor, const LatDataT<T>& ld)
{
  return ld * factor;
}

template <typename T>
const LatDataT<T>& operator+=(LatDataT<T>& ld, const LatDataT<T>& ld1)
{
  if (is_zero(ld)) {
    ld.info = ld1.info;
    ld.res = ld1.res;
  } else {
    if (not is_matching(ld, ld1)) {
      displayln("operator+=(ld,ld1): ld.info: " + show(ld.info));
      displayln("operator+=(ld,ld1): ld1.info: " + show(ld1.info));
      Qassert(false);
    }
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] += ld1.res[(size_t)i];
    }
  }
  return ld;
}

template <typename T>
const LatDataT<T>& operator-=(LatDataT<T>& ld, const LatDataT<T>& ld1)
{
  if (is_zero(ld)) {
    ld.info = ld1.info;
    lat_data_alloc(ld);
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] = -ld1.res[(size_t)i];
    }
  } else {
    if (not is_matching(ld, ld1)) {
      displayln("operator-=(ld,ld1): ld.info: " + show(ld.info));
      displayln("operator-=(ld,ld1): ld1.info: " + show(ld1.info));
      Qassert(false);
    }
    for (Long i = 0; i < (Long)ld.res.size(); ++i) {
      ld.res[(size_t)i] -= ld1.res[(size_t)i];
    }
  }
  return ld;
}

template <typename T>
LatDataT<T> operator+(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret += ld2;
  return ret;
}

template <typename T>
LatDataT<T> operator-(const LatDataT<T>& ld1, const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret -= ld2;
  return ret;
}

template <typename T>
LatDataT<T> operator-(const LatDataT<T>& ld)
{
  LatDataT<T> ret;
  ret -= ld;
  return ret;
}

template <typename T>
LatDataT<T>& LatData::as_typed()
{
  static_assert(IsBasicLatDataType<T>::value,
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  LatDataT<T>* p = std::get_if<LatDataT<T>>(&data);
  if (nullptr == p) {
    detail::throw_runtime(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <typename T>
const LatDataT<T>& LatData::as_typed() const
{
  static_assert(IsBasicLatDataType<T>::value,
                "LatData::as_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  const LatDataT<T>* p = std::get_if<LatDataT<T>>(&data);
  if (nullptr == p) {
    detail::throw_runtime(
        LatDataErrorKind::WrongElementKind,
        "LatData::as_typed: requested element type does not match the "
        "active element kind");
  }
  return *p;
}

template <typename T>
LatData LatData::from_typed(const LatDataT<T>& ld)
{
  static_assert(IsBasicLatDataType<T>::value,
                "LatData::from_typed<T> requires T to be ComplexD, RealD, "
                "ComplexF, RealF, Long, or Int");
  if constexpr (IsBasicLatDataType<T>::value) {
    LatDataPayload payload(ld);
    return LatData(std::move(payload), IsBasicLatDataType<T>::dtype);
  } else {
    return LatData();
  }
}

}  // namespace qlat
