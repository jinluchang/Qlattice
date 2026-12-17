#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/mpi-auto.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>

#include <cstring>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace qlat
{  //

template <typename T>
latdata::LatDataElementReturn<T, void> lat_data_alloc(LatDataT<T>& ld)
{
  ld.res.resize(lat_data_size(ld));
}

template <typename T>
latdata::LatDataElementReturn<T, Int> glb_sum(LatDataT<T>& ld)
{
  return glb_sum_vec(get_data(ld.res));
}

template <typename T>
latdata::LatDataElementReturn<T, Int> bcast(LatDataT<T>& ld, const Int root)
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
  ret = bcast_val(ld.res, root);
  return ret;
}

template <typename T>
latdata::LatDataElementReturn<T, std::string> show(const LatDataT<T>& ld)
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
latdata::LatDataElementReturn<T, void> print(const LatDataT<T>& ld)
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
latdata::LatDataElementReturn<T, RealD> qnorm(const LatDataT<T>& ld)
{
  RealD sum = 0.0;
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    sum += qnorm(ld.res[(size_t)i]);
  }
  return sum;
}

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator*=(
    LatDataT<T>& ld, const RealD factor)
{
  for (Long i = 0; i < (Long)ld.res.size(); ++i) {
    ld.res[(size_t)i] *= factor;
  }
  return ld;
}

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const LatDataT<T>& ld,
                                                        const RealD factor)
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
latdata::LatDataElementReturn<T, LatDataT<T>> operator*(const RealD factor,
                                                        const LatDataT<T>& ld)
{
  return ld * factor;
}

template <typename T>
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator+=(
    LatDataT<T>& ld, const LatDataT<T>& ld1)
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
latdata::LatDataElementReturn<T, const LatDataT<T>&> operator-=(
    LatDataT<T>& ld, const LatDataT<T>& ld1)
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
latdata::LatDataElementReturn<T, LatDataT<T>> operator+(const LatDataT<T>& ld1,
                                                        const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret += ld2;
  return ret;
}

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator-(const LatDataT<T>& ld1,
                                                        const LatDataT<T>& ld2)
{
  LatDataT<T> ret;
  ret.info = ld1.info;
  ret.res = ld1.res;
  ret -= ld2;
  return ret;
}

template <typename T>
latdata::LatDataElementReturn<T, LatDataT<T>> operator-(const LatDataT<T>& ld)
{
  LatDataT<T> ret;
  ret -= ld;
  return ret;
}

}  // namespace qlat
