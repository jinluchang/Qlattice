#pragma once

#include <qlat-utils/mat-vec.h>

#include <cmath>

namespace qlat
{  //

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator+(const MvectorT<DIMN, T>& x,
                                 const MvectorT<DIMN, T>& y)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = x.p[i] + y.p[i];
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator-(const MvectorT<DIMN, T>& x,
                                 const MvectorT<DIMN, T>& y)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = x.p[i] - y.p[i];
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator-(const MvectorT<DIMN, T>& x)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = -x.p[i];
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator*(const T& x, const MvectorT<DIMN, T>& y)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = x * y.p[i];
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator*(const MvectorT<DIMN, T>& x, const T& y)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = x.p[i] * y;
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> operator/(const MvectorT<DIMN, T>& x, const T& y)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = x.p[i] / y;
  }
  return ret;
}

template <Int DIMN, typename T>
qacc ComplexD dot_product(const MvectorT<DIMN, T>& x,
                          const MvectorT<DIMN, T>& y)
{
  ComplexD ret = 0.0;
  for (Int i = 0; i < DIMN; ++i) {
    ret += qconj(x.p[i]) * y.p[i];
  }
  return ret;
}

template <Int DIMN, typename T>
qacc void set_zero(MvectorT<DIMN, T>& m)
{
  memset((void*)&m, 0, sizeof(MvectorT<DIMN, T>));
}

template <Int DIMN, typename T>
qacc void set_unit(MvectorT<DIMN, T>& m, const ComplexD& coef = 1.0)
{
  for (Int i = 0; i < DIMN; ++i) {
    m.p[i] = coef;
  }
}

template <Int DIMN, typename T>
qacc RealD qnorm(const MvectorT<DIMN, T>& m)
{
  RealD ret = 0.0;
  for (Int i = 0; i < DIMN; ++i) {
    ret += qnorm(m.p[i]);
  }
  return ret;
}

template <Int DIMN, typename T>
qacc MvectorT<DIMN, T> vector_conjugate(const MvectorT<DIMN, T>& x)
{
  MvectorT<DIMN, T> ret;
  for (Int i = 0; i < DIMN; ++i) {
    ret.p[i] = qconj(x.p[i]);
  }
  return ret;
}

template <Int DIMN, typename T>
std::string show(const MvectorT<DIMN, T>& m)
{
  std::ostringstream out;
  out << "[ ";
  for (Int i = 0; i < DIMN; ++i) {
    out << m.p[i] << ", ";
  }
  out << "]";
  return out.str();
}

}  // namespace qlat
