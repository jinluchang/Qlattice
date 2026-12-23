#pragma once

#include <qlat-utils/complex.h>
#include <qlat-utils/config.h>

// -------------------------------------------------------------------------------------

#if defined QLAT_NO_ALIGNED_ALLOC
// #define EIGEN_MALLOC_ALREADY_ALIGNED 0
#define EIGEN_MAX_ALIGN_BYTES 0
#define EIGEN_MAX_STATIC_ALIGN_BYTES 0
#else
// #ifndef EIGEN_MALLOC_ALREADY_ALIGNED
// #define EIGEN_MALLOC_ALREADY_ALIGNED 1
// #endif
#ifndef EIGEN_MAX_ALIGN_BYTES
#define EIGEN_MAX_ALIGN_BYTES QLAT_ALIGNED_BYTES
#endif
#ifndef EIGEN_MAX_STATIC_ALIGN_BYTES
#define EIGEN_MAX_STATIC_ALIGN_BYTES QLAT_ALIGNED_BYTES
#endif
#endif

// -------------------------------------------------------------------------------------

#include <qlat-utils/eigen-sys.h>

// -------------------------------------------------------------------------------------

#ifdef QLAT_USE_ACC

namespace Eigen
{  //

#ifndef QLAT_GRID

template <>
struct NumTraits<thrust::complex<float>> : NumTraits<std::complex<float>> {
  typedef typename NumTraits<float>::Literal Literal;
  enum {
    IsComplexD = 1,
    RequireInitialization = NumTraits<float>::RequireInitialization,
    ReadCost = 2 * NumTraits<float>::ReadCost,
    AddCost = 2 * NumTraits<float>::AddCost,
    MulCost = 4 * NumTraits<float>::MulCost + 2 * NumTraits<float>::AddCost
  };
};

template <>
struct NumTraits<thrust::complex<double>> : NumTraits<std::complex<double>> {
  typedef typename NumTraits<double>::Literal Literal;
  enum {
    IsComplexD = 1,
    RequireInitialization = NumTraits<double>::RequireInitialization,
    ReadCost = 2 * NumTraits<double>::ReadCost,
    AddCost = 2 * NumTraits<double>::AddCost,
    MulCost = 4 * NumTraits<double>::MulCost + 2 * NumTraits<double>::AddCost
  };
};

#endif

}  // namespace Eigen

namespace thrust
{  //

template <typename T>
EIGEN_DEVICE_FUNC EIGEN_ALWAYS_INLINE T real(complex<T> const& x)
{
  return x.real();
}

template <typename T>
EIGEN_DEVICE_FUNC EIGEN_ALWAYS_INLINE T imag(complex<T> const& x)
{
  return x.imag();
}

}  // namespace thrust

#endif

// -------------------------------------------------------------------------------------
