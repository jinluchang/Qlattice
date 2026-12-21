#include <qlat/compute-f.h>
#include <qlat/compute-int-seq.h>

namespace qlat
{  //

RealD gxxCalc(const RealD len, const RealD ratio)
{
  if (false == IS_USING_INTERPOLATION) {
    return gxxCalcIntegrate(len, ratio);
  } else {
    const Int nlen = 512 + 1;
    const Int nratio = 128 + 1;
    static Interpolation2d fi(gxxInterpPrime, 1.0, 0.0, nlen, PI, 0.0, nratio);
    const RealD lenp = len / (1.0 + len);
    const RealD psi = std::acos(ratio);
    return fi(lenp, psi);
  }
}

RealD hxCalc(const RealD len)
{
  if (false == IS_USING_INTERPOLATION) {
    return hxCalcIntegrate(len);
  } else {
    const Int nlen = 16 * 1024 + 1;
    static Interpolation fi(hxInterpPrime, 1.0, 0.0, nlen);
    const RealD lenp = len / (1.0 + len);
    return fi(lenp);
  }
}

RealD f1xxCalc(const RealD len, const RealD ratio)
{
  if (0.0 == len) {
    return 1000.0;
  } else if (false == IS_USING_INTERPOLATION) {
    return 1.0 / len * f1xxCalcIntegrate(len, ratio);
  } else {
    const Int nlen = 512 + 1;
    const Int nratio = 128 + 1;
    static Interpolation2d fi(f1xxInterpPrime, 1.0, 0.0, nlen, PI, 0.0, nratio);
    const RealD lenp = len / (1.0 + len);
    const RealD psi = std::acos(ratio);
    return 1.0 / len * fi(lenp, psi);
  }
}

RealD g0xxCalc(const RealD len, const RealD ratio)
{
  if (0.0 == len) {
    return 10.0;
  } else if (false == IS_USING_INTERPOLATION) {
    return 1.0 / len * g0xxCalcIntegrate(len, ratio);
  } else {
    const Int nlen = 512 + 1;
    const Int nratio = 128 + 1;
    static Interpolation2d fi(g0xxInterpPrime, 1.0, 0.0, nlen, PI, 0.0, nratio);
    const RealD lenp = len / (1.0 + len);
    const RealD psi = std::acos(ratio);
    return 1.0 / len * fi(lenp, psi);
  }
}

RealD psiFromV(const RealD v)
{
  if (false == IS_USING_INTERPOLATION) {
    return psiFromVSolve(v);
  } else {
    const Int nv = 16 * 1024;
    static Interpolation fi(psiFromVSolve, PI, 0.0, nv);
    return fi(v);
  }
}

}  // namespace qlat
