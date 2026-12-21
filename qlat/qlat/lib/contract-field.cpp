#include <qlat/qlat.h>

namespace qlat
{  //

array<SpinMatrix, 8>& get_va_matrices()
{
  static bool initialized = false;
  static array<SpinMatrix, 8> ms;
  if (not initialized) {
    initialized = true;
    const array<SpinMatrix, 16>& gms = SpinMatrixConstants::get_cps_gms();
    ms[0] = gms[1];
    ms[1] = gms[2];
    ms[2] = gms[4];
    ms[3] = gms[8];
    ms[4] = gms[14];
    ms[5] = -gms[13];
    ms[6] = gms[11];
    ms[7] = -gms[7];
  }
  return ms;
}

}  // namespace qlat
