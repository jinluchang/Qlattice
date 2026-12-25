#pragma once

#include <qlat-utils/lat-data-func.h>
#include <qlat/contract-wall-src-prop.h>

namespace qlat
{  //

inline LatDataT<ComplexD> mk_hvp_table(const Coordinate& total_site)
{
  LatDataT<ComplexD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, total_site[3] - 1));
  ld.info.push_back(lat_dim_number("mu", 0, 2));
  lat_data_alloc(ld);
  set_zero(ld);
  return ld;
}

inline LatDataT<ComplexD> contract_chvp3(const SelProp& prop1,
                                         const SelProp& prop2,
                                         const Int tslice_src,
                                         const FieldSelection& fsel)
{
  TIMER_VERBOSE("contract_chvp3");
  const Geometry& geo = prop1.geo();
  const Coordinate total_site = geo.total_site();
  const array<SpinMatrix, 4>& v_ms = SpinMatrixConstants::get_cps_gammas();
  const SpinMatrix& gamma5 = SpinMatrixConstants::get_gamma5();
  qassert(fsel.n_elems == prop1.n_elems);
  qassert(fsel.n_elems == prop2.n_elems);
  const Int multiplicity = 3;
  ensure_acc(prop1);
  ensure_acc(prop2);
  SelectedFieldT<ComplexD> chvp;
  init_for_compute(chvp, fsel, multiplicity);
  qacc_for(idx, fsel.n_elems, {
    const WilsonMatrix& wm1_x_y = prop1.get_elem(idx);
    const WilsonMatrix& wm2_x_y = prop2.get_elem(idx);
    const WilsonMatrix wm2_y_x =
        gamma5 * (WilsonMatrix)matrix_adjoint(wm2_x_y) * gamma5;
    Vector<ComplexD> chvp_v = chvp.get_elems(idx);
    for (Int mu = 0; mu < 3; ++mu) {
      const WilsonMatrix wm = wm2_y_x * v_ms[mu] * wm1_x_y;
      chvp_v[mu] = matrix_trace(wm, v_ms[mu]);
    }
  });
  LatDataT<ComplexD> ld = mk_hvp_table(total_site);
  HostFieldRead<SelectedFieldT<ComplexD>> chvp_host(chvp);
  const SelectedFieldT<ComplexD>& chvp_h = chvp_host.get();
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    const Long index = fsel.indices[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Int tsep = mod(xg[3] - tslice_src, total_site[3]);
    const ConstVector<ComplexD> chvp_v = chvp_h.get_elems_const(idx);
    Vector<ComplexD> ldv = lat_data_get(ld, make_array<int>(tsep));
    ldv += chvp_v;
  }
  {
    LatDataT<ComplexD> ret;
    {
      LatData any = LatData::from_typed(ld);
      glb_sum_in_place(any);
      ret = any.as_typed<ComplexD>();
    }
    ld = LatDataT<ComplexD>();
    ld.res = ret.res;
    ld.info = ret.info;
  }
  ld *= 1.0 / get_fsel_prob(fsel);
  return ld;
}

// Type-erased handle overload.  The concrete-return overload above remains the
// C++ API and storage layer.

inline void contract_chvp3(LatData& ld, const SelProp& prop1,
                           const SelProp& prop2, const Int tslice_src,
                           const FieldSelection& fsel)
{
  ld = LatData::from_typed(contract_chvp3(prop1, prop2, tslice_src, fsel));
}

}  // namespace qlat
