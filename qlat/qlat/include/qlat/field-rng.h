#pragma once

#include <qlat/field.h>

namespace qlat
{  //

// Compatibility-only field element trait for the internal per-site RNG field.
// RngState is not one of the 15 canonical DataType / IsBasicFieldType field
// element tags in qlat-utils/data-type.h (the public type-erased Field API is
// unchanged).  This qlat-local specialization lets the non-type-erased
// FieldM<RngState, 1> storage reuse FieldT with DataType::None; it is not
// exported through the canonical field tag table or the Python Field classes.
template <>
struct IsBasicFieldType<RngState> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  static constexpr DataType dtype = DataType::None;
  using ElementaryType = RngState;
  static std::string get_type_name() { return "RngState"; }
};

struct RngField : FieldM<RngState, 1> {
  using FieldM<RngState, 1>::init;
  //
  RngField() { FieldM<RngState, 1>::init(); }
  RngField(const RngField& rf)
  {
    (void)rf;
    qassert(false);
  }
  void init(const Geometry& geo_, const RngState& rs)
  {
    FieldM<RngState, 1>::init(geo_);
    Coordinate total_site = geo().total_site();
#pragma omp parallel for
    for (Long index = 0; index < geo().local_volume(); ++index) {
      Coordinate x = geo().coordinate_from_index(index);
      Coordinate xg = geo().coordinate_g_from_l(x);
      Long gindex = index_from_coordinate(xg, total_site);
      split_rng_state(get_elem(x), rs, gindex);
    }
  }
};

}  // namespace qlat
