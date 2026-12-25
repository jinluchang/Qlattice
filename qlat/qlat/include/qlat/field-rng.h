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
    // Host-only fill: preserve the payload memory type and stage Cpu.
    FieldT<RngState>& base = *this;
    with_host_field(base, [&](FieldT<RngState>& f) {
      const Geometry& geo_v = f.geo();
      const Coordinate total_site = geo_v.total_site();
#pragma omp parallel for
      for (Long index = 0; index < geo_v.local_volume(); ++index) {
        const Coordinate x = geo_v.coordinate_from_index(index);
        const Coordinate xg = geo_v.coordinate_g_from_l(x);
        const Long gindex = index_from_coordinate(xg, total_site);
        split_rng_state(f.get_elem(x), rs, gindex);
      }
    });
  }
};

}  // namespace qlat
