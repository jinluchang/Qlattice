#pragma once

#include <qlat/cps.h>

namespace qlat
{

void begin_with_cps(const std::vector<std::string>& sargs,
                    const Coordinate& total_site);

void end_with_cps(const bool is_preserving_cache = false);

void save_cps_prop_double(const FieldT<WilsonMatrix>& prop,
                          const std::string& path);

void load_cps_prop_double(FieldT<WilsonMatrix>& prop, const std::string& path);

inline void save_cps_prop_double(const Field& prop, const std::string& path)
{
  save_cps_prop_double(prop.as_typed<WilsonMatrix>(), path);
}

inline void load_cps_prop_double(Field& prop, const std::string& path)
{
  load_cps_prop_double(prop.as_typed<WilsonMatrix>(), path);
}

}  // namespace qlat
