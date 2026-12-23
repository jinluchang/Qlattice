#pragma once

#include <qlat/field-io.h>
#include <qlat/selected-field.h>

namespace qlat
{  //

std::string make_selected_field_header(const Geometry& geo, Int multiplicity,
                                       const Int sizeof_M, const crc32_t crc32);

Long read_selected_geo_info(Coordinate& total_site, Int& multiplicity,
                            Int& sizeof_M, crc32_t& crc,
                            const std::string& path);

bool is_selected_field(const std::string& path);

// ---------------------------------------

}  // namespace qlat
