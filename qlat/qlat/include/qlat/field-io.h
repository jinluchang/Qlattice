// vim: set ts=2 sw=2 expandtab:

#pragma once

#include <qlat/field-archive.h>

namespace qlat
{  //

bool is_field(const std::string& path);

bool is_d_field(const std::string& path);

bool is_dist_field(const std::string& path);

bool dist_repartition(const Coordinate& new_size_node, const std::string& path,
                      const std::string& new_path);

}  // namespace qlat
