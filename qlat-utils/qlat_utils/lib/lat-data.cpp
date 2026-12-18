#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/lat-data.h>

#include "lat-data-internal.h"

namespace qlat
{  //

namespace
{  //

bool lat_dim_idx_parse_long(const std::string& str, Long& value)
// Strictly parse the whole string as a Long (an integer).
{
  std::istringstream in(str);
  in >> value;
  if (in.fail()) {
    return false;
  }
  std::string rest;
  if (in >> rest) {
    return false;
  }
  return true;
}

Long lat_dim_idx_read_long(const std::string& idx)
{
  Long value = 0;
  if (!lat_dim_idx_parse_long(idx, value)) {
    qerr(ssprintf("lat_dim_idx: invalid index '%s': expected an integer.",
                  idx.c_str()));
  }
  return value;
}

}  // namespace

Long lat_dim_idx(const LatDim& dim, const std::string& idx)
// return the Long idx_int that dim.indices[idx_int] contains the std::string&
// idx. Will check if the idx_int is unique. Duplicate exact labels are
// rejected as ambiguous; an unparseable label is rejected instead of aliasing
// an index.
//
// For dim.indices does not cover the entire range, will require exact match or
// (- read_long(idx) - 1). Default index being -idx-1.
{
  if ((Long)dim.indices.size() == 0) {
    const Long parsed = lat_dim_idx_read_long(idx);
    if (parsed >= 0) {
      Qassert(parsed < dim.size);
      return parsed;
    }
    Qassert(parsed >= -dim.size);
    return -parsed - 1;
  } else if ((Long)dim.indices.size() == dim.size) {
    Long match_i = -1;
    Long num_matches = 0;
    for (Long i = 0; i < (Long)dim.indices.size(); ++i) {
      if (idx == dim.indices[i]) {
        match_i = i;
        num_matches += 1;
      }
    }
    Qassert(num_matches <= 1);
    if (num_matches == 1) {
      return match_i;
    }
    std::vector<Long> possible_i_vec;
    for (Long i = 0; i < (Long)dim.indices.size(); ++i) {
      if (dim.indices[i].find(idx) != std::string::npos) {
        possible_i_vec.push_back(i);
      }
    }
    Qassert(possible_i_vec.size() == 1);
    return possible_i_vec[0];
  } else {
    Qassert((Long)dim.indices.size() <= dim.size);
    Long match_i = -1;
    Long num_matches = 0;
    for (Long i = 0; i < (Long)dim.indices.size(); ++i) {
      if (idx == dim.indices[i]) {
        match_i = i;
        num_matches += 1;
      }
    }
    Qassert(num_matches <= 1);
    if (num_matches == 1) {
      return match_i;
    }
    const Long parsed = lat_dim_idx_read_long(idx);
    Qassert(parsed < 0);
    Qassert(parsed >= -dim.size);
    const Long i = -parsed - 1;
    Qassert((Long)dim.indices.size() <= i and i < dim.size);
    return i;
  }
}

API Long lat_info_size(const LatInfo& info, const Int level)
{
  Long total = 1;
  for (Int i = level; i < (Int)info.size(); ++i) {
    total *= info[i].size;
  }
  return total;
}

API Long lat_dim_idx(const LatDim& dim, const Long& idx)
{
  Qassert((Long)dim.indices.size() <= dim.size);
  Qassert(0 <= idx and idx < dim.size);
  return idx;
}

API std::string idx_name(const LatDim& dim, const Long idx)
{
  if (0 == (Long)dim.indices.size()) {
    return show(idx);
  } else if (idx < (Long)dim.indices.size()) {
    return dim.indices[idx];
  } else {
    return show(-idx - 1);
  }
}

API bool operator==(const LatDim& d1, const LatDim& d2)
{
  // return d1.name == d2.name and d1.size == d2.size and d1.indices ==
  // d2.indices;
  return d1.name == d2.name and d1.size == d2.size;
}

API bool operator!=(const LatDim& d1, const LatDim& d2)
{
  return not(d1 == d2);
}

LatDim lat_dim_number(const std::string& name, const Long start, const Long end,
                      const Long inc)
{
  LatDim dim;
  dim.name = name;
  if (start == 0 and inc == 1) {
    dim.size = end + 1;
  } else {
    for (Long i = start; i <= end; i += inc) {
      dim.size += 1;
      dim.indices.push_back(show(i));
    }
  }
  return dim;
}

std::string show(const LatDim& dim)
{
  std::ostringstream out;
  out << ssprintf("\"%s\"[%ld]:", dim.name.c_str(), dim.size);
  for (Long i = 0; i < (Long)dim.indices.size(); ++i) {
    out << ssprintf(" \"%s\"", dim.indices[i].c_str());
  }
  return out.str();
}

std::string show(const LatInfo& info)
{
  std::ostringstream out;
  out << ssprintf("ndim: %ld\n", info.size());
  for (Int i = 0; i < (Int)info.size(); ++i) {
    out << show(info[i]) << "\n";
  }
  return out.str();
}

LatDim read_lat_dim(const std::string& str)
{
  LatDim dim;
  Long cur = 0;
  char c;
  if (!parse_string(dim.name, cur, str)) {
    qerr("read_lat_dim: dim.name");
  } else if (!parse_char(c, cur, str) or c != '[') {
    qerr("read_lat_dim: [");
  } else if (!parse_long(dim.size, cur, str)) {
    qerr("read_lat_dim: Long");
  } else if (!parse_char(c, cur, str) or c != ']') {
    qerr("read_lat_dim: ]");
  } else if (!parse_char(c, cur, str) or c != ':') {
    qerr("read_lat_dim: :");
  } else {
    while (parse_char(c, cur, str)) {
      if (c == '\n') {
        Qassert(cur == (Long)str.size());
        break;
      }
      Qassert(c == ' ');
      std::string index;
      if (!parse_string(index, cur, str)) {
        qerr("read_lat_dim: string");
      }
      dim.indices.push_back(index);
    }
  }
  return dim;
}

LatInfo read_lat_info(const std::string& str)
{
  LatInfo info;
  const std::vector<std::string> infos = split_into_lines(str);
  Qassert(infos.size() >= 1);
  const std::string ndim_prop = "ndim: ";
  Qassert(infos[0].compare(0, ndim_prop.size(), ndim_prop) == 0);
  const Long ndim = read_long(std::string(infos[0], ndim_prop.size()));
  Qassert(ndim == (Long)infos.size() - 1);
  for (Int i = 1; i < (Int)infos.size(); ++i) {
    info.push_back(read_lat_dim(infos[i]));
  }
  return info;
}

}  // namespace qlat
