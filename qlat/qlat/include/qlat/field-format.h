#pragma once

#include <qlat-utils/show.h>

#include <string>

namespace qlat
{  //

// Internal C++ selectors for field I/O.  The public Python API binds plain
// strings only; these enum values are not exposed as Python enum types.
enum class FieldEndian {
  Auto = 0,
  Native = 1,
  Little = 2,
  Big = 3,
};

enum class FieldPrecision {
  Native = 0,
  Double = 1,
  Float = 2,
};

API FieldEndian field_endian_from_string(const std::string& endian);
API FieldPrecision field_precision_from_string(const std::string& precision);

}  // namespace qlat
