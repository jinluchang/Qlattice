#pragma once

#include <mpi.h>

#include <string>

namespace qlat
{  //

template <typename M>
struct IsMpiDataType {
  static constexpr bool value = false;
  static constexpr bool is_complex = false;
  using ElementaryType = M;
  static const std::string get_type_name() { return "unknown_type"; }
  static MPI_Datatype get_mpi_datatype() { return MPI_BYTE; }
};

}  // namespace qlat
