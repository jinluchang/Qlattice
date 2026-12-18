#pragma once

#include <qlat-utils/lat-data.h>
#include <qlat-utils/mpi-auto.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/utils-vec.h>
#include <qlat-utils/utils.h>

#include <cstdint>
#include <cstring>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace qlat
{  //

// ------------------------------------------

// ------------------------------------------
// Element-tagged containers.  `LatDataT<T>` is the canonical C++ container;
// the six supported element tags are checked by
// `IsBasicLatDataType<T>::value`.
// There are no separate concrete container structs.

// Element-tagged container helpers are plain function templates defined in
// lib/lat-data-templates-impl.h; the guarded LatDataT class head rejects
// unsupported element types.

// ------------------------------------------

// LatData public operations throw standard C++ exceptions:
// std::invalid_argument for invalid arguments/preconditions and
// std::runtime_error for runtime, collective, or I/O failures.  The message
// begins with a canonical "<PythonExceptionName>: " tag (ValueError,
// TypeError, BufferError, FileNotFoundError, OSError, or RuntimeError) followed
// by the human-readable error message; Cython strips that tag when mapping to
// the Python exception taxonomy.

// ------------------------------------------

LatDim lat_dim_number(const std::string& name, const Long start, const Long end,
                      const Long inc = 1);

API Long lat_info_size(const LatInfo& info, const Int level = 0);

template <typename VecS>
LatDim lat_dim_string(const std::string& name, const VecS& indices)
{
  LatDim dim;
  dim.name = name;
  dim.size = indices.size();
  for (Int i = 0; i < dim.size; ++i) {
    dim.indices.push_back(indices[i]);
  }
  return dim;
}

Long lat_dim_idx(const LatDim& dim, const std::string& idx);

API Long lat_dim_idx(const LatDim& dim, const Long& idx);

template <typename VecS>
Long lat_info_offset(const LatInfo& info, const VecS& idx)
// will return offset at the level the idx specify
// VecS can be std::vector<std::string> or std::vector<Long>
// or can be array of certain length
{
  Qassert((Long)idx.size() <= (Long)info.size());
  Long ret = 0;
  for (Int i = 0; i < (Int)idx.size(); ++i) {
    const Long k = lat_dim_idx(info[i], idx[i]);
    ret = ret * info[i].size + k;
  }
  return ret;
}

API std::string idx_name(const LatDim& dim, const Long idx);

API bool operator==(const LatDim& d1, const LatDim& d2);

API bool operator!=(const LatDim& d1, const LatDim& d2);

// ------------------------------------------
// Element-tagged container helpers.

// Declarations for definitions in lib/lat-data-templates-impl.h.
template <typename T>
bool is_initialized(const LatDataT<T>& ld);

template <typename T>
void clear(LatDataT<T>& ld);

template <typename T>
Long lat_data_size(const LatDataT<T>& ld, const Int level = 0);

template <typename T>
bool is_zero(const LatDataT<T>& ld);

template <typename T>
Vector<T> get_data(const LatDataT<T>& ld);

template <typename T>
ConstVector<T> get_data_const(const LatDataT<T>& ld);

template <typename T>
void set_zero(LatDataT<T>& ld);

template <typename T>
bool is_matching(const LatDataT<T>& ld1, const LatDataT<T>& ld2);

template <typename T>
Vector<T> lat_data_get(LatDataT<T>& ld);

template <typename T>
ConstVector<T> lat_data_get_const(const LatDataT<T>& ld);

template <typename T>
void lat_data_alloc(LatDataT<T>& ld);

template <typename T, typename VecS>
Long lat_data_offset(const LatDataT<T>& ld, const VecS& idx)
// will return offset at the level the idx specify
// VecS can be std::vector<std::string> or std::vector<Long>
// or can be array of certain length
{
  return lat_info_offset(ld.info, idx);
}

template <typename T, typename VecS>
Vector<T> lat_data_get(LatDataT<T>& ld, const VecS& idx)
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  Vector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <typename T, typename VecS>
ConstVector<T> lat_data_get_const(const LatDataT<T>& ld, const VecS& idx)
{
  const Long offset = lat_data_offset(ld, idx);
  const Long size = lat_data_size(ld, idx.size());
  Qassert(offset * size + size <= (Long)ld.res.size());
  ConstVector<T> ret(&ld.res[offset * size], size);
  return ret;
}

template <typename T>
Int glb_sum_in_place(LatDataT<T>& ld);

template <typename T>
Int bcast(LatDataT<T>& ld, const Int root);

// ------------------------------------------
// Element-typed display, norm and arithmetic.

template <typename T>
std::string show(const LatDataT<T>& ld);

template <typename T>
void print(const LatDataT<T>& ld);

template <typename T>
RealD qnorm(const LatDataT<T>& ld);

template <typename T>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const RealD factor);

template <typename T, QLAT_ENABLE_IF(is_complex<T>())>
const LatDataT<T>& operator*=(LatDataT<T>& ld, const ComplexD& factor);

template <typename T>
LatDataT<T> operator*(const LatDataT<T>& ld, const RealD factor);

template <typename T>
LatDataT<T> operator*(const RealD factor, const LatDataT<T>& ld);

template <typename T, QLAT_ENABLE_IF(is_complex<T>())>
LatDataT<T> operator*(const LatDataT<T>& ld, const ComplexD& factor);

template <typename T, QLAT_ENABLE_IF(is_complex<T>())>
LatDataT<T> operator*(const ComplexD& factor, const LatDataT<T>& ld);

template <typename T>
const LatDataT<T>& operator+=(LatDataT<T>& ld, const LatDataT<T>& ld1);

template <typename T>
const LatDataT<T>& operator-=(LatDataT<T>& ld, const LatDataT<T>& ld1);

template <typename T>
LatDataT<T> operator+(const LatDataT<T>& ld1, const LatDataT<T>& ld2);

template <typename T>
LatDataT<T> operator-(const LatDataT<T>& ld1, const LatDataT<T>& ld2);

template <typename T>
LatDataT<T> operator-(const LatDataT<T>& ld);

// Validate logical metadata and shape limits.  An empty return means no error;
// otherwise the returned string is the first validation error (stable order).
// This checks logical metadata/shape and payload-size limits only, not actual
// payload bytes/length/CRC or header-size limits.  There is no hidden trailing
// `re-im` dimension in the in-memory representation; the `.lat` codec
// owns that wire-only convention.
API std::string check_consistency(const LatInfo& info, const DataType dtype);
//

API LatData cast(const LatData& ld, const DataType to, const bool is_unsafe);

// Sum of squared magnitudes using a double accumulator for every supported
// dtype (integer elements are converted to double, so integer qnorm is
// approximate).
API RealD qnorm(const LatData& ld);

// Integer arithmetic on the element containers uses ordinary C++ Int/Long
// operations; overflow behavior is not pinned or wrapped.

// Public LatData collective operations.
API Int bcast(LatData& ld, const Int root);
//
API Int glb_sum_in_place(LatData& ld);
//
API LatData glb_sum(const LatData& ld);

// Existing node-0 helper names with the dtype-carrying wrapper.  The old
// typed overloads are removed.  The sync-node helpers use the collective MPI
// load protocol; save_info is node-0 only.
void API lat_data_save_info(const std::string& path, const LatData& ld);

void API
lat_data_load_sync_node(LatData& ld, const std::string& path,
                        const std::optional<DataType> target = std::nullopt);

LatData API
lat_data_load_sync_node(const std::string& path,
                        const std::optional<DataType> target = std::nullopt);

}  // namespace qlat
