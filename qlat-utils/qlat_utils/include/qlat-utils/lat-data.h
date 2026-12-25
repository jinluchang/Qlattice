#pragma once

#include <qlat-utils/complex.h>
#include <qlat-utils/data-type.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/vector.h>

#include <optional>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

namespace qlat
{  //

struct DataView;
struct QFile;

struct API LatDim {
  std::string name;
  Long size;                         // size of this dimension
  std::vector<std::string> indices;  // indices names
                                     // (default: "-1", "-2", "-3", ...)
                                     // If indices.size() < size then example
                                     // will be indices[0], indices[1], "-3",
                                     // "-4", ... Duplicate labels are allowed
                                     // in the metadata, but lat_dim_idx
                                     // rejects ambiguous lookups.
  //
  LatDim() { size = 0; }
};

typedef std::vector<LatDim> LatInfo;

// ------------------------------------------

template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>
struct API LatDataT {
  LatInfo info;
  vector<T> res;
  //
  static_assert(IsBasicLatDataType<T>::value,
                "LatDataT<T> requires T to be ComplexD, RealD, ComplexF, "
                "RealF, Long, Int, or Char");
  //
  LatDataT();
  LatDataT(const LatDataT&) = default;
  LatDataT(LatDataT&&) noexcept = default;
  ~LatDataT() = default;
  LatDataT& operator=(const LatDataT& other);
  LatDataT& operator=(LatDataT&&) noexcept = default;
  //
  void init();
  //
  Int ndim() const;
  T* data();
  const T* data() const;
  //
  // Host-accessible memory view of the payload.  Cpu, Both (via its Cpu side)
  // and legacy compatibility Uvm are accepted; Acc/Comm/CommAcc throw
  // std::invalid_argument with a "ValueError: DataView: ..." tag.  The view is
  // non-owning.
  DataView view();
  //
  DataView view() const;
};

// ------------------------------------------
// LatData: C++17 type-erased handle over the seven element-tagged containers.
// The handle carries the authoritative seven-way dtype (DataType, defined in
// <qlat-utils/data-type.h>, included above) and the canonical element payload
// (complex elements stored as ComplexD/ComplexF).  All file I/O goes through
// this handle.  Payloads are host-only Cpu storage (no set_mem_type /
// get_mem_type): construction, copy assignment, cast, save/load and MPI
// operations stage legacy non-Cpu input (Uvm/Both/Acc) into Cpu storage.

using LatDataPayload =
    std::variant<LatDataT<ComplexD>, LatDataT<RealD>, LatDataT<ComplexF>,
                 LatDataT<RealF>, LatDataT<Long>, LatDataT<Int>,
                 LatDataT<Char>>;

struct API LatData {
  LatDataPayload data;
  DataType dtype;
  //
  LatData(LatDataPayload&& payload, const DataType dtype_arg);
  //
  LatData();  // shape-() scalar ComplexD, one zero logical element
  //
  explicit LatData(const DataType dtype_arg);  // shape-() scalar of dtype
  //
  LatData(const LatData& other);
  //
  LatData(LatData&& other) noexcept;
  //
  ~LatData() = default;
  //
  static LatDataPayload make_scalar_payload(const DataType dtype_arg);
  //
  static void validate_payload(const LatDataPayload& payload,
                               const DataType dtype_arg);
  //
  LatData& operator=(const LatData& other);
  //
  // A destination with live host view pins rejects replacement (tagged
  // BufferError); view operations themselves live on the payload vector.
  LatData& operator=(LatData&& other);
  //
  // Bridge from an element-tagged container.  T is one of the whitelisted
  // element types (ComplexD, RealD, ComplexF, RealF, Long, Int, Char); it
  // determines the dtype, so no dtype argument is needed.  Logical metadata and
  // the shape/payload invariants are validated, and the resulting LatData
  // payload is a Cpu copy (legacy non-Cpu input is staged from its host side).
  template <typename T>
  static LatData from_typed(const LatDataT<T>& ld);
  //
  // Validated factory for an owned zero-filled object of the requested dtype
  // and logical metadata.  Handles shape-() scalars (one element), empty and
  // huge-empty shapes (zero elements) without materializing any payload bytes
  // or using NumPy.  The metadata names and label indices are preserved.
  static LatData from_info(const LatInfo& info, const DataType dtype_arg);
  //
  bool is_scalar() const;
  //
  bool is_empty() const;
  //
  bool is_complex() const;
  //
  LatInfo info() const;
  //
  // Non-owning runtime-typed view of the payload.  The owning LatData must
  // outlive the view; the view carries no lifetime guard.
  DataView view();
  //
  DataView view() const;
  //
  // Host-view pins.  The count lives on the payload vector's shared Memory
  // slot (so aliases of the same storage share it) and is used by the Python
  // buffer protocol: acquire_view()/release_view() bracket each live buffer
  // export, get_view_count() reports the count, and assert_no_host_views()
  // throws a tagged BufferError when any host view is live.  LatData is
  // host-only and has no set_mem_type.
  Long get_view_count() const;
  void acquire_view() const;
  void release_view() const;
  void assert_no_host_views(const char* operation) const;
  //
  // View-safe metadata replacement: changes only info/names/labels and
  // preserves the existing payload storage (and thus live raw views).  The
  // new metadata must keep the current dtype, dimensions, and dimension sizes.
  void set_info_in_place(const LatInfo& info);
  //
  // Direct element-tagged access to the active container.  T is the element
  // type; a mismatch throws std::runtime_error with a "TypeError: " tag.
  template <typename T>
  LatDataT<T>& as_typed();
  //
  template <typename T>
  const LatDataT<T>& as_typed() const;
  //
  // .lat serialization; no state/dtype/magic/trailer fields in the
  // file.  save() writes on node 0 only; save_node() is local.
  void save(const std::string& path) const;
  //
  void save_node(const std::string& path) const;
  //
  std::string save_str() const;
  //
  // Collective load (definition provided by P1-03).
  void load(const std::string& path,
            const std::optional<DataType> target = std::nullopt);
  //
  // Local load variants.
  void load_node(const std::string& path,
                 const std::optional<DataType> target = std::nullopt);
  //
  void load_str(std::string& content,
                const std::optional<DataType> target = std::nullopt);
  //
  void load(QFile& qfile, const std::optional<DataType> target = std::nullopt);
};

}  // namespace qlat
