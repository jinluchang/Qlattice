#pragma once

#include <qlat-utils/coordinate.h>
#include <qlat-utils/core.h>
#include <qlat-utils/data-type.h>
#include <qlat-utils/data-view.h>
#include <qlat-utils/mat-vec.h>
#include <qlat-utils/mat.h>
#include <qlat-utils/matrix-hmc.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/utils-vec.h>
#include <qlat/config.h>
#include <qlat/env.h>
#include <qlat/field-meta.h>

#include <cstdint>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "qlat-utils/types.h"

namespace qlat
{  //

template <typename M, typename N>
void vector_share_cast(vector<M>& dst, const vector<N>& src)
// Replaces dst with a cheap share of src's owned bank slot (byte cast).
{
  qassert(0 <= src.n);
  dst.release_memory();
  dst.n = 0;
  if (src.memory_view.memory_index >= 0) {
    const Long total_size = src.memory_view.get_slot_size();
    qassert(total_size == src.n * (Long)sizeof(N));
    qassert(total_size % (Long)sizeof(M) == 0);
    dst.n = total_size / (Long)sizeof(M);
    qassert(dst.n * (Long)sizeof(M) == total_size);
    dst.memory_view = src.memory_view;
  } else {
    qassert(src.n == 0);
  }
}

template <typename M>
inline void detach_shared_buffer(vector<M>& v)
{
  // Generic type-erased handles hold cheap vector copies that share the
  // storage slot. Detach before a deep-copy assignment needs sole ownership.
  if (v.get_memory_index() >= 0 and not v.can_write_memory()) {
    const MemType mem_type = v.get_mem_type();
    v.release_memory();
    if (mem_type != get_default_mem_type()) {
      v.set_mem_type(mem_type);
    }
  }
}

struct API GeometryNode {
  bool initialized;
  // About node geometry.
  Int num_node;
  // num_node = size_node[0] * size_node[1] * size_node[2] * size_node[3]
  Int id_node;
  // id_node = get_id_node()
  // 0 <= id_node < num_node
  Coordinate size_node;
  Coordinate coor_node;
  // 0 <= coor_node[i] < size_node[i]
  //
  qacc GeometryNode() { init(); }
  qacc GeometryNode(const Coordinate& coor_node_, const Coordinate& size_node_)
  {
    init(coor_node_, size_node_);
  }
  qacc GeometryNode(const Int id_node_, const Coordinate& size_node_)
  {
    init(id_node_, size_node_);
  }
  //
  qacc void init()
  {
    initialized = false;
    num_node = 0;
    id_node = 0;
    size_node.init();
    coor_node.init();
  }
  qacc void init(const Coordinate& coor_node_, const Coordinate& size_node_)
  {
    const Int id_node_ = index_from_coordinate(coor_node_, size_node_);
    const Int num_node_ = volume(size_node_);
    initialized = true;
    num_node = num_node_;
    id_node = id_node_;
    size_node = size_node_;
    coor_node = coor_node_;
  }
  qacc void init(const Int id_node_, const Coordinate& size_node_)
  {
    // An empty node grid (a zero extent in size_node) has no coordinate to
    // derive; use the origin instead of dividing by a zero extent
    // (qlat-issue-9).  num_node is then volume(size_node) == 0.
    const Coordinate coor_node_ =
        volume(size_node_) == 0 ? Coordinate()
                                : coordinate_from_index(id_node_, size_node_);
    init(coor_node_, size_node_);
  }
};

std::string show(const GeometryNode& geon);

qacc bool operator==(const GeometryNode& geon1, const GeometryNode& geon2)
{
  return geon1.initialized == geon2.initialized &&
         geon1.num_node == geon2.num_node && geon1.id_node == geon2.id_node &&
         geon1.size_node == geon2.size_node &&
         geon1.coor_node == geon2.coor_node;
}

qacc bool operator!=(const GeometryNode& geon1, const GeometryNode& geon2)
{
  return !(geon1 == geon2);
}

API GeometryNode& get_geometry_node_internal();

inline const GeometryNode& get_geometry_node()
{
  return get_geometry_node_internal();
}

// --------------------

struct API Geometry {
  bool initialized;
  //
  GeometryNode geon;
  //
  Int eo;                // 0:full; 1:odd ; 2:even
                         //
  Coordinate node_site;  // size of the coordinate on local node.
  Coordinate expansion_left;
  Coordinate expansion_right;
  //
  Coordinate node_site_expanded;
  // node_site_expanded[i] = expansion_left[i] + node_site[i] +
  // expansion_right[i]
  //
  bool is_only_local;
  //
  qacc Geometry() { init(); }
  //
  Geometry(const Coordinate& total_site);
  //
  qacc void init()
  {
    initialized = false;
    geon.init();
    eo = 0;
    node_site.init();
    expansion_left.init();
    expansion_right.init();
    node_site_expanded.init();
    is_only_local = false;
  };
  qacc void init(const GeometryNode& geon_, const Coordinate& node_site_)
  {
    init();
    geon = geon_;
    node_site = node_site_;
    reset_node_site_expanded();
    initialized = true;
  }
  qacc void init(const Coordinate& coor_node_, const Coordinate& size_node_,
                 const Coordinate& node_site_)
  {
    GeometryNode geon;
    geon.init(coor_node_, size_node_);
    init(geon, node_site_);
  }
  qacc void init(const Int id_node_, const Coordinate& size_node_,
                 const Coordinate& node_site_)
  {
    GeometryNode geon;
    geon.init(id_node_, size_node_);
    init(geon, node_site_);
  }
  void init(const Coordinate& total_site);
  //
  qacc void reset_node_site_expanded()
  {
    is_only_local = true;
    for (Int i = 0; i < DIMN; ++i) {
      node_site_expanded[i] =
          expansion_left[i] + node_site[i] + expansion_right[i];
      if (expansion_left[i] != 0 or expansion_right[i] != 0) {
        is_only_local = false;
      }
    }
  }
  //
  qacc void resize(const Coordinate& expansion_left_,
                   const Coordinate& expansion_right_)
  {
    expansion_left = expansion_left_;
    expansion_right = expansion_right_;
    for (Int i = 0; i < DIMN; ++i) {
      if (geon.size_node[i] == 1) {
        expansion_left[i] = 0;
        expansion_right[i] = 0;
      }
    }
    reset_node_site_expanded();
  }
  qacc void resize(const Int thick)
  {
    const Coordinate expansion(thick, thick, thick, thick);
    resize(expansion, expansion);
  }
  //
  qacc Coordinate mirror(const Coordinate& xl) const
  // avoid communicate in direction mu when geon.size_node[mu] == 1
  {
    Coordinate ret = xl;
    for (Int mu = 0; mu < DIMN; ++mu) {
      // `node_site[mu] != 0` keeps an empty geometry (zero extents) from
      // calling mod() with a zero length, which asserts and throws.
      if (geon.size_node[mu] == 1 and node_site[mu] != 0) {
        ret[mu] = mod(xl[mu], node_site[mu]);
      }
    }
    return ret;
  }
  //
  qacc Long offset_from_coordinate(const Coordinate& xl,
                                   const Int multiplicity) const
  {
    Coordinate xe = mirror(xl);
    if (eo == 0) {
      xe = xe + expansion_left;
      return qlat::index_from_coordinate(xe, node_site_expanded) * multiplicity;
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site % 2 == Coordinate());
      qassert(eo_from_coordinate(xl) == eo);
      xe = xe + expansion_left;
      return qlat::index_from_coordinate(xe, node_site_expanded) / 2 *
             multiplicity;
    }
  }
  //
  qacc Coordinate coordinate_from_offset(const Long offset,
                                         const Int multiplicity) const
  // 0 <= offset < local_volume_expanded() * multiplicity
  {
    Coordinate xl;
    // An empty geometry owns no site; return the zero coordinate rather than
    // dividing by a zero extent.
    if (qlat::volume(node_site_expanded) == 0) {
      return xl;
    }
    if (eo == 0) {
      xl = qlat::coordinate_from_index(offset / multiplicity,
                                       node_site_expanded);
      xl = xl - expansion_left;
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site % 2 == Coordinate());
      xl = qlat::coordinate_from_index(offset / multiplicity * 2,
                                       node_site_expanded);
      xl = xl - expansion_left;
      if (eo_from_coordinate(xl) != eo) {
        xl = qlat::coordinate_from_index(offset / multiplicity * 2 + 1,
                                         node_site_expanded);
        xl = xl - expansion_left;
      }
    }
    return xl;
  }
  //
  qacc Long index_from_coordinate(const Coordinate& xl) const
  // 0 <= index < local_volume()
  {
    const Coordinate xm = mirror(xl);
    if (eo == 0) {
      return qlat::index_from_coordinate(xm, node_site);
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site % 2 == Coordinate());
      qassert(eo_from_coordinate(xl) == eo);
      return qlat::index_from_coordinate(xm, node_site) / 2;
    }
  }
  //
  qacc Coordinate coordinate_from_index(const Long index) const
  // get local coordinate from index
  // 0 <= index < local_volume()
  {
    // An empty geometry owns no site; return the zero coordinate rather than
    // dividing by a zero extent (qlat-issue-9).
    if (local_volume() == 0) {
      return Coordinate();
    }
    if (eo == 0) {
      return qlat::coordinate_from_index(index, node_site);
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site % 2 == Coordinate());
      Coordinate xl = qlat::coordinate_from_index(index * 2, node_site);
      if (eo_from_coordinate(xl) != eo) {
        xl = qlat::coordinate_from_index(index * 2 + 1, node_site);
      }
      return xl;
    }
  }
  //
  qacc Long offset_from_index(const Long index, Int multiplicity) const
  {
    return offset_from_coordinate(coordinate_from_index(index), multiplicity);
  }
  //
  qacc Long g_index_from_g_coordinate(const Coordinate& xg) const
  {
    const Coordinate ts = total_site();
    // An empty geometry has a zero total extent; mod() would assert on the
    // zero length, so return 0 (qlat-issue-9).
    if (qlat::volume(ts) == 0) {
      return 0;
    }
    return qlat::index_from_coordinate(mod(xg, ts), ts);
  }
  //
  qacc bool is_on_node(const Coordinate& xl) const
  {
    for (Int mu = 0; mu < DIMN; mu++) {
      if (not((-expansion_left[mu] <= xl[mu] and
               xl[mu] < node_site[mu] + expansion_right[mu]) or
              geon.size_node[mu] == 1)) {
        return false;
      }
    }
    return eo == 0 or eo_from_coordinate(xl) == eo;
  }
  //
  qacc bool is_local(const Coordinate& xl) const
  {
    for (Int mu = 0; mu < DIMN; mu++) {
      if (not((0 <= xl[mu] and xl[mu] < node_site[mu]) or
              geon.size_node[mu] == 1)) {
        return false;
      }
    }
    return eo == 0 or eo_from_coordinate(xl) == eo;
  }
  //
  qacc const Coordinate& local_site() const { return node_site; }
  //
  qacc Long local_volume() const
  {
    if (eo == 0) {
      return node_site[0] * node_site[1] * node_site[2] * node_site[3];
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site[0] % 2 == 0);
      return node_site[0] * node_site[1] * node_site[2] * node_site[3] / 2;
    }
  }
  //
  qacc Long local_volume_expanded() const
  {
    if (eo == 0) {
      return node_site_expanded[0] * node_site_expanded[1] *
             node_site_expanded[2] * node_site_expanded[3];
    } else {
      qassert(eo == 1 or eo == 2);
      qassert(node_site[0] % 2 == 0);
      qassert(node_site_expanded[0] % 2 == 0);
      return node_site_expanded[0] * node_site_expanded[1] *
             node_site_expanded[2] * node_site_expanded[3] / 2;
    }
  }
  //
  qacc Coordinate total_site() const { return node_site * geon.size_node; }
  //
  qacc Long total_volume() const { return local_volume() * geon.num_node; }
  //
  qacc Long spatial_volume() const
  {
    // An empty geometry (zero extent) has zero volume; guard the division so
    // that it returns 0 instead of raising SIGFPE (qlat-issue-9).
    const Long time_size = node_site[3] * geon.size_node[3];
    if (time_size == 0) {
      return 0;
    }
    return total_volume() / time_size;
  }
  //
  qacc Coordinate coordinate_g_from_l(const Coordinate& xl) const
  {
    const Coordinate xg = xl + geon.coor_node * node_site;
    return xg;
  }
  //
  qacc Coordinate coordinate_l_from_g(const Coordinate& xg) const
  {
    const Coordinate xl = xg - geon.coor_node * node_site;
    return xl;
  }
  //
  qacc Long index_from_g_coordinate(const Coordinate& xg) const
  // 0 <= index < local_volume()
  {
    const Coordinate xl = coordinate_l_from_g(xg);
    return index_from_coordinate(xl);
  }
  //
  qacc Coordinate g_coordinate_from_index(const Long index) const
  // get global coordinate from index
  // 0 <= index < local_volume()
  {
    const Coordinate xl = coordinate_from_index(index);
    return coordinate_g_from_l(xl);
  }
};

template <>
struct IsBasicDataType<Geometry> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  using ElementaryType = Char;
  static const std::string get_type_name() { return "Geometry"; }
};

std::string show(const qlat::Geometry& geo);

qacc bool operator==(const Geometry& geo1, const Geometry& geo2)
{
  return geo1.initialized == geo2.initialized && geo1.eo == geo2.eo &&
         geo1.geon == geo2.geon && geo1.node_site == geo2.node_site &&
         geo1.expansion_left == geo2.expansion_left &&
         geo1.expansion_right == geo2.expansion_right &&
         geo1.node_site_expanded == geo2.node_site_expanded &&
         geo1.is_only_local == geo2.is_only_local;
}

qacc bool operator!=(const Geometry& geo1, const Geometry& geo2)
{
  return !(geo1 == geo2);
}

qacc Geometry geo_resize(const Geometry& geo_, const Int thick = 0)
{
  Geometry geo = geo_;
  geo.resize(thick);
  return geo;
}

qacc Geometry geo_resize(const Geometry& geo_,
                         const Coordinate& expansion_left_,
                         const Coordinate& expansion_right_)
{
  Geometry geo = geo_;
  geo.resize(expansion_left_, expansion_right_);
  return geo;
}

qacc Geometry geo_eo(const Geometry& geo_, const Int eo_ = 0)
// 0:regular; 1:odd; 2:even
{
  Geometry geo = geo_;
  geo.eo = eo_;
  return geo;
}

qacc bool is_matching_geo(const Geometry& geo1, const Geometry& geo2)
{
  return geo1.initialized == geo2.initialized && geo1.geon == geo2.geon &&
         geo1.node_site == geo2.node_site;
}

qacc bool is_matching_geo_included(const Geometry& geo1, const Geometry& geo2)
// return if geo1 is included in geo2
{
  bool include = is_matching_geo(geo1, geo2);
  for (Int i = 0; i < 4; i++) {
    if (geo2.expansion_left[i] < geo1.expansion_left[i]) {
      include = false;
    }
  }
  for (Int i = 0; i < 4; i++) {
    if (geo2.expansion_right[i] < geo1.expansion_right[i]) {
      include = false;
    }
  }
  return include;
}

template <typename FT>
inline bool field_needs_storage_replace(const FT& dst, const FT& src)
// True when a FieldT copy assignment replaces or reallocates dst's payload
// storage instead of writing an equal-size payload in place.  In-place writes
// remain allowed while a host view is pinned; replacement paths preflight
// assert_no_host_views() so a live view raises a catchable BufferError instead
// of hitting the noexcept release path.
{
  if (not dst.initialized or not src.initialized) {
    return true;
  }
  const Geometry geo_local = geo_resize(src.geo.get());
  return dst.multiplicity != src.multiplicity or
         not is_matching_geo_included(geo_local, dst.get_geo());
}

inline void assert_slot_releases_no_host_views(
    const std::vector<const MemoryView*>& slots, const char* operation)
// Preflight the destination storage containers an operation will release.
// Throwing is required only when the operation would drop the last reference
// to a slot that still has live host views: a shared slot (its
// get_slot_ref_count() exceeds the number of releases listed here) keeps its
// storage alive through the remaining handles, and Memory::release_ref only
// asserts view_count == 0 on the last release.  Counting every released
// handle also covers aliased destination containers sharing one slot.
{
  for (const MemoryView* const slot : slots) {
    if (slot->memory_index < 0 or slot->get_view_count() == 0) {
      continue;
    }
    Long n_releases = 0;
    for (const MemoryView* const other : slots) {
      if (other->memory_index == slot->memory_index) {
        ++n_releases;
      }
    }
    if (slot->get_slot_ref_count() <= n_releases) {
      slot->assert_no_host_views(operation);
    }
  }
}

template <typename V>
inline void assert_slot_release_no_host_views(const V& v, const char* operation)
{
  assert_slot_releases_no_host_views({&v.memory_view}, operation);
}

template <typename FT>
inline void assert_field_release_no_host_views(const FT& f,
                                               const char* operation)
{
  assert_slot_releases_no_host_views({&f.field.memory_view, &f.geo.memory_view},
                                     operation);
}

inline void set_geo_box(box<Geometry>& geo_box, const Geometry& geo_new,
                        const MemType mem_type)
// Replace the box handle with a fresh owning Geometry.  The old boxed
// Geometry (which may be shared/cached and viewed) is never written through.
// Geometry boxes are always dual Cpu+Acc memory; mem_type is kept in the
// signature for API compatibility and ignored.
{
  (void)mem_type;
  box<Geometry> new_box;
  new_box.set_mem_type(MemType::Both);
  new_box.set(geo_new);
  geo_box = std::move(new_box);
}

inline void ensure_geo_box_both(box<Geometry>& dst)
// Geometry boxes must keep host and accelerator access regardless of the
// field payload memory type.  Shared owned slots are converted in place so
// that all handles observe Both; an external slot is copied into a fresh Both
// box.
{
  if (dst.get_mem_type() == MemType::Both) {
    return;
  }
  if (dst.memory_view.memory_index >= 0 and
      not dst.memory_view.is_slot_owned()) {
    const Geometry value = dst.get();
    set_geo_box(dst, value, MemType::Both);
    return;
  }
  dst.set_mem_type(MemType::Both);
}

inline void copy_geo_box_both(box<Geometry>& dst, const box<Geometry>& src)
// Copy a Geometry box handle (sharing when possible) and enforce Both.
{
  dst = box<Geometry>(src);
  ensure_geo_box_both(dst);
}

inline void swap_geo_boxes(box<Geometry>& geo_box1, box<Geometry>& geo_box2)
// View-safe geometry box handle swap (does not write boxed Geometry values).
{
  swap_box_handles(geo_box1, geo_box2);
  ensure_geo_box_both(geo_box1);
  ensure_geo_box_both(geo_box2);
}

inline MemType selection_metadata_mem_type()
// Memory type for selection metadata (PointsSelection::xgs and the four
// FieldSelection metadata containers).  Selection metadata is dual-buffer
// Both on CUDA/HIP so host builders and device kernels stay in sync through
// sync_to_cpu/sync_to_acc; CPU-only builds use the explicit Cpu label (Both
// has a single Cpu buffer there anyway).
{
  return is_both_dual_mem_type(MemType::Both) ? MemType::Both : MemType::Cpu;
}

// --------------------

template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct API SelectedPointsT;

enum struct PointsDistType : Int {
  Global,  // Default
  Full,    // Similar to FieldT
  Local,   // Similar to SelectedFieldT
  Random,  // Shuffle based on coordinate
  Other,
};

std::string show(const PointsDistType points_dist_type);

PointsDistType read_points_dist_type(const std::string& points_dist_type_str);

struct API PointsSelection {
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node
                                    // has the same data)
  Coordinate total_site;
  vector<Coordinate> xgs;
  //
  PointsSelection() { init(); }
  PointsSelection(const PointsSelection&) = default;
  PointsSelection(PointsSelection&&) noexcept = default;
  PointsSelection(
      const Coordinate& total_site_, const Long n_points_,
      const PointsDistType points_dist_type_ = PointsDistType::Global)
  {
    init(total_site_, n_points_, points_dist_type_);
  }
  PointsSelection(const Coordinate& total_site_,
                  const std::vector<Coordinate>& xgs_)
  {
    init(total_site_, xgs_);
  }
  //
  void init();
  void init(const Coordinate& total_site_, const Long n_points_,
            const PointsDistType points_dist_type_ = PointsDistType::Global);
  void init(const Coordinate& total_site_, const std::vector<Coordinate>& xgs_);
  void init(const Coordinate& total_site_, const vector<Coordinate>& xgs_);
  void init(const Coordinate& total_site_,
            const SelectedPointsT<Coordinate>& spx);
  //
  PointsSelection& operator=(const PointsSelection& psel);
  PointsSelection& operator=(PointsSelection&& psel);
  //
  void set_mem_type(const MemType mem_type) const
  {
    xgs.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return xgs.get_mem_type(); }
  void acquire_view() const { xgs.acquire_view(); }
  void release_view() const { xgs.release_view(); }
  Long get_view_count() const { return xgs.get_view_count(); }
  void assert_no_host_views(const char* operation) const
  {
    xgs.assert_no_host_views(operation);
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    xgs.sync_to_acc(offset, count);
  }
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    xgs.sync_to_cpu(offset, count);
  }
  //
  qacc Long size() const { return xgs.size(); }
  qacc const Coordinate* data() const { return get_data(xgs).data(); }
  qacc Coordinate* data() { return get_data(xgs).data(); }
  DataView view()
  {
    check_dataview_mem_type(xgs.get_mem_type());
    void* p = xgs.size() > 0 ? static_cast<void*>(xgs.data()) : nullptr;
    return DataView(p, DataType::Coordinate, std::vector<Long>{xgs.size()});
  }
  DataView view() const
  {
    check_dataview_mem_type(xgs.get_mem_type());
    const void* p =
        xgs.size() > 0 ? static_cast<const void*>(xgs.data()) : nullptr;
    return DataView(p, DataType::Coordinate, std::vector<Long>{xgs.size()});
  }
  qacc const Coordinate* data_acc() const
  {
    return get_data_acc_const(xgs).data();
  }
  qacc Coordinate* data_acc() { return get_data_acc(xgs).data(); }
  //
  qacc const Coordinate& operator[](const Long i) const { return xgs[i]; }
  qacc Coordinate& operator[](const Long i) { return xgs[i]; }
  //
  void resize(const Long size);
  //
  SelectedPointsT<Coordinate> as_selected_points() const;
  //
  void push_back_slow(const Coordinate& xg);  // Try to avoid. Very inefficient.
};

inline PointsSelection& PointsSelection::operator=(const PointsSelection& psel)
{
  if (this == &psel) {
    return *this;
  }
  const char* const operation = "PointsSelection::operator=";
  // A same-size copy into an unshared destination writes in place and stays
  // allowed under a view.  Every other path releases/reallocates xgs.
  const bool in_place = xgs.get_memory_index() >= 0 and
                        xgs.size() == psel.xgs.size() and
                        xgs.can_write_memory();
  if (not in_place) {
    assert_slot_release_no_host_views(xgs, operation);
  }
  initialized = psel.initialized;
  points_dist_type = psel.points_dist_type;
  total_site = psel.total_site;
  detach_shared_buffer(xgs);
  xgs = psel.xgs;
  return *this;
}

inline PointsSelection& PointsSelection::operator=(PointsSelection&& psel)
{
  if (this == &psel) {
    return *this;
  }
  assert_slot_release_no_host_views(xgs, "PointsSelection::operator=");
  initialized = psel.initialized;
  points_dist_type = psel.points_dist_type;
  total_site = psel.total_site;
  xgs = std::move(psel.xgs);
  return *this;
}

template <typename SP>
inline void assert_selected_points_release_no_host_views(
    const SP& sp, const char* operation, const bool include_points = true)
{
  std::vector<const MemoryView*> slots;
  if (include_points) {
    slots.push_back(&sp.points.memory_view);
  }
  slots.push_back(&sp.psel.xgs.memory_view);
  assert_slot_releases_no_host_views(slots, operation);
}

void qswap(PointsSelection& f1, PointsSelection& f2);

inline void share_points_selection(PointsSelection& dst,
                                   const PointsSelection& src)
// Replace dst with a cheap shared-memory copy of src (copy construction
// shares the xgs MemoryView; move assignment transfers the shared handle).
{
  if (&dst == &src) {
    return;
  }
  PointsSelection tmp(src);
  dst = std::move(tmp);
}

bool operator==(const PointsSelection& psel1, const PointsSelection& psel2);

bool operator!=(const PointsSelection& psel1, const PointsSelection& psel2);

qacc Vector<Coordinate> get_data_acc(const PointsSelection& psel)
{
  return get_data_acc(psel.xgs);
}

qacc ConstVector<Coordinate> get_data_acc_const(const PointsSelection& psel)
{
  return get_data_acc_const(psel.xgs);
}

// --------------------

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)>
struct API SelectedPointsT {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node
                                    // has the same data)
  Int multiplicity;
  Long n_points;
  vector<M> points;  // global quantity, same on each node if points_dist_type
  PointsSelection psel;
  //
  SelectedPointsT() { init(); }
  SelectedPointsT(const SelectedPointsT&) = default;
  SelectedPointsT(SelectedPointsT&&) noexcept = default;
  // == PointsDistType::Global
  // points.size() == n_points * multiplicity if initialized = true
  //
  void init();
  void init(const Long n_points_, const Int multiplicity_,
            const PointsDistType points_dist_type_);
  void init(const PointsSelection& psel, const Int multiplicity_);
  //
  void init_zero(const Long n_points_, const Int multiplicity_,
                 const PointsDistType points_dist_type_);
  void init_zero(const PointsSelection& psel, const Int multiplicity);
  //
  SelectedPointsT& operator=(const SelectedPointsT& other)
  {
    if (this == &other) {
      return *this;
    }
    const char* const operation = "SelectedPointsT::operator=";
    // Same-size in-place payload copies under a view stay allowed; resizing,
    // detaching a shared buffer, or growing a fresh vector replaces storage.
    const bool replace_points = points.get_memory_index() < 0 or
                                points.size() != other.points.size() or
                                not points.can_write_memory();
    // The selection handle is always reassigned; reject before touching any
    // member so a refused assignment leaves *this intact.  A shared
    // destination slot is safe to release; only the last reference to a
    // viewed slot is rejected.
    assert_selected_points_release_no_host_views(*this, operation,
                                                 replace_points);
    // A fresh, default-typed destination adopts the source payload type before
    // its first allocation (cheap copy).  An initialized or explicitly typed
    // destination keeps its type; the deep copy stages across types.
    if (points.get_memory_index() < 0 and
        other.points.get_mem_type() != points.get_mem_type()) {
      points.set_mem_type(other.points.get_mem_type());
    }
    initialized = other.initialized;
    points_dist_type = other.points_dist_type;
    multiplicity = other.multiplicity;
    n_points = other.n_points;
    detach_shared_buffer(points);
    points = other.points;
    share_points_selection(psel, other.psel);
    return *this;
  }
  SelectedPointsT& operator=(SelectedPointsT&& other)
  {
    if (this == &other) {
      return *this;
    }
    const char* const operation = "SelectedPointsT::operator=";
    assert_selected_points_release_no_host_views(*this, operation);
    initialized = other.initialized;
    points_dist_type = other.points_dist_type;
    multiplicity = other.multiplicity;
    n_points = other.n_points;
    points = std::move(other.points);
    psel = std::move(other.psel);
    return *this;
  }
  //
  void set_mem_type(const MemType mem_type) const
  {
    points.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return points.get_mem_type(); }
  void acquire_view() const { points.acquire_view(); }
  void release_view() const { points.release_view(); }
  Long get_view_count() const { return points.get_view_count(); }
  void assert_no_host_views(const char* operation) const
  {
    points.assert_no_host_views(operation);
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    points.sync_to_acc(offset, count);
  }
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    points.sync_to_cpu(offset, count);
  }
  //
  DataView view()
  {
    check_dataview_mem_type(points.get_mem_type());
    void* p = points.size() > 0 ? static_cast<void*>(points.data()) : nullptr;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n_points, multiplicity});
  }
  DataView view() const
  {
    check_dataview_mem_type(points.get_mem_type());
    const void* p =
        points.size() > 0 ? static_cast<const void*>(points.data()) : nullptr;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n_points, multiplicity});
  }
  //
  template <typename N>
  SelectedPointsT<N> as_type() const
  {
    TIMER("SelectedPointsT::as_type");
    Qassert(initialized);
    const Int total_size = multiplicity * sizeof(M);
    SelectedPointsT<N> sp;
    sp.initialized = initialized;
    sp.points_dist_type = points_dist_type;
    sp.multiplicity = total_size / sizeof(N);
    Qassert(sp.multiplicity * (Int)sizeof(N) == total_size);
    sp.n_points = n_points;
    vector_share_cast(sp.points, points);
    share_points_selection(sp.psel, psel);
    return sp;
  }
  //
  qacc M& get_elem(const Long& idx)
  {
    qassert(1 == multiplicity);
    return points[idx];
  }
  qacc const M& get_elem(const Long& idx) const
  {
    qassert(1 == multiplicity);
    return points[idx];
  }
  //
  qacc M& get_elem(const Long& idx, const Int m)
  {
    qassert(0 <= m and m < multiplicity);
    return points[idx * multiplicity + m];
  }
  qacc const M& get_elem(const Long& idx, const Int m) const
  {
    qassert(0 <= m and m < multiplicity);
    return points[idx * multiplicity + m];
  }
  //
  qacc Vector<M> get_elems(const Long idx)
  {
    return Vector<M>(&points[idx * multiplicity], multiplicity);
  }
  qacc ConstVector<M> get_elems_const(const Long idx) const
  {
    return ConstVector<M>(&points[idx * multiplicity], multiplicity);
  }
  qacc Vector<M> get_elems_acc(const Long idx)
  {
    return Vector<M>(get_data_acc(points).data() + idx * multiplicity,
                     multiplicity);
  }
  qacc ConstVector<M> get_elems_acc_const(const Long idx) const
  {
    return ConstVector<M>(
        get_data_acc_const(points).data() + idx * multiplicity, multiplicity);
  }
};

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedPointsT<M, B>::init()
{
  assert_selected_points_release_no_host_views(*this, "SelectedPointsT::init");
  initialized = false;
  points_dist_type = PointsDistType::Global;
  multiplicity = 0;
  n_points = 0;
  points.init();
  psel.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedPointsT<M, B>::init(const Long n_points_, const Int multiplicity_,
                                 const PointsDistType points_dist_type_)
{
  if (initialized) {
    Qassert(points_dist_type_ == points_dist_type);
    Qassert(multiplicity_ == multiplicity);
    Qassert(n_points_ == n_points);
    Qassert((Long)points.size() == n_points * multiplicity);
  } else {
    TIMER("SelectedPointsT::init(np,mult,dist)")
    init();
    initialized = true;
    points_dist_type = points_dist_type_;
    multiplicity = multiplicity_;
    n_points = n_points_;
    points.resize(n_points * multiplicity);
    if (1 == get_field_init()) {
      set_zero(*this);
    } else if (2 == get_field_init()) {
      set_u_rand(get_data(points), RngState(show(get_time())));
    } else {
      Qassert(0 == get_field_init());
    }
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedPointsT<M, B>::init(const PointsSelection& psel_,
                                 const Int multiplicity)
{
  init(psel_.size(), multiplicity, psel_.points_dist_type);
  share_points_selection(psel, psel_);
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedPointsT<M, B>::init_zero(const Long n_points_,
                                      const Int multiplicity_,
                                      const PointsDistType points_dist_type_)
{
  if (initialized) {
    Qassert(points_dist_type_ == points_dist_type);
    Qassert(multiplicity_ == multiplicity);
    Qassert(n_points_ == n_points);
    Qassert((Long)points.size() == n_points * multiplicity);
  } else {
    TIMER("SelectedPointsT::init_zero(np,mult,dist)")
    init();
    initialized = true;
    // Allocate at the container's current memory type.  Compute callers pick
    // Acc explicitly with ensure_acc()/init_for_compute() before calling;
    // cheap callers (zeros_like/assign) pre-set the source type here.
    points_dist_type = points_dist_type_;
    multiplicity = multiplicity_;
    n_points = n_points_;
    points.resize(n_points * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedPointsT<M, B>::init_zero(const PointsSelection& psel_,
                                      const Int multiplicity)
{
  init_zero(psel_.size(), multiplicity, psel_.points_dist_type);
  share_points_selection(psel, psel_);
}

template <typename M>
Vector<M> get_data(const SelectedPointsT<M>& sp)
{
  return get_data(sp.points);
}

template <typename M>
ConstVector<M> get_data_const(const SelectedPointsT<M>& sp)
{
  return get_data_const(sp.points);
}

template <typename M>
qacc Vector<M> get_data_acc(const SelectedPointsT<M>& sp)
{
  return get_data_acc(sp.points);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const SelectedPointsT<M>& sp)
{
  return get_data_acc_const(sp.points);
}

template <typename M>
qacc Vector<M> get_elems_acc(SelectedPointsT<M>& sp, const Long idx)
{
  return sp.get_elems_acc(idx);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const SelectedPointsT<M>& sp,
                                        const Long idx)
{
  return sp.get_elems_acc_const(idx);
}

template <typename M>
void set_zero(SelectedPointsT<M>& sp)
{
  TIMER("set_zero(SelectedPointsT)");
  set_zero(sp.points);
}

template <typename M>
void qswap(SelectedPointsT<M>& f1, SelectedPointsT<M>& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.points_dist_type, f2.points_dist_type);
  std::swap(f1.n_points, f2.n_points);
  std::swap(f1.multiplicity, f2.multiplicity);
  qswap(f1.points, f2.points);
  qswap(f1.psel, f2.psel);
}

template <typename M, typename N>
void qswap_cast(SelectedPointsT<M>& f1, SelectedPointsT<N>& f2)
{
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.points_dist_type, f2.points_dist_type);
  const Long data_size1 = f2.multiplicity * sizeof(N);
  const Long data_size2 = f1.multiplicity * sizeof(M);
  f1.multiplicity = data_size1 / sizeof(M);
  f2.multiplicity = data_size2 / sizeof(N);
  Qassert(f1.multiplicity * (Long)sizeof(M) == data_size1);
  Qassert(f2.multiplicity * (Long)sizeof(N) == data_size2);
  std::swap(f1.n_points, f2.n_points);
  qswap_cast(f1.points, f2.points);
  qswap(f1.psel, f2.psel);
}

template <typename M>
void qswap_cast(PointsSelection& f1, SelectedPointsT<M>& f2,
                Coordinate& total_site2)
{
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.points_dist_type, f2.points_dist_type);
  std::swap(f1.total_site, total_site2);
  Qassert(f2.multiplicity == 0 or
          (f2.multiplicity * sizeof(M) == sizeof(Coordinate)));
  if (f2.initialized) {
    f2.multiplicity = sizeof(Coordinate) / sizeof(M);
    Qassert(f2.multiplicity * sizeof(M) == sizeof(Coordinate));
  }
  qswap_cast(f1.xgs, f2.points);
}

// --------------------

enum struct MemOrder : Int {
  TZYXM,  // default (M stand for multiplicity)
  MTZYX,
};

template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct API FieldT {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  Int multiplicity;
  MemOrder mem_order;
  box<Geometry> geo;
  vector<M> field;
  //
  FieldT() { init(); }
  FieldT(const FieldT& other)
      : initialized(other.initialized),
        multiplicity(other.multiplicity),
        mem_order(other.mem_order),
        geo(other.geo),
        field(other.field)
  {
    ensure_geo_box_both(geo);
  }
  FieldT(FieldT&& other) noexcept
      : initialized(other.initialized),
        multiplicity(other.multiplicity),
        mem_order(other.mem_order),
        geo(std::move(other.geo)),
        field(std::move(other.field))
  {
    ensure_geo_box_both(geo);
  }
  //
  void init();
  void init(const Geometry& geo_, const Int multiplicity_);
  void init(const FieldT& f);
  //
  void init_zero(const Geometry& geo_, const Int multiplicity_);
  //
  FieldT& operator=(const FieldT& f);
  FieldT& operator=(FieldT&& f)
  {
    if (this == &f) {
      return *this;
    }
    // Replacing a destination that owns the last reference to a viewed slot
    // would release pinned storage.  A shared destination slot keeps its
    // storage alive through the other handles and is safe to drop.
    assert_field_release_no_host_views(*this, "FieldT::operator=");
    initialized = f.initialized;
    multiplicity = f.multiplicity;
    mem_order = f.mem_order;
    geo = std::move(f.geo);
    field = std::move(f.field);
    ensure_geo_box_both(geo);
    return *this;
  }
  //
  void set_mem_type(const MemType mem_type) const
  {
    field.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return field.get_mem_type(); }
  void acquire_view() const { field.acquire_view(); }
  void release_view() const { field.release_view(); }
  Long get_view_count() const { return field.get_view_count(); }
  void assert_no_host_views(const char* operation) const
  {
    field.assert_no_host_views(operation);
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    field.sync_to_acc(offset, count);
    geo.sync_to_acc();
  }
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    field.sync_to_cpu(offset, count);
    geo.sync_to_cpu();
  }
  //
  template <typename N>
  FieldT<N> as_type() const
  {
    TIMER("FieldT::as_type");
    Qassert(initialized);
    Qassert(mem_order == MemOrder::TZYXM);
    const Int total_size = multiplicity * sizeof(M);
    FieldT<N> f;
    f.initialized = initialized;
    f.multiplicity = total_size / sizeof(N);
    f.mem_order = mem_order;
    Qassert(f.multiplicity * (Int)sizeof(N) == total_size);
    copy_geo_box_both(f.geo, geo);
    vector_share_cast(f.field, field);
    return f;
  }
  //
  SelectedPointsT<M> as_selected_points() const
  {
    TIMER("FieldT::as_selected_points");
    const Geometry geo_local = geo.get();
    Qassert(geo_local.is_only_local);
    Qassert(mem_order == MemOrder::TZYXM);
    SelectedPointsT<M> f;
    f.initialized = initialized;
    f.points_dist_type = PointsDistType::Full;
    f.multiplicity = multiplicity;
    f.n_points = geo_local.local_volume();
    f.points = vector<M>(field);
    return f;
  }
  //
  qacc Geometry get_geo() const { return geo.get(); }
  //
  DataView view()
  {
    check_dataview_mem_type(field.get_mem_type());
    void* p = field.size() > 0 ? static_cast<void*>(field.data()) : nullptr;
    const Long n = multiplicity > 0 ? field.size() / multiplicity : 0;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n, multiplicity});
  }
  DataView view() const
  {
    check_dataview_mem_type(field.get_mem_type());
    const void* p =
        field.size() > 0 ? static_cast<const void*>(field.data()) : nullptr;
    const Long n = multiplicity > 0 ? field.size() / multiplicity : 0;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n, multiplicity});
  }
  //
  void set_geo(const Geometry& geo_new)
  // Replace the geometry metadata with a fresh box.  The field data is not
  // resized; the new geometry must describe the same expanded data layout.
  {
    Qassert(initialized);
    assert_slot_release_no_host_views(geo, "FieldT::set_geo");
    const Geometry geo_old = get_geo();
    Qassert(geo_new.initialized);
    Qassert(is_matching_geo(geo_new, geo_old));
    Qassert(geo_new.expansion_left == geo_old.expansion_left);
    Qassert(geo_new.expansion_right == geo_old.expansion_right);
    Qassert(geo_new.node_site_expanded == geo_old.node_site_expanded);
    Qassert(geo_new.is_only_local == geo_old.is_only_local);
    Qassert(geo_new.local_volume_expanded() * multiplicity == field.size());
    set_geo_box(geo, geo_new, MemType::Both);
  }
  void set_geo_eo(const Int eo_new)
  {
    Geometry geo_new = get_geo();
    geo_new.eo = eo_new;
    set_geo(geo_new);
  }
  //
  qacc M& get_elem_offset(const Long offset)
  {
    qassert(0 <= offset && offset < (Long)field.size());
    return field[offset];
  }
  qacc const M& get_elem_offset(const Long offset) const
  {
    qassert(0 <= offset && offset < (Long)field.size());
    return field[offset];
  }
  //
  qacc M& get_elem(const Coordinate& x, const Int m)
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    qassert(geo_v.is_on_node(x));
    qassert(0 <= m && m < multiplicity);
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity) + m;
    return get_elem_offset(offset);
  }
  qacc const M& get_elem(const Coordinate& x, const Int m) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    qassert(geo_v.is_on_node(x));
    qassert(0 <= m && m < multiplicity);
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity) + m;
    return get_elem_offset(offset);
  }
  //
  qacc M& get_elem(const Coordinate& x)
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(1 == multiplicity);
    return get_elem(x, 0);
  }
  qacc const M& get_elem(const Coordinate& x) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(1 == multiplicity);
    return get_elem(x, 0);
  }
  //
  qacc Vector<M> get_elems(const Coordinate& x)
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    qassert(geo_v.is_on_node(x));
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity);
    return Vector<M>(&field[offset], multiplicity);
  }
  qacc ConstVector<M> get_elems_const(const Coordinate& x) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    if (not geo_v.is_on_node(x)) {
#ifndef QLAT_IN_ACC
      qerr("FieldT::get_elems_const: x=" + show(x) + "\ngeo=" + show(geo_v));
#else
      qassert(false);
#endif
    }
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity);
    return ConstVector<M>(&field[offset], multiplicity);
  }
  //
  qacc M& get_elem(const Long index, const Int m)
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    qassert(0 <= m && m < multiplicity);
    return get_elem_offset(index * multiplicity + m);
  }
  qacc const M& get_elem(const Long index, const Int m) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    qassert(0 <= m && m < multiplicity);
    return get_elem_offset(index * multiplicity + m);
  }
  //
  qacc M& get_elem(const Long index)
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    if (1 != multiplicity) {
      qerr(ssprintf("FieldT::get_elem: mult=%d", multiplicity));
    }
    return get_elem_offset(index);
  }
  qacc const M& get_elem(const Long index) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    qassert(1 == multiplicity);
    return get_elem_offset(index);
  }
  //
  qacc Vector<M> get_elems(const Long index)
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    return Vector<M>(&field[index * multiplicity], multiplicity);
  }
  qacc ConstVector<M> get_elems_const(const Long index) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    return ConstVector<M>(&field[index * multiplicity], multiplicity);
  }
  //
  qacc Vector<M> get_elems_acc(const Coordinate& x)
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    qassert(geo_v.is_on_node(x));
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity);
    return Vector<M>(get_data_acc(field).data() + offset, multiplicity);
  }
  qacc ConstVector<M> get_elems_acc_const(const Coordinate& x) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    const Geometry& geo_v = geo();
    qassert(geo_v.is_on_node(x));
    const Long offset = geo_v.offset_from_coordinate(x, multiplicity);
    return ConstVector<M>(get_data_acc_const(field).data() + offset,
                          multiplicity);
  }
  qacc Vector<M> get_elems_acc(const Long index)
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    return Vector<M>(get_data_acc(field).data() + index * multiplicity,
                     multiplicity);
  }
  qacc ConstVector<M> get_elems_acc_const(const Long index) const
  {
    qassert(mem_order == MemOrder::TZYXM);
    qassert(geo().is_only_local);
    return ConstVector<M>(
        get_data_acc_const(field).data() + index * multiplicity, multiplicity);
  }
};

template <typename M, Int multiplicity>
struct API FieldM : FieldT<M> {
  //
  FieldM() { init(); }
  FieldM(const FieldM<M, multiplicity>&) = default;
  FieldM(FieldM<M, multiplicity>&&) noexcept = default;
  void init()
  {
    FieldT<M>::init();
    this->multiplicity = multiplicity;
  }
  void init(const Geometry& geo_) { FieldT<M>::init(geo_, multiplicity); }
  void init(const Geometry& geo_, const Int multiplicity_)
  {
    Qassert(multiplicity == multiplicity_);
    FieldT<M>::init(geo_, multiplicity);
  }
  void init(const FieldT<M>& f)
  {
    Qassert(multiplicity == f.multiplicity);
    FieldT<M>::init(f);
  }
  FieldM<M, multiplicity>& operator=(FieldM<M, multiplicity>&&) = default;
  //
  FieldM<M, multiplicity>& operator=(const FieldM<M, multiplicity>& f)
  {
    Qassert(f.multiplicity == multiplicity);
    FieldT<M>::operator=(f);
    return *this;
  }
};

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void FieldT<M, B>::init()
{
  assert_field_release_no_host_views(*this, "FieldT::init");
  initialized = false;
  multiplicity = 0;
  mem_order = MemOrder::TZYXM;
  geo.init();
  ensure_geo_box_both(geo);
  field.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void FieldT<M, B>::init(const Geometry& geo_, const Int multiplicity_)
// only initialize if uninitialized
// if initialized already, then check for matching geo (including
// multiplicity)
// can have different geo expansion
{
  if (initialized) {
    const Geometry geo_new = geo_;
    const Geometry geo_old = get_geo();
    if (not is_matching_geo_included(geo_new, geo_old)) {
      displayln("old geo = " + show(geo_old));
      displayln("new geo = " + show(geo_new));
      Qassert(false);
    }
    if (multiplicity != multiplicity_) {
      qerr(ssprintf("FieldT::init: mult=%d ; mult_=%d", multiplicity,
                    multiplicity_));
    }
  } else {
    TIMER("FieldT::init(geo,mult)");
    init();
    initialized = true;
    set_geo_box(geo, geo_, MemType::Both);
    multiplicity = multiplicity_;
    mem_order = MemOrder::TZYXM;
    field.resize(geo_.local_volume_expanded() * multiplicity);
    if (1 == get_field_init()) {
      set_zero(*this);
    } else if (2 == get_field_init()) {
      set_u_rand(*this, RngState(show(get_time())));
    } else {
      Qassert(0 == get_field_init());
    }
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void FieldT<M, B>::init(const FieldT<M, B>& f)
// initialize to be identical to f if uninitilized
// otherwise use assignment operator
{
  if (initialized) {
    (*this) = f;
  } else {
    assert_field_release_no_host_views(*this, "FieldT::init");
    TIMER("FieldT::init(f)");
    // The geometry box is always Both, independently from the data payload.
    // A default target data vector adopts the source payload label so
    // explicit source memory types are preserved.
    detach_shared_buffer(field);
    if (f.initialized and field.get_mem_type() == get_default_mem_type() and
        f.field.get_mem_type() != field.get_mem_type()) {
      field.set_mem_type(f.field.get_mem_type());
    }
    initialized = f.initialized;
    multiplicity = f.multiplicity;
    mem_order = f.mem_order;
    if (f.initialized) {
      if (not geo.can_write_memory()) {
        geo.init();
      }
      copy_geo_box_both(geo, f.geo);
    } else {
      geo.init();
      ensure_geo_box_both(geo);
    }
    field = f.field;
    ensure_geo_box_both(geo);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void FieldT<M, B>::init_zero(const Geometry& geo_, const Int multiplicity_)
// only initialize and zero the field if uninitialized
// if initialized already, then check for matching geo (including
// multiplicity)
// can have different geo expansion (actual field needs to be larger)
// if check failed, the program crash
{
  if (initialized) {
    const Geometry geo_new = geo_;
    const Geometry geo_old = get_geo();
    if (not is_matching_geo_included(geo_new, geo_old)) {
      displayln("old geo = " + show(geo_old));
      displayln("new geo = " + show(geo_new));
      Qassert(false);
    }
    Qassert(multiplicity == multiplicity_);
  } else {
    TIMER("FieldT::init_zero(geo,mult)");
    init();
    initialized = true;
    // Allocate at the container's current memory type.  Compute callers pick
    // Acc explicitly with ensure_acc()/init_for_compute() before calling;
    // cheap callers (zeros_like/assign) pre-set the source type here.
    multiplicity = multiplicity_;
    mem_order = MemOrder::TZYXM;
    set_geo_box(geo, geo_, MemType::Both);
    field.resize(geo_.local_volume_expanded() * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
FieldT<M, B>& FieldT<M, B>::operator=(const FieldT<M, B>& f)
// skip if same object
// otherwise:
// 1. assert f is initialized
// 2. init with geo_resize(f.geo())
// 3. copy content preserving the destination memory type (cheap data movement
//    with cross-type staging; a fresh default-typed destination adopts the
//    source type before allocation)
{
  if (this == &f) {
    return *this;
  }
  TIMER_FLOPS("FieldT::operator=");
  Qassert(f.initialized);
  const Geometry geo_local = geo_resize(f.geo.get());
  const bool fresh = not initialized;
  const bool replace_storage = field_needs_storage_replace(*this, f);
  if (replace_storage) {
    assert_field_release_no_host_views(*this, "FieldT::operator=");
  }
  // An initialized destination whose geometry/multiplicity no longer matches
  // the source (e.g. a host-side operation replaced the value through
  // with_host_field) is reinitialized in place, keeping its own memory type.
  if (initialized and (multiplicity != f.multiplicity or
                       not is_matching_geo_included(geo_local, get_geo()))) {
    initialized = false;
    multiplicity = 0;
  }
  // Cheap data movement preserves the destination memory type.  A fresh
  // destination still at the default type adopts the source type before the
  // first allocation, so no cross-type conversion is needed.
  if (fresh) {
    detach_shared_buffer(field);
  }
  if (fresh and field.get_mem_type() == get_default_mem_type() and
      f.field.get_mem_type() != field.get_mem_type()) {
    field.set_mem_type(f.field.get_mem_type());
  }
  init(geo_local, f.multiplicity);
  FieldT<M, B>& f0 = *this;
  const Int mult = f0.multiplicity;
  const Long n_sites = geo_local.local_volume();
  const MemType dst_type = f0.field.get_mem_type();
  const MemType src_type = f.field.get_mem_type();
#ifdef QLAT_USE_ACC
  if (is_both_dual_mem_type(dst_type)) {
    // Dual destination: one qmem_for loop on the copy execution side reaches
    // both operands (host for host-only sources, device for device sources).
    const MemType exec_mem_type = get_copy_exec_mem_type(dst_type, src_type);
    qmem_for(index, n_sites, exec_mem_type, {
      const Geometry& geo_v = f0.geo();
      const Coordinate xl = geo_v.coordinate_from_index(index);
      const Long dst_off = geo_v.offset_from_coordinate(xl, mult);
      const Long src_off = f.geo().offset_from_coordinate(xl, mult);
      for (Int m = 0; m < mult; ++m) {
        f0.field[dst_off + m] = f.field[src_off + m];
      }
    });
    sync_after_write(f0.field, exec_mem_type);
  } else if (is_host_accessible(dst_type)) {
    // Host-side destination: run a host loop and read the source through a
    // host read view (syncs a dual source; stages a device-only source).
    HostReadView<M> src_view(f.field);
    M* const dp = f0.field.data();
    const M* const sp = src_view.data();
    for (Long index = 0; index < n_sites; ++index) {
      const Geometry& geo_v = f0.geo();
      const Coordinate xl = geo_v.coordinate_from_index(index);
      const Long dst_off = geo_v.offset_from_coordinate(xl, mult);
      const Long src_off = f.geo().offset_from_coordinate(xl, mult);
      for (Int m = 0; m < mult; ++m) {
        dp[dst_off + m] = sp[src_off + m];
      }
    }
    sync_after_write(f0.field, MemType::Cpu);
  } else if (is_device_accessible(src_type)) {
    // Device-side destination and source: copy on the device side.
    if (is_both_dual_mem_type(src_type)) {
      f.sync_to_acc();
    }
    M* const dp = f0.field.data_acc();
    const M* const sp = f.field.data_acc();
    qmem_for(index, n_sites, MemType::Acc, {
      const Geometry& geo_v = f0.geo();
      const Coordinate xl = geo_v.coordinate_from_index(index);
      const Long dst_off = geo_v.offset_from_coordinate(xl, mult);
      const Long src_off = f.geo().offset_from_coordinate(xl, mult);
      for (Int m = 0; m < mult; ++m) {
        dp[dst_off + m] = sp[src_off + m];
      }
    });
    sync_after_write(f0.field, MemType::Acc);
  } else {
    // Device-side destination from a host-only source: stage the source into
    // an Acc working copy and copy on the device side.
    const auto staged = stage_acc_copy(f.field);
    M* const dp = f0.field.data_acc();
    const M* const sp = staged.data_acc();
    qmem_for(index, n_sites, MemType::Acc, {
      const Geometry& geo_v = f0.geo();
      const Coordinate xl = geo_v.coordinate_from_index(index);
      const Long dst_off = geo_v.offset_from_coordinate(xl, mult);
      const Long src_off = f.geo().offset_from_coordinate(xl, mult);
      for (Int m = 0; m < mult; ++m) {
        dp[dst_off + m] = sp[src_off + m];
      }
    });
    sync_after_write(f0.field, MemType::Acc);
  }
#else
  // CPU-only: every label is backed by host memory, so one qmem_for loop
  // (which maps Acc labels onto a host loop here) reaches both operands.
  const MemType exec_mem_type = get_copy_exec_mem_type(f0.field, f.field);
  qmem_for(index, n_sites, exec_mem_type, {
    const Geometry& geo_v = f0.geo();
    const Coordinate xl = geo_v.coordinate_from_index(index);
    const Long dst_off = geo_v.offset_from_coordinate(xl, mult);
    const Long src_off = f.geo().offset_from_coordinate(xl, mult);
    for (Int m = 0; m < mult; ++m) {
      f0.field[dst_off + m] = f.field[src_off + m];
    }
  });
  sync_after_write(f0.field, exec_mem_type);
#endif
  timer.flops += f0.field.data_size();
  ensure_geo_box_both(geo);
  return *this;
}

template <typename M>
void set_zero(FieldT<M>& f)
{
  TIMER("set_zero(FieldT)");
  set_zero(f.field);
}

template <typename M>
void set_unit(FieldT<M>& f, const ComplexD& coef = 1.0)
{
  TIMER("set_unit(FieldT)");
  vector<M>& xx = f.field;
  // Device-kernel compute in place: convert the target to Acc on CUDA/HIP;
  // CPU-only ensure_acc is a no-op and keeps the Cpu label.
  ensure_acc(xx);
  const MemType exec_mem_type = xx.get_mem_type();
  qmem_for(idx, xx.size(), exec_mem_type, { set_unit(xx[idx], coef); });
  sync_after_write(xx, exec_mem_type);
}

template <typename M>
qacc Vector<M> get_data(const FieldT<M>& f)
{
  return get_data(f.field);
}

template <typename M>
qacc ConstVector<M> get_data_const(const FieldT<M>& f)
{
  return get_data_const(f.field);
}

template <typename M>
qacc Vector<M> get_data_acc(const FieldT<M>& f)
{
  return get_data_acc(f.field);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const FieldT<M>& f)
{
  return get_data_acc_const(f.field);
}

template <typename M>
qacc Vector<M> get_elems_acc(FieldT<M>& f, const Coordinate& x)
{
  return f.get_elems_acc(x);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const FieldT<M>& f, const Coordinate& x)
{
  return f.get_elems_acc_const(x);
}

template <typename M>
qacc Vector<M> get_elems_acc(FieldT<M>& f, const Long index)
{
  return f.get_elems_acc(index);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const FieldT<M>& f, const Long index)
{
  return f.get_elems_acc_const(index);
}

template <typename M>
void qswap(FieldT<M>& f1, FieldT<M>& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.multiplicity, f2.multiplicity);
  std::swap(f1.mem_order, f2.mem_order);
  swap_geo_boxes(f1.geo, f2.geo);
  qswap(f1.field, f2.field);
}

template <typename M, typename N>
void qswap_cast(FieldT<M>& f1, FieldT<N>& f2)
{
  std::swap(f1.initialized, f2.initialized);
  const Long data_size1 = f2.multiplicity * sizeof(N);
  const Long data_size2 = f1.multiplicity * sizeof(M);
  f1.multiplicity = data_size1 / sizeof(M);
  f2.multiplicity = data_size2 / sizeof(N);
  Qassert(f1.multiplicity * (Long)sizeof(M) == data_size1);
  Qassert(f2.multiplicity * (Long)sizeof(N) == data_size2);
  Qassert(f1.mem_order == MemOrder::TZYXM);
  Qassert(f2.mem_order == MemOrder::TZYXM);
  swap_geo_boxes(f1.geo, f2.geo);
  qswap_cast(f1.field, f2.field);
}

template <typename M>
void set_field_from_pointer(FieldT<M>& f, Vector<M> field, const Geometry& geo,
                            const Int multiplicity, const MemType mem_type,
                            const MemOrder mem_order = MemOrder::TZYXM)
// `field.p` must point into an existing owned Memory bank slot; share that
// slot with a normal positive ref_count increment.  The pointer must be in the
// bank and its size, mem_type and alignment must match.
{
  Qassert(mem_type != MemType::Both);
  Qassert(field.n >= 0);
  Qassert(field.p != NULL or field.n == 0);
  Qassert(geo.initialized);
  Qassert(multiplicity >= 0);
  Qassert((Long)geo.local_volume_expanded() * (Long)multiplicity == field.n);
  const Long bytes = (Long)field.n * (Long)sizeof(M);
  MemoryView shared = memory_view_find_bank_slot((void*)field.p, bytes,
                                                 mem_type, (Long)alignof(M));
  f.init();
  f.initialized = true;
  f.multiplicity = multiplicity;
  f.mem_order = mem_order;
  set_geo_box(f.geo, geo, MemType::Both);
  f.field.memory_view = std::move(shared);
  f.field.n = field.n;
  Qassert(f.field.memory_view.get_slot_size() == bytes);
  Qassert((Long)f.geo().local_volume_expanded() * (Long)f.multiplicity ==
          f.field.size());
}

void set_field_m(FieldT<Char>& f, const FieldT<Char>& f1, const Int m,
                 const Int m1, const Int sizeof_m);

template <typename M>
void set_field_m(FieldT<M>& f, const FieldT<M>& f1, const Int m, const Int m1)
{
  const Int sizeof_m = sizeof(M);
  Qassert(f.initialized);
  Qassert(f1.initialized);
  FieldT<Char> fc, fc1;
  qswap_cast(fc, f);
  fc1 = f1.template as_type<Char>();
  set_field_m(fc, fc1, m, m1, sizeof_m);
  qswap_cast(f, fc);
}

// --------------------

template <typename T = RealD>
struct API GaugeFieldT : FieldM<ColorMatrixT<T>, 4> {
};

template <typename T = RealD>
struct API GaugeTransformT : FieldM<ColorMatrixT<T>, 1> {
};

template <typename T = RealD>
struct API Propagator4dT : FieldM<WilsonMatrixT<T>, 1> {
};

template <typename T = RealD>
struct API FermionField4dT : FieldM<WilsonVectorT<T>, 1> {
};

template <typename T = RealD>
struct API FermionField5dT : FieldT<WilsonVectorT<T>> {
};

using GaugeField = GaugeFieldT<>;

using GaugeTransform = GaugeTransformT<>;

using Propagator4d = Propagator4dT<>;

using FermionField4d = FermionField4dT<>;

using FermionField5d = FermionField5dT<>;

// --------------------

inline GaugeField& gf_from_field(FieldT<ColorMatrix>& f)
{
  Qassert(f.multiplicity == 4);
  return (GaugeField&)f;
}

// --------------------

using FieldRank = FieldM<int64_t, 1>;

using FieldIndex = FieldM<Long, 1>;

struct API FieldSelection {
  FieldRank f_rank;  // rank when the points being selected (-1 if not selected)
  //
  // Update the following info with `void update_field_selection(FieldSelection&
  // fsel)`.
  //
  Long n_elems;  // num points of this node
  //
  FieldIndex f_local_idx;  // idx of points on this node (-1 if not selected)
  //
  vector<int64_t>
      ranks;  // rank of the selected points. `ranks.size() == n_elems`
  vector<Long>
      indices;  // local indices of selected points. `indices.size() == n_elems`
  //
  FieldSelection() { init(); }
  FieldSelection(const FieldSelection&) = default;
  FieldSelection(FieldSelection&&) noexcept = default;
  FieldSelection& operator=(const FieldSelection& fsel);
  FieldSelection& operator=(FieldSelection&& fsel);
  //
  void init();
  //
  qacc Geometry get_geo() const { return f_rank.geo.get(); }
  //
  void set_mem_type(const MemType mem_type) const;
  MemType get_mem_type() const { return f_rank.field.get_mem_type(); }
  void acquire_view() const { f_rank.field.acquire_view(); }
  void release_view() const { f_rank.field.release_view(); }
  Long get_view_count() const
  {
    return f_rank.field.get_view_count() + f_local_idx.field.get_view_count() +
           ranks.get_view_count() + indices.get_view_count();
  }
  void assert_no_host_views(const char* operation) const
  {
    f_rank.field.assert_no_host_views(operation);
    f_local_idx.field.assert_no_host_views(operation);
    ranks.assert_no_host_views(operation);
    indices.assert_no_host_views(operation);
  }
  //
  void sync_to_acc() const
  {
    f_rank.sync_to_acc();
    f_local_idx.sync_to_acc();
    ranks.sync_to_acc();
    indices.sync_to_acc();
  }
  void sync_to_cpu() const
  {
    f_rank.sync_to_cpu();
    f_local_idx.sync_to_cpu();
    ranks.sync_to_cpu();
    indices.sync_to_cpu();
  }
  //
  DataView view()
  {
    check_dataview_mem_type(f_rank.field.get_mem_type());
    void* p = f_rank.field.size() > 0 ? static_cast<void*>(f_rank.field.data())
                                      : nullptr;
    return DataView(p, DataType::Long, std::vector<Long>{f_rank.field.size()});
  }
  DataView view() const
  {
    check_dataview_mem_type(f_rank.field.get_mem_type());
    const void* p = f_rank.field.size() > 0
                        ? static_cast<const void*>(f_rank.field.data())
                        : nullptr;
    return DataView(p, DataType::Long, std::vector<Long>{f_rank.field.size()});
  }
  //
};

inline void append_fsel_storage_slots(const FieldSelection& fsel,
                                      std::vector<const MemoryView*>& slots)
{
  slots.push_back(&fsel.f_rank.field.memory_view);
  slots.push_back(&fsel.f_rank.geo.memory_view);
  slots.push_back(&fsel.f_local_idx.field.memory_view);
  slots.push_back(&fsel.f_local_idx.geo.memory_view);
  slots.push_back(&fsel.ranks.memory_view);
  slots.push_back(&fsel.indices.memory_view);
}

inline void assert_fsel_release_no_host_views(const FieldSelection& fsel,
                                              const char* operation)
// Preflight every storage container of a FieldSelection that a wholesale
// replacement would release (including the two FieldT geometry boxes).
// Shared destination slots are safe to drop and are not rejected here.
{
  std::vector<const MemoryView*> slots;
  append_fsel_storage_slots(fsel, slots);
  assert_slot_releases_no_host_views(slots, operation);
}

template <typename SF>
inline void assert_selected_field_release_no_host_views(
    const SF& sf, const char* operation, const bool include_field = true)
{
  std::vector<const MemoryView*> slots;
  append_fsel_storage_slots(sf.fsel, slots);
  if (include_field) {
    slots.push_back(&sf.field.memory_view);
  }
  slots.push_back(&sf.geo.memory_view);
  assert_slot_releases_no_host_views(slots, operation);
}

inline void share_field_selection(FieldSelection& dst,
                                  const FieldSelection& src)
// Replace dst with a cheap shared-memory copy of src (copy construction
// shares the FieldRank/FieldIndex/ranks/indices MemoryViews; move assignment
// transfers the shared handles).
{
  if (&dst == &src) {
    return;
  }
  FieldSelection tmp(src);
  dst = std::move(tmp);
}

inline void qswap(FieldSelection& f1, FieldSelection& f2)
{
  if (&f1 == &f2) {
    return;
  }
  qswap(f1.f_rank, f2.f_rank);
  std::swap(f1.n_elems, f2.n_elems);
  qswap(f1.f_local_idx, f2.f_local_idx);
  qswap(f1.ranks, f2.ranks);
  qswap(f1.indices, f2.indices);
}

void set_psel_from_fsel(PointsSelection& psel, const FieldSelection& fsel);

void set_fsel_from_psel(FieldSelection& fsel, const PointsSelection& psel,
                        const Geometry& geo,
                        const Long rank_psel = 1024L * 1024L * 1024L * 1024L *
                                               1024L);

Geometry make_geo_from_psel(const PointsSelection& psel);
void set_geo_from_psel(box<Geometry>& geo_box, const PointsSelection& psel);

// --------------------

template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct API SelectedFieldT {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  Long n_elems;
  Int multiplicity;
  box<Geometry> geo;
  vector<M> field;  // field.size() == n_elems * multiplicity
  FieldSelection fsel;
  //
  SelectedFieldT() { init(); }
  SelectedFieldT(const SelectedFieldT& other)
      : initialized(other.initialized),
        n_elems(other.n_elems),
        multiplicity(other.multiplicity),
        geo(other.geo),
        field(other.field),
        fsel(other.fsel)
  {
    ensure_geo_box_both(geo);
  }
  SelectedFieldT(SelectedFieldT&& other) noexcept
      : initialized(other.initialized),
        n_elems(other.n_elems),
        multiplicity(other.multiplicity),
        geo(std::move(other.geo)),
        field(std::move(other.field)),
        fsel(std::move(other.fsel))
  {
    ensure_geo_box_both(geo);
  }
  //
  void init();
  void init(const Geometry& geo_, const Long n_elems_, const Int multiplicity_);
  void init(const FieldSelection& fsel, const Int multiplicity_);
  //
  void init_zero(const Geometry& geo_, const Long n_elems_,
                 const Int multiplicity_);
  void init_zero(const FieldSelection& fsel, const Int multiplicity_);
  //
  SelectedFieldT& operator=(const SelectedFieldT& sf)
  {
    if (this == &sf) {
      return *this;
    }
    const char* const operation = "SelectedFieldT::operator=";
    // Same-size in-place payload copies into an unshared destination stay
    // allowed under a view; resizing or detaching a shared buffer replaces
    // storage.
    const bool replace_field = field.get_memory_index() < 0 or
                               field.size() != sf.field.size() or
                               not field.can_write_memory();
    // The selection handle is always reassigned and the geometry box is
    // always replaced with a fresh box; reject before touching any member so
    // a refused assignment leaves *this intact.  Shared destination slots are
    // safe to release; only the last reference to a viewed slot is rejected.
    assert_selected_field_release_no_host_views(*this, operation,
                                                replace_field);
    // A fresh, default-typed destination adopts the source payload type before
    // its first allocation (cheap copy).  An initialized or explicitly typed
    // destination keeps its type; the deep copy stages across types.
    if (field.get_memory_index() < 0 and
        sf.field.get_mem_type() != field.get_mem_type()) {
      field.set_mem_type(sf.field.get_mem_type());
    }
    initialized = sf.initialized;
    n_elems = sf.n_elems;
    multiplicity = sf.multiplicity;
    if (sf.initialized and not sf.geo.null()) {
      set_geo_box(geo, sf.get_geo(), MemType::Both);
    } else {
      geo.init();
      ensure_geo_box_both(geo);
    }
    detach_shared_buffer(field);
    field = sf.field;
    share_field_selection(fsel, sf.fsel);
    ensure_geo_box_both(geo);
    return *this;
  }
  SelectedFieldT& operator=(SelectedFieldT&& sf)
  {
    if (this == &sf) {
      return *this;
    }
    const char* const operation = "SelectedFieldT::operator=";
    assert_selected_field_release_no_host_views(*this, operation);
    initialized = sf.initialized;
    n_elems = sf.n_elems;
    multiplicity = sf.multiplicity;
    geo = std::move(sf.geo);
    field = std::move(sf.field);
    fsel = std::move(sf.fsel);
    ensure_geo_box_both(geo);
    return *this;
  }
  //
  void set_mem_type(const MemType mem_type) const
  {
    field.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return field.get_mem_type(); }
  void acquire_view() const { field.acquire_view(); }
  void release_view() const { field.release_view(); }
  Long get_view_count() const { return field.get_view_count(); }
  void assert_no_host_views(const char* operation) const
  {
    field.assert_no_host_views(operation);
  }
  void sync_to_acc(const Long offset = 0, const Long count = -1) const
  {
    field.sync_to_acc(offset, count);
    geo.sync_to_acc();
  }
  void sync_to_cpu(const Long offset = 0, const Long count = -1) const
  {
    field.sync_to_cpu(offset, count);
    geo.sync_to_cpu();
  }
  //
  template <typename N>
  SelectedFieldT<N> as_type() const
  {
    TIMER("SelectedFieldT::as_type");
    Qassert(initialized);
    const Int total_size = multiplicity * sizeof(M);
    SelectedFieldT<N> sf;
    sf.initialized = initialized;
    sf.n_elems = n_elems;
    sf.multiplicity = total_size / sizeof(N);
    Qassert(sf.multiplicity * (Int)sizeof(N) == total_size);
    set_geo_box(sf.geo, get_geo(), MemType::Both);
    vector_share_cast(sf.field, field);
    share_field_selection(sf.fsel, fsel);
    return sf;
  }
  //
  SelectedPointsT<M> as_selected_points() const
  {
    TIMER("SelectedFieldT::as_selected_points");
    SelectedPointsT<M> f;
    f.initialized = initialized;
    f.points_dist_type = PointsDistType::Local;
    f.multiplicity = multiplicity;
    f.n_points = n_elems;
    f.points = vector<M>(field);
    return f;
  }
  //
  qacc Geometry get_geo() const { return geo.get(); }
  //
  DataView view()
  {
    check_dataview_mem_type(field.get_mem_type());
    void* p = field.size() > 0 ? static_cast<void*>(field.data()) : nullptr;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n_elems, multiplicity});
  }
  DataView view() const
  {
    check_dataview_mem_type(field.get_mem_type());
    const void* p =
        field.size() > 0 ? static_cast<const void*>(field.data()) : nullptr;
    return DataView(p, IsBasicFieldType<M>::dtype,
                    std::vector<Long>{n_elems, multiplicity});
  }
  //
  void set_geo(const Geometry& geo_new)
  // Replace the geometry metadata with a fresh box.  The selected field data
  // is not resized; the new geometry must describe the same expanded layout.
  {
    Qassert(initialized);
    assert_slot_release_no_host_views(geo, "SelectedFieldT::set_geo");
    const Geometry geo_old = get_geo();
    Qassert(geo_new.initialized);
    Qassert(is_matching_geo(geo_new, geo_old));
    Qassert(geo_new.expansion_left == geo_old.expansion_left);
    Qassert(geo_new.expansion_right == geo_old.expansion_right);
    Qassert(geo_new.node_site_expanded == geo_old.node_site_expanded);
    Qassert(geo_new.is_only_local == geo_old.is_only_local);
    Qassert(n_elems * multiplicity == field.size());
    set_geo_box(geo, geo_new, MemType::Both);
  }
  void set_geo_eo(const Int eo_new)
  {
    Geometry geo_new = get_geo();
    geo_new.eo = eo_new;
    set_geo(geo_new);
  }
  //
  qacc M& get_elem(const Long idx)
  {
    qassert(1 == multiplicity);
    return field[idx];
  }
  qacc const M& get_elem(const Long idx) const
  {
    qassert(1 == multiplicity);
    return field[idx];
  }
  qacc M& get_elem(const Long idx, const Int m)
  {
    qassert(0 <= m and m < multiplicity);
    return field[idx * multiplicity + m];
  }
  qacc const M& get_elem(const Long idx, const Int m) const
  {
    qassert(0 <= m and m < multiplicity);
    return field[idx * multiplicity + m];
  }
  //
  qacc Vector<M> get_elems(const Long idx)
  {
    return Vector<M>(&field[idx * multiplicity], multiplicity);
  }
  qacc ConstVector<M> get_elems_const(const Long idx) const
  {
    return ConstVector<M>(&field[idx * multiplicity], multiplicity);
  }
  qacc Vector<M> get_elems_acc(const Long idx)
  {
    return Vector<M>(get_data_acc(field).data() + idx * multiplicity,
                     multiplicity);
  }
  qacc ConstVector<M> get_elems_acc_const(const Long idx) const
  {
    return ConstVector<M>(get_data_acc_const(field).data() + idx * multiplicity,
                          multiplicity);
  }
};

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedFieldT<M, B>::init()
{
  assert_selected_field_release_no_host_views(*this, "SelectedFieldT::init");
  initialized = false;
  n_elems = 0;
  multiplicity = 0;
  geo.init();
  ensure_geo_box_both(geo);
  field.init();
  fsel.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedFieldT<M, B>::init(const Geometry& geo_, const Long n_elems_,
                                const Int multiplicity_)
{
  if (initialized) {
    Qassert(geo() == geo_);
    Qassert(n_elems == n_elems_);
    if (multiplicity != multiplicity_) {
      qerr(ssprintf("SelectedFieldT::init: mult=%d ; mult_=%d", multiplicity,
                    multiplicity_));
    }
    Qassert((Long)field.size() == n_elems * multiplicity);
  } else {
    TIMER("SelectedFieldT::init(geo,n_elems,mult)")
    Qassert(multiplicity_ != 0);
    init();
    initialized = true;
    set_geo_box(geo, geo_, MemType::Both);
    n_elems = n_elems_;
    multiplicity = multiplicity_;
    field.resize(n_elems * multiplicity);
    if (1 == get_field_init()) {
      set_zero(*this);
    } else if (2 == get_field_init()) {
      set_u_rand(get_data(field), RngState(show(get_time())));
    } else {
      Qassert(0 == get_field_init());
    }
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedFieldT<M, B>::init(const FieldSelection& fsel_,
                                const Int multiplicity_)
{
  init(fsel_.f_rank.geo.get(), fsel_.n_elems, multiplicity_);
  share_field_selection(fsel, fsel_);
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedFieldT<M, B>::init_zero(const Geometry& geo_, const Long n_elems_,
                                     const Int multiplicity_)
{
  if (initialized) {
    Qassert(geo() == geo_);
    Qassert(n_elems == n_elems_);
    Qassert(multiplicity == multiplicity_);
    Qassert((Long)field.size() == n_elems * multiplicity);
  } else {
    TIMER("SelectedFieldT::init_zero(geo,n_elems,mult)");
    Qassert(multiplicity_ != 0);
    init();
    initialized = true;
    // Allocate at the container's current memory type.  Compute callers pick
    // Acc explicitly with ensure_acc()/init_for_compute() before calling;
    // cheap callers (zeros_like/assign) pre-set the source type here.
    set_geo_box(geo, geo_, MemType::Both);
    n_elems = n_elems_;
    multiplicity = multiplicity_;
    field.resize(n_elems * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B>
void SelectedFieldT<M, B>::init_zero(const FieldSelection& fsel_,
                                     const Int multiplicity_)
{
  init_zero(fsel_.f_rank.geo.get(), fsel_.n_elems, multiplicity_);
  share_field_selection(fsel, fsel_);
}

template <typename M>
Vector<M> get_data(const SelectedFieldT<M>& sf)
{
  return get_data(sf.field);
}

template <typename M>
ConstVector<M> get_data_const(const SelectedFieldT<M>& sf)
{
  return get_data_const(sf.field);
}

template <typename M>
qacc Vector<M> get_data_acc(const SelectedFieldT<M>& sf)
{
  return get_data_acc(sf.field);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const SelectedFieldT<M>& sf)
{
  return get_data_acc_const(sf.field);
}

template <typename M>
qacc Vector<M> get_elems_acc(SelectedFieldT<M>& sf, const Long idx)
{
  return sf.get_elems_acc(idx);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const SelectedFieldT<M>& sf,
                                        const Long idx)
{
  return sf.get_elems_acc_const(idx);
}

template <typename M>
void set_zero(SelectedFieldT<M>& sf)
{
  TIMER("set_zero(SelectedFieldT)");
  set_zero(sf.field);
}

template <typename M>
void qswap(SelectedFieldT<M>& f1, SelectedFieldT<M>& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.n_elems, f2.n_elems);
  std::swap(f1.multiplicity, f2.multiplicity);
  swap_geo_boxes(f1.geo, f2.geo);
  qswap(f1.field, f2.field);
  qswap(f1.fsel, f2.fsel);
}

template <typename M, typename N>
void qswap_cast(SelectedFieldT<M>& f1, SelectedFieldT<N>& f2)
{
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.n_elems, f2.n_elems);
  const Long data_size1 = f2.multiplicity * sizeof(N);
  const Long data_size2 = f1.multiplicity * sizeof(M);
  f1.multiplicity = data_size1 / sizeof(M);
  f2.multiplicity = data_size2 / sizeof(N);
  Qassert(f1.multiplicity * (Long)sizeof(M) == data_size1);
  Qassert(f2.multiplicity * (Long)sizeof(N) == data_size2);
  swap_geo_boxes(f1.geo, f2.geo);
  qswap_cast(f1.field, f2.field);
  qswap(f1.fsel, f2.fsel);
}

// --------------------

template <typename M, typename N>
void qswap_cast(FieldT<M>& f1, SelectedPointsT<N>& f2, box<Geometry>& geo2)
{
  if (f1.initialized) {
    Qassert(f1.mem_order == MemOrder::TZYXM);
  }
  if (f2.initialized) {
    Qassert(f2.points_dist_type == PointsDistType::Full);
  }
  std::swap(f1.initialized, f2.initialized);
  const Long data_size1 = f2.multiplicity * sizeof(N);
  const Long data_size2 = f1.multiplicity * sizeof(M);
  f1.multiplicity = data_size1 / sizeof(M);
  f2.multiplicity = data_size2 / sizeof(N);
  Qassert(f1.multiplicity * (Long)sizeof(M) == data_size1);
  Qassert(f2.multiplicity * (Long)sizeof(N) == data_size2);
  swap_geo_boxes(f1.geo, geo2);
  qswap_cast(f1.field, f2.points);
  if (f1.initialized) {
    Qassert(f1.geo().local_volume_expanded() * f1.multiplicity ==
            f1.field.size());
  }
  if (f2.initialized) {
    f2.points_dist_type = PointsDistType::Full;
    f2.n_points = f2.points.size() / f2.multiplicity;
    Qassert(f2.n_points * f2.multiplicity == f2.points.size());
  }
}

template <typename M, typename N>
Geometry qswap_cast(FieldT<M>& f1, SelectedPointsT<N>& f2, const Geometry& geo2)
{
  box<Geometry> bgeo2;
  bgeo2.set_mem_type(MemType::Both);
  if (geo2.initialized) {
    bgeo2.set(geo2);
  }
  qswap_cast(f1, f2, bgeo2);
  if (bgeo2.null()) {
    return Geometry();
  }
  return bgeo2.get();
}

template <typename M, typename N>
Geometry qswap_cast(FieldT<M>& f1, SelectedPointsT<N>& f2)
{
  return qswap_cast(f1, f2, Geometry());
}

template <typename M, typename N>
void qswap_cast(SelectedFieldT<M>& f1, SelectedPointsT<N>& f2,
                box<Geometry>& geo2)
{
  if (f2.initialized) {
    Qassert(f2.points_dist_type == PointsDistType::Local or
            f2.points_dist_type == PointsDistType::Full);
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.n_elems, f2.n_points);
  const Long data_size1 = f2.multiplicity * sizeof(N);
  const Long data_size2 = f1.multiplicity * sizeof(M);
  f1.multiplicity = data_size1 / sizeof(M);
  f2.multiplicity = data_size2 / sizeof(N);
  Qassert(f1.multiplicity * (Long)sizeof(M) == data_size1);
  Qassert(f2.multiplicity * (Long)sizeof(N) == data_size2);
  swap_geo_boxes(f1.geo, geo2);
  qswap_cast(f1.field, f2.points);
  if (f1.initialized) {
    Qassert(f1.n_elems * f1.multiplicity == f1.field.size());
  }
  if (f2.initialized) {
    f2.points_dist_type = PointsDistType::Full;
    Qassert(f2.n_points * f2.multiplicity == f2.points.size());
  }
}

template <typename M, typename N>
Geometry qswap_cast(SelectedFieldT<M>& f1, SelectedPointsT<N>& f2,
                    const Geometry& geo2)
{
  box<Geometry> bgeo2;
  bgeo2.set_mem_type(MemType::Both);
  if (geo2.initialized) {
    bgeo2.set(geo2);
  }
  qswap_cast(f1, f2, bgeo2);
  if (bgeo2.null()) {
    return Geometry();
  }
  return bgeo2.get();
}

template <typename M, typename N>
Geometry qswap_cast(SelectedFieldT<M>& f1, SelectedPointsT<N>& f2)
{
  return qswap_cast(f1, f2, Geometry());
}

// --------------------

using Prop = Propagator4d;

using SelProp = SelectedFieldT<WilsonMatrix>;

using PselProp = SelectedPointsT<WilsonMatrix>;

// --------------------

template <typename M,
          QLAT_ENABLE_IF(is_data_value_type<M>() and is_composed_of_real<M>())>
void set_u_rand(FieldT<M>& f, const RngState& rs, const RealD lower = -1.0,
                const RealD upper = 1.0)
{
  TIMER("set_u_rand(f,rs,lower,upper)");
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Int mult = f.multiplicity;
  const Long n_elem = (Long)mult * (Long)sizeof(M) / (Long)sizeof(Elem);
  const Geometry& geo = f.geo();
  // Host-only RNG fill: preserve the container memory type (Both syncs around
  // the loop, Acc stages through an owned Cpu copy and copies back).
  with_host_write(f.field, [&](vectorGeneric<M>& hf) {
    qthread_for(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Long gindex = geo.g_index_from_g_coordinate(xg);
      RngState rsi = rs.newtype(gindex);
      const Long offset = geo.offset_from_coordinate(xl, mult);
      Vector<Elem> dv((Elem*)&hf[offset], n_elem);
      for (Long m = 0; m < dv.size(); ++m) {
        dv[m] = u_rand_gen(rsi, lower, upper);
      }
    });
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>() and
                                     (not is_composed_of_real<M>()))>
void set_u_rand(FieldT<M>& f, const RngState& rs, const RealD lower = -1.0,
                const RealD upper = 1.0)
{
  TIMER("set_u_rand(f,rs,lower,upper)(zero)");
  (void)rs;
  (void)upper;
  (void)lower;
  set_zero(f);
}

template <typename M,
          QLAT_ENABLE_IF(is_data_value_type<M>() and is_composed_of_real<M>())>
void set_g_rand(FieldT<M>& f, const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(f,rs,center,sigma)");
  if (not is_composed_of_real<M>()) {
    Qassert(is_composed_of_real<M>());
    return;
  }
  using Elem = typename IsDataValueType<M>::ElementaryType;
  const Int mult = f.multiplicity;
  const Long n_elem = (Long)mult * (Long)sizeof(M) / (Long)sizeof(Elem);
  const Geometry& geo = f.geo();
  // Host-only RNG fill: preserve the container memory type.
  with_host_write(f.field, [&](vectorGeneric<M>& hf) {
    qthread_for(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Long gindex = geo.g_index_from_g_coordinate(xg);
      RngState rsi = rs.newtype(gindex);
      const Long offset = geo.offset_from_coordinate(xl, mult);
      Vector<Elem> dv((Elem*)&hf[offset], n_elem);
      for (Long m = 0; m < dv.size(); ++m) {
        dv[m] = g_rand_gen(rsi, center, sigma);
      }
    });
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>() and
                                     (not is_composed_of_real<M>()))>
void set_g_rand(FieldT<M>& f, const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(f,rs,center,sigma)(zero)");
  (void)rs;
  (void)center;
  (void)sigma;
  set_zero(f);
}

// --------------------

// Runtime field element tag.  DataType is the single canonical tag shared by
// Field / SelectedField / SelectedPoints generic handles and DataView.
using FieldElemType = DataType;

template <typename M>
struct FieldElemTypeOf {
  static constexpr bool value = IsBasicFieldType<M>::value;
  static constexpr DataType elem_type = IsBasicFieldType<M>::dtype;
};

#define QLAT_FIELD_PAYLOAD_ITEM(NAME) FieldT<NAME>
#define QLAT_SELECTED_FIELD_PAYLOAD_ITEM(NAME) SelectedFieldT<NAME>
#define QLAT_SELECTED_POINTS_PAYLOAD_ITEM(NAME) SelectedPointsT<NAME>
using FieldPayload = std::variant<QLAT_FIELD_ELEM_TYPE_TUPLE(
    QLAT_FIELD_PAYLOAD_ITEM, QLAT_FIELD_TUPLE_SEP_COMMA)>;
using SelectedFieldPayload = std::variant<QLAT_FIELD_ELEM_TYPE_TUPLE(
    QLAT_SELECTED_FIELD_PAYLOAD_ITEM, QLAT_FIELD_TUPLE_SEP_COMMA)>;
using SelectedPointsPayload = std::variant<QLAT_FIELD_ELEM_TYPE_TUPLE(
    QLAT_SELECTED_POINTS_PAYLOAD_ITEM, QLAT_FIELD_TUPLE_SEP_COMMA)>;
#undef QLAT_SELECTED_POINTS_PAYLOAD_ITEM
#undef QLAT_SELECTED_FIELD_PAYLOAD_ITEM
#undef QLAT_FIELD_PAYLOAD_ITEM

struct API Field {
  FieldPayload data;
  FieldElemType elem_type;
  //
  Field();
  explicit Field(const FieldElemType elem_type_arg);
  Field(const Geometry& geo, const Int multiplicity,
        const FieldElemType elem_type_arg);
  Field(const Field&) = default;
  Field(Field&&) noexcept = default;
  ~Field() = default;
  Field& operator=(const Field& other);
  Field& operator=(Field&& other);
  //
  void set_mem_type(const MemType mem_type) const;
  MemType get_mem_type() const;
  void acquire_view() const;
  void release_view() const;
  Long get_view_count() const;
  void assert_no_host_views(const char* operation) const;
  void sync_to_cpu() const;
  void sync_to_acc() const;
  //
  template <typename M>
  static Field from_typed(const FieldT<M>& f);
  //
  template <typename M>
  FieldT<M>& as_typed();
  //
  template <typename M>
  const FieldT<M>& as_typed() const;
  //
  bool is_initialized() const;
  Int get_multiplicity() const;
  Long get_n_sites() const;
  std::size_t get_sizeof_m() const;
  Coordinate get_total_site() const;
  Geometry get_geo() const;
  DataView view();
  DataView view() const;
};

struct API SelectedField {
  SelectedFieldPayload data;
  FieldElemType elem_type;
  //
  SelectedField();
  explicit SelectedField(const FieldElemType elem_type_arg);
  SelectedField(const FieldSelection& fsel, const Int multiplicity,
                const FieldElemType elem_type_arg);
  SelectedField(const SelectedField&) = default;
  SelectedField(SelectedField&&) noexcept = default;
  ~SelectedField() = default;
  SelectedField& operator=(const SelectedField& other);
  SelectedField& operator=(SelectedField&& other);
  //
  void set_mem_type(const MemType mem_type) const;
  MemType get_mem_type() const;
  void acquire_view() const;
  void release_view() const;
  Long get_view_count() const;
  void assert_no_host_views(const char* operation) const;
  void sync_to_cpu() const;
  void sync_to_acc() const;
  //
  template <typename M>
  static SelectedField from_typed(const SelectedFieldT<M>& sf);
  //
  template <typename M>
  SelectedFieldT<M>& as_typed();
  //
  template <typename M>
  const SelectedFieldT<M>& as_typed() const;
  //
  bool is_initialized() const;
  Int get_multiplicity() const;
  Long get_n_elems() const;
  Long get_n_sites() const;
  std::size_t get_sizeof_m() const;
  Coordinate get_total_site() const;
  Geometry get_geo() const;
  DataView view();
  DataView view() const;
  FieldSelection& get_fsel();
  const FieldSelection& get_fsel() const;
};

struct API SelectedPoints {
  SelectedPointsPayload data;
  FieldElemType elem_type;
  //
  SelectedPoints();
  explicit SelectedPoints(const FieldElemType elem_type_arg);
  SelectedPoints(const PointsSelection& psel, const Int multiplicity,
                 const FieldElemType elem_type_arg);
  SelectedPoints(const Long n_points, const Int multiplicity,
                 const PointsDistType points_dist_type,
                 const FieldElemType elem_type_arg);
  SelectedPoints(const SelectedPoints&) = default;
  SelectedPoints(SelectedPoints&&) noexcept = default;
  ~SelectedPoints() = default;
  SelectedPoints& operator=(const SelectedPoints& other);
  SelectedPoints& operator=(SelectedPoints&& other);
  //
  void set_mem_type(const MemType mem_type) const;
  MemType get_mem_type() const;
  void acquire_view() const;
  void release_view() const;
  Long get_view_count() const;
  void assert_no_host_views(const char* operation) const;
  void sync_to_cpu() const;
  void sync_to_acc() const;
  //
  template <typename M>
  static SelectedPoints from_typed(const SelectedPointsT<M>& sp);
  //
  template <typename M>
  SelectedPointsT<M>& as_typed();
  //
  template <typename M>
  const SelectedPointsT<M>& as_typed() const;
  //
  bool is_initialized() const;
  Int get_multiplicity() const;
  Long get_n_points() const;
  Long get_n_sites() const;
  std::size_t get_sizeof_m() const;
  Coordinate get_total_site() const;
  Geometry get_geo() const;
  PointsDistType get_points_dist_type() const;
  void set_points_dist_type(const PointsDistType points_dist_type);
  DataView view();
  DataView view() const;
  PointsSelection& get_psel();
  const PointsSelection& get_psel() const;
};

template <typename M>
Field Field::from_typed(const FieldT<M>& f)
{
  static_assert(FieldElemTypeOf<M>::value,
                "Field::from_typed<M> requires a supported field element type");
  Field ret;
  FieldPayload payload(f);
  ret.data = std::move(payload);
  ret.elem_type = FieldElemTypeOf<M>::elem_type;
  return ret;
}

template <typename M>
FieldT<M>& Field::as_typed()
{
  static_assert(FieldElemTypeOf<M>::value,
                "Field::as_typed<M> requires a supported field element type");
  FieldT<M>* p = std::get_if<FieldT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "Field::as_typed: requested element type does not match the active "
        "element type");
  }
  return *p;
}

template <typename M>
const FieldT<M>& Field::as_typed() const
{
  static_assert(FieldElemTypeOf<M>::value,
                "Field::as_typed<M> requires a supported field element type");
  const FieldT<M>* p = std::get_if<FieldT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "Field::as_typed: requested element type does not match the active "
        "element type");
  }
  return *p;
}

template <typename M>
SelectedField SelectedField::from_typed(const SelectedFieldT<M>& sf)
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedField::from_typed<M> requires a supported field element type");
  SelectedField ret;
  SelectedFieldPayload payload(sf);
  ret.data = std::move(payload);
  ret.elem_type = FieldElemTypeOf<M>::elem_type;
  return ret;
}

template <typename M>
SelectedFieldT<M>& SelectedField::as_typed()
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedField::as_typed<M> requires a supported field element type");
  SelectedFieldT<M>* p = std::get_if<SelectedFieldT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "SelectedField::as_typed: requested element type does not match the "
        "active element type");
  }
  return *p;
}

template <typename M>
const SelectedFieldT<M>& SelectedField::as_typed() const
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedField::as_typed<M> requires a supported field element type");
  const SelectedFieldT<M>* p = std::get_if<SelectedFieldT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "SelectedField::as_typed: requested element type does not match the "
        "active element type");
  }
  return *p;
}

template <typename M>
SelectedPoints SelectedPoints::from_typed(const SelectedPointsT<M>& sp)
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedPoints::from_typed<M> requires a supported field element type");
  SelectedPoints ret;
  SelectedPointsPayload payload(sp);
  ret.data = std::move(payload);
  ret.elem_type = FieldElemTypeOf<M>::elem_type;
  return ret;
}

template <typename M>
SelectedPointsT<M>& SelectedPoints::as_typed()
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedPoints::as_typed<M> requires a supported field element type");
  SelectedPointsT<M>* p = std::get_if<SelectedPointsT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "SelectedPoints::as_typed: requested element type does not match the "
        "active element type");
  }
  return *p;
}

template <typename M>
const SelectedPointsT<M>& SelectedPoints::as_typed() const
{
  static_assert(
      FieldElemTypeOf<M>::value,
      "SelectedPoints::as_typed<M> requires a supported field element type");
  const SelectedPointsT<M>* p = std::get_if<SelectedPointsT<M>>(&data);
  if (nullptr == p) {
    qerr(
        "SelectedPoints::as_typed: requested element type does not match the "
        "active element type");
  }
  return *p;
}

template <typename M>
Field make_field_handle(const FieldT<M>& f)
{
  return Field::from_typed(f);
}

template <typename M>
SelectedField make_selected_field_handle(const SelectedFieldT<M>& sf)
{
  return SelectedField::from_typed(sf);
}

template <typename M>
SelectedPoints make_selected_points_handle(const SelectedPointsT<M>& sp)
{
  return SelectedPoints::from_typed(sp);
}

inline void share_selected_field_selection(SelectedField& sf,
                                           const FieldSelection& fsel)
{
  share_field_selection(sf.get_fsel(), fsel);
}

inline void clear_selected_field_selection(SelectedField& sf)
{
  sf.get_fsel().init();
}

inline void share_selected_points_selection(SelectedPoints& sp,
                                            const PointsSelection& psel)
{
  share_points_selection(sp.get_psel(), psel);
}

inline void clear_selected_points_selection(SelectedPoints& sp)
{
  sp.get_psel().init();
}

// --------------------

#define QLAT_CALL_WITH_TYPES(FUNC) \
  FUNC(ColorMatrix);               \
  FUNC(WilsonMatrix);              \
  FUNC(NonRelWilsonMatrix);        \
  FUNC(IsospinMatrix);             \
  FUNC(SpinMatrix);                \
  FUNC(WilsonVector);              \
  FUNC(ComplexD);                  \
  FUNC(ComplexF);                  \
  FUNC(RealD);                     \
  FUNC(RealF);                     \
  FUNC(Long);                      \
  FUNC(Int);                       \
  FUNC(Char)

#define QLAT_CALL_WITH_TYPES_1(FUNC, TYPENAME) \
  FUNC(ColorMatrix, TYPENAME);                 \
  FUNC(WilsonMatrix, TYPENAME);                \
  FUNC(NonRelWilsonMatrix, TYPENAME);          \
  FUNC(IsospinMatrix, TYPENAME);               \
  FUNC(SpinMatrix, TYPENAME);                  \
  FUNC(WilsonVector, TYPENAME);                \
  FUNC(ComplexD, TYPENAME);                    \
  FUNC(ComplexF, TYPENAME);                    \
  FUNC(RealD, TYPENAME);                       \
  FUNC(RealF, TYPENAME);                       \
  FUNC(Long, TYPENAME);                        \
  FUNC(Int, TYPENAME);                         \
  FUNC(Char, TYPENAME)

#define QLAT_CALL_WITH_TYPES_2(FUNC)                \
  QLAT_CALL_WITH_TYPES_1(FUNC, ColorMatrix);        \
  QLAT_CALL_WITH_TYPES_1(FUNC, WilsonMatrix);       \
  QLAT_CALL_WITH_TYPES_1(FUNC, NonRelWilsonMatrix); \
  QLAT_CALL_WITH_TYPES_1(FUNC, IsospinMatrix);      \
  QLAT_CALL_WITH_TYPES_1(FUNC, SpinMatrix);         \
  QLAT_CALL_WITH_TYPES_1(FUNC, WilsonVector);       \
  QLAT_CALL_WITH_TYPES_1(FUNC, ComplexD);           \
  QLAT_CALL_WITH_TYPES_1(FUNC, ComplexF);           \
  QLAT_CALL_WITH_TYPES_1(FUNC, RealD);              \
  QLAT_CALL_WITH_TYPES_1(FUNC, RealF);              \
  QLAT_CALL_WITH_TYPES_1(FUNC, Long);               \
  QLAT_CALL_WITH_TYPES_1(FUNC, Int);                \
  QLAT_CALL_WITH_TYPES_1(FUNC, Char)

#ifdef QLAT_INSTANTIATE_CORE
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                         \
                                                                               \
  QLAT_EXTERN template struct FieldT<TYPENAME>;                                \
                                                                               \
  QLAT_EXTERN template struct SelectedFieldT<TYPENAME>;                        \
                                                                               \
  QLAT_EXTERN template struct SelectedPointsT<TYPENAME>;                       \
                                                                               \
  QLAT_EXTERN template void set_zero<TYPENAME>(FieldT<TYPENAME> & f);          \
                                                                               \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedFieldT<TYPENAME> & f);  \
                                                                               \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedPointsT<TYPENAME> & f); \
                                                                               \
  QLAT_EXTERN template void set_unit<TYPENAME>(FieldT<TYPENAME> & f,           \
                                               const ComplexD& coef);          \
                                                                               \
  QLAT_EXTERN template void qswap<TYPENAME>(FieldT<TYPENAME> & f1,             \
                                            FieldT<TYPENAME> & f2);            \
                                                                               \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedPointsT<TYPENAME> & f1,    \
                                            SelectedPointsT<TYPENAME> & f2);   \
                                                                               \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedFieldT<TYPENAME> & f1,     \
                                            SelectedFieldT<TYPENAME> & f2);    \
                                                                               \
  QLAT_EXTERN template void set_u_rand<TYPENAME>(                              \
      FieldT<TYPENAME> & f, const RngState& rs, const RealD lower,             \
      const RealD upper);                                                      \
                                                                               \
  QLAT_EXTERN template void set_g_rand<TYPENAME>(                              \
      FieldT<TYPENAME> & f, const RngState& rs, const RealD center,            \
      const RealD sigma)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

// Coordinate and CoordinateD are valid Field/SelectedField/SelectedPoints
// container element types, but are not arithmetic field types (the full
// operation set above only applies to the canonical numeric/matrix types).
#define QLAT_EXTERN_CONTAINER_TEMPLATE(TYPENAME)                               \
  QLAT_EXTERN template struct FieldT<TYPENAME>;                                \
  QLAT_EXTERN template struct SelectedFieldT<TYPENAME>;                        \
  QLAT_EXTERN template struct SelectedPointsT<TYPENAME>;                       \
  QLAT_EXTERN template void set_zero<TYPENAME>(FieldT<TYPENAME> & f);          \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedFieldT<TYPENAME> & f);  \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedPointsT<TYPENAME> & f); \
  QLAT_EXTERN template void qswap<TYPENAME>(FieldT<TYPENAME> & f1,             \
                                            FieldT<TYPENAME> & f2);            \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedFieldT<TYPENAME> & f1,     \
                                            SelectedFieldT<TYPENAME> & f2);    \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedPointsT<TYPENAME> & f1,    \
                                            SelectedPointsT<TYPENAME> & f2)

QLAT_EXTERN_CONTAINER_TEMPLATE(Coordinate);
QLAT_EXTERN_CONTAINER_TEMPLATE(CoordinateD);
#undef QLAT_EXTERN_CONTAINER_TEMPLATE

#define QLAT_EXTERN_CLASS                              \
                                                       \
  QLAT_EXTERN template struct FieldM<ColorMatrix, 4>;  \
                                                       \
  QLAT_EXTERN template struct FieldM<ColorMatrix, 1>;  \
                                                       \
  QLAT_EXTERN template struct FieldM<WilsonMatrix, 1>; \
                                                       \
  QLAT_EXTERN template struct FieldM<WilsonVector, 1>

QLAT_EXTERN_CLASS;
#undef QLAT_EXTERN_CLASS

#undef QLAT_EXTERN

// --------------------

}  // namespace qlat
