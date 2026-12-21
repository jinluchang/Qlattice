#pragma once

#include <qlat-utils/coordinate.h>
#include <qlat-utils/core.h>
#include <qlat-utils/mat-vec.h>
#include <qlat-utils/mat.h>
#include <qlat-utils/matrix-hmc.h>
#include <qlat-utils/type-traits.h>
#include <qlat-utils/utils-vec.h>
#include <qlat/config.h>
#include <qlat/env.h>

#include <utility>

#include "qlat-utils/types.h"

namespace qlat
{  //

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

API inline GeometryNode& get_geometry_node_internal()
{
  static GeometryNode geon;
  return geon;
}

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

inline void set_geo_box(box<Geometry>& geo_box, const Geometry& geo_new,
                        const MemType mem_type)
// Replace the box handle with a fresh owning Geometry.  The old boxed
// Geometry (which may be shared/cached and viewed) is never written through.
{
  box<Geometry> new_box;
  new_box.set_mem_type(mem_type);
  new_box.set(geo_new);
  geo_box = std::move(new_box);
}

inline void swap_geo_boxes(box<Geometry>& geo_box1, box<Geometry>& geo_box2)
// View-safe geometry box handle swap (does not write boxed Geometry values).
{
  swap_box_handles(geo_box1, geo_box2);
}

// --------------------

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API SelectedPoints;

enum struct PointsDistType : Int {
  Global,  // Default
  Full,    // Similar to Field
  Local,   // Similar to SelectedField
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
            const SelectedPoints<Coordinate>& spx);
  //
  PointsSelection& operator=(const PointsSelection& psel) = default;
  PointsSelection& operator=(PointsSelection&& psel) noexcept = default;
  //
  void set_mem_type(const MemType mem_type) const
  {
    xgs.set_mem_type(mem_type);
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
  void set_view(const PointsSelection& psel);
  //
  SelectedPoints<Coordinate> view_sp() const;
  //
  void push_back_slow(const Coordinate& xg);  // Try to avoid. Very inefficient.
};

void qswap(PointsSelection& f1, PointsSelection& f2);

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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)>
struct API SelectedPoints {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node
                                    // has the same data)
  Int multiplicity;
  Long n_points;
  vector<M> points;  // global quantity, same on each node if points_dist_type
  //
  SelectedPoints() { init(); }
  SelectedPoints(const SelectedPoints&) = default;
  SelectedPoints(SelectedPoints&&) noexcept = default;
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
  SelectedPoints& operator=(const SelectedPoints&) = default;
  SelectedPoints& operator=(SelectedPoints&&) noexcept = default;
  //
  void set_mem_type(const MemType mem_type) const
  {
    points.set_mem_type(mem_type);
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
  void set_view(const SelectedPoints& sp)
  {
    TIMER("SelectedPoints::set_view");
    Qassert(sp.initialized);
    initialized = sp.initialized;
    points_dist_type = sp.points_dist_type;
    multiplicity = sp.multiplicity;
    n_points = sp.n_points;
    points.set_view(sp.points);
  }
  //
  template <typename N>
  void set_view_cast(const SelectedPoints<N>& sp)
  {
    TIMER("SelectedPoints::set_view_cast");
    Qassert(sp.initialized);
    const Int total_size = sp.multiplicity * sizeof(N);
    initialized = sp.initialized;
    points_dist_type = sp.points_dist_type;
    multiplicity = total_size / sizeof(M);
    Qassert(multiplicity * (Int)sizeof(M) == total_size);
    n_points = sp.n_points;
    points.set_view_cast(sp.points);
  }
  //
  SelectedPoints view_sp() const
  {
    TIMER("SelectedPoints::view_sp");
    SelectedPoints sp;
    sp.set_view(*this);
    return sp;
  }
  //
  SelectedPoints<Char> view_as_char() const
  {
    TIMER("SelectedPoints::view_as_char");
    SelectedPoints<Char> sp;
    sp.set_view_cast(*this);
    return sp;
  }
  //
  qacc bool is_view() { return points.is_view(); }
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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedPoints<M, B>::init()
{
  initialized = false;
  points_dist_type = PointsDistType::Global;
  multiplicity = 0;
  n_points = 0;
  points.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedPoints<M, B>::init(const Long n_points_, const Int multiplicity_,
                                const PointsDistType points_dist_type_)
{
  if (initialized) {
    Qassert(points_dist_type_ == points_dist_type);
    Qassert(multiplicity_ == multiplicity);
    Qassert(n_points_ == n_points);
    Qassert((Long)points.size() == n_points * multiplicity);
  } else {
    TIMER("SelectedPoints::init(np,mult,dist)")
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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedPoints<M, B>::init(const PointsSelection& psel,
                                const Int multiplicity)
{
  init(psel.size(), multiplicity, psel.points_dist_type);
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedPoints<M, B>::init_zero(const Long n_points_,
                                     const Int multiplicity_,
                                     const PointsDistType points_dist_type_)
{
  if (initialized) {
    Qassert(points_dist_type_ == points_dist_type);
    Qassert(multiplicity_ == multiplicity);
    Qassert(n_points_ == n_points);
    Qassert((Long)points.size() == n_points * multiplicity);
  } else {
    TIMER("SelectedPoints::init_zero(np,mult,dist)")
    init();
    initialized = true;
    points_dist_type = points_dist_type_;
    multiplicity = multiplicity_;
    n_points = n_points_;
    points.resize(n_points * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedPoints<M, B>::init_zero(const PointsSelection& psel,
                                     const Int multiplicity)
{
  init_zero(psel.size(), multiplicity, psel.points_dist_type);
}

template <typename M>
Vector<M> get_data(const SelectedPoints<M>& sp)
{
  return get_data(sp.points);
}

template <typename M>
ConstVector<M> get_data_const(const SelectedPoints<M>& sp)
{
  return get_data_const(sp.points);
}

template <typename M>
qacc Vector<M> get_data_acc(const SelectedPoints<M>& sp)
{
  return get_data_acc(sp.points);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const SelectedPoints<M>& sp)
{
  return get_data_acc_const(sp.points);
}

template <typename M>
qacc Vector<M> get_elems_acc(SelectedPoints<M>& sp, const Long idx)
{
  return sp.get_elems_acc(idx);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const SelectedPoints<M>& sp,
                                        const Long idx)
{
  return sp.get_elems_acc_const(idx);
}

template <typename M>
void set_zero(SelectedPoints<M>& sp)
{
  TIMER("set_zero(SelectedPoints)");
  set_zero(sp.points);
}

template <typename M>
void qswap(SelectedPoints<M>& f1, SelectedPoints<M>& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.points_dist_type, f2.points_dist_type);
  std::swap(f1.n_points, f2.n_points);
  std::swap(f1.multiplicity, f2.multiplicity);
  qswap(f1.points, f2.points);
}

template <typename M, typename N>
void qswap_cast(SelectedPoints<M>& f1, SelectedPoints<N>& f2)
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
}

template <typename M>
void qswap_cast(PointsSelection& f1, SelectedPoints<M>& f2,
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

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Field {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  Int multiplicity;
  MemOrder mem_order;
  box<Geometry> geo;
  vector<M> field;
  //
  Field() { init(); }
  Field(const Field&) = default;
  Field(Field&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_, const Int multiplicity_);
  void init(const Field& f);
  //
  void init_zero(const Geometry& geo_, const Int multiplicity_);
  //
  Field& operator=(const Field& f);
  Field& operator=(Field&&) noexcept = default;
  //
  void set_mem_type(const MemType mem_type) const
  {
    geo.set_mem_type(mem_type);
    field.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return field.get_mem_type(); }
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
  void set_view(const Field& f)
  {
    TIMER("Field::set_view");
    Qassert(f.initialized);
    initialized = f.initialized;
    geo.set_view(f.geo);
    multiplicity = f.multiplicity;
    mem_order = f.mem_order;
    field.set_view(f.field);
  }
  //
  template <typename N>
  void set_view_cast(const Field<N>& f)
  {
    TIMER("Field::set_view_cast");
    Qassert(f.initialized);
    Qassert(f.mem_order == MemOrder::TZYXM);
    const Int total_size = f.multiplicity * sizeof(N);
    initialized = f.initialized;
    multiplicity = total_size / sizeof(M);
    mem_order = f.mem_order;
    Qassert(multiplicity * (Int)sizeof(M) == total_size);
    geo.set_view(f.geo);
    field.set_view_cast(f.field);
  }
  //
  SelectedPoints<M> view_sp() const
  {
    TIMER("Field::view_sp");
    const Geometry geo_local = geo.get();
    Qassert(geo_local.is_only_local);
    Qassert(mem_order == MemOrder::TZYXM);
    SelectedPoints<M> f;
    f.initialized = initialized;
    f.points_dist_type = PointsDistType::Full;
    f.multiplicity = multiplicity;
    f.n_points = geo_local.local_volume();
    f.points.set_view(field);
    return f;
  }
  //
  qacc Geometry get_geo() const { return geo.get(); }
  //
  void set_geo(const Geometry& geo_new)
  // Replace the geometry metadata with a fresh box.  The field data is not
  // resized; the new geometry must describe the same expanded data layout.
  {
    Qassert(initialized);
    const Geometry geo_old = get_geo();
    Qassert(geo_new.initialized);
    Qassert(is_matching_geo(geo_new, geo_old));
    Qassert(geo_new.expansion_left == geo_old.expansion_left);
    Qassert(geo_new.expansion_right == geo_old.expansion_right);
    Qassert(geo_new.node_site_expanded == geo_old.node_site_expanded);
    Qassert(geo_new.is_only_local == geo_old.is_only_local);
    Qassert(geo_new.local_volume_expanded() * multiplicity == field.size());
    set_geo_box(geo, geo_new, geo.get_mem_type());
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
      qerr("Field::get_elems_const: x=" + show(x) + "\ngeo=" + show(geo_v));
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
      qerr(ssprintf("Field::get_elem: mult=%d", multiplicity));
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
struct API FieldM : Field<M> {
  //
  FieldM() { init(); }
  FieldM(const FieldM<M, multiplicity>&) = default;
  FieldM(FieldM<M, multiplicity>&&) noexcept = default;
  void init() { Field<M>::init(); }
  void init(const Geometry& geo_) { Field<M>::init(geo_, multiplicity); }
  void init(const Geometry& geo_, const Int multiplicity_)
  {
    Qassert(multiplicity == multiplicity_);
    Field<M>::init(geo_, multiplicity);
  }
  void init(const Field<M>& f)
  {
    Qassert(multiplicity == f.multiplicity);
    Field<M>::init(f);
  }
  FieldM<M, multiplicity>& operator=(FieldM<M, multiplicity>&&) noexcept =
      default;
  //
  FieldM<M, multiplicity>& operator=(const FieldM<M, multiplicity>& f)
  {
    Qassert(f.multiplicity == multiplicity);
    Field<M>::operator=(f);
    return *this;
  }
};

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void Field<M, B>::init()
{
  initialized = false;
  multiplicity = 0;
  mem_order = MemOrder::TZYXM;
  geo.init();
  field.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void Field<M, B>::init(const Geometry& geo_, const Int multiplicity_)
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
      qerr(ssprintf("Field::init: mult=%d ; mult_=%d", multiplicity,
                    multiplicity_));
    }
  } else {
    TIMER("Field::init(geo,mult)");
    init();
    initialized = true;
    set_geo_box(geo, geo_, geo.get_mem_type());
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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void Field<M, B>::init(const Field<M, B>& f)
// initialize to be identical to f if uninitilized
// otherwise use assignment operator
{
  if (initialized) {
    (*this) = f;
  } else {
    TIMER("Field::init(f)");
    if (geo.get_mem_type() == get_default_mem_type() and
        field.get_mem_type() == get_default_mem_type()) {
      // An uninitialized default target adopts the source labels (including
      // Both), then deep-copies the content. A target with an explicitly
      // pre-set non-default label keeps that label.
      if (f.geo.get_mem_type() != geo.get_mem_type()) {
        geo.set_mem_type(f.geo.get_mem_type());
      }
      if (f.field.get_mem_type() != field.get_mem_type()) {
        field.set_mem_type(f.field.get_mem_type());
      }
    }
    initialized = f.initialized;
    multiplicity = f.multiplicity;
    mem_order = f.mem_order;
    if (f.initialized) {
      set_geo_box(geo, f.get_geo(), geo.get_mem_type());
    } else {
      geo.init();
    }
    field = f.field;
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void Field<M, B>::init_zero(const Geometry& geo_, const Int multiplicity_)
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
    TIMER("Field::init_zero(geo,mult)");
    init();
    initialized = true;
    multiplicity = multiplicity_;
    mem_order = MemOrder::TZYXM;
    set_geo_box(geo, geo_, geo.get_mem_type());
    field.resize(geo_.local_volume_expanded() * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
Field<M, B>& Field<M, B>::operator=(const Field<M, B>& f)
// skip if same object
// otherwise:
// 1. assert f is initialized
// 2. init with geo_resize(f.geo())
// 3. copy content
{
  if (this == &f) {
    return *this;
  }
  TIMER_FLOPS("Field::operator=");
  Qassert(f.initialized);
  const Geometry geo_local = geo_resize(f.geo.get());
  init(geo_local, f.multiplicity);
  Field<M, B>& f0 = *this;
  const MemType exec_mem_type = get_copy_exec_mem_type(f0.field, f.field);
  qmem_for(index, geo_local.local_volume(), exec_mem_type, {
    const Geometry& geo_v = f0.geo();
    const Coordinate xl = geo_v.coordinate_from_index(index);
    const ConstVector<M> v = f.get_elems_const(xl);
    Vector<M> v0 = f0.get_elems(xl);
    for (Int m = 0; m < f0.multiplicity; ++m) {
      v0[m] = v[m];
    }
  });
  sync_after_write(f0.field, exec_mem_type);
  timer.flops += f0.field.data_size();
  return *this;
}

template <typename M>
void set_zero(Field<M>& f)
{
  TIMER("set_zero(Field)");
  set_zero(f.field);
}

template <typename M>
void set_unit(Field<M>& f, const ComplexD& coef = 1.0)
{
  TIMER("set_unit(Field)");
  vector<M>& xx = f.field;
  qmem_for(idx, xx.size(), xx.get_mem_type(), { set_unit(xx[idx], coef); });
}

template <typename M>
qacc Vector<M> get_data(const Field<M>& f)
{
  return get_data(f.field);
}

template <typename M>
qacc ConstVector<M> get_data_const(const Field<M>& f)
{
  return get_data_const(f.field);
}

template <typename M>
qacc Vector<M> get_data_acc(const Field<M>& f)
{
  return get_data_acc(f.field);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const Field<M>& f)
{
  return get_data_acc_const(f.field);
}

template <typename M>
qacc Vector<M> get_elems_acc(Field<M>& f, const Coordinate& x)
{
  return f.get_elems_acc(x);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const Field<M>& f, const Coordinate& x)
{
  return f.get_elems_acc_const(x);
}

template <typename M>
qacc Vector<M> get_elems_acc(Field<M>& f, const Long index)
{
  return f.get_elems_acc(index);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const Field<M>& f, const Long index)
{
  return f.get_elems_acc_const(index);
}

template <typename M>
void qswap(Field<M>& f1, Field<M>& f2)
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
void qswap_cast(Field<M>& f1, Field<N>& f2)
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
void set_field_from_pointer(Field<M>& f, Vector<M> field, const Geometry& geo,
                            const Int multiplicity, const MemType mem_type,
                            const MemOrder mem_order = MemOrder::TZYXM,
                            const bool is_copy = true)
// `field.p` is the pointer to the data.
// `field.n` is number of data elements (with type `M`).
// By default, `is_copy == true`.
// In this case, the `Field<M>` value `f` will be a view of the pointer.
// When `f` is deconstructed, it will NOT free the data.
// If `is_copy == false`, then `f` will assume ownership of the data.
// In this case, `f` will free the data when it is deconstructed.
{
  f.init();
  Qassert(mem_type != MemType::Both);
  f.initialized = true;
  f.multiplicity = multiplicity;
  f.mem_order = mem_order;
  set_geo_box(f.geo, geo, mem_type);
  f.field.set_mem_type(mem_type);
  if (is_copy) {
    f.field.set_view(field);
  } else {
    f.field.set_view_owned(field, mem_type);
  }
  Qassert(f.geo().local_volume_expanded() * f.multiplicity == f.field.size());
}

void set_field_m(Field<Char>& f, const Field<Char>& f1, const Int m,
                 const Int m1, const Int sizeof_m);

template <typename M>
void set_field_m(Field<M>& f, const Field<M>& f1, const Int m, const Int m1)
{
  const Int sizeof_m = sizeof(M);
  Qassert(f.initialized);
  Qassert(f1.initialized);
  Field<Char> fc, fc1;
  qswap_cast(fc, f);
  fc1.set_view_cast(f1);
  set_field_m(fc, fc1, m, m1, sizeof_m);
  qswap_cast(f, fc);
}

// --------------------

template <typename T = Real>
struct API GaugeFieldT : FieldM<ColorMatrixT<T>, 4> {
};

template <typename T = Real>
struct API GaugeTransformT : FieldM<ColorMatrixT<T>, 1> {
};

template <typename T = Real>
struct API Propagator4dT : FieldM<WilsonMatrixT<T>, 1> {
};

template <typename T = Real>
struct API FermionField4dT : FieldM<WilsonVectorT<T>, 1> {
};

template <typename T = Real>
struct API FermionField5dT : Field<WilsonVectorT<T>> {
};

using GaugeField = GaugeFieldT<>;

using GaugeTransform = GaugeTransformT<>;

using Propagator4d = Propagator4dT<>;

using FermionField4d = FermionField4dT<>;

using FermionField5d = FermionField5dT<>;

// --------------------

inline GaugeField& gf_from_field(Field<ColorMatrix>& f)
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
  //
  void init();
  //
  qacc Geometry get_geo() const { return f_rank.geo.get(); }
  //
  void set_mem_type(const MemType mem_type) const;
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
  void set_view(const FieldSelection& fsel);
};

void set_psel_from_fsel(PointsSelection& psel, const FieldSelection& fsel);

void set_fsel_from_psel(FieldSelection& fsel, const PointsSelection& psel,
                        const Geometry& geo,
                        const Long rank_psel = 1024L * 1024L * 1024L * 1024L *
                                               1024L);

Geometry make_geo_from_psel(const PointsSelection& psel);
void set_geo_from_psel(box<Geometry>& geo_box, const PointsSelection& psel);

// --------------------

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API SelectedField {
  // Avoid copy constructor when possible
  // (it is likely not what you think it is)
  //
  bool initialized;
  Long n_elems;
  Int multiplicity;
  box<Geometry> geo;
  vector<M> field;  // field.size() == n_elems * multiplicity
  //
  SelectedField() { init(); }
  SelectedField(const SelectedField&) = default;
  SelectedField(SelectedField&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_, const Long n_elems_, const Int multiplicity_);
  void init(const FieldSelection& fsel, const Int multiplicity_);
  //
  void init_zero(const Geometry& geo_, const Long n_elems_,
                 const Int multiplicity_);
  void init_zero(const FieldSelection& fsel, const Int multiplicity_);
  //
  SelectedField& operator=(const SelectedField& sf)
  {
    if (this == &sf) {
      return *this;
    }
    initialized = sf.initialized;
    n_elems = sf.n_elems;
    multiplicity = sf.multiplicity;
    if (sf.initialized and not sf.geo.null()) {
      set_geo_box(geo, sf.get_geo(), geo.get_mem_type());
    } else {
      geo.init();
    }
    field = sf.field;
    return *this;
  }
  SelectedField& operator=(SelectedField&&) noexcept = default;
  //
  void set_mem_type(const MemType mem_type) const
  {
    geo.set_mem_type(mem_type);
    field.set_mem_type(mem_type);
  }
  MemType get_mem_type() const { return field.get_mem_type(); }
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
  void set_view(const SelectedField& sf)
  {
    TIMER("SelectedField::set_view");
    initialized = sf.initialized;
    n_elems = sf.n_elems;
    multiplicity = sf.multiplicity;
    geo.set_view(sf.geo);
    field.set_view(sf.field);
  }
  //
  template <typename N>
  void set_view_cast(const SelectedField<N>& sf)
  {
    TIMER("SelectedField::set_view_cast");
    Qassert(sf.initialized);
    const Int total_size = sf.multiplicity * sizeof(N);
    initialized = sf.initialized;
    n_elems = sf.n_elems;
    multiplicity = total_size / sizeof(M);
    Qassert(multiplicity * (Int)sizeof(M) == total_size);
    set_geo_box(geo, sf.get_geo(), sf.geo.get_mem_type());
    field.set_view_cast(sf.field);
  }
  //
  SelectedPoints<M> view_sp() const
  {
    TIMER("SelectedField::view_sp");
    SelectedPoints<M> f;
    f.initialized = initialized;
    f.points_dist_type = PointsDistType::Local;
    f.multiplicity = multiplicity;
    f.n_points = n_elems;
    f.points.set_view(field);
    return f;
  }
  //
  qacc Geometry get_geo() const { return geo.get(); }
  //
  void set_geo(const Geometry& geo_new)
  // Replace the geometry metadata with a fresh box.  The selected field data
  // is not resized; the new geometry must describe the same expanded layout.
  {
    Qassert(initialized);
    const Geometry geo_old = get_geo();
    Qassert(geo_new.initialized);
    Qassert(is_matching_geo(geo_new, geo_old));
    Qassert(geo_new.expansion_left == geo_old.expansion_left);
    Qassert(geo_new.expansion_right == geo_old.expansion_right);
    Qassert(geo_new.node_site_expanded == geo_old.node_site_expanded);
    Qassert(geo_new.is_only_local == geo_old.is_only_local);
    Qassert(n_elems * multiplicity == field.size());
    set_geo_box(geo, geo_new, geo.get_mem_type());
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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedField<M, B>::init()
{
  initialized = false;
  geo.init();
  field.init();
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedField<M, B>::init(const Geometry& geo_, const Long n_elems_,
                               const Int multiplicity_)
{
  if (initialized) {
    Qassert(geo() == geo_);
    Qassert(n_elems == n_elems_);
    if (multiplicity != multiplicity_) {
      qerr(ssprintf("SelectedField::init: mult=%d ; mult_=%d", multiplicity,
                    multiplicity_));
    }
    Qassert((Long)field.size() == n_elems * multiplicity);
  } else {
    TIMER("SelectedField::init(geo,n_elems,mult)")
    Qassert(multiplicity_ != 0);
    init();
    initialized = true;
    set_geo_box(geo, geo_, geo.get_mem_type());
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

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedField<M, B>::init(const FieldSelection& fsel,
                               const Int multiplicity_)
{
  init(fsel.f_rank.geo.get(), fsel.n_elems, multiplicity_);
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedField<M, B>::init_zero(const Geometry& geo_, const Long n_elems_,
                                    const Int multiplicity_)
{
  if (initialized) {
    Qassert(geo() == geo_);
    Qassert(n_elems == n_elems_);
    Qassert(multiplicity == multiplicity_);
    Qassert((Long)field.size() == n_elems * multiplicity);
  } else {
    TIMER("SelectedField::init_zero(geo,n_elems,mult)");
    Qassert(multiplicity_ != 0);
    init();
    initialized = true;
    set_geo_box(geo, geo_, geo.get_mem_type());
    n_elems = n_elems_;
    multiplicity = multiplicity_;
    field.resize(n_elems * multiplicity);
    set_zero(*this);
  }
}

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
void SelectedField<M, B>::init_zero(const FieldSelection& fsel,
                                    const Int multiplicity_)
{
  init_zero(fsel.f_rank.geo.get(), fsel.n_elems, multiplicity_);
}

template <typename M>
Vector<M> get_data(const SelectedField<M>& sf)
{
  return get_data(sf.field);
}

template <typename M>
ConstVector<M> get_data_const(const SelectedField<M>& sf)
{
  return get_data_const(sf.field);
}

template <typename M>
qacc Vector<M> get_data_acc(const SelectedField<M>& sf)
{
  return get_data_acc(sf.field);
}

template <typename M>
qacc ConstVector<M> get_data_acc_const(const SelectedField<M>& sf)
{
  return get_data_acc_const(sf.field);
}

template <typename M>
qacc Vector<M> get_elems_acc(SelectedField<M>& sf, const Long idx)
{
  return sf.get_elems_acc(idx);
}

template <typename M>
qacc ConstVector<M> get_elems_acc_const(const SelectedField<M>& sf,
                                        const Long idx)
{
  return sf.get_elems_acc_const(idx);
}

template <typename M>
void set_zero(SelectedField<M>& sf)
{
  TIMER("set_zero(SelectedField)");
  set_zero(sf.field);
}

template <typename M>
void qswap(SelectedField<M>& f1, SelectedField<M>& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.n_elems, f2.n_elems);
  std::swap(f1.multiplicity, f2.multiplicity);
  swap_geo_boxes(f1.geo, f2.geo);
  qswap(f1.field, f2.field);
}

template <typename M, typename N>
void qswap_cast(SelectedField<M>& f1, SelectedField<N>& f2)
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
}

// --------------------

template <typename M, typename N>
void qswap_cast(Field<M>& f1, SelectedPoints<N>& f2, box<Geometry>& geo2)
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
Geometry qswap_cast(Field<M>& f1, SelectedPoints<N>& f2, const Geometry& geo2)
{
  box<Geometry> bgeo2;
  bgeo2.set_mem_type(f2.points.get_mem_type());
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
Geometry qswap_cast(Field<M>& f1, SelectedPoints<N>& f2)
{
  return qswap_cast(f1, f2, Geometry());
}

template <typename M, typename N>
void qswap_cast(SelectedField<M>& f1, SelectedPoints<N>& f2,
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
Geometry qswap_cast(SelectedField<M>& f1, SelectedPoints<N>& f2,
                    const Geometry& geo2)
{
  box<Geometry> bgeo2;
  bgeo2.set_mem_type(f2.points.get_mem_type());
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
Geometry qswap_cast(SelectedField<M>& f1, SelectedPoints<N>& f2)
{
  return qswap_cast(f1, f2, Geometry());
}

// --------------------

using Prop = Propagator4d;

using SelProp = SelectedField<WilsonMatrix>;

using PselProp = SelectedPoints<WilsonMatrix>;

// --------------------

template <typename M,
          QLAT_ENABLE_IF(is_data_value_type<M>() and is_composed_of_real<M>())>
void set_u_rand(Field<M>& f, const RngState& rs, const RealD lower = -1.0,
                const RealD upper = 1.0)
{
  TIMER("set_u_rand(f,rs,lower,upper)");
  using Real = typename IsDataValueType<M>::ElementaryType;
  qthread_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Long gindex = geo.g_index_from_g_coordinate(xg);
    RngState rsi = rs.newtype(gindex);
    Vector<M> v = f.get_elems(xl);
    Vector<Real> dv((Real*)v.data(), v.data_size() / sizeof(Real));
    for (Int m = 0; m < dv.size(); ++m) {
      dv[m] = u_rand_gen(rsi, lower, upper);
    }
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>() and
                                     (not is_composed_of_real<M>()))>
void set_u_rand(Field<M>& f, const RngState& rs, const RealD lower = -1.0,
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
void set_g_rand(Field<M>& f, const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(f,rs,center,sigma)");
  if (not is_composed_of_real<M>()) {
    Qassert(is_composed_of_real<M>());
    return;
  }
  using Real = typename IsDataValueType<M>::ElementaryType;
  const Geometry& geo = f.geo();
  qthread_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    const Long gindex = geo.g_index_from_g_coordinate(xg);
    RngState rsi = rs.newtype(gindex);
    Vector<M> v = f.get_elems(xl);
    Vector<Real> dv((Real*)v.data(), v.data_size() / sizeof(Real));
    for (Int m = 0; m < dv.size(); ++m) {
      dv[m] = g_rand_gen(rsi, center, sigma);
    }
  });
}

template <typename M, QLAT_ENABLE_IF(is_data_value_type<M>() and
                                     (not is_composed_of_real<M>()))>
void set_g_rand(Field<M>& f, const RngState& rs, const RealD center = 0.0,
                const RealD sigma = 1.0)
{
  TIMER("set_g_rand(f,rs,center,sigma)(zero)");
  (void)rs;
  (void)center;
  (void)sigma;
  set_zero(f);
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

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                        \
                                                                              \
  QLAT_EXTERN template struct Field<TYPENAME>;                                \
                                                                              \
  QLAT_EXTERN template struct SelectedField<TYPENAME>;                        \
                                                                              \
  QLAT_EXTERN template struct SelectedPoints<TYPENAME>;                       \
                                                                              \
  QLAT_EXTERN template void set_zero<TYPENAME>(Field<TYPENAME> & f);          \
                                                                              \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedField<TYPENAME> & f);  \
                                                                              \
  QLAT_EXTERN template void set_zero<TYPENAME>(SelectedPoints<TYPENAME> & f); \
                                                                              \
  QLAT_EXTERN template void set_unit<TYPENAME>(Field<TYPENAME> & f,           \
                                               const ComplexD& coef);         \
                                                                              \
  QLAT_EXTERN template void qswap<TYPENAME>(Field<TYPENAME> & f1,             \
                                            Field<TYPENAME> & f2);            \
                                                                              \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedPoints<TYPENAME> & f1,    \
                                            SelectedPoints<TYPENAME> & f2);   \
                                                                              \
  QLAT_EXTERN template void qswap<TYPENAME>(SelectedField<TYPENAME> & f1,     \
                                            SelectedField<TYPENAME> & f2);    \
                                                                              \
  QLAT_EXTERN template void set_u_rand<TYPENAME>(                             \
      Field<TYPENAME> & f, const RngState& rs, const RealD lower,             \
      const RealD upper);                                                     \
                                                                              \
  QLAT_EXTERN template void set_g_rand<TYPENAME>(                             \
      Field<TYPENAME> & f, const RngState& rs, const RealD center,            \
      const RealD sigma)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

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
