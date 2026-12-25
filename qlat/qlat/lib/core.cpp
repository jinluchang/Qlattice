#define QLAT_INSTANTIATE_CORE

#include <qlat/core.h>
#include <qlat/selected-field.h>
#include <qlat/utils-coordinate.h>

namespace qlat
{  //

GeometryNode& get_geometry_node_internal()
{
  static GeometryNode geon;
  return geon;
}

Int epsilon_tensor(const Int a, const Int b, const Int c, const Int d)
{
  static EpsilonTensorTable table;
  return table.tensor[a][b][c][d];
}

std::string show(const qlat::GeometryNode& geon)
{
  std::string s;
  s += ssprintf("{ initialized = %s\n", show(geon.initialized).c_str());
  s += ssprintf(", num_node    = %d\n", geon.num_node);
  s += ssprintf(", id_node     = %d\n", geon.id_node);
  s += ssprintf(", size_node   = %s\n", show(geon.size_node).c_str());
  s += ssprintf(", coor_node   = %s }", show(geon.coor_node).c_str());
  return s;
}

Geometry::Geometry(const Coordinate& total_site) { init(total_site); }

void Geometry::init(const Coordinate& total_site)
{
  const GeometryNode& geon_ = get_geometry_node();
  if (not geon_.initialized) {
    Qerr(
        "Geometry::init(total_site): qlat is not initialized, so the global "
        "geometry node (and thus size_node) is unknown; call "
        "q.begin_with_mpi() "
        "(or q.begin(id_node, size_node)) first");
  }
  Coordinate node_site_;
  for (Int i = 0; i < DIMN; ++i) {
    Qassert_info(0 == total_site[i] % geon_.size_node[i], {
      qerr(ssprintf(
          "Geometry::init(total_site=%s): total_site[%d]=%d is not "
          "divisible by size_node[%d]=%d",
          show(total_site).c_str(), i, total_site[i], i, geon_.size_node[i]));
    });
    node_site_[i] = total_site[i] / geon_.size_node[i];
  }
  init(geon_, node_site_);
}

std::string show(const qlat::Geometry& geo)
{
  std::string s;
  s += ssprintf("{ initialized   = %s\n", show(geo.initialized).c_str());
  s += ssprintf(", eo            = %s\n", show(geo.eo).c_str());
  s += ssprintf(", geon          =\n%s\n", show(geo.geon).c_str());
  s += ssprintf(", node_site     = %s\n", show(geo.node_site).c_str());
  s += ssprintf(", expan_left    = %s\n", show(geo.expansion_left).c_str());
  s += ssprintf(", expan_right   = %s\n", show(geo.expansion_right).c_str());
  s += ssprintf(", node_site_exp = %s\n", show(geo.node_site_expanded).c_str());
  s += ssprintf(", is_only_local = %s }", show(geo.is_only_local).c_str());
  return s;
}

// ----------------

std::string show(const PointsDistType points_dist_type)
{
  if (points_dist_type == PointsDistType::Global) {
    return "g";
  } else if (points_dist_type == PointsDistType::Full) {
    return "f";
  } else if (points_dist_type == PointsDistType::Local) {
    return "l";
  } else if (points_dist_type == PointsDistType::Random) {
    return "r";
  } else if (points_dist_type == PointsDistType::Other) {
    return "o";
  } else {
    Qassert(false);
    return "";
  }
}

PointsDistType read_points_dist_type(const std::string& points_dist_type_str)
{
  if (points_dist_type_str == "g") {
    return PointsDistType::Global;
  } else if (points_dist_type_str == "f") {
    return PointsDistType::Full;
  } else if (points_dist_type_str == "l") {
    return PointsDistType::Local;
  } else if (points_dist_type_str == "r") {
    return PointsDistType::Random;
  } else if (points_dist_type_str == "o") {
    return PointsDistType::Other;
  } else {
    Qassert(false);
    return PointsDistType::Global;
  }
}

static bool selection_xgs_can_copy_in_place(const vector<Coordinate>& xgs,
                                            const Long src_size)
// A same-size copy into an unshared xgs with the metadata memory type writes
// in place and is allowed while a host view is pinned (matching the vector
// guard contract).  Every other case releases or reallocates the storage.
{
  return xgs.get_memory_index() >= 0 and xgs.size() == src_size and
         xgs.can_write_memory() and
         xgs.get_mem_type() == selection_metadata_mem_type();
}

static void preflight_points_selection_xgs_copy_init(
    const vector<Coordinate>& xgs, const Long src_size)
{
  if (selection_xgs_can_copy_in_place(xgs, src_size)) {
    return;
  }
  // The copy-init path converts the destination to the metadata type before
  // detaching/copying.  A viewed shared slot cannot change type in place, so
  // keep the strict guard for that case; otherwise only a release of the
  // last reference to a viewed slot must be rejected.
  if (xgs.get_mem_type() != selection_metadata_mem_type()) {
    xgs.assert_no_host_views("PointsSelection::init");
    return;
  }
  assert_slot_release_no_host_views(xgs, "PointsSelection::init");
}

void PointsSelection::init()
{
  assert_slot_release_no_host_views(xgs, "PointsSelection::init");
  initialized = false;
  points_dist_type = PointsDistType::Global;
  xgs.init();
  xgs.set_mem_type(selection_metadata_mem_type());
}

void PointsSelection::init(const Coordinate& total_site_, const Long n_points_,
                           const PointsDistType points_dist_type_)
{
  assert_slot_release_no_host_views(xgs, "PointsSelection::init");
  initialized = true;
  points_dist_type = points_dist_type_;
  total_site = total_site_;
  xgs.clear();
  xgs.set_mem_type(selection_metadata_mem_type());
  xgs.resize(n_points_);
}

void PointsSelection::init(const Coordinate& total_site_,
                           const std::vector<Coordinate>& xgs_)
{
  preflight_points_selection_xgs_copy_init(xgs, (Long)xgs_.size());
  initialized = true;
  points_dist_type = PointsDistType::Global;
  total_site = total_site_;
  xgs.set_mem_type(selection_metadata_mem_type());
  detach_shared_buffer(xgs);
  xgs = xgs_;
}

void PointsSelection::init(const Coordinate& total_site_,
                           const vector<Coordinate>& xgs_)
{
  preflight_points_selection_xgs_copy_init(xgs, xgs_.size());
  initialized = true;
  points_dist_type = PointsDistType::Global;
  total_site = total_site_;
  xgs.set_mem_type(selection_metadata_mem_type());
  detach_shared_buffer(xgs);
  xgs = xgs_;
}

void PointsSelection::init(const Coordinate& total_site_,
                           const SelectedPointsT<Coordinate>& spx)
{
  Qassert(spx.multiplicity == 1);
  preflight_points_selection_xgs_copy_init(xgs, spx.points.size());
  initialized = spx.initialized;
  points_dist_type = spx.points_dist_type;
  total_site = total_site_;
  xgs.set_mem_type(selection_metadata_mem_type());
  detach_shared_buffer(xgs);
  xgs = spx.points;
}

void PointsSelection::resize(const Long n_points) { xgs.resize(n_points); }

SelectedPointsT<Coordinate> PointsSelection::as_selected_points() const
{
  TIMER("PointsSelection::as_selected_points");
  SelectedPointsT<Coordinate> f;
  f.initialized = initialized;
  f.points_dist_type = points_dist_type;
  f.multiplicity = 1;
  f.n_points = xgs.size();
  f.points.set_mem_type(selection_metadata_mem_type());
  f.points = xgs;
  return f;
}

void PointsSelection::push_back_slow(const Coordinate& xg)
{
  const Long n_points = xgs.size();
  xgs.resize(n_points + 1);
  xgs[n_points] = xg;
  xgs.sync_to_acc();
}

void qswap(PointsSelection& f1, PointsSelection& f2)
{
  if (&f1 == &f2) {
    return;
  }
  std::swap(f1.initialized, f2.initialized);
  std::swap(f1.points_dist_type, f2.points_dist_type);
  std::swap(f1.total_site, f2.total_site);
  qswap(f1.xgs, f2.xgs);
}

bool operator==(const PointsSelection& psel1, const PointsSelection& psel2)
{
  if (psel1.initialized != psel2.initialized) {
    return false;
  }
  if (psel1.points_dist_type != psel2.points_dist_type) {
    return false;
  }
  if (psel1.total_site != psel2.total_site) {
    return false;
  }
  if (psel1.xgs.size() != psel2.xgs.size()) {
    return false;
  }
  // Host comparison reads the point coordinates; stage device-only or
  // explicit Acc metadata to a Cpu temporary without changing its type.
  HostReadView<Coordinate> xgs1(psel1.xgs);
  HostReadView<Coordinate> xgs2(psel2.xgs);
  for (Long i = 0; i < psel1.xgs.size(); ++i) {
    if (xgs1[i] != xgs2[i]) {
      return false;
    }
  }
  return true;
}

bool operator!=(const PointsSelection& psel1, const PointsSelection& psel2)
{
  return not(psel1 == psel2);
}

// ----------------

void set_field_m(FieldT<Char>& f, const FieldT<Char>& f1, const Int m,
                 const Int m1, const Int sizeof_m)
// `m` and `m1` have NOT be multiplied by `sizeof_m` yet.
{
  TIMER_FLOPS("set_field_m(f,f1,m,m1,sizeof_m)");
  Qassert(f.initialized);
  Qassert(f1.initialized);
  const Geometry geo = f.get_geo();
  Qassert(geo.is_only_local);
  Qassert(geo == f1.get_geo());
  const Int multiplicity = f.multiplicity;
  const Int multiplicity1 = f1.multiplicity;
  Qassert(multiplicity % sizeof_m == 0);
  Qassert(multiplicity1 % sizeof_m == 0);
  const Int m_c = m * sizeof_m;
  const Int m1_c = m1 * sizeof_m;
  const Long local_volume = geo.local_volume();
  qacc_for(index, local_volume, {
    const ConstVector<Char> v1 = f1.get_elems_const(index);
    const Vector<Char> v1s(v1.p + m1_c, sizeof_m);
    Vector<Char> v = f.get_elems(index);
    Vector<Char> vs(v.p + m_c, sizeof_m);
    assign(vs, v1s);
  });
  f.sync_to_cpu();
  timer.flops += local_volume * sizeof_m;
}

// ----------------

void FieldSelection::init()
{
  assert_fsel_release_no_host_views(*this, "FieldSelection::init");
  const MemType metadata_mem_type = selection_metadata_mem_type();
  f_rank.init();
  f_local_idx.init();
  n_elems = 0;
  ranks.init();
  indices.init();
  f_rank.set_mem_type(metadata_mem_type);
  f_local_idx.set_mem_type(metadata_mem_type);
  ranks.set_mem_type(metadata_mem_type);
  indices.set_mem_type(metadata_mem_type);
}

FieldSelection& FieldSelection::operator=(const FieldSelection& fsel)
{
  if (this == &fsel) {
    return *this;
  }
  const char* const operation = "FieldSelection::operator=";
  std::vector<const MemoryView*> release_slots;
  if (field_needs_storage_replace(f_rank, fsel.f_rank)) {
    release_slots.push_back(&f_rank.field.memory_view);
    release_slots.push_back(&f_rank.geo.memory_view);
  }
  if (field_needs_storage_replace(f_local_idx, fsel.f_local_idx)) {
    release_slots.push_back(&f_local_idx.field.memory_view);
    release_slots.push_back(&f_local_idx.geo.memory_view);
  }
  const bool replace_ranks = ranks.get_memory_index() < 0 or
                             ranks.size() != fsel.ranks.size() or
                             not ranks.can_write_memory();
  if (replace_ranks) {
    release_slots.push_back(&ranks.memory_view);
  }
  const bool replace_indices = indices.get_memory_index() < 0 or
                               indices.size() != fsel.indices.size() or
                               not indices.can_write_memory();
  if (replace_indices) {
    release_slots.push_back(&indices.memory_view);
  }
  assert_slot_releases_no_host_views(release_slots, operation);
  f_rank = fsel.f_rank;
  n_elems = fsel.n_elems;
  f_local_idx = fsel.f_local_idx;
  detach_shared_buffer(ranks);
  ranks = fsel.ranks;
  detach_shared_buffer(indices);
  indices = fsel.indices;
  return *this;
}

FieldSelection& FieldSelection::operator=(FieldSelection&& fsel)
{
  if (this == &fsel) {
    return *this;
  }
  assert_fsel_release_no_host_views(*this, "FieldSelection::operator=");
  f_rank = std::move(fsel.f_rank);
  n_elems = fsel.n_elems;
  f_local_idx = std::move(fsel.f_local_idx);
  ranks = std::move(fsel.ranks);
  indices = std::move(fsel.indices);
  return *this;
}

void FieldSelection::set_mem_type(const MemType mem_type) const
{
  // All four metadata containers are updated together; preflight the host
  // view guard before touching any of them so a refused change cannot leave
  // a partially converted selection. A same-type request is a no-op even
  // while views are active (matching Memory::set_mem_type semantics).
  if (get_view_count() > 0) {
    const bool all_same = f_rank.get_mem_type() == mem_type and
                          f_local_idx.get_mem_type() == mem_type and
                          ranks.get_mem_type() == mem_type and
                          indices.get_mem_type() == mem_type;
    if (all_same) {
      return;
    }
    assert_no_host_views("FieldSelection::set_mem_type");
  }
  f_rank.set_mem_type(mem_type);
  f_local_idx.set_mem_type(mem_type);
  ranks.set_mem_type(mem_type);
  indices.set_mem_type(mem_type);
}

void set_psel_from_fsel(PointsSelection& psel, const FieldSelection& fsel)
// psel.points_dist_type will be PointsDistType::Local
{
  TIMER("set_psel_from_fsel(psel,fsel)");
  Qassert(fsel.f_rank.initialized);
  fsel.sync_to_cpu();
  // Read-only host view of the selection indices: aliases host-accessible
  // metadata (after the Both sync above) and stages explicit Acc/device-only
  // metadata to a Cpu temporary without changing fsel's type.
  HostReadView<Long> indices_view(fsel.indices);
  const Long* const indices_p = indices_view.data();
  const Geometry& geo = fsel.f_rank.geo();
  const Coordinate total_site = geo.total_site();
  const Long n_points = fsel.n_elems;
  psel.init(total_site, n_points);
  psel.points_dist_type = PointsDistType::Local;
  qthread_for(idx, n_points, {
    const Long index = indices_p[idx];
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    psel[idx] = xg;
  });
  psel.sync_to_acc();
}

void set_fsel_from_psel(FieldSelection& fsel, const PointsSelection& psel,
                        const Geometry& geo, const Long rank_psel)
// psel.points_dist_type can be either
// PointsDistType::Local
// or PointsDistType::Full
// or PointsDistType::Global
{
  TIMER("set_fsel_from_psel(fsel,psel,geo,rank_psel)");
  Qassert(psel.initialized);
  Qassert((psel.points_dist_type == PointsDistType::Local) or
          (psel.points_dist_type == PointsDistType::Full) or
          (psel.points_dist_type == PointsDistType::Global));
  Qassert(psel.total_site == geo.total_site());
  fsel.init();
  mk_field_selection(fsel.f_rank, geo, -1);
  psel.sync_to_cpu();
  // Read-only host view of the point coordinates: aliases host-accessible
  // metadata (after the Both sync above) and stages explicit Acc/device-only
  // metadata to a Cpu temporary without changing psel's type.
  HostReadView<Coordinate> xgs_view(psel.xgs);
  const Coordinate* const xgs_p = xgs_view.data();
  qthread_for(idx, psel.size(), {
    const Coordinate xg = xgs_p[idx];
    const Coordinate xl = geo.coordinate_l_from_g(xg);
    if (geo.is_local(xl)) {
      fsel.f_rank.get_elem(xl) = rank_psel;
    } else {
      qassert(psel.points_dist_type == PointsDistType::Global);
    }
  });
  fsel.f_rank.sync_to_acc();
  update_field_selection(fsel);
  if ((psel.points_dist_type == PointsDistType::Local) or
      (psel.points_dist_type == PointsDistType::Full)) {
    Qassert(fsel.n_elems == psel.size());
  }
}

Geometry make_geo_from_psel(const PointsSelection& psel)
{
  TIMER("make_geo_from_psel");
  Qassert(psel.points_dist_type == PointsDistType::Full);
  const Coordinate total_site = psel.total_site;
  const Long n_points = psel.size();
  Qassert(n_points > 0);
  vector<Coordinate> xgs;
  xgs.set_mem_type(MemType::Cpu);
  xgs = psel.xgs;
  Coordinate left = xgs[0];
  Coordinate right = xgs[n_points - 1];
  qfor(idx, n_points, {
    const Coordinate& xg = xgs[idx];
    for (Int m = 0; m < 4; ++m) {
      if (xg[m] < left[m]) {
        left[m] = xg[m];
      }
      if (xg[m] > right[m]) {
        right[m] = xg[m];
      }
    }
  });
  Coordinate node_site, size_node, coor_node;
  node_site = right - left;
  for (Int m = 0; m < 4; ++m) {
    node_site[m] = right[m] - left[m] + 1;
    size_node[m] = total_site[m] / node_site[m];
    coor_node[m] = left[m] / node_site[m];
    Qassert(size_node[m] * node_site[m] == total_site[m]);
    Qassert(coor_node[m] * node_site[m] == left[m]);
  }
  Geometry geo;
  geo.init(coor_node, size_node, node_site);
  Qassert(geo.local_volume() == n_points);
  return geo;
}

void set_geo_from_psel(box<Geometry>& geo_box, const PointsSelection& psel)
{
  TIMER("set_geo_from_psel");
  set_geo_box(geo_box, make_geo_from_psel(psel), geo_box.get_mem_type());
}

}  // namespace qlat
