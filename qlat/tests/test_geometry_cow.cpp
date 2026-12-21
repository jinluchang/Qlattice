// Regression checks for Geometry copy-on-write (task-245).
//
// The program runs directly against the installed headers/library and avoids
// global MPI initialization: every geometry is built from an explicit
// GeometryNode, and only local (non-communicating) operations are exercised.

#include <qlat/qlat.h>
#include <qlat/vector_utils/utils_geo_cache.h>

#include <cstdlib>
#include <iostream>

using namespace qlat;

namespace
{

void require(const bool ok, const char* msg)
{
  if (not ok) {
    std::cerr << "FAILED: " << msg << std::endl;
    std::exit(1);
  }
}

Geometry make_geo(const Int eo)
{
  GeometryNode geon;
  geon.init(Coordinate(0, 0, 0, 0), Coordinate(1, 1, 1, 1));
  Geometry geo;
  geo.init(geon, Coordinate(4, 4, 4, 8));
  geo.eo = eo;
  return geo;
}

template <typename F>
void set_cpu(F& f)
{
  f.geo.set_mem_type(MemType::Cpu);
  f.field.set_mem_type(MemType::Cpu);
}

template <typename H>
const void* memory_p(const H& h)
{
  return h.memory_view.p;
}

void test_helpers_and_cache()
{
  const Geometry geo = make_geo(1);
  //
  // A fresh box installs a new owned Geometry and does not write the old
  // viewed Geometry.
  Geometry shared = make_geo(0);
  const Geometry shared_before = shared;
  box<Geometry> view_box;
  view_box.set_view(shared);
  require(view_box.is_view(), "cache test starts from a view");
  set_geo_box(view_box, geo, MemType::Cpu);
  require(not view_box.is_view(), "set_geo_box detaches the target view");
  require(memory_p(view_box) != &shared, "set_geo_box installs a fresh box");
  require(view_box() == geo, "set_geo_box copies the new Geometry value");
  require(shared == shared_before,
          "set_geo_box leaves the viewed Geometry untouched");
  //
  // View-safe box handle swap.
  Geometry shared2 = make_geo(2);
  Geometry other = make_geo(0);
  const Geometry shared2_before = shared2;
  box<Geometry> a;
  a.set_view(shared2);
  box<Geometry> b;
  b.set_mem_type(MemType::Cpu);
  b.set(other);
  const Geometry* b_ptr = (const Geometry*)memory_p(b);
  swap_geo_boxes(a, b);
  require(shared2 == shared2_before,
          "swap_geo_boxes leaves viewed Geometry untouched");
  require(not a.is_view(), "swap_geo_boxes moves the owned handle to a");
  require(memory_p(a) == b_ptr, "swap_geo_boxes transfers the owned handle");
  require(b.is_view(), "swap_geo_boxes makes b a view");
  require(memory_p(b) == &shared2, "swap_geo_boxes keeps the view target");
  //
  // Cache references stay unchanged and box helpers detach a view target.
  clear_geo_cache();
  const Geometry& cached = get_geo_cache(geo);
  const Geometry cached_before = cached;
  const Geometry* cached_ptr = &cached;
  Field<Char> f;
  set_cpu(f);
  f.init(cached, 1);
  require(memory_p(f.geo) != cached_ptr,
          "Field::init allocates its own geometry box");
  f.set_geo_eo(2);
  require(f.get_geo().eo == 2, "Field::set_geo_eo updates the field geometry");
  require(cached.eo == 1,
          "Field::set_geo_eo leaves the cached Geometry untouched");
  require(cached == cached_before,
          "Field::set_geo_eo preserves the cached Geometry");
  //
  box<Geometry> cache_view;
  cache_view.set_view(cached);
  const Geometry& installed = get_geo_cache_resize(
      geo, Coordinate(0, 0, 0, 0), Coordinate(0, 0, 0, 0), cache_view);
  require(not cache_view.is_view(),
          "get_geo_cache_resize detaches a view target");
  require(memory_p(cache_view) != cached_ptr,
          "get_geo_cache_resize uses a fresh box");
  require(&installed == &cache_view(),
          "get_geo_cache_resize returns the boxed Geometry");
  require(installed.eo == 1, "get_geo_cache_resize preserves the geometry");
  require(cached == cached_before,
          "get_geo_cache_resize leaves the cache untouched");
  require(&get_geo_cache(geo) == cached_ptr,
          "get_geo_cache reuses the cache entry");
  clear_geo_cache();
}

void test_field_cow()
{
  const Geometry geo = make_geo(1);
  Field<Char> owner;
  set_cpu(owner);
  owner.init(geo, 1);
  set_zero(owner);
  owner.get_elem_offset(0) = 11;
  Field<Char> view;
  view.set_view(owner);
  const Geometry* shared_geo_p = (const Geometry*)memory_p(view.geo);
  require(view.geo.is_view(), "Field::set_view views the owner geometry");
  const Geometry owner_geo_before = owner.get_geo();
  view.set_geo_eo(2);
  require(view.get_geo().eo == 2, "view set_geo_eo updates the view geometry");
  require(owner.get_geo() == owner_geo_before,
          "view set_geo_eo leaves the owner geometry");
  require(not view.geo.is_view(), "view set_geo_eo detaches the geometry box");
  require(memory_p(view.geo) != shared_geo_p,
          "view set_geo_eo installs a fresh box");
  require(view.field.is_view(), "view set_geo_eo keeps the field data view");
  require(view.get_elem_offset(0) == 11,
          "view set_geo_eo keeps the shared field data");
  //
  // set_field_from_pointer replaces geometry through a fresh box even when the
  // destination is a view.
  Field<Char> ptr_view;
  ptr_view.set_view(owner);
  const Geometry* old_geo_p = (const Geometry*)memory_p(ptr_view.geo);
  vector<Char> data;
  data.resize(geo.local_volume_expanded());
  data.set_mem_type(MemType::Cpu);
  set_zero(data);
  Vector<Char> h((Char*)data.data(), data.size());
  set_field_from_pointer(ptr_view, h, geo, 1, MemType::Cpu, MemOrder::TZYXM,
                         true);
  require(ptr_view.get_geo() == geo,
          "set_field_from_pointer installs the geometry");
  require(not ptr_view.geo.is_view(),
          "set_field_from_pointer detaches geometry");
  require(memory_p(ptr_view.geo) != old_geo_p,
          "set_field_from_pointer uses a fresh box");
  require(owner.get_geo() == owner_geo_before,
          "set_field_from_pointer leaves the owner geometry");
  require(owner.get_elem_offset(0) == 11,
          "set_field_from_pointer leaves the owner data");
}

void test_selected_field_and_selection()
{
  const Geometry geo1 = make_geo(1);
  const Geometry geo0 = make_geo(0);
  SelectedField<Char> sf;
  set_cpu(sf);
  sf.init(geo1, 4, 4);
  set_zero(sf);
  sf.get_elem(0, 0) = 5;
  const Geometry* sf_geo_p = (const Geometry*)memory_p(sf.geo);
  const Geometry sf_geo_before = sf.get_geo();
  //
  SelectedField<Char> view;
  view.set_view(sf);
  require(view.geo.is_view(), "SelectedField::set_view views geometry");
  view.set_view_cast(sf);
  require(sf.get_geo() == sf_geo_before,
          "set_view_cast leaves the source geometry");
  require(not view.geo.is_view(),
          "set_view_cast installs a fresh geometry box");
  require(memory_p(view.geo) != sf_geo_p,
          "set_view_cast detaches the old geometry");
  require(view.field.is_view(),
          "set_view_cast keeps viewing the source field data");
  //
  SelectedField<Int> view_i;
  set_cpu(view_i);
  view_i.set_view_cast(sf);
  require(view_i.get_geo() == sf_geo_before,
          "set_view_cast cross-type copies geometry");
  require(not view_i.geo.is_view(),
          "set_view_cast cross-type installs fresh geometry");
  require(memory_p(view_i.geo) != sf_geo_p,
          "set_view_cast cross-type uses a fresh box");
  //
  SelectedField<Char> assigned;
  set_cpu(assigned);
  assigned = sf;
  require(assigned.initialized,
          "SelectedField copy assignment initializes target");
  require(assigned.get_geo() == sf_geo_before,
          "SelectedField copy assignment copies geometry");
  require(memory_p(assigned.geo) != sf_geo_p,
          "SelectedField copy assignment uses a fresh box");
  require(not assigned.geo.is_view(),
          "SelectedField copy assignment owns geometry");
  assigned.get_elem(0, 0) = 7;
  require(sf.get_elem(0, 0) == 5,
          "SelectedField copy assignment deep-copies field data");
  require(sf.get_geo() == sf_geo_before,
          "SelectedField copy assignment leaves source geometry");
  //
  // set_field_selection deep-copies FieldRank geometry and data.
  FieldRank f_rank;
  set_cpu(f_rank);
  f_rank.init(geo0, 1);
  set_zero(f_rank);
  f_rank.get_elem_offset(0) = 7;
  const Geometry* rank_geo_p = (const Geometry*)memory_p(f_rank.geo);
  const Geometry rank_geo_before = f_rank.get_geo();
  FieldSelection fsel;
  set_field_selection(fsel, f_rank);
  require(memory_p(fsel.f_rank.geo) != rank_geo_p,
          "set_field_selection allocates independent geometry");
  require(fsel.f_rank.get_geo() == rank_geo_before,
          "set_field_selection copies the source geometry");
  fsel.f_rank.get_elem_offset(0) = 123;
  require(f_rank.get_elem_offset(0) == 7,
          "set_field_selection deep-copies the source data");
  require(f_rank.get_geo() == rank_geo_before,
          "set_field_selection leaves the source geometry");
  require(memory_p(f_rank.geo) == rank_geo_p,
          "set_field_selection leaves the source box");
}

void test_geo_from_psel_and_qswap()
{
  const Coordinate total_site(4, 4, 4, 8);
  std::vector<Coordinate> xgs;
  xgs.push_back(Coordinate(0, 0, 0, 0));
  xgs.push_back(Coordinate(1, 0, 0, 0));
  PointsSelection psel(total_site, xgs);
  psel.points_dist_type = PointsDistType::Full;
  const Coordinate x0_before = psel[0];
  const Coordinate x1_before = psel[1];
  const Long n_before = psel.size();
  const MemType mem_type_before = psel.xgs.get_mem_type();
  const Coordinate* xgs_ptr_before = (const Coordinate*)memory_p(psel.xgs);
  const Geometry made1 = make_geo_from_psel(psel);
  const Geometry made2 = make_geo_from_psel(psel);
  require(made1 == made2, "make_geo_from_psel is deterministic");
  require(made1.initialized,
          "make_geo_from_psel returns an initialized Geometry");
  require(made1.local_volume() == 2,
          "make_geo_from_psel computes the right volume");
  require(
      psel.size() == n_before and psel[0] == x0_before and psel[1] == x1_before,
      "make_geo_from_psel leaves the PointsSelection coordinates");
  require(memory_p(psel.xgs) == xgs_ptr_before,
          "make_geo_from_psel leaves the PointsSelection storage");
  require(psel.xgs.get_mem_type() == mem_type_before,
          "make_geo_from_psel leaves the PointsSelection mem type");
  //
  Geometry shared = make_geo(0);
  const Geometry shared_before = shared;
  box<Geometry> view_box;
  view_box.set_view(shared);
  set_geo_from_psel(view_box, psel);
  require(view_box() == made1, "set_geo_from_psel installs the made Geometry");
  require(not view_box.is_view(), "set_geo_from_psel detaches a view target");
  require(shared == shared_before,
          "set_geo_from_psel leaves the viewed Geometry");
  //
  // qswap_cast Field/SelectedPoints returns a new Geometry and does not write
  // the caller's Geometry argument.
  const Geometry geo1 = make_geo(1);
  Field<Char> f;
  set_cpu(f);
  f.init(geo1, 1);
  set_zero(f);
  f.get_elem_offset(0) = 9;
  const Geometry f_geo_before = f.get_geo();
  SelectedPoints<Char> sp;
  Geometry extracted = qswap_cast(f, sp);
  require(extracted == f_geo_before,
          "qswap_cast returns the extracted Geometry");
  require(not f.initialized, "qswap_cast marks the source field uninitialized");
  require(sp.initialized, "qswap_cast initializes the SelectedPoints");
  require(sp.get_elem(0) == 9, "qswap_cast moves the field data");
  const Geometry input_before = extracted;
  Geometry restored = qswap_cast(f, sp, extracted);
  require(extracted == input_before,
          "qswap_cast leaves its Geometry argument untouched");
  require(f.initialized, "qswap_cast restores the field");
  require(f.get_geo() == f_geo_before,
          "qswap_cast restores the field geometry");
  require(f.get_elem_offset(0) == 9, "qswap_cast restores the field data");
  require(not restored.initialized,
          "qswap_cast returns an empty Geometry when restoring");
  //
  SelectedField<Char> sf;
  set_cpu(sf);
  sf.init(geo1, 4, 1);
  set_zero(sf);
  const Geometry sf_geo_before = sf.get_geo();
  SelectedPoints<Char> ssp;
  Geometry sf_extracted = qswap_cast(sf, ssp);
  require(sf_extracted == sf_geo_before,
          "SelectedField qswap_cast returns the extracted Geometry");
  require(not sf.initialized, "SelectedField qswap_cast clears the source");
  Geometry sf_restored = qswap_cast(sf, ssp, sf_extracted);
  require(sf.initialized, "SelectedField qswap_cast restores the source");
  require(sf.get_geo() == sf_geo_before,
          "SelectedField qswap_cast restores the geometry");
  require(not sf_restored.initialized,
          "SelectedField qswap_cast returns empty when restoring");
}

void test_dslash_shared_geometry()
{
  const Geometry geo1 = make_geo(1);
  Geometry shared_geo = make_geo(2);
  const Geometry shared_before = shared_geo;
  const Int ls = 2;
  FermionField5d in;
  set_cpu(in);
  in.init(geo1, ls);
  set_zero(in);
  FermionField5d out;
  set_cpu(out);
  out.init(shared_geo, ls);
  set_zero(out);
  out.geo.set_view(shared_geo);
  require(out.geo.is_view(), "dslash test starts with a viewed geometry");
  FermionField5d observer;
  observer.set_view(out);
  const Geometry* observer_geo_p = (const Geometry*)memory_p(observer.geo);
  require(observer_geo_p == &shared_geo, "observer views the shared Geometry");
  const FermionAction fa(0.1, ls, 1.0);
  multiply_m_e_e(out, in, fa);
  require(shared_geo == shared_before,
          "dslash leaves the shared Geometry untouched");
  require(shared_geo.eo == 2, "dslash leaves the shared eo unchanged");
  require(observer.get_geo().eo == 2,
          "dslash leaves a Geometry view untouched");
  require(memory_p(observer.geo) == observer_geo_p,
          "dslash leaves the view box untouched");
  require(out.get_geo().eo == 1, "dslash updates the output geometry eo");
  require(not out.geo.is_view(), "dslash installs a fresh output geometry box");
  require(memory_p(out.geo) != &shared_geo,
          "dslash output geometry is detached");
  require(observer.field.is_view(), "dslash keeps an observer data view");
}

}  // namespace

int main()
{
  try {
    test_helpers_and_cache();
    test_field_cow();
    test_selected_field_and_selection();
    test_geo_from_psel_and_qswap();
    test_dslash_shared_geometry();
  } catch (const std::exception& e) {
    std::cerr << "FAILED with exception: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "Geometry COW C++ contract checks passed" << std::endl;
  return 0;
}
