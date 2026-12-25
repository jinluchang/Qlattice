// Regression checks for Geometry copy-on-write (task-245).
//
// The program runs directly against the installed headers/library and avoids
// global MPI initialization: every geometry is built from an explicit
// GeometryNode, and only local (non-communicating) operations are exercised.

#include <qlat/qlat.h>
#include <qlat/vector_utils/utils_field_gpu.h>
#include <qlat/vector_utils/utils_gauge_box.h>
#include <qlat/vector_utils/utils_geo_cache.h>

#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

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
  // shared Geometry.
  Geometry shared = make_geo(0);
  const Geometry shared_before = shared;
  box<Geometry> shared_box(shared);
  box<Geometry> view_box(shared_box);
  require(view_box.memory_view.is_slot_owned() and
              view_box.memory_view.get_slot_ref_count() == 2 and
              not view_box.can_write_memory(),
          "cache test starts with shared owned geometry");
  const Geometry* shared_box_p = (const Geometry*)memory_p(shared_box);
  set_geo_box(view_box, geo, MemType::Cpu);
  require(view_box.get_mem_type() == MemType::Both,
          "set_geo_box forces Geometry box memory type to Both");
  require(view_box.memory_view.is_slot_owned() and
              view_box.memory_view.get_slot_ref_count() == 1 and
              view_box.can_write_memory(),
          "set_geo_box installs owned geometry");
  require(memory_p(view_box) != shared_box_p,
          "set_geo_box installs a fresh box");
  require(view_box() == geo, "set_geo_box copies the new Geometry value");
  require(shared_box() == shared_before,
          "set_geo_box leaves the shared Geometry untouched");
  require(shared_box.memory_view.get_slot_ref_count() == 1,
          "set_geo_box releases the old box handle");
  //
  // Safe box handle swap.
  Geometry shared2 = make_geo(2);
  Geometry other = make_geo(0);
  const Geometry shared2_before = shared2;
  box<Geometry> shared_box2(shared2);
  box<Geometry> a(shared_box2);
  require(a.memory_view.is_slot_owned() and
              a.memory_view.get_slot_ref_count() == 2 and
              not a.can_write_memory(),
          "swap_geo_boxes test starts with a shared box");
  box<Geometry> b;
  b.set(other);
  const Geometry* b_ptr = (const Geometry*)memory_p(b);
  swap_geo_boxes(a, b);
  require(shared_box2() == shared2_before,
          "swap_geo_boxes leaves shared Geometry untouched");
  require(a.memory_view.is_slot_owned() and
              a.memory_view.get_slot_ref_count() == 1 and a.can_write_memory(),
          "swap_geo_boxes moves the owned handle to a");
  require(memory_p(a) == b_ptr, "swap_geo_boxes transfers the owned handle");
  require(b.memory_view.is_slot_owned() and
              b.memory_view.get_slot_ref_count() == 2 and
              not b.can_write_memory(),
          "swap_geo_boxes moves the shared storage to b");
  require(memory_p(b) == memory_p(shared_box2),
          "swap_geo_boxes keeps the shared box target");
  //
  // Cache references stay unchanged and box helpers detach a shared target.
  clear_geo_cache();
  const Geometry& cached = get_geo_cache(geo);
  const Geometry cached_before = cached;
  const Geometry* cached_ptr = &cached;
  FieldT<Char> f;
  set_cpu(f);
  f.init(cached, 1);
  require(memory_p(f.geo) != cached_ptr,
          "FieldT::init allocates its own geometry box");
  f.set_geo_eo(2);
  require(f.get_geo().eo == 2, "FieldT::set_geo_eo updates the field geometry");
  require(cached.eo == 1,
          "FieldT::set_geo_eo leaves the cached Geometry untouched");
  require(cached == cached_before,
          "FieldT::set_geo_eo preserves the cached Geometry");
  //
  box<Geometry> cached_box(cached);
  box<Geometry> cache_view(cached_box);
  require(cache_view.memory_view.is_slot_owned() and
              cache_view.memory_view.get_slot_ref_count() == 2 and
              not cache_view.can_write_memory(),
          "cache test starts with a shared box");
  const Geometry& installed = get_geo_cache_resize(
      geo, Coordinate(0, 0, 0, 0), Coordinate(0, 0, 0, 0), cache_view);
  require(cache_view.memory_view.is_slot_owned() and
              cache_view.memory_view.get_slot_ref_count() == 1 and
              cache_view.can_write_memory(),
          "get_geo_cache_resize detaches a shared target");
  require(memory_p(cache_view) != memory_p(cached_box),
          "get_geo_cache_resize uses a fresh box");
  require(&installed == &cache_view(),
          "get_geo_cache_resize returns the boxed Geometry");
  require(installed.eo == 1, "get_geo_cache_resize preserves the geometry");
  require(cached == cached_before,
          "get_geo_cache_resize leaves the cache untouched");
  require(cached_box() == cached_before,
          "get_geo_cache_resize leaves the shared box untouched");
  require(&get_geo_cache(geo) == cached_ptr,
          "get_geo_cache reuses the cache entry");
  clear_geo_cache();
}

void test_field_cow()
{
  const Geometry geo = make_geo(1);
  FieldT<Char> owner;
  set_cpu(owner);
  owner.init(geo, 1);
  set_zero(owner);
  owner.get_elem_offset(0) = 11;
  FieldT<Char> view(owner);
  const Geometry* shared_geo_p = (const Geometry*)memory_p(view.geo);
  require(view.geo.memory_view.is_slot_owned() and
              view.geo.memory_view.get_slot_ref_count() == 2 and
              not view.geo.can_write_memory(),
          "FieldT copy construction shares the owner geometry");
  require(memory_p(view.geo) == memory_p(owner.geo),
          "FieldT copy construction shares the geometry slot");
  require(view.field.memory_view.is_slot_owned() and
              view.field.memory_view.get_slot_ref_count() == 2 and
              not view.field.can_write_memory(),
          "FieldT copy construction shares the field data slot");
  require(memory_p(view.field) == memory_p(owner.field),
          "FieldT copy construction shares the field data pointer");
  const Geometry owner_geo_before = owner.get_geo();
  view.set_geo_eo(2);
  require(view.get_geo().eo == 2, "view set_geo_eo updates the view geometry");
  require(owner.get_geo() == owner_geo_before,
          "view set_geo_eo leaves the owner geometry");
  require(view.geo.memory_view.is_slot_owned() and
              view.geo.memory_view.get_slot_ref_count() == 1 and
              view.geo.can_write_memory(),
          "view set_geo_eo detaches the geometry box");
  require(memory_p(view.geo) != shared_geo_p,
          "view set_geo_eo installs a fresh box");
  require(view.field.memory_view.is_slot_owned() and
              view.field.memory_view.get_slot_ref_count() == 2 and
              not view.field.can_write_memory(),
          "view set_geo_eo keeps the field data shared");
  require(view.get_elem_offset(0) == 11,
          "view set_geo_eo keeps the shared field data");
  //
  // A shared Geometry box in a FieldT detaches through set_geo_eo.
  FieldT<Char> geo_owner;
  set_cpu(geo_owner);
  geo_owner.init(geo, 1);
  set_zero(geo_owner);
  FieldT<Char> geo_view(geo_owner);
  const Geometry* geo_owner_p = (const Geometry*)memory_p(geo_owner.geo);
  require(geo_view.geo.memory_view.is_slot_owned() and
              geo_view.geo.memory_view.get_slot_ref_count() == 2 and
              not geo_view.geo.can_write_memory(),
          "FieldT copy shares the geometry box");
  geo_view.set_geo_eo(2);
  require(geo_view.geo.memory_view.is_slot_owned() and
              geo_view.geo.memory_view.get_slot_ref_count() == 1 and
              geo_view.geo.can_write_memory(),
          "set_geo_eo detaches a shared geometry box");
  require(memory_p(geo_view.geo) != geo_owner_p,
          "set_geo_eo installs a fresh geometry box");
  require(geo_owner.get_geo() == geo, "set_geo_eo leaves the source geometry");
  require(geo_owner.geo.memory_view.get_slot_ref_count() == 1,
          "set_geo_eo releases the shared geometry handle");
  //
  // set_field_from_pointer shares an existing owned bank slot by pointer.
  FieldT<Char> ptr_view(owner);
  vector<Char> data;
  data.resize(geo.local_volume_expanded());
  data.set_mem_type(MemType::Cpu);
  set_zero(data);
  const Char* data_p = data.data();
  Vector<Char> h((Char*)data_p, data.size());
  set_field_from_pointer(ptr_view, h, geo, 1, MemType::Cpu);
  require(ptr_view.get_geo() == geo,
          "set_field_from_pointer installs the geometry");
  require(ptr_view.geo.memory_view.is_slot_owned() and
              ptr_view.geo.memory_view.get_slot_ref_count() == 1 and
              ptr_view.geo.can_write_memory(),
          "set_field_from_pointer installs fresh owned geometry");
  require(memory_p(ptr_view.field) == data_p,
          "set_field_from_pointer shares the bank slot pointer");
  require(ptr_view.field.memory_view.is_slot_owned() and
              ptr_view.field.memory_view.get_slot_ref_count() == 2 and
              not ptr_view.field.can_write_memory(),
          "set_field_from_pointer increments the bank slot ref_count");
  require(data.memory_view.get_slot_ref_count() == 2,
          "set_field_from_pointer registers the shared bank handle");
  require(
      owner.get_geo() == owner_geo_before and owner.get_elem_offset(0) == 11,
      "set_field_from_pointer leaves the owner field untouched");
  ptr_view.init();
  require(
      data.memory_view.get_slot_ref_count() == 1 and data.can_write_memory(),
      "set_field_from_pointer release decrements the bank ref_count");
  FieldT<Char> casted = owner.as_type<Char>();
  require(memory_p(casted.geo) == memory_p(owner.geo),
          "FieldT::as_type shares the geometry slot");
  require(memory_p(casted.field) == memory_p(owner.field),
          "FieldT::as_type shares the field data slot");
  require(casted.geo.memory_view.is_slot_owned() and
              casted.field.memory_view.is_slot_owned() and
              casted.geo.memory_view.get_slot_ref_count() >= 2 and
              casted.field.memory_view.get_slot_ref_count() >= 2 and
              not casted.geo.can_write_memory() and
              not casted.field.can_write_memory(),
          "FieldT::as_type is a MemoryView cheap copy");
}

void test_selected_field_and_selection()
{
  const Geometry geo1 = make_geo(1);
  const Geometry geo0 = make_geo(0);
  SelectedFieldT<Char> sf;
  set_cpu(sf);
  sf.init(geo1, 4, 4);
  set_zero(sf);
  sf.get_elem(0, 0) = 5;
  const Geometry* sf_geo_p = (const Geometry*)memory_p(sf.geo);
  const Geometry sf_geo_before = sf.get_geo();
  //
  SelectedFieldT<Char> view(sf);
  require(view.geo.memory_view.is_slot_owned() and
              view.geo.memory_view.get_slot_ref_count() == 2 and
              not view.geo.can_write_memory(),
          "SelectedFieldT copy construction shares geometry");
  require(memory_p(view.geo) == memory_p(sf.geo),
          "SelectedFieldT copy construction shares the geometry slot");
  view = sf.as_type<Char>();
  require(sf.get_geo() == sf_geo_before, "as_type leaves the source geometry");
  require(view.geo.memory_view.is_slot_owned() and
              view.geo.memory_view.get_slot_ref_count() == 1 and
              view.geo.can_write_memory(),
          "as_type installs a fresh owned geometry box");
  require(memory_p(view.geo) != sf_geo_p, "as_type detaches the old geometry");
  require(view.field.memory_view.is_slot_owned() and
              view.field.memory_view.get_slot_ref_count() == 2 and
              not view.field.can_write_memory(),
          "as_type keeps sharing the source field data");
  //
  SelectedFieldT<Int> view_i;
  set_cpu(view_i);
  view_i = sf.as_type<Int>();
  require(view_i.get_geo() == sf_geo_before,
          "as_type cross-type copies geometry");
  require(view_i.geo.memory_view.is_slot_owned() and
              view_i.geo.memory_view.get_slot_ref_count() == 1 and
              view_i.geo.can_write_memory(),
          "as_type cross-type installs fresh owned geometry");
  require(memory_p(view_i.geo) != sf_geo_p,
          "as_type cross-type uses a fresh box");
  //
  SelectedFieldT<Char> assigned;
  set_cpu(assigned);
  assigned = sf;
  require(assigned.initialized,
          "SelectedFieldT copy assignment initializes target");
  require(assigned.get_geo() == sf_geo_before,
          "SelectedFieldT copy assignment copies geometry");
  require(memory_p(assigned.geo) != sf_geo_p,
          "SelectedFieldT copy assignment uses a fresh box");
  require(assigned.geo.memory_view.is_slot_owned() and
              assigned.geo.memory_view.get_slot_ref_count() == 1 and
              assigned.geo.can_write_memory(),
          "SelectedFieldT copy assignment owns geometry");
  assigned.get_elem(0, 0) = 7;
  require(sf.get_elem(0, 0) == 5,
          "SelectedFieldT copy assignment deep-copies field data");
  require(sf.get_geo() == sf_geo_before,
          "SelectedFieldT copy assignment leaves source geometry");
  //
  // SelectedPointsT cheap copy and cross-type MemoryView sharing.
  PointsSelection psel(geo0.total_site(), 2);
  SelectedPointsT<Char> sp;
  sp.init(psel, (Int)sizeof(Long));
  set_zero(sp);
  SelectedPointsT<Char> sp_view(sp);
  require(sp_view.points.memory_view.is_slot_owned() and
              sp_view.points.memory_view.get_slot_ref_count() == 2 and
              not sp_view.points.can_write_memory(),
          "SelectedPointsT copy construction shares the points slot");
  require(memory_p(sp_view.points) == memory_p(sp.points),
          "SelectedPointsT copy construction shares the points pointer");
  SelectedPointsT<Long> sp_cast = sp.as_type<Long>();
  require(sp_cast.n_points == sp.n_points,
          "SelectedPointsT::as_type keeps n_points");
  require(sp_cast.multiplicity == 1,
          "SelectedPointsT::as_type converts multiplicity");
  require(sp_cast.points.memory_view.is_slot_owned() and
              sp_cast.points.memory_view.get_slot_ref_count() == 3 and
              not sp_cast.points.can_write_memory(),
          "SelectedPointsT::as_type shares the points slot");
  require(memory_p(sp_cast.points) == memory_p(sp.points),
          "SelectedPointsT::as_type shares the points pointer");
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
  box<Geometry> shared_box(shared);
  box<Geometry> view_box(shared_box);
  set_geo_from_psel(view_box, psel);
  require(view_box() == made1, "set_geo_from_psel installs the made Geometry");
  require(view_box.memory_view.is_slot_owned() and
              view_box.memory_view.get_slot_ref_count() == 1 and
              view_box.can_write_memory(),
          "set_geo_from_psel detaches a shared target");
  require(shared_box() == shared_before,
          "set_geo_from_psel leaves the shared box Geometry");
  require(shared_box.memory_view.get_slot_ref_count() == 1,
          "set_geo_from_psel releases the shared handle");
  //
  // qswap_cast FieldT/SelectedPointsT returns a new Geometry and does not write
  // the caller's Geometry argument.
  const Geometry geo1 = make_geo(1);
  FieldT<Char> f;
  set_cpu(f);
  f.init(geo1, 1);
  set_zero(f);
  f.get_elem_offset(0) = 9;
  const Geometry f_geo_before = f.get_geo();
  SelectedPointsT<Char> sp;
  Geometry extracted = qswap_cast(f, sp);
  require(extracted == f_geo_before,
          "qswap_cast returns the extracted Geometry");
  require(not f.initialized, "qswap_cast marks the source field uninitialized");
  require(sp.initialized, "qswap_cast initializes the SelectedPointsT");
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
  SelectedFieldT<Char> sf;
  set_cpu(sf);
  sf.init(geo1, 4, 1);
  set_zero(sf);
  const Geometry sf_geo_before = sf.get_geo();
  SelectedPointsT<Char> ssp;
  Geometry sf_extracted = qswap_cast(sf, ssp);
  require(sf_extracted == sf_geo_before,
          "SelectedFieldT qswap_cast returns the extracted Geometry");
  require(not sf.initialized, "SelectedFieldT qswap_cast clears the source");
  Geometry sf_restored = qswap_cast(sf, ssp, sf_extracted);
  require(sf.initialized, "SelectedFieldT qswap_cast restores the source");
  require(sf.get_geo() == sf_geo_before,
          "SelectedFieldT qswap_cast restores the geometry");
  require(not sf_restored.initialized,
          "SelectedFieldT qswap_cast returns empty when restoring");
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
  require(out.geo.memory_view.is_slot_owned() and
              out.geo.memory_view.get_slot_ref_count() == 1 and
              out.geo.can_write_memory(),
          "dslash test starts with owned geometry");
  FermionField5d observer(out);
  const Geometry* observer_geo_p = (const Geometry*)memory_p(observer.geo);
  require(observer_geo_p == memory_p(out.geo),
          "observer shares the output Geometry box");
  require(observer.geo.memory_view.is_slot_owned() and
              observer.geo.memory_view.get_slot_ref_count() == 2 and
              not observer.geo.can_write_memory(),
          "observer keeps the output Geometry slot shared");
  const FermionAction fa(0.1, ls, 1.0);
  multiply_m_e_e(out, in, fa);
  require(shared_geo == shared_before,
          "dslash leaves the shared Geometry untouched");
  require(shared_geo.eo == 2, "dslash leaves the shared eo unchanged");
  require(observer.get_geo().eo == 2,
          "dslash leaves the observer Geometry untouched");
  require(memory_p(observer.geo) == observer_geo_p,
          "dslash leaves the observer geometry box untouched");
  require(observer.geo.memory_view.is_slot_owned() and
              observer.geo.memory_view.get_slot_ref_count() == 1 and
              observer.geo.can_write_memory(),
          "dslash detaches the observer old geometry handle");
  require(out.get_geo().eo == 1, "dslash updates the output geometry eo");
  require(out.geo.memory_view.is_slot_owned() and
              out.geo.memory_view.get_slot_ref_count() == 1 and
              out.geo.can_write_memory(),
          "dslash installs a fresh owned output geometry box");
  require(memory_p(out.geo) != observer_geo_p,
          "dslash output geometry is detached");
  require(memory_p(out.field) == memory_p(observer.field),
          "dslash keeps the observer field slot shared");
  require(observer.field.memory_view.is_slot_owned() and
              observer.field.memory_view.get_slot_ref_count() == 2 and
              not observer.field.can_write_memory(),
          "dslash keeps the observer data shared");
}

void test_fieldg_external_alias()
{
  const Geometry geo = make_geo(1);
  const Long V = geo.local_volume_expanded();
  FieldG<ComplexD> owned;
  owned.init(geo, 1, QMCPU, QLAT_OUTTER);
  require(owned.initialized, "FieldG owned path initializes");
  require(owned.field.memory_view.is_slot_owned() and
              not owned.field.memory_view.is_slot_external() and
              owned.field.memory_view.get_slot_ref_count() == 1,
          "FieldG owned path owns the base storage");
  owned.set_zero();
  ((ComplexD*)get_data(owned).data())[0] = ComplexD(9.0, 10.0);
  require(owned.field[0] == ComplexD(9.0, 10.0),
          "FieldG owned path writes owned storage");
  owned.clear_copy();
  require(owned.field.size() == 0 and
              owned.field.memory_view.get_slot_size() == 0 and
              not owned.field.memory_view.is_slot_external(),
          "FieldG owned path releases owned storage");
  std::vector<ComplexD> raw(V, ComplexD(0.0, 0.0));
  raw[0] = ComplexD(3.0, 4.0);
  FieldG<ComplexD> alias;
  alias.set_pointer((ComplexD*)raw.data(), V, geo, QMCPU, QLAT_OUTTER);
  require(alias.initialized, "FieldG raw path initializes");
  require(alias.get_geo() == geo, "FieldG raw path keeps the geometry");
  require(alias.multiplicity == 1, "FieldG raw path sets multiplicity");
  require(alias.field.memory_view.is_slot_external() and
              not alias.field.memory_view.is_slot_owned() and
              alias.field.memory_view.get_slot_ref_count() == 1 and
              not alias.field.can_write_memory(),
          "FieldG raw path aliases external memory");
  require((void*)get_data(alias).data() == (void*)raw.data(),
          "FieldG raw path shares the external pointer");
  require(alias.field[0] == ComplexD(3.0, 4.0),
          "FieldG raw path reads the external buffer");
  require(alias.geo.get_mem_type() == MemType::Both,
          "FieldG point path keeps geometry box Both");
  raw[1] = ComplexD(5.0, 6.0);
  require(alias.field[1] == ComplexD(5.0, 6.0),
          "FieldG raw path observes external writes");
  alias.set_zero();
  require(raw[0] == ComplexD(0.0, 0.0) and raw[1] == ComplexD(0.0, 0.0),
          "FieldG set_zero writes the external buffer in place");
  ((ComplexD*)get_data(alias).data())[2] = ComplexD(7.0, 8.0);
  require(raw[2] == ComplexD(7.0, 8.0),
          "FieldG base field writes the external buffer in place");
  FieldT<ComplexD> shared_field;
  Vector<ComplexD> raw_vec(raw.data(), V);
  set_field_from_pointer(shared_field, raw_vec, geo, 1, MemType::Cpu);
  require(shared_field.field.memory_view.is_slot_external() and
              not shared_field.field.memory_view.is_slot_owned() and
              shared_field.field.memory_view.get_slot_ref_count() == 2,
          "set_field_from_pointer shares an external bank slot");
  require((void*)get_data(shared_field).data() == (void*)raw.data(),
          "set_field_from_pointer external share keeps the pointer");
  shared_field.init();
  require(alias.field.memory_view.is_slot_external() and
              alias.field.memory_view.get_slot_ref_count() == 1,
          "set_field_from_pointer release keeps the external alias");
  alias.clear_copy();
  require(raw[2] == ComplexD(7.0, 8.0),
          "FieldG release leaves the external buffer intact");
  require(alias.field.size() == 0 and
              alias.field.memory_view.get_slot_size() == 0 and
              not alias.field.memory_view.is_slot_external(),
          "FieldG release clears the external handle");
}

void test_mem_type_default_and_isolation()
{
  const Geometry geo = make_geo(0);
  // box/boxGeneric default to MemType::Both; vectors and Field payloads keep
  // get_default_mem_type().
  box<Geometry> empty_box;
  require(empty_box.get_mem_type() == MemType::Both,
          "empty box<Geometry> defaults to MemType::Both");
  box<Geometry> value_box(geo);
  require(value_box.get_mem_type() == MemType::Both,
          "box<Geometry> value constructor defaults to MemType::Both");
  require(value_box().eo == geo.eo,
          "box<Geometry> value constructor copies value");
  vector<RealD> default_vector;
  require(default_vector.get_mem_type() == get_default_mem_type(),
          "vector payload keeps get_default_mem_type()");
  //
  FieldT<RealD> f;
  f.init(geo, 1);
  require(f.geo.get_mem_type() == MemType::Both,
          "FieldT geometry box defaults to MemType::Both");
  require(f.field.get_mem_type() == get_default_mem_type(),
          "FieldT payload defaults to get_default_mem_type()");
  f.set_mem_type(MemType::Both);
  require(f.field.get_mem_type() == MemType::Both,
          "FieldT::set_mem_type updates payload memory type");
  require(f.geo.get_mem_type() == MemType::Both,
          "FieldT::set_mem_type is payload-only and keeps geometry Both");
  f.set_mem_type(MemType::Cpu);
  require(f.field.get_mem_type() == MemType::Cpu,
          "FieldT::set_mem_type can return payload to Cpu");
  require(f.geo.get_mem_type() == MemType::Both,
          "FieldT geometry box remains Both when payload is Cpu");
  //
  SelectedFieldT<RealD> sf;
  sf.init(geo, 1, 1);
  require(sf.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT geometry box defaults to MemType::Both");
  require(sf.field.get_mem_type() == get_default_mem_type(),
          "SelectedFieldT payload defaults to get_default_mem_type()");
  sf.set_mem_type(MemType::Both);
  require(sf.field.get_mem_type() == MemType::Both,
          "SelectedFieldT::set_mem_type updates payload memory type");
  require(
      sf.geo.get_mem_type() == MemType::Both,
      "SelectedFieldT::set_mem_type is payload-only and keeps geometry Both");
  sf.set_mem_type(MemType::Cpu);
  require(sf.field.get_mem_type() == MemType::Cpu,
          "SelectedFieldT::set_mem_type can return payload to Cpu");
  require(sf.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT geometry box remains Both when payload is Cpu");
  sf.set_mem_type(MemType::Both);
  require(sf.field.get_mem_type() == MemType::Both,
          "SelectedFieldT::set_mem_type restores payload memory type");
  //
  Field gf(geo, 1, FieldElemType::RealD);
  require(gf.get_mem_type() == get_default_mem_type(),
          "generic Field payload defaults to get_default_mem_type()");
  require(gf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field geometry box defaults to MemType::Both");
  gf.set_mem_type(MemType::Both);
  require(gf.get_mem_type() == MemType::Both,
          "generic Field::set_mem_type updates payload memory type");
  require(
      gf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
      "generic Field::set_mem_type is payload-only and keeps geometry Both");
  gf.set_mem_type(MemType::Cpu);
  require(gf.get_mem_type() == MemType::Cpu,
          "generic Field::set_mem_type returns payload to Cpu");
  require(gf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field geometry box remains Both when payload is Cpu");
  //
  SelectedField gsf = SelectedField::from_typed(sf);
  require(gsf.get_mem_type() == MemType::Both,
          "generic SelectedField reports payload memory type");
  gsf.set_mem_type(MemType::Cpu);
  require(gsf.get_mem_type() == MemType::Cpu,
          "generic SelectedField::set_mem_type updates payload memory type");
  require(gsf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic SelectedField geometry box remains Both");
  //
  SelectedPointsT<RealD> sp;
  sp.init(2, 1, PointsDistType::Full);
  require(sp.points.get_mem_type() == get_default_mem_type(),
          "SelectedPointsT payload defaults to get_default_mem_type()");
  SelectedPoints gsp = SelectedPoints::from_typed(sp);
  gsp.set_mem_type(MemType::Both);
  require(gsp.get_mem_type() == MemType::Both,
          "generic SelectedPoints::set_mem_type updates payload memory type");
  gsp.set_mem_type(MemType::Cpu);
  require(gsp.get_mem_type() == MemType::Cpu,
          "generic SelectedPoints::set_mem_type returns payload to Cpu");
}

void test_geometry_box_both_lifecycle()
{
  const Geometry geo = make_geo(0);
  const Geometry geo2 = make_geo(2);
  //
  // Every FieldT lifecycle operation keeps the geometry box Both.
  FieldT<RealD> owner;
  owner.init(geo, 1);
  require(owner.geo.get_mem_type() == MemType::Both,
          "FieldT init keeps geometry Both");
  FieldT<RealD> copy(owner);
  require(copy.geo.get_mem_type() == MemType::Both,
          "FieldT copy construction keeps geometry Both");
  FieldT<RealD> moved(std::move(copy));
  require(moved.geo.get_mem_type() == MemType::Both and
              copy.geo.get_mem_type() == MemType::Both,
          "FieldT move construction keeps geometry Both");
  FieldT<RealD> assigned;
  assigned.init(geo, 1);
  assigned = owner;
  require(assigned.geo.get_mem_type() == MemType::Both,
          "FieldT copy assignment keeps geometry Both");
  FieldT<RealD> move_assigned;
  move_assigned.init(geo, 1);
  move_assigned = std::move(assigned);
  require(move_assigned.geo.get_mem_type() == MemType::Both and
              assigned.geo.get_mem_type() == MemType::Both,
          "FieldT move assignment keeps geometry Both");
  FieldT<RealD> zeroed;
  zeroed.init_zero(geo, 1);
  require(zeroed.geo.get_mem_type() == MemType::Both,
          "FieldT init_zero keeps geometry Both");
  FieldT<RealD> init_from;
  init_from.init(owner);
  require(init_from.geo.get_mem_type() == MemType::Both,
          "FieldT init-from-field keeps geometry Both");
  FieldT<RealD> casted = owner.as_type<RealD>();
  require(casted.geo.get_mem_type() == MemType::Both,
          "FieldT as_type keeps geometry Both");
  FieldT<RealD> regeo;
  regeo.init(make_geo(1), 1);
  regeo.set_geo_eo(2);
  require(regeo.geo.get_mem_type() == MemType::Both,
          "FieldT set_geo_eo keeps geometry Both");
  regeo.set_geo(geo2);
  require(regeo.geo.get_mem_type() == MemType::Both,
          "FieldT set_geo keeps geometry Both");
  FieldT<RealD> swap1;
  swap1.init(geo, 1);
  FieldT<RealD> swap2;
  swap2.init(geo2, 1);
  qswap(swap1, swap2);
  require(swap1.geo.get_mem_type() == MemType::Both and
              swap2.geo.get_mem_type() == MemType::Both,
          "FieldT qswap keeps geometry Both");
  //
  // A non-Both geometry label from a raw box mutation is repaired by copy,
  // assignment, and init-from-field paths.
  FieldT<RealD> corrupt;
  corrupt.init(geo, 1);
  corrupt.geo.set_mem_type(MemType::Cpu);
  FieldT<RealD> repaired_copy(corrupt);
  require(repaired_copy.geo.get_mem_type() == MemType::Both and
              corrupt.geo.get_mem_type() == MemType::Both,
          "FieldT copy repairs geometry box to Both");
  corrupt.geo.set_mem_type(MemType::Cpu);
  corrupt = owner;
  require(corrupt.geo.get_mem_type() == MemType::Both,
          "FieldT assignment repairs geometry box to Both");
  //
  SelectedFieldT<RealD> sf;
  sf.init(geo, 1, 1);
  require(sf.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT init keeps geometry Both");
  SelectedFieldT<RealD> sf_copy(sf);
  require(sf_copy.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT copy construction keeps geometry Both");
  SelectedFieldT<RealD> sf_moved(std::move(sf_copy));
  require(sf_moved.geo.get_mem_type() == MemType::Both and
              sf_copy.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT move construction keeps geometry Both");
  SelectedFieldT<RealD> sf_assigned;
  sf_assigned.init(geo, 1, 1);
  sf_assigned = sf;
  require(sf_assigned.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT copy assignment keeps geometry Both");
  SelectedFieldT<RealD> sf_move_assigned;
  sf_move_assigned.init(geo, 1, 1);
  sf_move_assigned = std::move(sf_assigned);
  require(sf_move_assigned.geo.get_mem_type() == MemType::Both and
              sf_assigned.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT move assignment keeps geometry Both");
  SelectedFieldT<RealD> sf_casted = sf.as_type<RealD>();
  require(sf_casted.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT as_type keeps geometry Both");
  SelectedFieldT<RealD> sf_regeo;
  sf_regeo.init(geo, 1, 1);
  sf_regeo.set_geo_eo(2);
  require(sf_regeo.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT set_geo_eo keeps geometry Both");
  sf_regeo.set_geo(geo2);
  require(sf_regeo.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT set_geo keeps geometry Both");
  SelectedFieldT<RealD> sf_corrupt;
  sf_corrupt.init(geo, 1, 1);
  sf_corrupt.geo.set_mem_type(MemType::Cpu);
  SelectedFieldT<RealD> sf_repaired(sf_corrupt);
  require(sf_repaired.geo.get_mem_type() == MemType::Both and
              sf_corrupt.geo.get_mem_type() == MemType::Both,
          "SelectedFieldT copy repairs geometry box to Both");
  //
  // Generic type-erased handles and FieldSelection metadata keep Both.
  Field gf(geo, 1, FieldElemType::RealD);
  require(gf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field creation keeps geometry Both");
  Field gf_copy(gf);
  require(gf_copy.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field copy construction keeps geometry Both");
  Field gf_assigned;
  gf_assigned = gf;
  require(gf_assigned.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field copy assignment keeps geometry Both");
  gf.as_typed<RealD>().geo.set_mem_type(MemType::Cpu);
  Field gf_repaired(gf);
  require(gf_repaired.as_typed<RealD>().geo.get_mem_type() == MemType::Both and
              gf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic Field copy repairs geometry box to Both");
  SelectedField gsf = SelectedField::from_typed(sf);
  require(gsf.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic SelectedField creation keeps geometry Both");
  SelectedField gsf_copy(gsf);
  require(gsf_copy.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic SelectedField copy construction keeps geometry Both");
  SelectedField gsf_assigned;
  gsf_assigned = gsf;
  require(gsf_assigned.as_typed<RealD>().geo.get_mem_type() == MemType::Both,
          "generic SelectedField copy assignment keeps geometry Both");
  FieldRank f_rank;
  f_rank.init(geo, 1);
  require(f_rank.geo.get_mem_type() == MemType::Both,
          "FieldRank init keeps geometry Both");
  FieldSelection fsel;
  set_field_selection(fsel, f_rank);
  require(fsel.f_rank.geo.get_mem_type() == MemType::Both,
          "FieldSelection keeps geometry Both");
  //
  // Caches and helpers never introduce a non-Both Geometry box.
  box<Geometry> cache_box(geo, MemType::Cpu);
  require(cache_box.get_mem_type() == MemType::Cpu,
          "raw box starts with requested Cpu label");
  get_geo_cache_resize(geo, Coordinate(0, 0, 0, 0), Coordinate(0, 0, 0, 0),
                       cache_box);
  require(cache_box.get_mem_type() == MemType::Both,
          "get_geo_cache_resize forces target box Both");
  box<Geometry> non_both(geo, MemType::Cpu);
  set_geo_box(non_both, geo, MemType::Acc);
  require(non_both.get_mem_type() == MemType::Both,
          "set_geo_box forces target box Both");
  box<Geometry> swap_a(geo, MemType::Cpu);
  box<Geometry> swap_b(geo, MemType::Acc);
  swap_geo_boxes(swap_a, swap_b);
  require(swap_a.get_mem_type() == MemType::Both and
              swap_b.get_mem_type() == MemType::Both,
          "swap_geo_boxes forces both boxes Both");
  //
  // FieldBoxT constructors/init/copy/assign/move keep Both.
  FieldM<RealD, 9> fm;
  fm.init(geo, 9);
  FieldBoxT<RealD, Su3::u9> fb;
  require(fb.geo.get_mem_type() == MemType::Both,
          "FieldBoxT default keeps geometry Both");
  fb.init(fm);
  require(fb.geo.get_mem_type() == MemType::Both,
          "FieldBoxT init keeps geometry Both");
  FieldBoxT<RealD, Su3::u9> fb_copy(fb);
  require(fb_copy.geo.get_mem_type() == MemType::Both,
          "FieldBoxT copy construction keeps geometry Both");
  FieldBoxT<RealD, Su3::u9> fb_assigned;
  fb_assigned = fb;
  require(fb_assigned.geo.get_mem_type() == MemType::Both,
          "FieldBoxT copy assignment keeps geometry Both");
  FieldBoxT<RealD, Su3::u9> fb_move_assigned;
  fb_move_assigned = std::move(fb_assigned);
  require(fb_move_assigned.geo.get_mem_type() == MemType::Both,
          "FieldBoxT move assignment keeps geometry Both");
  fb_move_assigned.clear();
  require(fb_move_assigned.geo.get_mem_type() == MemType::Both,
          "FieldBoxT clear keeps geometry Both");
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
    test_fieldg_external_alias();
    test_mem_type_default_and_isolation();
    test_geometry_box_both_lifecycle();
  } catch (const std::exception& e) {
    std::cerr << "FAILED with exception: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "Geometry COW C++ contract checks passed" << std::endl;
  return 0;
}
