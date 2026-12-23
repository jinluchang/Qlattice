#include <qlat-grid/qlat-grid.h>
#include <qlat/field-ops.h>

#include <cstring>

namespace qlat
{  //

// -------------------- handle Field I/O --------------------

static Propagator4d raw_prop_handle_to_typed(const Field& prop)
{
  Field c = field_copy(prop);
  c.set_mem_type(MemType::Cpu);
  const DataView v = c.view();
  Propagator4d p;
  p.init(prop.get_geo());
  const Long nbytes = (Long)v.element_count * (Long)v.itemsize;
  qassert(nbytes == get_data(p).data_size());
  if (nbytes > 0) {
    std::memcpy(get_data(p).data(), v.data, nbytes);
  }
  return p;
}

static Field raw_prop_typed_to_handle(const Propagator4d& p)
{
  Field ret(p.geo(), 1, DataType::WilsonMatrix);
  ret.set_mem_type(MemType::Cpu);
  DataView v = ret.view();
  const Long nbytes = (Long)v.element_count * (Long)v.itemsize;
  qassert(nbytes == get_data_const(p).data_size());
  if (nbytes > 0) {
    std::memcpy(v.data_mut, get_data_const(p).data(), nbytes);
  }
  return ret;
}

void save_grid_prop_float(const Field& prop, const std::string& path)
{
  TIMER_VERBOSE("save_grid_prop_float");
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const std::string path_dir = dirname(path);
  qmkdir_p_info(path_dir);
  const Propagator4d p = raw_prop_handle_to_typed(prop);
  const Geometry& geo = p.geo();
  const Coordinate total_site = geo.total_site();
  const Coordinate size_node = geo.geon.size_node;
  Grid::GridCartesian UGrid(
      grid_convert(total_site),
      Grid::GridDefaultSimd(Grid::Nd, Grid::vComplexF::Nsimd()),
      grid_convert(size_node));
  Grid::LatticePropagatorF gprop(&UGrid);
  grid_convert(gprop, p);
  Grid::emptyUserRecord record;
  Grid::ScidacWriter sw(UGrid.IsBoss());
  sw.open(path + ".partial");
  sw.writeScidacFieldRecord(gprop, record);
  sw.close();
  qrename(path + ".partial", path);
}

void load_grid_prop_float(Field& prop, const std::string& path)
{
  TIMER_VERBOSE("load_grid_prop_float");
  if (not does_file_exist_sync_node(path)) {
    displayln_info(fname +
                   ssprintf(": file='%s' does not exist.", path.c_str()));
    prop = Field(prop.elem_type);
    return;
  }
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const MemType prop_mem_type = prop.get_mem_type();
  const Geometry geo = prop.get_geo();
  const Coordinate total_site = geo.total_site();
  const Coordinate size_node = geo.geon.size_node;
  Grid::GridCartesian UGrid(
      grid_convert(total_site),
      Grid::GridDefaultSimd(Grid::Nd, Grid::vComplexF::Nsimd()),
      grid_convert(size_node));
  Grid::LatticePropagatorF gprop(&UGrid);
  Grid::emptyUserRecord record;
  Grid::ScidacReader sr;
  sr.open(path);
  sr.readScidacFieldRecord(gprop, record);
  sr.close();
  Propagator4d p;
  p.init(geo);
  grid_convert(p, gprop);
  prop = raw_prop_typed_to_handle(p);
  prop.set_mem_type(prop_mem_type);
}

void save_grid_prop_double(const Field& prop, const std::string& path)
{
  TIMER_VERBOSE("save_grid_prop_double");
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const std::string path_dir = dirname(path);
  qmkdir_p_info(path_dir);
  const Propagator4d p = raw_prop_handle_to_typed(prop);
  const Geometry& geo = p.geo();
  const Coordinate total_site = geo.total_site();
  const Coordinate size_node = geo.geon.size_node;
  Grid::GridCartesian UGrid(
      grid_convert(total_site),
      Grid::GridDefaultSimd(Grid::Nd, Grid::vComplexD::Nsimd()),
      grid_convert(size_node));
  Grid::LatticePropagatorD gprop(&UGrid);
  grid_convert(gprop, p);
  Grid::emptyUserRecord record;
  Grid::ScidacWriter sw(UGrid.IsBoss());
  sw.open(path + ".partial");
  sw.writeScidacFieldRecord(gprop, record);
  sw.close();
  qrename(path + ".partial", path);
}

void load_grid_prop_double(Field& prop, const std::string& path)
{
  TIMER_VERBOSE("load_grid_prop_double");
  if (not does_file_exist_sync_node(path)) {
    displayln_info(fname +
                   ssprintf(": file='%s' does not exist.", path.c_str()));
    prop = Field(prop.elem_type);
    return;
  }
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const MemType prop_mem_type = prop.get_mem_type();
  const Geometry geo = prop.get_geo();
  const Coordinate total_site = geo.total_site();
  const Coordinate size_node = geo.geon.size_node;
  Grid::GridCartesian UGrid(
      grid_convert(total_site),
      Grid::GridDefaultSimd(Grid::Nd, Grid::vComplexD::Nsimd()),
      grid_convert(size_node));
  Grid::LatticePropagatorD gprop(&UGrid);
  Grid::emptyUserRecord record;
  Grid::ScidacReader sr;
  sr.open(path);
  sr.readScidacFieldRecord(gprop, record);
  sr.close();
  Propagator4d p;
  p.init(geo);
  grid_convert(p, gprop);
  prop = raw_prop_typed_to_handle(p);
  prop.set_mem_type(prop_mem_type);
}

}  // namespace qlat
