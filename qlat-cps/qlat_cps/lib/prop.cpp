#include <qlat-cps/qlat-cps.h>
#include <qlat/field-ops.h>
#include <util/qio_readPropagator.h>
#include <util/qio_writePropagator.h>

namespace qlat
{  //

// -------------------- handle Field I/O --------------------

void save_cps_prop_double(const Field& prop, const std::string& path)
{
  TIMER_VERBOSE("save_cps_prop_double");
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const std::string path_dir = dirname(path);
  qmkdir_p_info(path_dir);
  Field c = field_copy(prop);
  c.set_mem_type(MemType::Cpu);
  DataView v = c.view();
  const Long nbytes = (Long)v.element_count * (Long)v.itemsize;
  std::vector<char> src_data((size_t)nbytes, 0);
  const std::string path_partial = path + ".partial";
  char* outfile = const_cast<char*>(path_partial.c_str());
  const cps::QIO_PROP_SOURCE_TYPES sType = cps::QIO_FULL_SOURCE;
  void* prop_data = (void*)v.data;
  void* prop_src_data = src_data.data();
  const int volFormat = QIO_SINGLEFILE;
  const cps::FP_FORMAT floatFormat = cps::FP_AUTOMATIC;
  cps::qio_writePropagator(outfile, sType, prop_data, prop_src_data, volFormat,
                           floatFormat);
  qrename_info(path + ".partial", path);
}

void load_cps_prop_double(Field& prop, const std::string& path)
{
  TIMER_VERBOSE("load_cps_prop_double");
  if (not does_file_exist_sync_node(path)) {
    displayln_info(fname +
                   ssprintf(": file='%s' does not exist.", path.c_str()));
    prop = Field(prop.elem_type);
    return;
  }
  qassert(prop.is_initialized());
  qassert(prop.elem_type == DataType::WilsonMatrix);
  qassert(prop.get_multiplicity() == 1);
  const Geometry geo = prop.get_geo();
  const MemType prop_mem_type = prop.get_mem_type();
  Field tmp(geo, 1, DataType::WilsonMatrix);
  tmp.set_mem_type(MemType::Cpu);
  DataView v = tmp.view();
  std::vector<char> src_data((size_t)((Long)v.element_count * (Long)v.itemsize),
                             0);
  char* infile = const_cast<char*>(path.c_str());
  const cps::QIO_PROP_SOURCE_TYPES sType = cps::QIO_FULL_SOURCE;
  void* prop_data = v.data_mut;
  void* prop_src_data = src_data.data();
  const int volFormat = QIO_UNKNOWN;
  cps::qio_readPropagator(infile, sType, prop_data, prop_src_data, volFormat);
  // Restore the destination memory type so the loaded field remains usable by
  // accelerator kernels (a CPU-only temporary has no accelerator pointer).
  tmp.set_mem_type(prop_mem_type);
  prop = tmp;
}

}  // namespace qlat
