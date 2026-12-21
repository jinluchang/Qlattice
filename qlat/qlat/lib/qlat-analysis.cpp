#include <qlat-utils/rng-state.h>
#include <qlat-utils/show.h>

#include <string>

namespace qlat
{  //

API std::string& get_result_path();
API RngState& get_project_root_rng_state();

std::string& get_result_path()
{
  static std::string path = "";
  return path;
}

RngState& get_project_root_rng_state()
{
  static RngState rs;
  return rs;
}

}  // namespace qlat
