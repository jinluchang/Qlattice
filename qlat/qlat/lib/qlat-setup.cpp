#include <qlat/qlat-setup.h>

namespace qlat
{  //

Long& get_log_idx()
{
  static Long idx = -1;
  return idx;
}

bool& is_partially_quench_for_48I_and_64I()
{
  static bool b = true;
  return b;
}

}  // namespace qlat
