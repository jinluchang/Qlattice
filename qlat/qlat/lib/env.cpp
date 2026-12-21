#include <qlat-utils/timer.h>
#include <qlat/env.h>

namespace qlat
{  //

Int get_field_init_from_env()
{
  std::string tag = get_env_default("q_field_init", "fast");
  if (tag == "fast") {
    displayln_info("set q_field_init=fast.");
    return 0;  // do not do anything
  } else if (tag == "zero") {
    displayln_info("set q_field_init=zero.");
    return 1;  // set_zero
  } else if (tag == "random") {
    displayln_info("set q_field_init=random.");
    return 2;  // set rand
  } else {
    qassert(false);
    return -1;
  }
}

Int& get_field_init()
{
  static Int t = get_field_init_from_env();
  return t;
}

Long& get_max_field_shift_direct_msg_size()
{
  static Long size = 1024L * 1024L * 1024L;
  return size;
}

std::string& get_lock_location()
{
  static std::string path;
  return path;
}

}  // namespace qlat
