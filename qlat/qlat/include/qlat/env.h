#pragma once

#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>

namespace qlat
{  //

Int get_field_init_from_env();

API Int& get_field_init();
// qlat parameter

API Long& get_max_field_shift_direct_msg_size();

API std::string& get_lock_location();

}  // namespace qlat
