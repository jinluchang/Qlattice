#pragma once

#include <dirent.h>
#include <qlat-utils/show.h>

namespace qlat
{  //

std::string get_env(const std::string& var_name);

std::string get_env_default(const std::string& var_name, const std::string& x0);

RealD get_env_double_default(const std::string& var_name, const RealD x0);

Long get_env_long_default(const std::string& var_name, const Long x0);

Long get_verbose_level_default();

RealD get_time_limit_default();

RealD get_time_budget_default();

Long get_qar_multi_vol_max_size_default();

API Long& get_verbose_level();
// qlat parameter

API RealD& get_time_limit();
// qlat parameter

API RealD& get_time_budget();
// qlat parameter

API Long& get_qar_multi_vol_max_size();
// qlat parameter
// size in bytes

API mode_t& default_dir_mode();
// qlat parameter

API Long& write_from_qfile_chunk_size();
// qlat parameter
// size in bytes

API std::string& get_fftw_plan_flag();
// qlat parameter
// "estimate" (default), "measure"

}  // namespace qlat
