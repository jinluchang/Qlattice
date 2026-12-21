#include <qlat/vector_utils/utils_FFT_GPU.h>
#include <qlat/vector_utils/utils_field_expand.h>
#include <qlat/vector_utils/utils_io_vec.h>
#include <qlat/vector_utils/utils_mcg_debug.h>
#include <qlat/vector_utils/utils_mcg_signature.h>
#include <qlat/vector_utils/utils_shift_vecs.h>
#include <qlat/vector_utils/utils_smear_vecs.h>

namespace qlat
{  //

std::vector<std::string>& expand_tags()
{
  static std::vector<std::string> tagL = {
      "dirmt",   "dirmz", "dirmy", "dirmx",  "dirx",   "diry",   "dirz",
      "dirt",    "dirL",  "dirR",  "dirT",   "dirZ",   "dirY",   "dirX",
      "dirxy",   "diryz", "dirxz", "dirxyz", "dirmxy", "dirmyz", "dirmxz",
      "dirmxyz", "dirXY", "dirYZ", "dirXZ",  "dirXYZ", "dirXYZT"};
  return tagL;
}

Cache<expand_index_Key, expand_index_buf>& get_expand_index_buf_cache()
{
  static Cache<expand_index_Key, expand_index_buf> cache("expand_index_Key",
                                                         MAX_EXPAND_BUF + 1);
  return cache;
}

std::vector<MPI_Request>& get_expand_buffer_reqs_send()
{
  static std::vector<MPI_Request> reqs_send;
  return reqs_send;
}

std::vector<MPI_Request>& get_expand_buffer_reqs_recv()
{
  static std::vector<MPI_Request> reqs_recv;
  return reqs_recv;
}

std::vector<expand_field_buffer>& get_expand_buffer_full_list()
{
  static std::vector<expand_field_buffer> bufs;
  if (bufs.size() != MAX_EXPAND_BUF) {
    bufs.resize(MAX_EXPAND_BUF);
  };
  return bufs;
}

void clean_expand_buffer_vecs()
{
  static const Long max_bytes = Long(
      get_env_double_default("q_expand_buffer_size", 0.5) * 1024 * 1024 * 1024);
  std::vector<expand_field_buffer>& bufs = get_expand_buffer_full_list();
  Long total_size = 0;
  bool clean = false;
  for (unsigned int i = 0; i < bufs.size(); i++) {
    if (!bufs[i].initialized) {
      continue;
    }
    total_size += bufs[i].buf_size();
    if (total_size > max_bytes) {
      clean = true;
    }
    if (clean) {
      TIMER("clean_expand_buffer_vecs");
      bufs[i].buf_clean();
    }
  }
}

void expand_buffer_wait_mpi()
{
  TIMER_FLOPS("expand_buffer_wait_mpi");
  std::vector<expand_field_buffer>& bufs = get_expand_buffer_full_list();
  std::vector<MPI_Request>& reqs_recv = get_expand_buffer_reqs_recv();
  std::vector<MPI_Request>& reqs_send = get_expand_buffer_reqs_send();
  static Int do_comm_step = qlat::get_env_long_default(
      std::string("qlat_field_expand_buffer_AMD"), 0);
  Qassert(do_comm_step == 1 or do_comm_step == 0);
  if (do_comm_step == 0) {
    mpi_waitall(reqs_recv);
    for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
      timer.flops += bufs[i].get_flops();
      bufs[i].excute_copy(1);
    }
    mpi_waitall(reqs_send);
  }
  if (do_comm_step == 1) {
    mpi_waitall(reqs_recv);
    mpi_waitall(reqs_send);
    for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
      timer.flops += bufs[i].get_flops();
      bufs[i].excute_copy(1);
    }
  }
  reqs_send.resize(0);
  reqs_recv.resize(0);
  clean_expand_buffer_vecs();
}

Cache<IOvecKey, io_vec>& get_io_vec_cache()
{
  static Cache<IOvecKey, io_vec> cache("IOvecKey", 16);
  return cache;
}

io_vec& get_io_vec_plan(const Geometry& geo, Int ionum_)
{
  static const Long qlat_vecs_io_checksum =
      get_env_double_default("q_vecs_io_checksum", 1);
  Qassert(qlat_vecs_io_checksum == 0 or qlat_vecs_io_checksum == 1);
  IOvecKey fkey(geo, ionum_, qlat_vecs_io_checksum);
  return get_io_vec_plan(fkey);
}

Cache<FFTdescKey, fft_desc_basic>& get_fft_desc_basic_cache()
{
  static Cache<FFTdescKey, fft_desc_basic> cache("FFTdescKey", 16);
  return cache;
}

Cache<ShiftVecsKey, shift_vec>& get_shift_vec_cache()
{
  static Cache<ShiftVecsKey, shift_vec> cache("ShiftVecsKey", 16);
  return cache;
}

Cache<SmearGaugeKey, SmearGauge>& get_smear_gauge_cache()
{
  static Cache<SmearGaugeKey, SmearGauge> cache("smear_gauge", 0);
  return cache;
}

Long smear_gauge_cache_capacity()
{
  static const Long capacity = []() -> Long {
    const char* setting = std::getenv("q_smear_gauge_cache_size");
    if (setting == nullptr) return 6;
    char* end = nullptr;
    errno = 0;
    const long value = std::strtol(setting, &end, 10);
    return (errno == 0 && end != setting && *end == '\0' && value > 0) ? value
                                                                       : 6;
  }();
  return capacity;
}

Cache<SmearPlanKey, smear_fun_copy>& get_smear_plan_cache()
{
  static Cache<SmearPlanKey, smear_fun_copy> cache("SmearPlanKeyCache", 64);
  return cache;
}

Cache<FFTGPUPlanKey, fft_gpu_copy>& get_fft_gpu_plan_cache()
{
  static Cache<FFTGPUPlanKey, fft_gpu_copy> cache("FFTGPUPlanCache", 5);
  return cache;
}

int mcg_debug_level()
{
  static const int value = [] {
    const char* s = std::getenv("qlat_mcg_debug");
    if (!s) return 0;
    if (std::strcmp(s, "0") == 0) return 0;
    if (std::strcmp(s, "1") == 0) return 1;
    if (std::strcmp(s, "2") == 0) return 2;
    std::fprintf(stderr, "qlat_mcg_debug must be 0, 1, or 2\n");
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (initialized) MPI_Abort(MPI_COMM_WORLD, 97);
    std::abort();
  }();
  return value;
}

void MCGDebugState::open()
{
  if (events) return;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  static const std::string prefix = [] {
    const char* s = std::getenv("qlat_mcg_debug_prefix");
    return std::string(s && *s ? s : "mcg-debug");
  }();
  const std::string base = prefix + ".rank" + std::to_string(rank) + ".pid" +
                           std::to_string(getpid());
  events = std::fopen((base + ".log").c_str(), "w");
  int fd =
      ::open((base + ".current").c_str(), O_RDWR | O_CREAT | O_TRUNC, 0600);
  if (!events || fd < 0 || ftruncate(fd, 2048) != 0) {
    std::fprintf(stderr, "MCG_DEBUG cannot create %s: %s\n", base.c_str(),
                 std::strerror(errno));
    MPI_Abort(MPI_COMM_WORLD, 97);
    std::abort();
  }
  void* mapping =
      mmap(nullptr, 2048, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
  close(fd);
  if (mapping == MAP_FAILED) {
    std::fprintf(stderr, "MCG_DEBUG mmap failed: %s\n", std::strerror(errno));
    MPI_Abort(MPI_COMM_WORLD, 97);
    std::abort();
  }
  current = static_cast<char*>(mapping);
  std::setvbuf(events, nullptr, _IOLBF, 0);
}

MCGDebugState& mcg_debug_state()
{
  static auto* state = new MCGDebugState;
  return *state;
}

std::vector<MCGDebugGuard>& mcg_debug_guards()
{
  static auto* guards = new std::vector<MCGDebugGuard>;
  return *guards;
}

bool mcg_signature_enabled()
{
  static const bool enabled =
      qlat::get_env_long_default(std::string("qlat_mcg_signature"), 0) != 0;
  return enabled;
}

void mcg_signature_config_once()
{
  if (!mcg_signature_enabled()) return;
  static const bool printed = [] {
    qmessage(
        "MCG_SIG_CONFIG version=1 basis=coord-normalized probes=phase-signed "
        "global=1\n");
    return true;
  }();
  (void)printed;
}

}  // namespace qlat
