#define QLAT_INSTANTIATE_FIELD_FFT

#include <qlat/field-fft.h>
#include <qlat/field-ops.h>
#include <qlat/field.h>
#include <qlat/mpi.h>
#include <qlat/selected-shuffle.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "field-dispatch.h"

namespace qlat
{  //

Cache<std::string, FftComplexFieldPlan>& get_fft_plan_cache()
{
  static Cache<std::string, FftComplexFieldPlan> cache(
      "FftComplexFieldPlanCache", 32);
  return cache;
}

bool check_fft_plan_key(const Geometry& geo, const Int mc, const Int dir,
                        const bool is_forward)
{
  (void)mc;
  bool b = true;
  b = b && geo.eo == 0;
  b = b && geo.is_only_local;
  b = b && 0 <= dir and dir < 4;
  b = b && (is_forward == true or is_forward == false);
  return b;
}

void FftComplexFieldPlan::init()
{
  if (geo.initialized) {
    displayln_info("FftComplexFieldPlan::end(): free a plan.");
    fftw_destroy_plan(fftplan);
    geo.init();
  }
}

void FftComplexFieldPlan::init(const Geometry& geo_, const Int mc_,
                               const Int dir_, const bool is_forward_)
{
  TIMER_VERBOSE("FftComplexFieldPlan::init");
  qassert(check_fft_plan_key(geo_, mc_, dir_, is_forward_));
  geo = geo_;
  mc = mc_;
  dir = dir_;
  is_forward = is_forward_;
  const Int sizec = geo.total_site()[dir];
  const Long nc = geo.local_volume() / geo.node_site[dir] * mc;
  const Long chunk = ((nc / mc - 1) / geo.geon.size_node[dir] + 1) * mc;
  const Long nc_start = std::min(nc, geo.geon.coor_node[dir] * chunk);
  const Long nc_stop = std::min(nc, nc_start + chunk);
  const Long nc_size = nc_stop - nc_start;
  // fftw_init_threads();
  // fftw_plan_with_nthreads(omp_get_max_threads());
  displayln_info(ssprintf("FftComplexFieldPlan::init: malloc %ld",
                          nc_size * sizec * sizeof(ComplexD)));
  ComplexD* fftdatac =
      (ComplexD*)fftw_malloc(nc_size * sizec * sizeof(ComplexD));
  const Int rank = 1;
  const Int n[1] = {sizec};
  const Long howmany = nc_size;
  const Long dist = 1;
  const Long stride = nc_size;
  unsigned fftw_plan_flag = FFTW_ESTIMATE;
  if (get_fftw_plan_flag() == "measure") {
    fftw_plan_flag = FFTW_MEASURE;
  } else {
    qassert(get_fftw_plan_flag() == "estimate");
    fftw_plan_flag = FFTW_ESTIMATE;
  }
  fftplan = fftw_plan_many_dft(rank, n, howmany, (fftw_complex*)fftdatac, n,
                               stride, dist, (fftw_complex*)fftdatac, n, stride,
                               dist, is_forward ? FFTW_FORWARD : FFTW_BACKWARD,
                               fftw_plan_flag);
  fftw_free(fftdatac);
  displayln_info(ssprintf("FftComplexFieldPlan::init: free %ld",
                          nc_size * sizec * sizeof(ComplexD)));
  sp = make_shuffle_plan_fft(geo.total_site(), dir);
}

FftComplexFieldPlan& get_fft_plan(const Geometry& geo, const Int mc,
                                  const Int dir, const bool is_forward)
{
  TIMER("get_fft_plan");
  qassert(check_fft_plan_key(geo, mc, dir, is_forward));
  Cache<std::string, FftComplexFieldPlan>& cache = get_fft_plan_cache();
  const std::string key =
      ssprintf("%s %s %d %d %d %d", show(geo.node_site).c_str(),
               show(geo.geon.size_node).c_str(), geo.geon.id_node, mc, dir,
               is_forward ? 1 : 0);
  if (cache.has(key)) {
    return cache[key];
  }
  FftComplexFieldPlan& plan = cache[key];
  plan.init(geo, mc, dir, is_forward);
  return plan;
}

namespace
{  //

[[noreturn]] void fft_throw_value_error(const std::string& message)
{
  throw std::invalid_argument("ValueError: " + message);
}

template <typename M>
constexpr bool fft_is_unsupported_elem_type()
{
  return std::is_same_v<M, Long> || std::is_same_v<M, Int> ||
         std::is_same_v<M, Char> || std::is_same_v<M, Coordinate> ||
         std::is_same_v<M, CoordinateD>;
}

#ifndef QLAT_USE_ACC
unsigned get_fft_full_field_plan_flag()
{
  if (get_fftw_plan_flag() == "measure") {
    return FFTW_MEASURE;
  }
  qassert(get_fftw_plan_flag() == "estimate");
  return FFTW_ESTIMATE;
}
#endif

struct FftFullFieldLayout {
  Long len = 0;
  Long howmany = 0;
  Long stride = 0;
  Long dist = 0;
  Long n_blocks = 0;
  Long block_stride = 0;
};

FftFullFieldLayout get_fft_full_field_layout(const Coordinate& total_site,
                                             const Int dir)
{
  const Long n0 = total_site[0];
  const Long n1 = total_site[1];
  const Long n2 = total_site[2];
  const Long n3 = total_site[3];
  qassert(n0 > 0 && n1 > 0 && n2 > 0 && n3 > 0);
  FftFullFieldLayout layout;
  // Native qlat field layout is [t][z][y][x] with x fastest.  Each rank-1 plan
  // transforms consecutive lines with a regular start stride; the other
  // coordinates form independent blocks that are executed separately.
  switch (dir) {
    case 0:  // x
      layout.len = n0;
      layout.howmany = n1 * n2 * n3;
      layout.stride = 1;
      layout.dist = n0;
      layout.n_blocks = 1;
      layout.block_stride = n0 * n1 * n2 * n3;
      break;
    case 1:  // y
      layout.len = n1;
      layout.howmany = n0;
      layout.stride = n0;
      layout.dist = 1;
      layout.n_blocks = n3 * n2;
      layout.block_stride = n0 * n1;
      break;
    case 2:  // z
      layout.len = n2;
      layout.howmany = n1 * n0;
      layout.stride = n0 * n1;
      layout.dist = 1;
      layout.n_blocks = n3;
      layout.block_stride = n0 * n1 * n2;
      break;
    case 3:  // t
      layout.len = n3;
      layout.howmany = n0 * n1 * n2;
      layout.stride = n0 * n1 * n2;
      layout.dist = 1;
      layout.n_blocks = 1;
      layout.block_stride = n0 * n1 * n2 * n3;
      break;
    default:
      fft_throw_value_error("fft_complex_fields: fft direction out of range");
      break;
  }
  return layout;
}

#ifndef QLAT_USE_ACC
struct FftFullField1DPlan {
  fftw_plan plan_d = nullptr;
  fftwf_plan plan_f = nullptr;
  bool is_float = false;
  //
  FftFullField1DPlan() = default;
  ~FftFullField1DPlan() { clear(); }
  FftFullField1DPlan(const FftFullField1DPlan&) = delete;
  FftFullField1DPlan& operator=(const FftFullField1DPlan&) = delete;
  //
  void clear()
  {
    if (plan_d != nullptr) {
      fftw_destroy_plan(plan_d);
      plan_d = nullptr;
    }
    if (plan_f != nullptr) {
      fftwf_destroy_plan(plan_f);
      plan_f = nullptr;
    }
  }
  //
  void init(const Long len, const Long howmany, const Long stride,
            const Long dist, const bool is_float_, const bool is_forward)
  {
    clear();
    qassert(len > 0 && howmany > 0 && stride > 0 && dist > 0);
    const Long max_int = std::numeric_limits<int>::max();
    qassert(len <= max_int && howmany <= max_int && stride <= max_int &&
            dist <= max_int);
    const Long total = (len - 1) * stride + (howmany - 1) * dist + 1;
    qassert(total > 0);
    is_float = is_float_;
    const int n[1] = {static_cast<int>(len)};
    const unsigned flag = get_fft_full_field_plan_flag();
    if (!is_float) {
      fftw_complex* dummy = static_cast<fftw_complex*>(
          fftw_malloc(static_cast<std::size_t>(total) * sizeof(fftw_complex)));
      qassert(dummy != nullptr);
      plan_d = fftw_plan_many_dft(
          1, n, static_cast<int>(howmany), dummy, n, static_cast<int>(stride),
          static_cast<int>(dist), dummy, n, static_cast<int>(stride),
          static_cast<int>(dist), is_forward ? FFTW_FORWARD : FFTW_BACKWARD,
          flag);
      fftw_free(dummy);
      qassert(plan_d != nullptr);
    } else {
      fftwf_complex* dummy = static_cast<fftwf_complex*>(fftwf_malloc(
          static_cast<std::size_t>(total) * sizeof(fftwf_complex)));
      qassert(dummy != nullptr);
      plan_f = fftwf_plan_many_dft(
          1, n, static_cast<int>(howmany), dummy, n, static_cast<int>(stride),
          static_cast<int>(dist), dummy, n, static_cast<int>(stride),
          static_cast<int>(dist), is_forward ? FFTW_FORWARD : FFTW_BACKWARD,
          flag);
      fftwf_free(dummy);
      qassert(plan_f != nullptr);
    }
  }
};

FftFullField1DPlan& get_fft_full_field_1d_plan(
    const Long len, const Long howmany, const Long stride, const Long dist,
    const bool is_float, const bool is_forward)
{
  TIMER("get_fft_full_field_1d_plan");
  static Cache<std::string, FftFullField1DPlan> cache("FftFullField1DPlanCache",
                                                      64);
  const std::string key = ssprintf(
      "full1d len=%ld howmany=%ld stride=%ld dist=%ld float=%d forward=%d", len,
      howmany, stride, dist, is_float ? 1 : 0, is_forward ? 1 : 0);
  if (!cache.has(key)) {
    FftFullField1DPlan& plan = cache[key];
    plan.init(len, howmany, stride, dist, is_float, is_forward);
    return plan;
  }
  return cache[key];
}
#endif

#ifdef QLAT_USE_ACC

void fft_check_cufft_result(const qacc_fftResult result, const char* what)
{
  if (result != qacc_FFT_SUCCESS) {
    qerr(ssprintf("fft_complex_fields: cuFFT %s failed with error code %d",
                  what, static_cast<int>(result)));
  }
}

struct FftFullField1DCufftPlan {
  qacc_fftHandle plan = {};
  bool has_plan = false;
  bool is_float = false;
  //
  FftFullField1DCufftPlan() = default;
  ~FftFullField1DCufftPlan() { clear(); }
  FftFullField1DCufftPlan(const FftFullField1DCufftPlan&) = delete;
  FftFullField1DCufftPlan& operator=(const FftFullField1DCufftPlan&) = delete;
  //
  void clear()
  {
    if (has_plan) {
      qacc_fftDestroy(plan);
      plan = {};
      has_plan = false;
    }
  }
  //
  void init(const Long len, const Long howmany, const Long stride,
            const Long dist, const bool is_float_)
  {
    clear();
    qassert(len > 0 && howmany > 0 && stride > 0 && dist > 0);
    const Long max_int = std::numeric_limits<int>::max();
    qassert(len <= max_int && howmany <= max_int && stride <= max_int &&
            dist <= max_int);
    int n[1] = {static_cast<int>(len)};
    const int istride = static_cast<int>(stride);
    const int idist = static_cast<int>(dist);
    const int batch = static_cast<int>(howmany);
    const qacc_fftType type = is_float_ ? qacc_FFT_C2C : qacc_FFT_Z2Z;
    const qacc_fftResult result = qacc_fftPlanMany(
        &plan, 1, n, n, istride, idist, n, istride, idist, type, batch);
    if (result != qacc_FFT_SUCCESS) {
      plan = {};
      qerr(
          ssprintf("fft_complex_fields: cuFFT plan creation failed with "
                   "error code %d",
                   static_cast<int>(result)));
    }
    has_plan = true;
    is_float = is_float_;
  }
};

FftFullField1DCufftPlan& get_fft_full_field_1d_cufft_plan(const Long len,
                                                          const Long howmany,
                                                          const Long stride,
                                                          const Long dist,
                                                          const bool is_float)
{
  TIMER("get_fft_full_field_1d_cufft_plan");
  static Cache<std::string, FftFullField1DCufftPlan> cache(
      "FftFullField1DCufftPlanCache", 64);
  const std::string key =
      ssprintf("full1dcufft len=%ld howmany=%ld stride=%ld dist=%ld float=%d",
               len, howmany, stride, dist, is_float ? 1 : 0);
  if (!cache.has(key)) {
    FftFullField1DCufftPlan& plan = cache[key];
    plan.init(len, howmany, stride, dist, is_float);
    return plan;
  }
  return cache[key];
}

struct FftFullFieldPrefixCufftPlan {
  qacc_fftHandle plan = {};
  bool has_plan = false;
  bool is_float = false;
  Int rank = 0;
  //
  FftFullFieldPrefixCufftPlan() = default;
  ~FftFullFieldPrefixCufftPlan() { clear(); }
  FftFullFieldPrefixCufftPlan(const FftFullFieldPrefixCufftPlan&) = delete;
  FftFullFieldPrefixCufftPlan& operator=(const FftFullFieldPrefixCufftPlan&) =
      delete;
  //
  void clear()
  {
    if (has_plan) {
      qacc_fftDestroy(plan);
      plan = {};
      has_plan = false;
    }
  }
  //
  void init(const Coordinate& total_site, const Int rank_, const bool is_float_)
  {
    clear();
    qassert(rank_ >= 2 && rank_ <= 3);
    const Long max_int = std::numeric_limits<int>::max();
    Long block_len = 1;
    for (Int d = 0; d < rank_; ++d) {
      const Long nd = static_cast<Long>(total_site[d]);
      qassert(nd > 1);
      qassert(nd <= max_int);
      block_len *= nd;
      qassert(block_len <= max_int);
    }
    Long total_len = 1;
    for (Int d = 0; d < 4; ++d) {
      total_len *= static_cast<Long>(total_site[d]);
    }
    qassert(total_len > 0 && total_len % block_len == 0);
    const Long batch = total_len / block_len;
    qassert(batch > 0 && batch <= max_int);
    // cuFFT multi-dimensional arrays are ordered from the most significant
    // (slowest) dimension to the least significant (fastest) one, the reverse
    // of qlat's [t][z][y][x] axis order.  For the prefix axes 0..rank-1, x is
    // the innermost (fastest) dimension, so pass the sizes in reverse order.
    int n[3] = {1, 1, 1};
    int embed[3] = {1, 1, 1};
    for (Int d = 0; d < rank_; ++d) {
      const int nd = static_cast<int>(total_site[rank_ - 1 - d]);
      n[d] = nd;
      embed[d] = nd;
    }
    const int block_len_i = static_cast<int>(block_len);
    const qacc_fftType type = is_float_ ? qacc_FFT_C2C : qacc_FFT_Z2Z;
    const qacc_fftResult result =
        qacc_fftPlanMany(&plan, rank_, n, embed, 1, block_len_i, embed, 1,
                         block_len_i, type, static_cast<int>(batch));
    if (result != qacc_FFT_SUCCESS) {
      plan = {};
      qerr(
          ssprintf("fft_complex_fields: cuFFT prefix plan creation failed "
                   "with error code %d",
                   static_cast<int>(result)));
    }
    has_plan = true;
    is_float = is_float_;
    rank = rank_;
  }
};

FftFullFieldPrefixCufftPlan& get_fft_full_field_prefix_cufft_plan(
    const Coordinate& total_site, const Int rank, const bool is_float)
{
  TIMER("get_fft_full_field_prefix_cufft_plan");
  static Cache<std::string, FftFullFieldPrefixCufftPlan> cache(
      "FftFullFieldPrefixCufftPlanCache", 32);
  const std::string key = ssprintf(
      "prefixcufft n0=%ld n1=%ld n2=%ld n3=%ld rank=%d float=%d",
      static_cast<Long>(total_site[0]), static_cast<Long>(total_site[1]),
      static_cast<Long>(total_site[2]), static_cast<Long>(total_site[3]),
      static_cast<int>(rank), is_float ? 1 : 0);
  if (cache.has(key)) {
    return cache[key];
  }
  FftFullFieldPrefixCufftPlan& plan = cache[key];
  plan.init(total_site, rank, is_float);
  return plan;
}

template <typename C>
void* fft_full_field_acc_data(FieldT<C>& f)
{
  const MemType mem_type = f.field.get_mem_type();
  const MemType eff_mem_type = get_eff_mem_type(mem_type);
  if (eff_mem_type == MemType::Acc) {
    return f.field.memory_view.get_p_acc();
  }
  return nullptr;
}

template <typename C>
void fft_full_field_dir_acc(FieldT<C>& f, const Int dir, const bool is_forward)
{
  TIMER("fft_full_field_dir_acc");
  qassert(f.initialized);
  qassert(f.multiplicity == 1);
  const Geometry geo = f.get_geo();
  qassert(geo.initialized && geo.is_only_local);
  const FftFullFieldLayout layout =
      get_fft_full_field_layout(geo.total_site(), dir);
  constexpr bool use_float = std::is_same_v<C, ComplexF>;
  FftFullField1DCufftPlan& plan = get_fft_full_field_1d_cufft_plan(
      layout.len, layout.howmany, layout.stride, layout.dist, use_float);
  qassert(plan.has_plan);
  C* data = static_cast<C*>(fft_full_field_acc_data(f));
  qassert(data != nullptr);
  const int direction = is_forward ? qacc_FFT_FORWARD : qacc_FFT_INVERSE;
  for (Long block = 0; block < layout.n_blocks; ++block) {
    C* p = data + block * layout.block_stride;
    if constexpr (use_float) {
      qacc_fftComplex* pc = reinterpret_cast<qacc_fftComplex*>(p);
      fft_check_cufft_result(qacc_fftExecC2C(plan.plan, pc, pc, direction),
                             "C2C execution");
    } else {
      qacc_fftDoubleComplex* pc = reinterpret_cast<qacc_fftDoubleComplex*>(p);
      fft_check_cufft_result(qacc_fftExecZ2Z(plan.plan, pc, pc, direction),
                             "Z2Z execution");
    }
  }
}

template <typename C>
bool fft_full_field_prefix_acc(FieldT<C>& f, const Int k, const bool is_forward)
// Apply axes 0, 1, ..., k-1 in one batched cuFFT plan (k <= 3), or axes 0-2
// plus the time axis (k == 4).  Requires ascending distinct axes with a common
// direction, which is how the FFT wrappers and HMC construct direction lists.
{
  TIMER("fft_full_field_prefix_acc");
  qassert(f.initialized);
  qassert(f.multiplicity == 1);
  qassert(k >= 1 && k <= 4);
  const Geometry geo = f.get_geo();
  qassert(geo.initialized && geo.is_only_local);
  const Coordinate total_site = geo.total_site();
  for (Int d = 0; d < k; ++d) {
    if (static_cast<Long>(total_site[d]) <= 1) {
      return false;
    }
  }
  if (k == 1) {
    fft_full_field_dir_acc<C>(f, 0, is_forward);
    return true;
  }
  constexpr bool use_float = std::is_same_v<C, ComplexF>;
  const Int rank = k <= 3 ? k : 3;
  FftFullFieldPrefixCufftPlan& plan =
      get_fft_full_field_prefix_cufft_plan(total_site, rank, use_float);
  qassert(plan.has_plan);
  C* data = static_cast<C*>(fft_full_field_acc_data(f));
  qassert(data != nullptr);
  const int direction = is_forward ? qacc_FFT_FORWARD : qacc_FFT_INVERSE;
  if constexpr (use_float) {
    qacc_fftComplex* pc = reinterpret_cast<qacc_fftComplex*>(data);
    fft_check_cufft_result(qacc_fftExecC2C(plan.plan, pc, pc, direction),
                           "C2C prefix execution");
  } else {
    qacc_fftDoubleComplex* pc = reinterpret_cast<qacc_fftDoubleComplex*>(data);
    fft_check_cufft_result(qacc_fftExecZ2Z(plan.plan, pc, pc, direction),
                           "Z2Z prefix execution");
  }
  if (k == 4) {
    fft_full_field_dir_acc<C>(f, 3, is_forward);
  }
  return true;
}

#endif

template <typename C>
bool fft_full_field_dir(FieldT<C>& f, const Int dir, const bool is_forward)
// FFT is a GPU-kernel compute operation under the approved memory policy:
// CUDA/HIP builds always transform a device-accessible (Acc/Both) field with
// cuFFT and never run the host FFTW path on an all-Cpu field; CPU-only builds
// only use the host FFTW path.  Returns true when the accelerator path ran.
{
  TIMER("fft_full_field_dir");
  qassert(f.initialized);
  qassert(f.multiplicity == 1);
  const Geometry geo = f.get_geo();
  qassert(geo.initialized && geo.is_only_local);
#ifdef QLAT_USE_ACC
  qassert(get_eff_mem_type(f.field.get_mem_type()) == MemType::Acc);
  fft_full_field_dir_acc<C>(f, dir, is_forward);
  return true;
#else
  const FftFullFieldLayout layout =
      get_fft_full_field_layout(geo.total_site(), dir);
  const Long len = layout.len;
  const Long howmany = layout.howmany;
  const Long stride = layout.stride;
  const Long dist = layout.dist;
  const Long n_blocks = layout.n_blocks;
  const Long block_stride = layout.block_stride;
  const bool is_float = std::is_same_v<C, ComplexF>;
  FftFullField1DPlan& plan = get_fft_full_field_1d_plan(
      len, howmany, stride, dist, is_float, is_forward);
  C* data = get_data(f).data();
  qassert(data != nullptr);
  if constexpr (std::is_same_v<C, ComplexF>) {
    qassert(plan.plan_f != nullptr);
    for (Long block = 0; block < n_blocks; ++block) {
      fftwf_complex* p =
          reinterpret_cast<fftwf_complex*>(data + block * block_stride);
      fftwf_execute_dft(plan.plan_f, p, p);
    }
  } else {
    qassert(plan.plan_d != nullptr);
    for (Long block = 0; block < n_blocks; ++block) {
      fftw_complex* p =
          reinterpret_cast<fftw_complex*>(data + block * block_stride);
      fftw_execute_dft(plan.plan_d, p, p);
    }
  }
  return false;
#endif
}

template <typename C>
bool fft_full_field_prefix(FieldT<C>& f, const Int k, const bool is_forward)
// Compute prefix transform.  CUDA/HIP builds require an Acc field and always
// stay on the cuFFT path; CPU-only builds run the host FFTW path.
{
#ifdef QLAT_USE_ACC
  if (fft_full_field_prefix_acc<C>(f, k, is_forward)) {
    return true;
  }
  for (Int dir = 0; dir < k; ++dir) {
    fft_full_field_dir_acc<C>(f, dir, is_forward);
  }
  return true;
#else
  bool used_acc = false;
  for (Int dir = 0; dir < k; ++dir) {
    if (fft_full_field_dir<C>(f, dir, is_forward)) {
      used_acc = true;
    }
  }
  return used_acc;
#endif
}

std::string fft_fields_plan_key(const Geometry& geo_src,
                                const Long n_send_units,
                                const std::vector<Int>& owner,
                                const std::vector<Int>& n_recv_slots)
{
  const Int num_node = get_num_node();
  std::uint64_t hash = 1469598103934665603ULL;
  auto mix = [&](const std::uint64_t x) {
    hash ^= x;
    hash *= 1099511628211ULL;
  };
  mix(static_cast<std::uint64_t>(n_send_units));
  mix(static_cast<std::uint64_t>(num_node));
  for (Long u = 0; u < n_send_units; ++u) {
    mix(static_cast<std::uint64_t>(static_cast<std::uint32_t>(owner[u])) +
        0x9e3779b97f4a7c15ULL * static_cast<std::uint64_t>(u + 1));
  }
  for (Int r = 0; r < num_node; ++r) {
    mix(static_cast<std::uint64_t>(
            static_cast<std::uint32_t>(n_recv_slots[r])) +
        0x9e3779b97f4a7c15ULL * static_cast<std::uint64_t>(r + 1));
  }
  return ssprintf(
      "fft_fields %s %s %s %ld %d %016llx", show(geo_src.node_site).c_str(),
      show(geo_src.geon.size_node).c_str(), show(geo_src.total_site()).c_str(),
      n_send_units, num_node, static_cast<unsigned long long>(hash));
}

SelectedShufflePlan& get_fft_fields_shuffle_plan(
    const Geometry& geo_src, const Long n_send_units,
    const std::vector<Int>& owner, const std::vector<Int>& n_recv_slots)
{
  TIMER("get_fft_fields_shuffle_plan");
  static Cache<std::string, SelectedShufflePlan> cache(
      "FftFieldsSelectedShufflePlanCache", 8);
  const std::string key =
      fft_fields_plan_key(geo_src, n_send_units, owner, n_recv_slots);
  // All ranks call the FFT pipeline collectively with identical plan keys, so
  // a local cache hit implies a global hit.  Plan construction is itself
  // collective and only runs on the (uniform) first use of a key; avoid a
  // per-call global reduction on the cache-hit hot path.
  if (cache.has(key)) {
    return cache[key];
  }
  SelectedShufflePlan& plan = cache[key];
  plan.init();
  set_selected_shuffle_plan_fft_fields(plan, geo_src, n_send_units, owner,
                                       n_recv_slots);
  return plan;
}

#ifdef QLAT_USE_ACC
void fft_synchronize_acc(const bool any_acc_work)
{
  if (not any_acc_work) {
    return;
  }
  const qacc_Error err = qacc_DeviceSynchronize();
  if (err != qacc_Success) {
    qerr(ssprintf("fft_complex_fields: cuFFT synchronization failed: %s",
                  qacc_GetErrorString(err)));
  }
}
#endif

struct FftMemoryPolicy {
  MemType target;
};

FftMemoryPolicy get_fft_memory_policy(const std::vector<Field>& vec)
// FFT is a GPU-kernel compute operation under the approved memory policy:
// CUDA/HIP builds make every input Acc in place and produce Acc outputs (the
// all-Cpu FFTW-on-CUDA and Both-output branches are removed); CPU-only builds
// keep Cpu inputs and outputs.
{
  (void)vec;
#ifdef QLAT_USE_ACC
  return {MemType::Acc};
#else
  return {MemType::Cpu};
#endif
}

template <typename M>
FieldT<M> make_fft_owned_field(const FieldT<M>& src, const MemType target)
// Owned working copy / legacy Uvm boundary conversion: allocate an owned field
// with explicit target memory type and copy the payload.  The source field
// (and its memory type) is untouched; no Uvm target is ever requested here.
// On GPU builds the only non-work-copy caller is the legacy Uvm input
// compatibility path; Cpu inputs are converted in place with ensure_acc.
{
  FieldT<M> dst;
  dst.init();
  dst.initialized = true;
  dst.multiplicity = src.multiplicity;
  dst.mem_order = MemOrder::TZYXM;
  copy_geo_box_both(dst.geo, src.geo);
  if (target != get_default_mem_type()) {
    dst.field.set_mem_type(target);
  }
#ifdef QLAT_USE_ACC
  if (target == MemType::Acc and
      get_eff_mem_type(src.field.get_mem_type()) == MemType::Uvm) {
    // Boundary conversion of a legacy Uvm input into owned Acc storage: read
    // the Uvm source directly in a qacc kernel instead of issuing a
    // copy_mem(Uvm) transfer.  No new Uvm storage is created.
    dst.field.resize(src.field.size());
    qacc_forNB(index, src.geo().local_volume(), {
      const Geometry& g = src.geo();
      const Coordinate xl = g.coordinate_from_index(index);
      const ConstVector<M> sv = src.get_elems_const(xl);
      Vector<M> dv = dst.get_elems(xl);
      for (Int m = 0; m < src.multiplicity; ++m) {
        dv[m] = sv[m];
      }
    });
    qacc_barrier(dummy);
    return dst;
  }
#endif
  dst.field = src.field;
  return dst;
}

template <typename M, typename SrcM>
void init_fft_field(FieldT<M>& dst, const FieldT<SrcM>& src,
                    const Int multiplicity, const MemType target)
// Allocate a fresh FFT output field in the policy target type (Acc on GPU
// builds, Cpu on CPU-only builds) before touching the payload.
{
  dst.init();
  dst.initialized = true;
  dst.multiplicity = multiplicity;
  dst.mem_order = MemOrder::TZYXM;
  copy_geo_box_both(dst.geo, src.geo);
  if (target != get_default_mem_type()) {
    dst.field.set_mem_type(target);
  }
  dst.field.resize(src.geo.get().local_volume() * multiplicity);
}

template <typename C>
void fft_scale_field_nosync(FieldT<C>& f, const RealD scale, bool& any_acc)
// FFT output normalization (compute): convert the in-place target to Acc with
// ensure_acc and scale with the device kernel when device-accessible; CPU-only
// builds (or a host-side legacy field) use the host loop.
{
  TIMER("field_operator*=(F,D)");
  const Geometry geo = f.get_geo();
  const Int multiplicity = f.multiplicity;
  ensure_acc(f);
#ifdef QLAT_USE_ACC
  if (is_device_accessible(f.field.get_mem_type())) {
    qacc_forNB(index, geo.local_volume(), {
      const Geometry& g = f.geo();
      const Coordinate xl = g.coordinate_from_index(index);
      Vector<C> v = f.get_elems(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        v[m] *= scale;
      }
    });
    any_acc = true;
    return;
  }
#endif
  (void)any_acc;
  qthread_for(index, geo.local_volume(), {
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<C> v = f.get_elems(xl);
    for (Int m = 0; m < multiplicity; ++m) {
      v[m] *= scale;
    }
  });
}

template <typename M>
void fft_complex_fields_impl(std::vector<Field>& vec,
                             const std::vector<Int>& fft_dirs,
                             const std::vector<bool>& fft_is_forwards,
                             const RealD scale, const bool is_normalizing)
{
  constexpr bool is_real_scalar =
      std::is_same_v<M, RealD> || std::is_same_v<M, RealF>;
  constexpr bool is_real_composite = std::is_same_v<M, AdjointColorMatrix> ||
                                     std::is_same_v<M, AdjointColorMatrixF>;
  constexpr bool is_real_input = is_real_scalar || is_real_composite;
  constexpr bool is_complex_scalar =
      std::is_same_v<M, ComplexD> || std::is_same_v<M, ComplexF>;
  using Elem = typename IsBasicDataType<M>::ElementaryType;
  constexpr bool use_float = std::is_same_v<Elem, RealF>;
  using C = std::conditional_t<use_float, ComplexF, ComplexD>;
  const Geometry geo = vec[0].get_geo();
  const std::size_t n_fields = vec.size();
  const FftMemoryPolicy mem_policy = get_fft_memory_policy(vec);
  bool any_acc_work = false;
  // Compute inputs: on GPU builds every input is converted in place to Acc
  // with ensure_acc (read-only inputs included), except legacy Uvm inputs
  // which keep the compatibility owned-copy path into an owned Acc field.  A
  // Both input stays device-accessible and is synced to its Acc side before
  // the kernels read it.  CPU-only builds copy any non-Cpu (Both/legacy Uvm)
  // input into an owned Cpu field so the host FFT path always reads Cpu
  // storage.  Input values are never modified.
  std::vector<Field> boundary_fields;
  boundary_fields.reserve(n_fields);
  std::vector<bool> boundary_owned(n_fields, false);
  for (std::size_t i = 0; i < n_fields; ++i) {
#ifdef QLAT_USE_ACC
    FieldT<M>& src = vec[i].as_typed<M>();
    if (get_eff_mem_type(src.field.get_mem_type()) == MemType::Uvm) {
      FieldT<M> owned = make_fft_owned_field(src, mem_policy.target);
      boundary_fields.push_back(Field::from_typed(owned));
      boundary_owned[i] = true;
      continue;
    }
    ensure_acc(src);
    if (is_both_dual_mem_type(src.field.get_mem_type())) {
      src.sync_to_acc();
    }
    boundary_fields.push_back(vec[i]);
#else
    const FieldT<M>& src = vec[i].as_typed<M>();
    if (src.field.get_mem_type() != mem_policy.target) {
      FieldT<M> owned = make_fft_owned_field(src, mem_policy.target);
      boundary_fields.push_back(Field::from_typed(owned));
      boundary_owned[i] = true;
    } else {
      boundary_fields.push_back(vec[i]);
    }
#endif
  }
  std::vector<Field> complex_fields;
  complex_fields.reserve(n_fields);
  for (std::size_t i = 0; i < n_fields; ++i) {
    if constexpr (is_real_scalar) {
      const FieldT<M>& src = boundary_fields[i].as_typed<M>();
      FieldT<C> dst;
      init_fft_field(dst, src, src.multiplicity, mem_policy.target);
#ifdef QLAT_USE_ACC
      if (mem_policy.target == MemType::Acc) {
        qacc_forNB(index, geo.local_volume(), {
          const Geometry& g = src.geo();
          const Coordinate xl = g.coordinate_from_index(index);
          const ConstVector<M> sv = src.get_elems_const(xl);
          Vector<C> dv = dst.get_elems(xl);
          for (Int m = 0; m < src.multiplicity; ++m) {
            using RealType = typename C::value_type;
            dv[m] = C(static_cast<RealType>(sv[m]), static_cast<RealType>(0));
          }
        });
        any_acc_work = true;
      } else
#endif
      {
        for (Long index = 0; index < geo.local_volume(); ++index) {
          Vector<C> dv = dst.get_elems(index);
          const ConstVector<M> sv = src.get_elems_const(index);
          for (Int m = 0; m < src.multiplicity; ++m) {
            using RealType = typename C::value_type;
            dv[m] = C(static_cast<RealType>(sv[m]), static_cast<RealType>(0));
          }
        }
      }
      complex_fields.push_back(Field::from_typed(dst));
    } else if constexpr (is_real_composite) {
      const FieldT<M>& src = boundary_fields[i].as_typed<M>();
      const FieldT<Elem> src_raw = src.template as_type<Elem>();
      FieldT<C> dst;
      init_fft_field(dst, src_raw, src_raw.multiplicity, mem_policy.target);
      using RealType = typename C::value_type;
#ifdef QLAT_USE_ACC
      if (mem_policy.target == MemType::Acc) {
        qacc_forNB(index, geo.local_volume(), {
          const Geometry& g = src_raw.geo();
          const Coordinate xl = g.coordinate_from_index(index);
          const ConstVector<Elem> sv = src_raw.get_elems_const(xl);
          Vector<C> dv = dst.get_elems(xl);
          for (Int m = 0; m < src_raw.multiplicity; ++m) {
            const RealType v = static_cast<RealType>(sv[m]);
            dv[m] = C(v, static_cast<RealType>(0));
          }
        });
        any_acc_work = true;
      } else
#endif
      {
        for (Long index = 0; index < geo.local_volume(); ++index) {
          Vector<C> dv = dst.get_elems(index);
          const ConstVector<Elem> sv = src_raw.get_elems_const(index);
          for (Int m = 0; m < src_raw.multiplicity; ++m) {
            const RealType v = static_cast<RealType>(sv[m]);
            dv[m] = C(v, static_cast<RealType>(0));
          }
        }
      }
      complex_fields.push_back(Field::from_typed(dst));
    } else {
      const FieldT<M>& src = boundary_fields[i].as_typed<M>();
      const FieldT<C> view = src.template as_type<C>();
      complex_fields.push_back(Field::from_typed(view));
    }
  }
  std::vector<Field> units;
  std::vector<Long> unit_start(n_fields);
  std::vector<Long> unit_count(n_fields);
  for (std::size_t i = 0; i < n_fields; ++i) {
    const Int k = complex_fields[i].get_multiplicity();
    qassert(k >= 1);
    unit_start[i] = static_cast<Long>(units.size());
    unit_count[i] = k;
    if (k == 1) {
      units.push_back(complex_fields[i]);
    } else {
      std::vector<Field> tmp(k);
      split_fields(tmp, complex_fields[i], mem_policy.target);
      for (std::size_t j = 0; j < tmp.size(); ++j) {
        units.push_back(std::move(tmp[j]));
      }
    }
  }
  const Long n_send_units = static_cast<Long>(units.size());
  qassert(n_send_units >= 1);
  const Int num_node = get_num_node();
  const Int id_node = get_id_node();
  const bool do_scale = is_normalizing && !fft_dirs.empty();
  Int prefix_k = 0;
  bool prefix_forward = false;
  if (!fft_dirs.empty() && fft_dirs.size() <= 4) {
    bool ok = true;
    for (std::size_t s = 0; s < fft_dirs.size(); ++s) {
      if (fft_dirs[s] != static_cast<Int>(s) ||
          fft_is_forwards[s] != fft_is_forwards[0]) {
        ok = false;
        break;
      }
    }
    if (ok) {
      prefix_k = static_cast<Int>(fft_dirs.size());
      prefix_forward = fft_is_forwards[0];
    }
  }
  std::vector<Field> out_unit_fields;
  if (num_node == 1) {
    // With one node every unit already spans the complete lattice, so no
    // selected shuffle or plan is needed.  Keep an owned working buffer for
    // complex inputs (their type-erased handle is a shallow view of the
    // caller's field); split/expanded units are already independent.
    if constexpr (!is_real_input) {
      for (std::size_t i = 0; i < n_fields; ++i) {
        if (unit_count[i] == 1 and !boundary_owned[i]) {
          const FieldT<C>& src = units[unit_start[i]].as_typed<C>();
          FieldT<C> work = make_fft_owned_field(src, mem_policy.target);
          units[unit_start[i]] = Field::from_typed(work);
        }
      }
    }
    if (prefix_k > 0) {
      for (Long u = 0; u < n_send_units; ++u) {
        if (fft_full_field_prefix<C>(units[u].as_typed<C>(), prefix_k,
                                     prefix_forward)) {
#ifdef QLAT_USE_ACC
          any_acc_work = true;
#endif
        }
      }
    } else {
      for (std::size_t step = 0; step < fft_dirs.size(); ++step) {
        for (Long u = 0; u < n_send_units; ++u) {
          if (fft_full_field_dir<C>(units[u].as_typed<C>(), fft_dirs[step],
                                    fft_is_forwards[step])) {
#ifdef QLAT_USE_ACC
            any_acc_work = true;
#endif
          }
        }
      }
    }
    out_unit_fields = std::move(units);
  } else {
    std::vector<Int> owner(n_send_units);
    std::vector<Int> n_recv_slots(num_node, 0);
    for (Long u = 0; u < n_send_units; ++u) {
      const Int r = static_cast<Int>(u % static_cast<Long>(num_node));
      owner[u] = r;
      n_recv_slots[r] += 1;
    }
    const Int n_recv = n_recv_slots[id_node];
    SelectedShufflePlan& plan =
        get_fft_fields_shuffle_plan(geo, n_send_units, owner, n_recv_slots);
    // Wrap distributed multiplicity-1 complex fields as char selected points.
    std::vector<SelectedPointsT<Char>> spc0_vec(n_send_units);
    for (Long u = 0; u < n_send_units; ++u) {
      const FieldT<C>& fc = units[u].as_typed<C>();
      qassert(fc.multiplicity == 1);
      const FieldT<Char> cf = fc.template as_type<Char>();
      spc0_vec[u] = cf.as_selected_points();
    }
    std::vector<SelectedPointsT<Char>> spc_full;
    shuffle_selected_points_char(spc_full, spc0_vec, plan,
                                 static_cast<Int>(sizeof(C)), true,
                                 mem_policy.target);
    qassert(static_cast<Long>(spc_full.size()) == static_cast<Long>(n_recv));
    Geometry geo_full;
    geo_full.init(Coordinate(0, 0, 0, 0), Coordinate(1, 1, 1, 1),
                  geo.total_site());
    geo_full.is_only_local = true;
    box<Geometry> geo_full_box;
    geo_full_box.set_mem_type(MemType::Both);
    geo_full_box.set(geo_full);
    std::vector<FieldT<C>> full_fields(n_recv);
    for (Int j = 0; j < n_recv; ++j) {
      box<Geometry> bgeo(geo_full_box);
      qswap_cast(full_fields[j], spc_full[j], bgeo);
      qassert(full_fields[j].initialized);
      qassert(full_fields[j].multiplicity == 1);
    }
    if (prefix_k > 0) {
      for (Int j = 0; j < n_recv; ++j) {
        if (fft_full_field_prefix<C>(full_fields[j], prefix_k,
                                     prefix_forward)) {
#ifdef QLAT_USE_ACC
          any_acc_work = true;
#endif
        }
      }
    } else {
      for (std::size_t step = 0; step < fft_dirs.size(); ++step) {
        for (Int j = 0; j < n_recv; ++j) {
          if (fft_full_field_dir<C>(full_fields[j], fft_dirs[step],
                                    fft_is_forwards[step])) {
#ifdef QLAT_USE_ACC
            any_acc_work = true;
#endif
          }
        }
      }
    }
    std::vector<SelectedPointsT<Char>> spc0_back(n_recv);
    for (Int j = 0; j < n_recv; ++j) {
      const FieldT<Char> cf = full_fields[j].template as_type<Char>();
      spc0_back[j] = cf.as_selected_points();
    }
    std::vector<SelectedPointsT<Char>> spc_back;
    bool reuse_backward_dest = true;
    for (std::size_t i = 0; i < n_fields; ++i) {
      if (unit_count[i] == 1) {
        reuse_backward_dest = false;
        break;
      }
    }
    shuffle_selected_points_back_char(spc_back, spc0_back, plan,
                                      static_cast<Int>(sizeof(C)),
                                      reuse_backward_dest, mem_policy.target);
    qassert(static_cast<Long>(spc_back.size()) == n_send_units);
    box<Geometry> geo_box;
    copy_geo_box_both(geo_box, vec[0].as_typed<M>().geo);
    std::vector<FieldT<C>> out_units(n_send_units);
    for (Long u = 0; u < n_send_units; ++u) {
      box<Geometry> bgeo(geo_box);
      qswap_cast(out_units[u], spc_back[u], bgeo);
      qassert(out_units[u].initialized);
      qassert(out_units[u].multiplicity == 1);
    }
    out_unit_fields.reserve(n_send_units);
    for (Long u = 0; u < n_send_units; ++u) {
      out_unit_fields.push_back(Field::from_typed(out_units[u]));
    }
  }
  for (std::size_t i = 0; i < n_fields; ++i) {
    Field merged;
    if (unit_count[i] == 1) {
      merged = std::move(out_unit_fields[unit_start[i]]);
    } else {
      std::vector<Field> seg;
      seg.reserve(static_cast<std::size_t>(unit_count[i]));
      for (Long k = 0; k < unit_count[i]; ++k) {
        seg.push_back(out_unit_fields[unit_start[i] + k]);
      }
      merge_fields_scaled(merged, seg, do_scale ? scale : 1.0,
                          mem_policy.target);
    }
    if (unit_count[i] == 1 && do_scale) {
      fft_scale_field_nosync(merged.as_typed<C>(), scale, any_acc_work);
    }
    Field out_field;
    if constexpr (is_real_input || is_complex_scalar) {
      out_field = std::move(merged);
    } else {
      FieldT<C>& merged_c = merged.as_typed<C>();
      FieldT<M> out_view = merged_c.template as_type<M>();
      out_field = Field::from_typed(out_view);
    }
    vec[i] = std::move(out_field);
  }
#ifdef QLAT_USE_ACC
  fft_synchronize_acc(any_acc_work);
#endif
}

}  // namespace

void fft_complex_fields(std::vector<Field>& vec,
                        const std::vector<Int>& fft_dirs,
                        const std::vector<bool>& fft_is_forwards,
                        const bool is_normalizing)
{
  if (fft_dirs.size() != fft_is_forwards.size()) {
    fft_throw_value_error(
        "fft_complex_fields: fft_dirs and fft_is_forwards size mismatch");
  }
  for (std::size_t i = 0; i < fft_dirs.size(); ++i) {
    if (fft_dirs[i] < 0 || fft_dirs[i] >= 4) {
      fft_throw_value_error("fft_complex_fields: fft direction out of range");
    }
  }
  if (vec.empty()) {
    fft_throw_value_error("fft_complex_fields: input vector must be non-empty");
  }
  const Geometry geo = vec[0].get_geo();
  if (!geo.initialized || !geo.is_only_local || geo.eo != 0 ||
      geo.local_volume() != geo.local_volume_expanded()) {
    fft_throw_value_error(
        "fft_complex_fields: field geometry must be initialized, only-local, "
        "full (eo=0) and unexpanded");
  }
  const DataType dtype =
      field_detail::checked_handle_dtype(vec[0], "fft_complex_fields");
  if (!vec[0].is_initialized()) {
    fft_throw_value_error("fft_complex_fields: input field is not initialized");
  }
  if (vec[0].get_multiplicity() <= 0) {
    fft_throw_value_error(
        "fft_complex_fields: field multiplicity must be positive");
  }
  for (std::size_t i = 1; i < vec.size(); ++i) {
    if (!vec[i].is_initialized()) {
      fft_throw_value_error(
          "fft_complex_fields: input field is not initialized");
    }
    field_detail::check_handle_metadata(vec[i], "fft_complex_fields");
    if (vec[i].elem_type != dtype) {
      fft_throw_value_error(
          "fft_complex_fields: all fields must have the same element type");
    }
    if (!(vec[i].get_geo() == geo)) {
      fft_throw_value_error(
          "fft_complex_fields: all fields must have the same geometry");
    }
    if (vec[i].get_multiplicity() <= 0) {
      fft_throw_value_error(
          "fft_complex_fields: field multiplicity must be positive");
    }
  }
  RealD scale = 1.0;
  if (is_normalizing && !fft_dirs.empty()) {
    Long scale_factor = 1;
    const Coordinate total_site = geo.total_site();
    for (const Int dir : fft_dirs) {
      scale_factor *= static_cast<Long>(total_site[dir]);
    }
    if (scale_factor <= 0) {
      fft_throw_value_error(
          "fft_complex_fields: invalid normalization scale factor");
    }
    scale = 1.0 / std::sqrt(static_cast<RealD>(scale_factor));
  }
  field_detail::visit_field_elem_type(dtype, [&](auto tag) {
    using M = typename decltype(tag)::type;
    if constexpr (fft_is_unsupported_elem_type<M>()) {
      fft_throw_value_error(
          "fft_complex_fields: unsupported field element type '" +
          field_elem_type_name(dtype) + "'");
    } else {
      fft_complex_fields_impl<M>(vec, fft_dirs, fft_is_forwards, scale,
                                 is_normalizing);
    }
  });
}

}  // namespace qlat
