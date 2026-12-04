// Multi-shift CG: selectable public-vector and Krylov precision.
#ifndef UTILS_MULTI_SHIFT_CG_H
#define UTILS_MULTI_SHIFT_CG_H
#pragma once

// Tuning and diagnostics are configured by MSCGOptions below. Defaults keep
// fused residual/norm updates, block 128, shift grouping 6, temporal window
// max(1, (shifts - 1) / 2), scoped qacc threads 128/64, and stopping observers disabled.
// True-residual evaluation is optional and defaults to off. Larger temporal
// windows allocate history lazily and retain it for reuse. Set temporal_batch
// positive to override the automatic window; finished lanes leave replay after
// their final pending update. D/F public
// calls default to float solution updates backed by caller output storage;
// public doubles are exported mass-by-mass after the solve. History copies
// and replay launches stop when no nonseed updates remain. Small scheduling
// buffers are cached with the vectors; fully active windows retain the dense
// kernel. Host-only execution resolves automatic to 1. See
// utils_staggered_multishift_mcg.h for environment controls,
// benchmark input keys, precision-specific evidence and observation costs.

#include "general_funs.h"
#include <qlat-utils/qacc.h>
#include "utils_geo_cache.h"
#include "utils_mcg_reduction.h"
#include <memory>
#include <limits>
#include <type_traits>
#include <chrono>
#include <map>
#include <array>

namespace qlat {

// Host-only observers. Iterations are one-based; -1 means no stopping poll.
// Host observations and caller options
enum class MSCGStopReason : char {
  target = 'T',
  epsilon = 'E',
  zero_source = 'Z',
  exact_zero = 'X',
  initial_target = 'I',
  fixed_limit = 'F',
  iteration_limit = 'L'
};

inline const char* mscg_stop_reason_name(MSCGStopReason reason) {
  switch (reason) {
  case MSCGStopReason::target:
    return "target";
  case MSCGStopReason::epsilon:
    return "epsilon";
  case MSCGStopReason::zero_source:
    return "zero-source";
  case MSCGStopReason::exact_zero:
    return "exact-zero";
  case MSCGStopReason::initial_target:
    return "initial-target";
  case MSCGStopReason::fixed_limit:
    return "fixed-limit";
  case MSCGStopReason::iteration_limit:
    return "iteration-limit";
  }
  return "unknown";
}

struct MSCGStoppingChecks {
  Int previous_iteration = -1, iteration = -1;
  double previous_ratio = std::numeric_limits<double>::quiet_NaN();
  double ratio = std::numeric_limits<double>::quiet_NaN();

  void record(Int step, double residual2, double threshold2) {
    previous_iteration = iteration;
    previous_ratio = ratio;
    iteration = step;
    // Preserve a zero/underflowed threshold as NaN or Inf in the diagnostic.
    ratio = threshold2 > 0  ? residual2 / threshold2
            : residual2 > 0 ? std::numeric_limits<double>::infinity()
                            : std::numeric_limits<double>::quiet_NaN();
  }
};

struct MSCGStoppingDiagnostics {
  Int maxiter = 0;
  std::vector<double> source_norm2, seed_threshold2, shift_threshold2;
  std::vector<MSCGStoppingChecks> seed_checks, shift_checks;
  std::vector<MSCGStopReason> seed_reason, shift_reason;
  std::vector<char> shift_retired;
  // Shift-major/RHS-major. The seed entry counts active recurrence updates;
  // higher entries count nonzero coefficients in the vector-update precision.
  std::vector<Int> effective_updates;
};

// Optional post-gather parent work is counted once, independently of child
// representatives. Its residuals already have full public shift/RHS ordering.
struct MSCGParentStats {
  Int refine_iterations=0,matrix_calls=0;
  Long reductions=0,residual_checks=0;
  std::vector<double> true_residual;
};
struct MSCGStats {
  Int iterations = 0, refine_iterations = 0, matrix_calls = 0;
  Long reductions = 0, seed_updates = 0, shift_updates = 0, residual_checks = 0;
  Long workspace_allocations = 0, matrix_allocations = 0;
  std::vector<Int> shift_iterations;
  std::vector<double> true_residual, iterative_residual;
  // Local conventional arithmetic counts (not hardware instruction counts).
  // The staggered adapter supplies operator FLOPs and synchronized wall time.
  double modeled_vector_flops = 0, modeled_operator_flops = 0, solve_seconds = 0;
  // Public completion total; the modeled fields above remain per-rank values.
  double global_modeled_flops = 0;
  // Internal reporting ownership, retained while single-RHS results merge.
  Int reporting_partitions=1, reporting_partition=0;
  bool reporting_representative=false;
  bool borrowed_solutions = false;
  Int accumulation_bytes = 0;
  double retirement_epsilon = 0;
  MSCGStoppingDiagnostics stopping;
  MSCGParentStats parent;
};
// Inherit is resolved by the staggered entry points. Generic matrix callers
// treat it as requested-target retirement and the ordinary norm-ratio beta.
enum class MSCGShiftStopPolicy { inherit, requested, cpu_epsilon, precision_epsilon };
enum class MSCGBetaPolicy { inherit, norm_ratio, quda };
enum class MSCGAccumulationPolicy { inherit, single, double_precision };

// A residual-check override has three states: inherit, disabled and enabled.
// Keep Boolean assignment distinct from testing whether an override is set.
class MSCGOptionalBool {
  bool set_ = false;
  bool value_ = false;

public:
  MSCGOptionalBool() = default;
  MSCGOptionalBool(bool value) : set_(true), value_(value) {}
  MSCGOptionalBool& operator=(bool value) {
    set_ = true;
    value_ = value;
    return *this;
  }
  bool has_value() const { return set_; }
  bool value_or(bool fallback) const { return set_ ? value_ : fallback; }
  void reset() { set_ = false; value_ = false; }
  friend bool operator==(const MSCGOptionalBool& a, const MSCGOptionalBool& b) {
    return a.set_ == b.set_ && (!a.set_ || a.value_ == b.value_);
  }
  friend bool operator!=(const MSCGOptionalBool& a, const MSCGOptionalBool& b) {
    return !(a == b);
  }
};

struct MSCGOptions {
  bool fixed_iterations = false;
  // Unset inherits the staggered process policy, or false for generic matrices.
  // Explicit true/false overrides the process policy.
  MSCGOptionalBool compute_true_res;
  double refine_tolerance = 0;
  Int refine_maxiter = -1;
  MSCGStats* stats = nullptr;
  // Diagnostic/tuning controls; precision still comes exclusively from qinv.
  bool generic_vector_layout = false;
  bool fuse_residual_norm = true;
  Int vector_block = 128, shift_batch = 6;
  Int temporal_batch = 0; // 0 selects max(1, (shifts - 1) / 2).
  Int qacc_threads_single = 128, qacc_threads_double = 64;
  bool stopping_diagnostics = false;
  MSCGShiftStopPolicy shift_stop = MSCGShiftStopPolicy::inherit;
  MSCGBetaPolicy beta = MSCGBetaPolicy::inherit;
  MSCGAccumulationPolicy accumulation = MSCGAccumulationPolicy::inherit;
  const void *workspace_owner = nullptr; // Adapter-owned capacity; generic calls retain shape keys.
  MPI_Comm reduction_comm = MPI_COMM_NULL; // Null retains the parent reduction path.
  Int stopping_check_interval = 0; // Zero uses the current solve batch width.
  // Internal split adapter: each child row is a logical concatenation of
  // independent caller segments. Ordinary public/local calls keep one segment.
  Int storage_segments = 1;
  size_t storage_segment_bytes = 0;

};

// Scoped launch settings and reduction primitives
class ScopedQaccNumThreads {
  Int& setting;
  Int previous;

public:
  explicit ScopedQaccNumThreads(Int threads) : setting(qacc_num_threads()), previous(setting) {
    Qassert(threads > 0 && threads <= 1024);
    setting = threads;
  }

  ScopedQaccNumThreads(const ScopedQaccNumThreads&) = delete;
  ScopedQaccNumThreads& operator=(const ScopedQaccNumThreads&) = delete;

  ~ScopedQaccNumThreads() {
    setting = previous;
  }
};

// Local, reusable two-stage reductions. Float components are promoted BEFORE
// products; neither stage uses float sums or QUDA BLAS. One grid-y row per RHS.
#ifdef QLAT_USE_ACC
template <class T> __global__ void mscg_dot_partial(const T* a, const T* b, double* partial, Long length,const Int* ids=nullptr) {
  __shared__ double sums[256];
  const Int h=ids?ids[blockIdx.y]:blockIdx.y;
  const Long base = Long(h) * length;
  double sum = 0;
  for (Long i = Long(blockIdx.x) * 256 + threadIdx.x; i < length; i += Long(gridDim.x) * 256) {
    mscg_trace_rhs_work(MSCGRHSWork::dot,h);
    const double ar = double(a[base + i].real()), ai = double(a[base + i].imag());
    const double br = double(b[base + i].real()), bi = double(b[base + i].imag());
    sum += ar * br + ai * bi;
  }
  sums[threadIdx.x] = sum;
  __syncthreads();
  for (int s = 128; s; s >>= 1) {
    if (threadIdx.x < s)
      sums[threadIdx.x] += sums[threadIdx.x + s];
    __syncthreads();
  }
  if (threadIdx.x == 0)
    partial[h * gridDim.x + blockIdx.x] = sums[0];
}

template <class T, class Real>
__global__ void mscg_residual_norm_partial(T* residual, const T* ap, const double* alpha, double* partial,
                                           Long length,const Int* ids=nullptr) {
  __shared__ double sums[256];
  const Int rhs = ids?ids[blockIdx.y]:blockIdx.y;
  const Long base = Long(rhs) * length;
  const Real a = Real(alpha[rhs]);
  double sum = 0;
  for (Long i = Long(blockIdx.x) * 256 + threadIdx.x; i < length; i += Long(gridDim.x) * 256) {
    const Long index = base + i;
    mscg_trace_rhs_work(MSCGRHSWork::residual,rhs);
    residual[index] -= a * ap[index];
    const double re = double(residual[index].real()), im = double(residual[index].imag());
    sum += re * re + im * im;
  }
  sums[threadIdx.x] = sum;
  __syncthreads();
  for (int s = 128; s; s >>= 1) {
    if (threadIdx.x < s)
      sums[threadIdx.x] += sums[threadIdx.x + s];
    __syncthreads();
  }
  if (threadIdx.x == 0)
    partial[rhs * gridDim.x + blockIdx.x] = sums[0];
}

static __global__ void mscg_dot_finish(const double* partial, double* result, Int blocks,const Int* ids=nullptr) {
  __shared__ double sums[256];
  const Int h=ids?ids[blockIdx.x]:blockIdx.x;
  double sum = 0;
  for (Int i = threadIdx.x; i < blocks; i += 256) {
    mscg_trace_rhs_work(MSCGRHSWork::reduction,h);
    sum += partial[h * blocks + i];
  }
  sums[threadIdx.x] = sum;
  __syncthreads();
  for (int s = 128; s; s >>= 1) {
    if (threadIdx.x < s)
      sums[threadIdx.x] += sums[threadIdx.x + s];
    __syncthreads();
  }
  if (threadIdx.x == 0)
    result[h] = sums[0];
}
#endif
// Temporary A9 profiler. Event storage is reused across calls.
#ifdef QLAT_MCG_TESTING
struct MSCGProfile {
  enum Phase {
    reduction, dot, residual, dot_partial, residual_partial, final_kernel,
    local_completion, stream_wait, mpi, readback, dslash, shifted_replay, count
  };
  static constexpr const char* names[count] = {
    "reduction", "dot", "residual_norm", "dot_partial", "residual_partial",
    "final_kernel", "local_completion", "stream_wait", "mpi", "readback",
    "dslash", "shifted_replay"
  };
  using Sample = std::array<double, 3>; // calls, host seconds, device seconds
  std::array<Sample, count> samples{};
#ifdef QLAT_USE_ACC
  struct EventPair {
    qacc_Event_t begin = nullptr, end = nullptr;
    Phase phase;
  };
  std::vector<EventPair> events;
  size_t used = 0;
#endif

  static inline thread_local MSCGProfile* active = nullptr;

  ~MSCGProfile() {
#ifdef QLAT_USE_ACC
    for (auto& pair : events) {
      qacc_Errchk(qacc_EventDestroy(pair.begin));
      qacc_Errchk(qacc_EventDestroy(pair.end));
    }
#endif
  }

  void reset() {
    samples = {};
#ifdef QLAT_USE_ACC
    used = 0;
#endif
  }

  // The A9 wall timer already synchronizes the device before this is called.
  void collect() {
#ifdef QLAT_USE_ACC
    for (size_t i = 0; i < used; ++i) {
      const auto& pair = events[i];
      float ms = 0;
      qacc_Errchk(qacc_EventElapsedTime(&ms, pair.begin, pair.end));
      samples[pair.phase][2] += ms * 1e-3;
    }
#endif
  }

  struct Scope {
    MSCGProfile* profile = active;
    Phase phase;
    std::chrono::steady_clock::time_point started;
#ifdef QLAT_USE_ACC
    size_t index = 0;
    bool record;
#endif

    Scope(Phase phase, bool device) : phase(phase)
#ifdef QLAT_USE_ACC
      , record(device)
#endif
    {
      (void)device;
      if (!profile) return;
#ifdef QLAT_USE_ACC
      if (record) {
        index = profile->used++;
        if (index == profile->events.size()) {
          profile->events.push_back({});
          auto& pair = profile->events.back();
          qacc_Errchk(qacc_EventCreate(&pair.begin));
          qacc_Errchk(qacc_EventCreate(&pair.end));
        }
        auto& pair = profile->events[index];
        pair.phase = phase;
        qacc_Errchk(qacc_EventRecord(pair.begin));
      }
#endif
      started = std::chrono::steady_clock::now();
    }

    ~Scope() {
      if (!profile) return;
      auto& sample = profile->samples[phase];
      ++sample[0];
      sample[1] += std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
#ifdef QLAT_USE_ACC
      if (record) qacc_Errchk(qacc_EventRecord(profile->events[index].end));
#endif
    }
  };
};
#define MSCG_PROFILE_SCOPE(phase, device) MSCGProfile::Scope profile_##phase(MSCGProfile::phase, device)
#else
#define MSCG_PROFILE_SCOPE(phase, device)
#endif

struct MSCGReduction {
  MCGBuffer<double> partial, result, host, source_terms;
  Int blocks = 0, mrh = 0;
  Long allocations = 0;
  MPI_Comm reduction_comm = MPI_COMM_NULL;

  void resize(Long length, Int rhs) {
    const Int nb = std::min<Long>(256, (length + 255) / 256);
    if (nb == blocks && rhs == mrh)
      return;
    blocks = nb;
    mrh = rhs;
    auto grow = [&](auto &v, size_t n, int memory) {
      if (v.size() < n) {
        v.resize(n, memory);
        ++allocations;
      }
    };
    grow(partial, Long(nb) * rhs, 1);
    grow(result, rhs, 1);
    grow(host, rhs, 0);
    MCG_TEST_NAME(partial,"reduction.partial");
    MCG_TEST_NAME(result,"reduction.result");
    MCG_TEST_NAME(host,"reduction.host");
  }

  const double* finish(Int rhs,const MSCGActiveRHS& active={}) {
    TIMERB("mcg reduction");
    MSCG_PROFILE_SCOPE(reduction, false);
    const Int n=active.size(rhs);const Int* ids=active.indices(rhs);
    mscg_trace_selection("reduction_finish",active,rhs);
#ifdef QLAT_USE_ACC
    {
      TIMERC("mcg reduction local completion");
      MSCG_PROFILE_SCOPE(local_completion, false);
      if(n!=rhs)qacc_Errchk(qacc_MemsetAsync(result.data(),0,size_t(rhs)*sizeof(double),nullptr));
      if(n) {
        MSCG_PROFILE_SCOPE(final_kernel, true);
        mscg_dot_finish<<<n, 256>>>(partial.data(), result.data(), blocks,ids);
        Qassert(qacc_GetLastError() == qacc_Success);
      }
      {
        MSCG_PROFILE_SCOPE(stream_wait, false);
        qacc_Errchk(qacc_StreamSynchronize(nullptr));
      }
    }
#endif
    return complete_global(rhs);
  }

  const double* complete_global(Int rhs) {
#ifdef QLAT_USE_ACC
    {
      TIMERC("mcg reduction MPI");
      MSCG_PROFILE_SCOPE(mpi, false);
      mcg_sum_device(result.data(), rhs, reduction_comm);
    }
    {
      TIMERC("mcg reduction readback");
      MSCG_PROFILE_SCOPE(readback, false);
      cpy_GPU(host.data(), result.data(), rhs, 0, 1);
    }
#else
    {
      TIMERC("mcg reduction MPI");
      MSCG_PROFILE_SCOPE(mpi, false);
      mcg_sum(host.data(), rhs, reduction_comm);
    }
#endif
    return host.data();
  }

  template <class T>
  const double* source_norm(const T* source, Long length, Int rhs) {
    TIMERB("mcg source norm");
    resize(length, rhs);
    const Long stride = length / mscg_source_norm_group(length);
#ifdef QLAT_USE_ACC
    constexpr Int gpu = 1;
    double* local = result.data();
#else
    constexpr Int gpu = 0;
    double* local = host.data();
#endif
    if (source_terms.size() < size_t(stride * rhs)) {
      source_terms.resize(stride * rhs, gpu);
      ++allocations;
    }
    MCG_TEST_NAME(source_terms,"reduction.source_terms");
    {
#ifdef QLAT_USE_ACC
      ScopedQaccNumThreads threads(256);
#endif
      mscg_source_norm_groups(source, source_terms.data(), length, stride, rhs, gpu);
    }
    {
      TIMERB("mcg reduction");
      MSCG_PROFILE_SCOPE(reduction, false);
      {
        TIMERC("mcg reduction local completion");
        MSCG_PROFILE_SCOPE(local_completion, false);
        zero_Ty(local, rhs, gpu, QTRUE);
        reduce_vecs(source_terms.data(), local, stride, rhs, gpu);
      }
      return complete_global(rhs);
    }
  }

  template <class T> const double* dot(const T* a, const T* b, Long length, Int rhs,const MSCGActiveRHS& active={}) {
    resize(length, rhs);
    const Int n=active.size(rhs);const Int* ids=active.indices(rhs);
    MSCG_PROFILE_SCOPE(dot, false);
    mscg_trace_selection("dot",active,rhs);
#ifdef QLAT_USE_ACC
    if(n) {
      MSCG_PROFILE_SCOPE(dot_partial, true);
      mscg_dot_partial<<<dim3(blocks, n), 256>>>(a, b, partial.data(), length,ids);
    }
    Qassert(qacc_GetLastError() == qacc_Success);
#else
    std::fill_n(host.data(),rhs,0.0);
    for (Int row = 0; row < n; ++row) {
      const Int h=ids?ids[row]:row;
      double sum = 0;
      for (Long i = 0; i < length; ++i) {
        const T aa = a[h * length + i], bb = b[h * length + i];
        sum += double(aa.real()) * double(bb.real()) + double(aa.imag()) * double(bb.imag());
      }
      host[h] = sum;
    }
#endif
    return finish(rhs,active);
  }

  template <class T, class Real>
  const double* residual_norm(T* residual, const T* ap, const double* alpha, Long length, Int rhs,const MSCGActiveRHS& active={}) {
    resize(length, rhs);
    const Int n=active.size(rhs);const Int* ids=active.indices(rhs);
    MSCG_PROFILE_SCOPE(residual, false);
    mscg_trace_selection("residual",active,rhs);
#ifdef QLAT_USE_ACC
    if(n) {
      MSCG_PROFILE_SCOPE(residual_partial, true);
      mscg_residual_norm_partial<T, Real>
          <<<dim3(blocks, n), 256>>>(residual, ap, alpha, partial.data(), length,ids);
    }
    Qassert(qacc_GetLastError() == qacc_Success);
#else
    std::fill_n(host.data(),rhs,0.0);
    for (Int row = 0; row < n; ++row) {
      const Int h=ids?ids[row]:row;
      const Real a = Real(alpha[h]);
      double sum = 0;
      for (Long i = 0; i < length; ++i) {
        residual[h * length + i] -= a * ap[h * length + i];
        const double re = double(residual[h * length + i].real()),
                     im = double(residual[h * length + i].imag());
        sum += re * re + im * im;
      }
      host[h] = sum;
    }
#endif
    return finish(rhs,active);
  }
};

// One group of shifted vectors with unapplied updates. Masks cover at most
// shift_batch lanes, not the total shift count. steps excludes unused tail slots.
struct MSCGShiftWork {
  Int rhs = 0, first = 0, mask = 0, steps = 0;
};

// Layout policies map a logical site/color separately for solution and Krylov
// storage. Non-QUDA matrix callers retain an identical contiguous layout.
// Vector layout policies and CUDA update kernels
struct MSCGFlatLayout {
  qacc Long double_index(Long site, Int color, Long) const {
    return 3 * site + color;
  }

  qacc Long storage_index(Long site, Int color, Long) const {
    return 3 * site + color;
  }

  template <class U> qacc Long public_index(Long site, Int color, Long sites) const {
    return double_index(site, color, sites);
  }
};

template<class T> struct staggered_mcg_layout;

// Staggered source/solution and Krylov indices coincide for the same type.
template<class T, class U, class Layout>
constexpr bool mscg_linear_field_layout =
    (std::is_same<T, ComplexD>::value || std::is_same<T, ComplexF>::value) &&
    std::is_same<T, U>::value &&
    std::is_same<std::remove_cv_t<Layout>, staggered_mcg_layout<T>>::value;

template <int Order> qacc Long mscg_native_index(Long site, Int color, Long sites) {
  static_assert(Order >= 2 && Order % 2 == 0, "Native complex packing must be positive and even");
  constexpr Int width = Order / 2, full = 3 / width, remainder = 3 - full * width;
  const Int group = color / width, lane = color % width;
  const Int pack = (remainder == 0 || group < full) ? width : remainder;
  return Long(group) * sites * width + site * pack + lane;
}

// Expression overloads select optional matrix/layout capabilities at compile time.
// The long overload is the fallback when the expression is unavailable.
template <class M>
inline auto mscg_vector_layout(M* matrix, bool generic, int)
    -> decltype(matrix->vector_layout(generic)) {
  return matrix->vector_layout(generic);
}
template <class M>
inline MSCGFlatLayout mscg_vector_layout(M*, bool, long) { return {}; }

template <class M>
inline auto mscg_reduction_config(int) -> decltype(M::staggered_reductions, MSCGReductionConfig{}) {
  return M::staggered_reductions ? get_mscg_reduction_config() : MSCGReductionConfig{};
}
template <class M>
inline MSCGReductionConfig mscg_reduction_config(long) { return {}; }

template <class M, class T>
inline auto mscg_apply_seed(M* matrix, T* out, T* in, double shift, int)
    -> decltype(matrix->multi_seed(out, in, shift), std::true_type{}) {
  matrix->multi_seed(out, in, shift);
  return {};
}
template <class M, class T>
inline std::false_type mscg_apply_seed(M* matrix, T* out, T* in, double, long) {
  matrix->multi(out, in);
  return {};
}

// Optional active-RHS operator entry; generic matrices keep the original API.
template <class M, class T>
inline auto mscg_apply_seed_rhs(M* matrix,T* out,T* in,double shift,
                              const std::vector<Int>& rhs,int)
    -> decltype(matrix->multi_seed(out,in,shift,rhs),void()) {
  matrix->multi_seed(out,in,shift,rhs);
}
template <class M,class T>
inline void mscg_apply_seed_rhs(M* matrix,T* out,T* in,double shift,
                              const std::vector<Int>&,long) {
  mscg_apply_seed(matrix,out,in,shift,0);
}

template <class M, class F>
inline auto mscg_apply_precise(M* matrix, ComplexD* out, ComplexD* in, F&&, int)
    -> decltype(matrix->multi_precise(out, in), void()) {
  matrix->multi_precise(out, in);
}
template <class M, class F>
inline void mscg_apply_precise(M*, ComplexD* out, ComplexD* in, F&& fallback, long) {
  fallback(out, in);
}

template<class M,class T> inline auto mscg_apply_rhs(M* matrix,T* out,T* in,
    const std::vector<Int>& rhs,int)->decltype(matrix->multi(out,in,rhs),void()) {
  matrix->multi(out,in,rhs);
}
template<class M,class T> inline void mscg_apply_rhs(M* matrix,T* out,T* in,
    const std::vector<Int>&,long) {matrix->multi(out,in);}
template<class M,class F> inline auto mscg_apply_precise_rhs(M* matrix,ComplexD* out,ComplexD* in,
    const std::vector<Int>& rhs,F&&,int)->decltype(matrix->multi_precise(out,in,rhs),void()) {
  matrix->multi_precise(out,in,rhs);
}
template<class M,class F> inline void mscg_apply_precise_rhs(M* matrix,ComplexD* out,ComplexD* in,
    const std::vector<Int>&,F&& fallback,long) {mscg_apply_precise(matrix,out,in,std::forward<F>(fallback),0);}

// Staggered search vectors retain Krylov arithmetic independently of the
// solution accumulator. Generic layouts retain their established arithmetic.
template <class T, class U, class Layout, class Scalar>
qacc auto mscg_search_update_impl(T residual, T old, Scalar z, Scalar beta, int)
    -> decltype(Layout::krylov_arithmetic, T{}) {
  using Real = decltype(T{}.real());
  return Real(z) * residual + Real(beta) * old;
}
template <class T, class U, class Layout, class Scalar>
qacc T mscg_search_update_impl(T residual, T old, Scalar z, Scalar beta, long) {
  return T(z * U(residual) + beta * U(old));
}
template <class T, class U, class Layout, class Scalar>
qacc T mscg_search_update(T residual, T old, Scalar z, Scalar beta) {
  return mscg_search_update_impl<T, U, Layout>(residual, old, z, beta, 0);
}

template<class U> struct MSCGRow {
  U* first=nullptr;
  void* const* segments=nullptr;
  size_t segment_bytes=0;
  Int count=1;
  qacc MSCGRow()=default;
  qacc MSCGRow(U* pointer):first(pointer){}
  qacc U& operator[](Long i) const {
    if(count==1)return first[i];
    const size_t byte=size_t(i)*sizeof(U);
    return reinterpret_cast<U*>(static_cast<char*>(segments[byte/segment_bytes])+byte%segment_bytes)[0];
  }
  qacc MSCGRow offset(Long i) const {MSCGRow r=*this;r.first+=i;return r;}
};

template<class U,class V> inline std::vector<MSCGRow<U>> mscg_bind_rows(
    MCGBuffer<void*>& pointers,const std::vector<V*>& rows,Int segments,size_t bytes) {
  Qassert(segments>0&&rows.size()%segments==0);
  if(pointers.size()<rows.size())pointers.resize(rows.size());
  std::vector<void*> values(rows.begin(),rows.end());
#ifdef QLAT_USE_ACC
  Qassert(qacc_Memcpy(pointers.data(),values.data(),values.size()*sizeof(void*),qacc_MemcpyHostToDevice)==qacc_Success);
#else
  std::copy(values.begin(),values.end(),pointers.data());
#endif
  std::vector<MSCGRow<U>> result(rows.size()/segments);
  for(size_t h=0;h<result.size();++h){
    result[h].first=reinterpret_cast<U*>(rows[h*segments]);result[h].count=segments;
    result[h].segments=pointers.data()+h*segments;result[h].segment_bytes=bytes;
  }
  return result;
}

template <bool Borrowed, class U>
qacc MSCGRow<U> mscg_solution_row(const MSCGRow<U>* rows, Int shift, Int rhs, Int mrh, Long length) {
  return Borrowed?rows[Long(shift)*mrh+rhs]:rows[shift].offset(Long(rhs)*length);
}
#ifdef QLAT_USE_ACC
static __global__ void mscg_stage_mixed_outputs(const MSCGRow<ComplexF>* rows, ComplexF* scratch, Long length) {
  const Long i = Long(blockIdx.x) * blockDim.x + threadIdx.x, h = blockIdx.y;
  if (i < length) scratch[h * length + i] = rows[h][i];
}

template <class Layout>
__global__ void mscg_export_mixed_outputs(const MSCGRow<ComplexF>* rows, const ComplexF* scratch,
                                         Long length, Layout layout) {
  const Long i = Long(blockIdx.x) * blockDim.x + threadIdx.x, h = blockIdx.y;
  if (i >= length) return;
  const auto packed = rows[h];
  MSCGRow<ComplexD> output(reinterpret_cast<ComplexD*>(packed.first));
  output.segments = packed.segments; output.segment_bytes = packed.segment_bytes; output.count = packed.count;
  const Long site = i / 3, sites = length / 3;
  const Int color = Int(i % 3);
  output[layout.template public_index<ComplexD>(site, color, sites)] =
      ComplexD(scratch[h * length + layout.storage_index(site, color, sites)]);
}

template <bool Borrowed, class U>
__global__ void mscg_zero_solutions(const MSCGRow<U>* rows, Int mrh, Long length) {
  const Long i = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < length)
    mscg_solution_row<Borrowed>(rows, blockIdx.z, blockIdx.y, mrh, length)[i] = U(0);
}

template <class T, class U, bool Linear = false, class Layout, class Search>
__global__ void mscg_initialize_vectors(const U* b, T* r, T* p, Search searches, Int shifts, Long sites,
                                        Layout layout) {
  const Long element = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  if (element >= (Linear ? 3 * sites : sites))
    return;
  const Long base = Long(blockIdx.y) * sites * 3;
#pragma unroll
  for (Int color = 0; color < (Linear ? 1 : 3); ++color) {
    const Long it = base + (Linear ? element : layout.storage_index(element, color, sites));
    const T value = T(b[base + (Linear ? element : layout.template public_index<U>(element, color, sites))]);
    r[it] = value;
    p[it] = value;
    for (Int j = 1; j < shifts; ++j)
      searches[j][it] = value;
  }
}

template <class T, class U, bool Borrowed = false, bool Linear = false, class Layout>
__global__ void mscg_seed_vectors(U* x, T* p, const T* r, const double* c, Int mrh, Long sites,
                                  Layout layout, const MSCGRow<U>* rows = nullptr, const Int* rhs_indices = nullptr) {
  const Long element = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  if (element >= (Linear ? 3 * sites : sites))
    return;
  const Int h = rhs_indices ? rhs_indices[blockIdx.y] : blockIdx.y;
  const Long base = Long(h) * sites * 3;
  using Scalar = decltype(U{}.real());
  const Scalar alpha = Scalar(c[h]);
  const Scalar beta = Scalar(c[mrh + h]);
  const MSCGRow<U> xrow=Borrowed?rows[h]:MSCGRow<U>(x+base);
#pragma unroll
  for (Int color = 0; color < (Linear ? 1 : 3); ++color) {
    const Long it = base + (Linear ? element : layout.storage_index(element, color, sites));
    const Long id = Linear ? element : layout.template public_index<U>(element, color, sites);
    const U old = U(p[it]);
    xrow[id] += U(alpha * old);
    // The seed's residual coefficient is 1 while live and 0 on retirement.
    // Apply the final solution update above, but leave p zero for future calls.
    p[it] = c[2*mrh+h] == 0 ? T(0) :
      mscg_search_update<T, U, Layout>(r[it], p[it], Scalar(1), beta);
  }
}

template <int Batch, class T, class U, bool Borrowed = false, bool Linear = false, class Layout>
__global__ void mscg_shift_vectors(const MSCGRow<U>* solutions, const MSCGRow<T>* searches, const T* r, const double* c,
                                   Int shifts, Int mrh, Long sites, Layout layout) {
  using Scalar = decltype(U{}.real());
  const Long element = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  if (element >= (Linear ? 3 * sites : sites))
    return;
  const Int h = blockIdx.y, first = 1 + blockIdx.z * Batch;
  const Long base = Long(h) * sites * 3, S = Long(shifts) * mrh;
#pragma unroll
  for (Int color = 0; color < (Linear ? 1 : 3); ++color) {
    const Long it = base + (Linear ? element : layout.storage_index(element, color, sites));
    const Long id = Linear ? element : layout.template public_index<U>(element, color, sites);
    const U residual = U(r[it]);
#pragma unroll
    for (Int lane = 0; lane < Batch; ++lane) {
      const Int j = first + lane;
      if (j < shifts) {
        const Long v = 2 * mrh + Long(j) * mrh + h;
        const Scalar residual_coefficient = Scalar(c[v]);
        if (residual_coefficient != Scalar(0)) {
          const Scalar solution_coefficient = Scalar(c[v + S]);
          const Scalar search_coefficient = Scalar(c[v + 2 * S]);
          const U old = U(searches[j][it]);
          mscg_solution_row<Borrowed>(solutions, j, h, mrh, 3 * sites)[id] += U(solution_coefficient * old);
          searches[j][it] = mscg_search_update<T, U, Layout>(T(residual), searches[j][it],
                                                           residual_coefficient, search_coefficient);
        }
      }
    }
  }
}

#endif  // QLAT_USE_ACC

// The temporal coefficient history must use the arithmetic precision of the
// solution vectors.  In the all-single path, keeping this history in double
// silently promotes every shifted update to FP64. Mixed D/F solves use float
// history for float accumulation and double history for double accumulation.
template <class U> struct mscg_history_scalar;

template <> struct mscg_history_scalar<ComplexF> {
  using type = float;
};

template <> struct mscg_history_scalar<ComplexD> {
  using type = double;
};
template <class U> using mscg_history_scalar_t = typename mscg_history_scalar<U>::type;

#ifdef QLAT_USE_ACC
template <class U>
__global__ void mscg_convert_coeff_history(const double* src, mscg_history_scalar_t<U>* dst, Long n) {
  for (Long i = Long(blockIdx.x) * blockDim.x + threadIdx.x; i < n; i += Long(gridDim.x) * blockDim.x)
    dst[i] = mscg_history_scalar_t<U>(src[i]);
}

inline size_t mscg_coefficient_shared_bytes(Int steps, Int batch, size_t scalar_bytes) {
  const size_t row_bytes = 3 * batch * scalar_bytes;
  return steps > 0 && size_t(steps) <= (32 * 1024) / row_bytes ? size_t(steps) * row_bytes : 0;
}

template <int Batch, class Scalar>
__device__ inline void mscg_stage_shared_coefficients(Scalar* shared, const Scalar* history,
    Int steps, Long stride, Int first, Int rhs, Int mrh, Int shifts, Int mask) {
  const Long S = Long(shifts) * mrh;
  for (Long i = threadIdx.x; i < Long(steps) * 3 * Batch; i += blockDim.x) {
    const Int lane = i % Batch, kind = (i / Batch) % 3;
    const Long t = i / (3 * Batch), v = 2 * mrh + Long(first + lane) * mrh + rhs;
    shared[i] = first + lane < shifts && (mask & (1 << lane))
                    ? history[t * stride + v + kind * S] : Scalar(0);
  }
  __syncthreads();
}
// Window 0 consumes the runtime step count; 4/8/16 retain bounded specializations.
template <int Window, int Batch, class T, class U, bool Borrowed = false, bool Linear = false, class Layout>
__global__ void
mscg_shift_vectors_temporal(const MSCGRow<U>* solutions, const MSCGRow<T>* searches, const T* residual_history,
                            const mscg_history_scalar_t<U>* coefficient_history, Int steps, Int shifts,
                            Int mrh, Long sites, Long coeff_stride, Layout layout, bool shared_coefficients = false) {
  const Long element = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  const Int h = blockIdx.y, first = 1 + blockIdx.z * Batch;
  extern __shared__ double coefficient_shared[];
  auto* shared = reinterpret_cast<mscg_history_scalar_t<U>*>(coefficient_shared);
  if (shared_coefficients)
    mscg_stage_shared_coefficients<Batch>(shared, coefficient_history, steps, coeff_stride,
                                        first, h, mrh, shifts, (1 << Batch) - 1);
  if (element >= (Linear ? 3 * sites : sites))
    return;
  const Long L = 3 * sites, base = Long(h) * L, S = Long(shifts) * mrh;
  const Long coefficient_step = shared_coefficients ? Batch : S;
  for (Int color = 0; color < (Linear ? 1 : 3); ++color) {
    const Long it = base + (Linear ? element : layout.storage_index(element, color, sites));
    const Long id = Linear ? element : layout.template public_index<U>(element, color, sites);
    // Keep each shifted solution/search value live across the temporal window.
    // This changes the dominant mass-vector traffic from one read/write pair
    // per iteration to one load and one store per window.  The lane loop is
    // compile-time unrolled so these small arrays become registers rather than
    // dynamically indexed local memory.
    U x_reg[Batch];
    T p_reg[Batch];
#pragma unroll
    for (Int lane = 0; lane < Batch; ++lane) {
      const Int j = first + lane;
      if (j < shifts) {
        x_reg[lane] = mscg_solution_row<Borrowed>(solutions, j, h, mrh, L)[id];
        p_reg[lane] = searches[j][it];
      } else {
        x_reg[lane] = U(0.0);
        p_reg[lane] = T(0.0);
      }
    }
    for (Int t = 0; t < steps && (Window == 0 || t < Window); ++t) {
      const U residual = U(residual_history[Long(t) * L * mrh + it]);
      const auto* c = shared_coefficients ? shared + Long(t) * 3 * Batch
                                          : coefficient_history + Long(t) * coeff_stride;
#pragma unroll
      for (Int lane = 0; lane < Batch; ++lane) {
        const Int j = first + lane;
        if (j < shifts) {
          const Long v = shared_coefficients ? lane : 2 * mrh + Long(j) * mrh + h;
          if (c[v] != 0) {
            const U old = U(p_reg[lane]);
            x_reg[lane] += U(c[v + coefficient_step] * old);
            p_reg[lane] = mscg_search_update<T, U, Layout>(T(residual), p_reg[lane], c[v], c[v + 2 * coefficient_step]);
          }
        }
      }
    }
#pragma unroll
    for (Int lane = 0; lane < Batch; ++lane) {
      const Int j = first + lane;
      if (j < shifts) {
        mscg_solution_row<Borrowed>(solutions, j, h, mrh, L)[id] = x_reg[lane];
        searches[j][it] = p_reg[lane];
      }
    }
  }
}

// Sparse replay is used only after a lane/RHS becomes inactive. Test the
// coefficients before reading history: unused RHS slots are deliberately not
// copied. In particular, a retired lane never loads/stores its vectors again
// once its last pending update has been applied.
template <bool Temporal, int Batch, class T, class U, bool Borrowed = false, bool Linear = false, class Layout>
__global__ void mscg_shift_vectors_pending(
    const MSCGRow<U>* solutions, const MSCGRow<T>* searches, const T* residuals,
    const mscg_history_scalar_t<U>* history, const double* coefficients,
    const MSCGShiftWork* work, Int shifts, Int mrh, Long sites, Long stride, Layout layout,
    bool shared_coefficients = false) {
  const Long element = Long(blockIdx.x) * blockDim.x + threadIdx.x;
  const auto entry = work[blockIdx.y];
  using Scalar = mscg_history_scalar_t<U>;
  extern __shared__ double coefficient_shared[];
  auto* shared = reinterpret_cast<Scalar*>(coefficient_shared);
  if (Temporal && shared_coefficients)
    mscg_stage_shared_coefficients<Batch>(shared, history, entry.steps, stride,
                                        entry.first, entry.rhs, mrh, shifts, entry.mask);
  if (element >= (Linear ? 3 * sites : sites))
    return;
  const Int h = entry.rhs, first = entry.first;
  const Long L = 3 * sites, base = Long(h) * L, S = Long(shifts) * mrh;
  const Long coefficient_step = shared_coefficients ? Batch : S;
  for (Int color = 0; color < (Linear ? 1 : 3); ++color) {
    const Long it = base + (Linear ? element : layout.storage_index(element, color, sites));
    const Long id = Linear ? element : layout.template public_index<U>(element, color, sites);
    U x_reg[Batch];
    T p_reg[Batch];
#pragma unroll
    for (Int lane = 0; lane < Batch; ++lane) {
      x_reg[lane] = U(0.0);
      p_reg[lane] = T(0.0);
      if (entry.mask & (1 << lane)) {
        x_reg[lane] = mscg_solution_row<Borrowed>(solutions, first + lane, h, mrh, L)[id];
        p_reg[lane] = searches[first + lane][it];
      }
    }
    for (Int t = 0; t < entry.steps; ++t) {
      Scalar a[Batch], b[Batch], beta[Batch];
      bool needed = false;
#pragma unroll
      for (Int lane = 0; lane < Batch; ++lane) {
        a[lane] = 0;
        if (entry.mask & (1 << lane)) {
          if (Temporal) {
            const Long v = shared_coefficients ? lane : 2 * mrh + Long(first + lane) * mrh + h;
            const auto* c = shared_coefficients ? shared + Long(t) * 3 * Batch : history + Long(t) * stride;
            a[lane] = c[v];
            b[lane] = c[v + coefficient_step];
            beta[lane] = c[v + 2 * coefficient_step];
          } else {
            const Long v = 2 * mrh + Long(first + lane) * mrh + h;
            a[lane] = Scalar(coefficients[v]);
            b[lane] = Scalar(coefficients[v + S]);
            beta[lane] = Scalar(coefficients[v + 2 * S]);
          }
          needed = needed || a[lane] != Scalar(0);
        }
      }
      if (!needed)
        continue;
      const U residual = U(residuals[(Temporal ? Long(t) * L * mrh : 0) + it]);
#pragma unroll
      for (Int lane = 0; lane < Batch; ++lane) {
        if (a[lane] != Scalar(0)) {
          const U old = U(p_reg[lane]);
          x_reg[lane] += U(b[lane] * old);
          p_reg[lane] = mscg_search_update<T, U, Layout>(T(residual), p_reg[lane], a[lane], beta[lane]);
        }
      }
    }
#pragma unroll
    for (Int lane = 0; lane < Batch; ++lane) {
      if (entry.mask & (1 << lane)) {
        mscg_solution_row<Borrowed>(solutions, first + lane, h, mrh, L)[id] = x_reg[lane];
        searches[first + lane][it] = p_reg[lane];
      }
    }
  }
}

#endif

// Cached solver workspace
struct MSCGKey {
  Geometry geo;
  Int shifts, mrh;
  bool borrowed = false;
  const void *owner = nullptr;
};

inline bool operator<(const MSCGKey& a, const MSCGKey& b) {
  if (a.owner != b.owner)
    return std::less<const void *>{}(a.owner, b.owner);
  if (Compare_geo_less(a.geo, b.geo))
    return true;
  if (Compare_geo_less(b.geo, a.geo))
    return false;
  if (!a.owner && a.shifts != b.shifts)
    return a.shifts < b.shifts;
  if (!a.owner && a.mrh != b.mrh)
    return a.mrh < b.mrh;
  return a.borrowed < b.borrowed;
}

template <class T, class U = ComplexD> struct mscg_workspace {
  MCGBuffer<U> source;
  MCGBuffer<T> r;
  std::vector<MCGBuffer<U>> xs;
  std::vector<MCGBuffer<T>> ps;
  std::vector<MSCGRow<U>> solution_rows;
  MCGBuffer<void*> input_segment_ptrs, output_segment_ptrs;
  MCGBuffer<double> coefficients;
  MCGBuffer<MSCGRow<U>> solution_ptrs;
  MCGBuffer<MSCGRow<T>> search_ptrs;
  std::vector<MSCGRow<T>> search_rows;
  MCGBuffer<void*> search_segment_ptrs;
  MCGBuffer<Int> seed_rhs_indices;
  std::vector<Int> seed_rhs;
  MCGBuffer<T> residual_history;
  MCGBuffer<mscg_history_scalar_t<U>> coefficient_history;
  MCGBuffer<MSCGShiftWork> pending_work;
  std::vector<MSCGShiftWork> window_work, replay_work;
  std::vector<char> history_rhs;
  MCGBuffer<ComplexD> refine_r, refine_p, refine_ap;
  MCGBuffer<ComplexD> public_source;
  MSCGReduction reduction;
  MSCGTypedReduction<double> color_reduction;
  MSCGTypedReduction<RealDD> dd_reduction;
  MSCGPairedReduction<double> cg_reduction;
  MSCGPairedReduction<RealDD> cg_dd_reduction;
  Long resize_changes = 0;
  bool borrowed_solutions = false;
  Int active_shifts = 0, active_rhs = 0;
  Long active_length = 0;

  struct ReductionScope {
    mscg_workspace& w;
    MPI_Comm previous;
    ReductionScope(mscg_workspace& workspace, MPI_Comm comm) : w(workspace), previous(w.reduction.reduction_comm) {
      bind(comm);
    }
    void bind(MPI_Comm comm) {
      w.reduction.reduction_comm = w.color_reduction.reduction_comm = w.dd_reduction.reduction_comm =
        w.cg_reduction.reduction_comm = w.cg_dd_reduction.reduction_comm = comm;
    }
    ~ReductionScope() { bind(previous); }
  };

  template <class V>
  const double* source_norm(const V* source, Long length, Int rhs) {
    const Long before = reduction.allocations;
    const double* norms = reduction.source_norm(source, length, rhs);
    resize_changes += reduction.allocations - before;
    return norms;
  }

  void resize(Int shifts, Long n, Int mrh, Int temporal_batch = 1, bool borrowed = false) {
    borrowed_solutions = borrowed;
    auto resize_one = [&](auto &v, Long size) {
      if (v.size() < size_t(size)) {
        v.resize(size);
        ++resize_changes;
      }
    };
    resize_one(seed_rhs_indices,mrh);
    seed_rhs.reserve(mrh);
    resize_one(source, n);
    resize_one(r, n);
    const Long before_vectors = resize_changes;
    const Long table_size = borrowed ? Long(shifts) * mrh : shifts;
    if (xs.size() < size_t(shifts))
      xs.resize(shifts);
    if (ps.size() < size_t(shifts))
      ps.resize(shifts);
    for (Int j = 0; j < shifts; ++j) {
      if (!borrowed)
        resize_one(xs[j], n);
      if (j)
        resize_one(ps[j], n);
    }
    resize_one(solution_ptrs, table_size);
    resize_one(search_ptrs, shifts);
    if (active_shifts != shifts || active_rhs != mrh || active_length != n ||
        before_vectors != resize_changes) { // Refresh active views without allocating device storage.
      std::vector<MSCGRow<U>> xp(table_size);
      std::vector<MSCGRow<T>> pp(shifts);
      for (Int j = 0; j < shifts; ++j) {
        if (!borrowed)
          xp[j] = xs[j].data();
        if (j)
          pp[j] = ps[j].data();
      }
#ifdef QLAT_USE_ACC
      Qassert(qacc_Memcpy(solution_ptrs.data(), xp.data(), table_size * sizeof(MSCGRow<U>), qacc_MemcpyHostToDevice) ==
              qacc_Success);
      Qassert(qacc_Memcpy(search_ptrs.data(), pp.data(), shifts * sizeof(MSCGRow<T>), qacc_MemcpyHostToDevice) ==
              qacc_Success);
#else
      std::copy(xp.begin(), xp.end(), solution_ptrs.data());
      std::copy(pp.begin(), pp.end(), search_ptrs.data());
#endif
      search_rows=pp;
    }
    active_shifts = shifts;
    active_rhs = mrh;
    active_length = n;
    resize_one(coefficients, 2 * mrh + 3 * shifts * mrh);
    // Maximum grouping is one shift per entry. Retain these small scheduling
    // buffers when a caller changes the grouping or temporal window.
    const Long work_size = Long(shifts - 1) * mrh;
    if (pending_work.size() < work_size)
      resize_one(pending_work, work_size);
    window_work.reserve(work_size);
    replay_work.reserve(work_size);
    history_rhs.resize(mrh);
    // Batch 1 and single-shift solves never use temporal histories. Grow only
    // when needed, so switching windows cannot shrink and reallocate a cache
    // entry on every call. History indexing uses the current solve's stride.
    if (shifts > 1 && temporal_batch > 1) {
      const Long residual_size = Long(temporal_batch) * n;
      const Long coefficient_size = Long(temporal_batch) * (2 * mrh + 3 * shifts * mrh);
      if (residual_history.size() < residual_size)
        resize_one(residual_history, residual_size);
      if (coefficient_history.size() < coefficient_size)
        resize_one(coefficient_history, coefficient_size);
    }
    const Long before = reduction.allocations;
    reduction.resize(n / mrh, mrh);
    resize_changes += reduction.allocations - before;

  }

  void prepare_refinement(Long n) {
    for (auto* v : {&refine_r, &refine_p, &refine_ap})
      if (v->size() < size_t(n)) {
        v->resize(n);
        ++resize_changes;
      }
    MCG_TEST_NAME(refine_r,"workspace.refine_r");
    MCG_TEST_NAME(refine_p,"workspace.refine_p");
    MCG_TEST_NAME(refine_ap,"workspace.refine_ap");
  }
};

// Call-specific output pointers must never survive in a cached workspace.
// Normal release stays asynchronous; finish() completes it before returning.
template <class T, class U> class MSCGSolutionRows {
  mscg_workspace<T, U>& w;
  bool active = true;

public:
  template <class V>
  MSCGSolutionRows(mscg_workspace<T, U>& workspace, const std::vector<V*>& rows,
                   Int segments=1,size_t bytes=0) : w(workspace) {

    w.solution_rows=mscg_bind_rows<U>(w.output_segment_ptrs,rows,segments,bytes);
#ifdef QLAT_USE_ACC
    Qassert(qacc_MemcpyAsync(w.solution_ptrs.data(),w.solution_rows.data(),w.solution_rows.size()*sizeof(MSCGRow<U>),
      qacc_MemcpyHostToDevice)==qacc_Success);
#else
    std::copy(w.solution_rows.begin(),w.solution_rows.end(),w.solution_ptrs.data());
#endif
  }

  void release() {
    if (!active) return;

#ifdef QLAT_USE_ACC
    Qassert(qacc_MemsetAsync(w.solution_ptrs.data(), 0, w.solution_rows.size() * sizeof(MSCGRow<U>)) == qacc_Success);
#else
    std::fill(w.solution_ptrs.data(), w.solution_ptrs.data() + w.solution_rows.size(), MSCGRow<U>{});
#endif
    w.solution_rows.clear();
#ifdef QLAT_USE_ACC
    Qassert(qacc_MemsetAsync(w.input_segment_ptrs.data(),0,w.input_segment_ptrs.size()*sizeof(void*))==qacc_Success);
    Qassert(qacc_MemsetAsync(w.output_segment_ptrs.data(),0,w.output_segment_ptrs.size()*sizeof(void*))==qacc_Success);
#endif
    active = false;
  }

  ~MSCGSolutionRows() {
    if (active) {
      release();
      // Exception cleanup must also complete use of caller-owned buffers.
      qacc_barrier(dummy);
    }
  }
};

template <class T, class U = ComplexD>
inline Cache<MSCGKey, std::shared_ptr<mscg_workspace<T, U>>>& get_mscg_cache() {
  static Cache<MSCGKey, std::shared_ptr<mscg_workspace<T, U>>> cache("MSCGWorkspace", 8);
  return cache;
}

// Inverter-owned raw workspaces have an explicit cleanup lifetime.  Keep them
// separate from the generic shape LRU so unrelated calls cannot evict warmed
// application storage. The array separates borrowed and owned solution modes.
template <class T, class U = ComplexD>
inline auto& get_owned_mscg_cache() {
  static std::map<const void*, std::array<std::shared_ptr<mscg_workspace<T, U>>, 2>> cache;
  return cache;
}

template <class T, class U = ComplexD>
inline std::shared_ptr<mscg_workspace<T, U>> find_mscg_workspace(const MSCGKey& key) {
  if (key.owner) {
    auto& cache = get_owned_mscg_cache<T, U>();
    const auto it = cache.find(key.owner);
    return it == cache.end() ? nullptr : it->second[size_t(key.borrowed)];
  }
  auto& cache = get_mscg_cache<T, U>();
  return cache.has(key) ? cache[key] : nullptr;
}

// Resolve before allocating histories. A single shift has no replay work.
inline Int resolve_mscg_temporal_batch(Int requested, size_t shifts) {
  if (requested < 0)
    throw std::invalid_argument("temporal_batch must be 0 (automatic) or positive");
  if (shifts == 0 || shifts > size_t(std::numeric_limits<Int>::max()))
    throw std::invalid_argument("shift count must be positive and fit Int");
#ifndef QLAT_USE_ACC
  if (requested > 1)
    throw std::invalid_argument("host-only MCG supports temporal_batch 0 or 1");
  return 1;
#else
  if (shifts == 1)
    return 1;
  return requested > 0 ? requested : std::max<Int>(1, Int((shifts - 1) / 2));
#endif
}

template <class T, class U = ComplexD>
inline std::shared_ptr<mscg_workspace<T, U>>
get_mscg_workspace(const Geometry &geo, Int shifts, Int mrh, Long n, Int temporal_batch = 1,
                   bool borrowed = false, const void *owner = nullptr) {
  MSCGKey key{geo, shifts, mrh, borrowed, owner};

  auto w = find_mscg_workspace<T, U>(key);
  if (!w) {
    w = std::make_shared<mscg_workspace<T, U>>();
    if (owner) get_owned_mscg_cache<T, U>()[owner][size_t(borrowed)] = w;
    else get_mscg_cache<T, U>()[key] = w;
  }
  w->resize(shifts, n, mrh, temporal_batch, borrowed);
  return w;
}

template <class U>
inline void copy_coefficient_history(double* out, const double* in, Long n) {
  cpy_GPU(out, in, n, 1, 1, QFALSE);
}
template <class U>
inline void copy_coefficient_history(float* out, const double* in, Long n) {
#ifdef QLAT_USE_ACC
  mscg_convert_coeff_history<U><<<(n + 127) / 128, 128>>>(in, out, n);
  Qassert(qacc_GetLastError() == qacc_Success);
#else
  for (Long i = 0; i < n; ++i) out[i] = float(in[i]);
#endif
}

// multi/multi_precise are massless; shifts are absolute 4*m*m. An optional
// multi_seed folds the lowest shift into the operator. Independent scalar
// recurrences per RHS. Cache entries are not safe for concurrent solves.
// Multishift recurrence and optional true-residual/refinement pass
template <class M, class Tv> struct multi_shift_cg {
  using T = typename std::remove_pointer<decltype(std::declval<M>().buf[0].data())>::type;
  using Real = typename std::conditional<sizeof(T) == sizeof(ComplexD), double, float>::type;
  M* mat;
  Int iterations = 0, refine_iterations = 0, multi_count = 0;
  Long reduction_count = 0, seed_update_count = 0, shifted_update_count = 0;
  Long residual_check_count = 0, result_copy_count = 0, workspace_resize_changes = 0;
  double modeled_vector_flops = 0;
  double retirement_epsilon = 0;
  std::vector<double> true_residual, iterative_residual;
  std::vector<Int> shift_iterations;
  MSCGStoppingDiagnostics stopping;

  explicit multi_shift_cg(M& m) : mat(&m) {}

  Int internal_qacc_threads(const MSCGOptions& options) const {
    return sizeof(T) == sizeof(ComplexD) ? options.qacc_threads_double : options.qacc_threads_single;
  }

  // Raw outputs are the solution storage, including independently allocated RHS rows.
  template <class U>
  void call_raw(const std::vector<U*>& res, const std::vector<U*>& src, const std::vector<double>& shifts,
                double tolerance, Int maxiter, const MSCGOptions& options = {}) {
    Qassert(!src.empty() && res.size() == src.size() * shifts.size());
    MSCGOptions opt = options;
    opt.temporal_batch = resolve_mscg_temporal_batch(options.temporal_batch, shifts.size());
    const Int rhs=Int(src.size())/opt.storage_segments;
    mat->set_mrh(rhs);
    const Long N = mat->get_vsize(), L = N / rhs;
    MSCGKey key{mscg_workspace_geometry(mat, 0), Int(shifts.size()), rhs, true, opt.workspace_owner};
    const auto previous = find_mscg_workspace<T, U>(key);
    const Long before = previous ? previous->resize_changes : 0;
    auto ws = get_mscg_workspace<T, U>(mscg_workspace_geometry(mat, 0), shifts.size(), rhs, N, opt.temporal_batch,
                                       true, opt.workspace_owner);
    auto& w = *ws;
    typename std::remove_reference<decltype(w)>::type::ReductionScope reduction_scope(w, opt.reduction_comm);
    const auto input=mscg_bind_rows<U>(w.input_segment_ptrs,src,opt.storage_segments,opt.storage_segment_bytes);
    {
        TIMERB("mcg input conversion");
      ScopedQaccNumThreads threads(internal_qacc_threads(options));
      for (Int h = 0; h < rhs; ++h) {
        const auto s = input[h];
        U* b = w.source.data() + h * L;
        qGPU_for(i, L, 1, { b[i] = s[i]; });
      }
    }
    MSCGSolutionRows<T, U> rows(w, res,opt.storage_segments,opt.storage_segment_bytes);
    solve<true>(w, shifts, tolerance, maxiter, rhs, opt);
    rows.release();
    workspace_resize_changes = w.resize_changes - before;
    finish(w, opt);
  }


  // Separate split solutions and caller-owned working vectors. Caller rows
  // supply shifted search directions; internal ps storage supplies solutions.
  // Ordinary call_raw continues to write solutions directly into caller res.
  template<class Acc,class Public>
  void call_split(const std::vector<Public*>& work,const std::vector<Acc*>& outputs,
      const std::vector<double>& shifts,double tolerance,Int maxiter,const MSCGOptions& options) {
    const Int rhs=outputs.size()/shifts.size();mat->set_mrh(rhs);
    const Long N=mat->get_vsize();
    auto ws=get_mscg_workspace<T,Acc>(mscg_workspace_geometry(mat,0),shifts.size(),rhs,N,
      resolve_mscg_temporal_batch(options.temporal_batch,shifts.size()),true,options.workspace_owner);
    auto& w=*ws;typename mscg_workspace<T,Acc>::ReductionScope reduction(w,options.reduction_comm);
    std::vector<MSCGRow<T>> original(shifts.size());
    for(size_t j=1;j<shifts.size();++j)original[j]=w.ps[j].data();
    // Each caller row contributes its first parent-row worth of T elements.
    std::vector<T*> searches;for(auto p:work)searches.push_back(reinterpret_cast<T*>(p));
    w.search_rows=mscg_bind_rows<T>(w.search_segment_ptrs,searches,work.size()/shifts.size(),
      size_t(N)*sizeof(T)/(work.size()/shifts.size()));
    // A contiguous public mass block can hold all working T values densely,
    // including float searches in double outputs. Only separate rows need the
    // segmented view; gather later writes the final public row positions.
    const size_t parent_rhs=work.size()/shifts.size(),parent_length=N/parent_rhs;
    for(size_t j=0;j<shifts.size();++j) {
      bool contiguous=true;
      for(size_t h=1;h<parent_rhs;++h)
        contiguous=contiguous&&work[j*parent_rhs+h]==work[j*parent_rhs]+h*parent_length;
      if(contiguous)w.search_rows[j]=reinterpret_cast<T*>(work[j*parent_rhs]);
    }
    struct Restore {
      mscg_workspace<T,Acc>& w;
      const std::vector<MSCGRow<T>>& original;
      void upload() const {
#ifdef QLAT_USE_ACC
        qacc_Errchk(qacc_Memcpy(w.search_ptrs.data(), w.search_rows.data(),
                              w.search_rows.size()*sizeof(MSCGRow<T>), qacc_MemcpyHostToDevice));
#else
        std::copy(w.search_rows.begin(), w.search_rows.end(), w.search_ptrs.data());
#endif
      }
      ~Restore() {
        w.search_rows = original;
        upload();
#ifdef QLAT_USE_ACC
        if (w.search_segment_ptrs.size())
          qacc_Errchk(qacc_Memset(w.search_segment_ptrs.data(), 0, w.search_segment_ptrs.size()*sizeof(void*)));
#else
        if (w.search_segment_ptrs.size())
          std::fill_n(w.search_segment_ptrs.data(), w.search_segment_ptrs.size(), nullptr);
#endif
      }
    } restore{w,original};
    restore.upload();
    MSCGSolutionRows<T,Acc> rows(w,outputs);
    MSCGOptions opt=options;opt.temporal_batch=resolve_mscg_temporal_batch(options.temporal_batch,shifts.size());
    // Observe and refine the exported double solution for packed float output.
    constexpr bool packed_float = std::is_same<Acc, ComplexF>::value &&
                                  std::is_same<Public, ComplexD>::value;
    solve<true, packed_float>(w,shifts,tolerance,maxiter,rhs,opt);
    rows.release();finish(w,opt);
  }

  // Split D/F: public double allocations hold segmented float solutions;
  // ps and the matrix seed buffer remain the ordinary internal searches.
  template<class Public>
  void call_split_float_outputs(const std::vector<Public*>& outputs,Int parts,
      const std::vector<double>& shifts,double tolerance,Int maxiter,const MSCGOptions& options) {
    static_assert(std::is_same<T,ComplexF>::value,"float split outputs require float Krylov storage");
    const Int rhs=outputs.size()/shifts.size()/parts;mat->set_mrh(rhs);
    const Long N=mat->get_vsize();
    auto ws=get_mscg_workspace<T,ComplexF>(mscg_workspace_geometry(mat,0),shifts.size(),rhs,N,
      options.temporal_batch,true,options.workspace_owner);
    auto& w=*ws;typename mscg_workspace<T,ComplexF>::ReductionScope reduction(w,options.reduction_comm);
    MSCGSolutionRows<T,ComplexF> rows(w,outputs,parts,size_t(N/rhs/parts)*sizeof(ComplexF));
    solve<true,true>(w,shifts,tolerance,maxiter,rhs,options);
    rows.release();finish(w,options);
  }

  // Observe/refine exported doubles on the restored parent layout. Reuse the
  // same workspace and existing refinement implementation; no double outputs.
  void check_parent_double(const std::vector<ComplexD*>& outputs,const std::vector<ComplexD*>& sources,
      const std::vector<double>& shifts,double tolerance,Int maxiter,const MSCGOptions& options) {
    static_assert(std::is_same<T,ComplexF>::value,"parent double checks follow float accumulation");
    const Int rhs=sources.size();mat->set_mrh(rhs);
    const Long N=mat->get_vsize(),L=N/rhs;
    auto ws=get_mscg_workspace<T,ComplexF>(mscg_workspace_geometry(mat,0),shifts.size(),rhs,N,
      1,true,options.workspace_owner);
    auto& w=*ws;typename mscg_workspace<T,ComplexF>::ReductionScope reduction(w,options.reduction_comm);
    if(w.public_source.size()<size_t(N)){w.public_source.resize(N);++w.resize_changes;}
    for(Int h=0;h<rhs;++h) {
      const ComplexD* input=sources[h];ComplexD* output=w.public_source.data()+Long(h)*L;
      qGPU_for(i,L,1,{output[i]=input[i];});
    }
    true_residual.assign(shifts.size()*rhs,std::numeric_limits<double>::quiet_NaN());
    struct ClearBindings {
      mscg_workspace<T,ComplexF>& w;
      ~ClearBindings(){
        if(w.output_segment_ptrs.size())qacc_Errchk(qacc_MemsetAsync(w.output_segment_ptrs.data(),0,w.output_segment_ptrs.size()*sizeof(void*)));
        qacc_barrier(dummy);
      }
    } clear{w};
    check_exported_double(w,outputs,shifts,tolerance,maxiter,rhs,options);
  }

  // Float solutions borrow the first sizeof(ComplexF)*L bytes of each double
  // result. RHS pointers need not be contiguous. No result-sized allocation is
  // made; the dead residual vector stages one mass before widening its output.
  void call_raw_mixed(const std::vector<ComplexD*>& res, const std::vector<ComplexD*>& src,
                      const std::vector<double>& shifts, double tolerance, Int maxiter,
                      const MSCGOptions& options) {
    static_assert(std::is_same<T, ComplexF>::value, "Unsupported solver precision");
    Qassert(!src.empty() && res.size() == src.size() * shifts.size());
    MSCGOptions opt = options;
    opt.temporal_batch = resolve_mscg_temporal_batch(opt.temporal_batch, shifts.size());
    const Int rhs=Int(src.size())/opt.storage_segments;
    mat->set_mrh(rhs);

    const Long N = mat->get_vsize(), L = N / rhs, sites = L / 3;
    MSCGKey key{mscg_workspace_geometry(mat, 0), Int(shifts.size()), rhs, true, opt.workspace_owner};
    const auto previous = find_mscg_workspace<T, ComplexF>(key);
    const Long before = previous ? previous->resize_changes : 0;
    auto ws = get_mscg_workspace<T, ComplexF>(mscg_workspace_geometry(mat, 0), shifts.size(), rhs, N, opt.temporal_batch,
                                              true, opt.workspace_owner);
    auto& w = *ws;
    typename std::remove_reference<decltype(w)>::type::ReductionScope reduction_scope(w, opt.reduction_comm);
    const auto layout = mat->vector_layout(opt.generic_vector_layout);
    const bool check = opt.compute_true_res.value_or(false) || opt.refine_tolerance > 0;
    if (check && w.public_source.size() < size_t(N)) {
      w.public_source.resize(N);
      ++w.resize_changes;
    }
    MCG_TEST_NAME(w.public_source,"workspace.public_source");
    const auto source_rows=mscg_bind_rows<ComplexD>(w.input_segment_ptrs,src,opt.storage_segments,opt.storage_segment_bytes);
    const auto output_rows=mscg_bind_rows<ComplexD>(w.output_segment_ptrs,res,opt.storage_segments,opt.storage_segment_bytes);
    {
        TIMERB("mcg input conversion");
      ScopedQaccNumThreads threads(opt.qacc_threads_single);
      for (Int h = 0; h < rhs; ++h) {
        const auto input = source_rows[h];
        ComplexF* b = w.source.data() + Long(h) * L;
        qGPU_for(i, L, 1, {
          const Long site = i / 3;
          const Int color = Int(i % 3);
          b[layout.storage_index(site, color, sites)] =
              ComplexF(input[layout.template public_index<ComplexD>(site, color, sites)]);
        });
        if (check) {
          ComplexD* saved = w.public_source.data() + Long(h) * L;
          qGPU_for(i, L, 1, {
            const Long site = i / 3;
            const Int color = Int(i % 3);
            const Long id = layout.template public_index<ComplexD>(site, color, sites);
            saved[id] = input[id];
          });
        }
      }
    }
    MSCGSolutionRows<T, ComplexF> rows(w, res,opt.storage_segments,opt.storage_segment_bytes);
    solve<true, true>(w, shifts, tolerance, maxiter, rhs, opt);
    {
        TIMERB("mcg output conversion");
#ifdef QLAT_USE_ACC
      const dim3 grid((L + opt.qacc_threads_single - 1) / opt.qacc_threads_single, rhs);
      for (size_t j = 0; j < shifts.size(); ++j) {
        const auto* packed = w.solution_ptrs.data() + j * rhs;
        mscg_stage_mixed_outputs<<<grid, opt.qacc_threads_single>>>(packed, w.r.data(), L);
        Qassert(qacc_GetLastError() == qacc_Success);
        mscg_export_mixed_outputs<<<grid, opt.qacc_threads_single>>>(packed, w.r.data(), L, layout);
        Qassert(qacc_GetLastError() == qacc_Success);
        result_copy_count += rhs;
      }
      qacc_barrier(dummy);
#else
      ScopedQaccNumThreads threads(opt.qacc_threads_single);
      for (size_t j = 0; j < shifts.size(); ++j) {
        for (Int h = 0; h < rhs; ++h) {
          const auto packed = w.solution_rows[j * rhs + h];
          ComplexF* scratch = w.r.data() + Long(h) * L;
          qGPU_for(i, L, 1, { scratch[i] = packed[i]; });
        }
        for (Int h = 0; h < rhs; ++h) {
          const ComplexF* scratch = w.r.data() + Long(h) * L;
          const auto output = output_rows[j * rhs + h];
          qGPU_for(i, L, 1, {
            const Long site = i / 3;
            const Int color = Int(i % 3);
            output[layout.template public_index<ComplexD>(site, color, sites)] =
                ComplexD(scratch[layout.storage_index(site, color, sites)]);
          });
          ++result_copy_count;
        }
      }
#endif
    }

    if (check)
      check_exported_double(w, res, shifts, tolerance, maxiter, rhs, opt);
    rows.release();
    workspace_resize_changes = w.resize_changes - before;
    finish(w, opt);
  }

  // Public-double observation/internal correction after a borrowed float solve.
  // The original source is saved only when this optional work is requested.
  void check_exported_double(mscg_workspace<T, ComplexF>& w, const std::vector<ComplexD*>& res,
                             const std::vector<double>& shifts, double tolerance, Int maxiter,
                             Int rhs, const MSCGOptions& opt) {
    const Long N = mat->get_vsize(), L = N / rhs;
    const auto output_rows=mscg_bind_rows<ComplexD>(w.output_segment_ptrs,res,opt.storage_segments,opt.storage_segment_bytes);
    w.prepare_refinement(N);
    auto* b = w.public_source.data();
    auto* r = w.refine_r.data();
    auto* p = w.refine_p.data();
    auto* ap = w.refine_ap.data();
    const auto layout = mat->vector_layout(opt.generic_vector_layout);
    const auto config = get_mscg_reduction_config();
    auto dot = [&](const ComplexD* a, const ComplexD* c,const MSCGActiveRHS& active=MSCGActiveRHS{},
                   bool source_norm = false) {
      const double* values = config.precision ? w.dd_reduction.dot(a, c, L, rhs, config.color_sum, layout, true,active)
                             : config.color_sum ? w.color_reduction.dot(a, c, L, rhs, true, layout, true,active)
                             : source_norm ? w.source_norm(a, L, rhs)
                                           : w.reduction.dot(a, c, L, rhs,active);
      ++reduction_count;
      modeled_vector_flops += 4.0 * L*active.size(rhs);
      return std::vector<double>(values, values + rhs);
    };
    auto precise = [&](const std::vector<Int>* selected=nullptr) {
      if(selected)mscg_apply_precise_rhs(mat,ap,p,*selected,[&](ComplexD* out,ComplexD* in){mat->multi_precise(out,in);},0);
      else mat->multi_precise(ap,p);
      ++multi_count;
    };
    const auto b2 = dot(b, b, {}, true);
    const Int limit = opt.refine_maxiter >= 0 ? opt.refine_maxiter : maxiter;
    ScopedQaccNumThreads threads(opt.qacc_threads_double);
    {
        TIMERB("mcg public checks refinement");
      for (size_t j = 0; j < shifts.size(); ++j) {
        const double sigma = shifts[j];
        Int used = 0, stagnant = 0;
        double previous = std::numeric_limits<double>::infinity();
        while (true) {
          for (Int h = 0; h < rhs; ++h) {
            const auto output = output_rows[j * rhs + h];
            ComplexD* ph = p + Long(h) * L;
            qGPU_for(i, L, 1, { ph[i] = output[i]; });
          }
          precise();
          qGPU_for(i, N, 1, { r[i] = b[i] - ap[i] - sigma * p[i]; p[i] = r[i]; });
          modeled_vector_flops += 6.0 * N;
          auto rr = dot(r, r);
          std::vector<char> done(rhs);
          bool all = true;
          const double target = opt.refine_tolerance > 0 ? std::min(tolerance, opt.refine_tolerance) : tolerance;
          for (Int h = 0; h < rhs; ++h) {
            const double residual = b2[h] == 0 ? std::sqrt(rr[h]) : std::sqrt(rr[h] / b2[h]);
            true_residual[j * rhs + h] = residual;
            ++residual_check_count;
            done[h] = b2[h] == 0 || residual <= target;
            all = all && done[h];
            if (done[h]) {
              ComplexD* ph = p + Long(h) * L;
              qGPU_for(i, L, 1, { ph[i] = 0.0; });
            }
          }
          double worst = 0;
          for (Int h = 0; h < rhs; ++h)
            worst = std::max(worst, true_residual[j * rhs + h]);
          stagnant = worst >= previous * 0.999 ? stagnant + 1 : 0;
          previous = worst;
          if (opt.refine_tolerance <= 0 || all || used >= limit || stagnant >= 2)
            break;
          for (Int pass = 0; pass < 32 && used < limit; ++pass) {
            const auto selected=select_active_rhs(w,done);if(!selected.count)break;
            const Int* ids=selected.indices(rhs);
            precise(&w.seed_rhs);
            qGPU_for(i,L*selected.count,1,{const Long h=ids?ids[i/L]:i/L,index=h*L+i%L;
              mscg_trace_rhs_work(MSCGRHSWork::shift,h);ap[index]+=sigma*p[index];});
            modeled_vector_flops+=4.0*L*selected.count;
            auto pap = dot(p, ap,selected);
            bool breakdown = false;
            for (Int h = 0; h < rhs; ++h)
              if (!done[h]) {
                if (!(pap[h] > 0 && std::isfinite(pap[h]))) {
                  breakdown = true;
                  break;
                }
                const double alpha = rr[h] / pap[h];
                const auto xh = output_rows[j * rhs + h];
                ComplexD *rh = r + Long(h) * L, *ph = p + Long(h) * L, *ah = ap + Long(h) * L;
                qGPU_for(i,L,1,{mscg_trace_rhs_work(MSCGRHSWork::correction,h);xh[i]+=alpha*ph[i];rh[i]-=alpha*ah[i];});
                modeled_vector_flops += 8.0 * L;
              }
            if (breakdown) {
              used = limit;
              break;
            }
            auto rn = dot(r, r,selected);
            bool finished = true;
            for (Int h = 0; h < rhs; ++h)
              if (!done[h]) {
                const double beta = rn[h] / rr[h];
                done[h] = rn[h] <= target * target * b2[h];
                finished = finished && done[h];
                const double keep = done[h] ? 0.0 : 1.0;
                ComplexD *rh = r + Long(h) * L, *ph = p + Long(h) * L;
                qGPU_for(i, L, 1, { ph[i] = keep * (rh[i] + beta * ph[i]); });
                modeled_vector_flops += 6.0 * L;
              }
            rr = rn;
            ++used;
            ++refine_iterations;
            if (finished)
              break;
          }
        }
      }
    }

  }

  // Retain the vector_cs entry point; its source/results now follow double I/O.
  void call(std::vector<Tv>& x, Tv& src, const std::vector<double>& shifts, double tolerance, Int maxiter,
            Int ir = 0, Int is = 0, Int mrh = 1, double refine_tolerance = 0, Int refine_maxiter = -1,
            const std::vector<double>& tolerances = {}, const MSCGOptions& options = {}) {
    static_assert(std::is_same<decltype(std::declval<Tv>().get_pointer_b(0, 0)), ComplexD*>::value,
                  "MCG public input/output must use double complex vectors");
    Qassert(tolerances.empty() || tolerances.size() == shifts.size());
    MSCGOptions opt = options;
    opt.temporal_batch = resolve_mscg_temporal_batch(options.temporal_batch, shifts.size());
    mat->set_mrh(mrh);
    const Long N = mat->get_vsize();
    MSCGKey key{mscg_workspace_geometry(mat, 0), Int(shifts.size()), mrh, false, opt.workspace_owner};
    const auto previous = find_mscg_workspace<T>(key);
    const Long before = previous ? previous->resize_changes : 0;
    auto ws = get_mscg_workspace<T>(mscg_workspace_geometry(mat, 0), shifts.size(), mrh, N, opt.temporal_batch, false,
                                    opt.workspace_owner);
    auto& w = *ws;
    typename std::remove_reference<decltype(w)>::type::ReductionScope reduction_scope(w, opt.reduction_comm);
    if (refine_tolerance > 0)
      opt.refine_tolerance = refine_tolerance;
    if (refine_maxiter >= 0)
      opt.refine_maxiter = refine_maxiter;
    Qassert(src.nsum == N / mrh && is >= 0 && is + mrh <= src.nvec);
    {
      ScopedQaccNumThreads threads(opt.qacc_threads_double);
      src.copy_to_group(w.source.data(), is, mrh);
    }
    solve(w, shifts, tolerance, maxiter, mrh, opt, tolerances);
    x.resize(shifts.size());
    for (size_t j = 0; j < shifts.size(); ++j) {
      if (!x[j].initialized)
        x[j].resize(ir + mrh, src);
      {
        ScopedQaccNumThreads threads(opt.qacc_threads_double);
        x[j].copy_from_group(w.xs[j].data(), ir, mrh);
      }
      ++result_copy_count;
    }
    workspace_resize_changes = w.resize_changes - before;
    finish(w, opt);
  }

  template <class U> void finish(mscg_workspace<T, U>& w, const MSCGOptions& options) {

    qacc_barrier(dummy);
    if (options.stats) {
      auto& s = *options.stats;
      s.iterations = iterations;
      s.refine_iterations = refine_iterations;
      s.matrix_calls = multi_count;
      s.reductions = reduction_count;
      s.seed_updates = seed_update_count;
      s.shift_updates = shifted_update_count;
      s.residual_checks = residual_check_count;
      s.workspace_allocations = workspace_resize_changes;
      s.shift_iterations = shift_iterations;
      s.true_residual = true_residual;
      s.iterative_residual = iterative_residual;
      s.stopping = stopping;
      s.modeled_vector_flops = modeled_vector_flops;
      s.borrowed_solutions = w.borrowed_solutions;
      s.accumulation_bytes = sizeof(U) / 2;
      s.retirement_epsilon = retirement_epsilon;
      s.modeled_operator_flops = 0;
      s.solve_seconds = 0;
      s.global_modeled_flops=0;
      s.reporting_partitions=1;s.reporting_partition=0;s.reporting_representative=false;
      s.parent={};
    }
  }

  template<class U> MSCGActiveRHS select_active_rhs(mscg_workspace<T,U>& w,const std::vector<char>& done) {
    const Int n=std::count(done.begin(),done.end(),char(0));
    bool changed=w.seed_rhs.size()!=size_t(n);
    if(!changed)for(Int h:w.seed_rhs)changed=changed||done[h];
    if(changed) {
      w.seed_rhs.clear();for(Int h=0;h<Int(done.size());++h)if(!done[h])w.seed_rhs.push_back(h);
      if(n) {
#ifdef QLAT_USE_ACC
        qacc_Errchk(qacc_MemcpyAsync(w.seed_rhs_indices.data(),w.seed_rhs.data(),n*sizeof(Int),qacc_MemcpyHostToDevice));
#else
        std::copy(w.seed_rhs.begin(),w.seed_rhs.end(),w.seed_rhs_indices.data());
#endif
      }
    }
    return {w.seed_rhs.data(),w.seed_rhs_indices.data(),n};
  }
  // A named reduction callable keeps CUDA extended lambdas out of template
  // arguments of functions that launch device work.
  template <class U, class Layout> struct DotVectors {
    multi_shift_cg& solver;
    mscg_workspace<T, U>& workspace;
    MSCGReductionConfig config;
    Layout layout;
    Long length;
    Int rhs;
    template <class A, class B>
    std::vector<double> operator()(A* a, B* b, bool public_vectors = false,const MSCGActiveRHS& active={},
                                   bool source_norm = false) {
      const double* out = nullptr;
      {
        TIMERB("mcg dot");
        if (config.precision == 1)
          out = workspace.dd_reduction.dot(a, b, length, rhs, config.color_sum, layout, public_vectors,active);
        else if (config.color_sum)
          out = workspace.color_reduction.dot(a, b, length, rhs, true, layout, public_vectors,active);
        else if (source_norm)
          out = workspace.source_norm(a, length, rhs);
        else
          out = workspace.reduction.dot(a, b, length, rhs,active);
      }
      solver.modeled_vector_flops += 4.0 * length * active.size(rhs);
      ++solver.reduction_count;
      return std::vector<double>(out, out + rhs);
    }
  };

  template <bool Borrowed = false, bool PackedFloat = false, class U>
  void solve(mscg_workspace<T, U>& w, const std::vector<double>& shifts, double tolerance, Int maxiter,
             Int mrh, const MSCGOptions& opt, const std::vector<double>& targets = {}) {
    TIMERB("mcg solve");
    Qassert(mrh > 0 && !shifts.empty() && tolerance > 0 && maxiter >= 0);
    for (size_t j = 0; j < shifts.size(); ++j) {
      Qassert(std::isfinite(shifts[j]) && shifts[j] >= 0);
      Qassert(j == 0 || shifts[j] >= shifts[j - 1]);
    }
    iterations = refine_iterations = multi_count = 0;
    reduction_count = seed_update_count = shifted_update_count = 0;
    residual_check_count = result_copy_count = 0;
    modeled_vector_flops = 0;
    const Long N = mat->get_vsize(), L = N / mrh;
    const size_t J = shifts.size(), S = J * mrh;

    Qassert(L % 3 == 0 && (opt.vector_block == 64 || opt.vector_block == 128 || opt.vector_block == 256));
    Qassert(opt.shift_batch == 1 || opt.shift_batch == 2 || opt.shift_batch == 4 || opt.shift_batch == 6);
    Qassert(opt.temporal_batch > 0);
    Qassert(opt.qacc_threads_single > 0 && opt.qacc_threads_single <= 1024 && opt.qacc_threads_double > 0 &&
            opt.qacc_threads_double <= 1024);
    const Long sites = L / 3;
    Qassert(opt.shift_stop == MSCGShiftStopPolicy::inherit ||
            opt.shift_stop == MSCGShiftStopPolicy::requested ||
            opt.shift_stop == MSCGShiftStopPolicy::cpu_epsilon ||
            opt.shift_stop == MSCGShiftStopPolicy::precision_epsilon);
    Qassert(opt.beta == MSCGBetaPolicy::inherit || opt.beta == MSCGBetaPolicy::norm_ratio ||
            opt.beta == MSCGBetaPolicy::quda);
    const bool epsilon_retirement = opt.shift_stop == MSCGShiftStopPolicy::cpu_epsilon ||
                                    opt.shift_stop == MSCGShiftStopPolicy::precision_epsilon;
    retirement_epsilon = !epsilon_retirement ? 0 :
        opt.shift_stop == MSCGShiftStopPolicy::precision_epsilon ? std::numeric_limits<Real>::epsilon()
                                                               : std::numeric_limits<double>::epsilon();
    const bool quda_beta = opt.beta == MSCGBetaPolicy::quda;
    const auto layout = mscg_vector_layout(mat, opt.generic_vector_layout, 0);
#ifdef QLAT_USE_ACC
    constexpr bool linear_fields = mscg_linear_field_layout<T, U, decltype(layout)>;
    const Long field_extent = linear_fields ? L : sites;
#endif
    // Only staggered adapters opt into process-wide reduction controls.
    const MSCGReductionConfig reduction_config = mscg_reduction_config<M>(0);
    if (reduction_config.precision || reduction_config.color_sum)
      {
        if (reduction_config.precision == 1) {
          const Long before = w.dd_reduction.allocations;
          w.dd_reduction.prepare(L, mrh, reduction_config.color_sum);
          w.resize_changes += w.dd_reduction.allocations - before;
        } else if (reduction_config.color_sum) {
          const Long before = w.color_reduction.allocations;
          w.color_reduction.prepare(L, mrh, true);
          w.resize_changes += w.color_reduction.allocations - before;
        }
      }
    if (quda_beta)
      {
        auto prepare = [&](auto& reduction) {
          const Long before = reduction.allocations;
          reduction.prepare(L, 2 * mrh, reduction_config.color_sum);
          w.resize_changes += reduction.allocations - before;
        };
        if (reduction_config.precision == 1)
          prepare(w.cg_dd_reduction);
        else
          prepare(w.cg_reduction);
      }
    // Collective even on cache reuse: allocation counts can differ by rank.

    vector<T*> mp;
    mat->set_buf_pointers(mp, mrh);
    U* b = w.source.data();
    T* r = w.r.data();
    T* p = mp[0];
    T* ap = mp[1];
    DotVectors<U, decltype(layout)> dot{*this, w, reduction_config, layout, L, mrh};
    std::vector<double> b2 = dot(b, b, true, {}, true), rr = b2, aold(mrh, 1), bold(mrh, 0);
    std::vector<double> z(S, 1), zo(S, 1), stop(J, tolerance), coeff(2 * mrh + 3 * S);
    if (!targets.empty())
      stop = targets;
    for (double target : stop)
      Qassert(std::isfinite(target) && target > 0);
    std::vector<double> retirement_threshold2(J * mrh);
    for (size_t j = 0; j < J; ++j)
      for (Int h = 0; h < mrh; ++h) {
        const double target = j && epsilon_retirement ? retirement_epsilon : stop[j];
        retirement_threshold2[j * mrh + h] = target * target * b2[h];
      }
    std::vector<char> done(mrh, 0), active(S, 1);
    true_residual.assign(S, std::numeric_limits<double>::quiet_NaN());
    iterative_residual.assign(S, 0);
    shift_iterations.assign(S, 0);
    for (size_t j = 0; j < J; ++j)
      for (Int h = 0; h < mrh; ++h)
        iterative_residual[j * mrh + h] = b2[h] == 0 ? 0.0 : 1.0;
    {
        TIMERB("mcg workspace prepare");
#ifdef QLAT_USE_ACC
      mscg_initialize_vectors<T, U, linear_fields>
          <<<dim3((field_extent + opt.vector_block - 1) / opt.vector_block, mrh), opt.vector_block>>>(
              b, r, p, w.search_ptrs.data(), J, sites, layout);
      Qassert(qacc_GetLastError() == qacc_Success);
      qacc_barrier(dummy);
      mscg_zero_solutions<Borrowed>
          <<<dim3((L + opt.vector_block - 1) / opt.vector_block, mrh, J), opt.vector_block>>>(
              w.solution_ptrs.data(), mrh, L);
      Qassert(qacc_GetLastError() == qacc_Success);
      qacc_barrier(dummy);
#else
      ScopedQaccNumThreads threads(internal_qacc_threads(opt));
      qGPU_for(i,N/3,0,{
        const Long site=i%sites,base=(i/sites)*L;
        for(Int color=0;color<3;++color) {
          const Long it=base+layout.storage_index(site,color,sites);
          r[it]=p[it]=T(b[base+layout.template public_index<U>(site,color,sites)]);
        }
      });
      for(size_t j=1;j<J;++j) { auto pj=w.search_rows[j];qGPU_for(i,N,0,{ pj[i]=r[i]; }); }
      for (size_t j = 0; j < J; ++j) {
        if (Borrowed) {
          for (Int h = 0; h < mrh; ++h) {
            const auto xx = w.solution_rows[j * mrh + h];
            qGPU_for(i, L, 1, { xx[i] = U(0); });
          }
        } else {
          U* xx = w.xs[j].data();
          ScopedQaccNumThreads threads(internal_qacc_threads(opt));
          qGPU_for(i, N, 1, { xx[i] = 0.0; });
        }
      }
#endif
    }
    for (Int h = 0; h < mrh; ++h)
      done[h] = b2[h] == 0 || (!opt.fixed_iterations && b2[h] < stop[0] * stop[0] * b2[h]);
    // Excluded initial RHS must have defined inputs to the unchanged reductions.
    for(Int h=0;h<mrh;++h)if(done[h]) {
      T* ph=p+Long(h)*L;T* ah=ap+Long(h)*L;
      qGPU_for(i,L,1,{ph[i]=T(0);ah[i]=T(0);});
    }
    bool seed_rhs_changed=true;

    stopping = {};
    if (opt.stopping_diagnostics) {
      stopping.maxiter = maxiter;
      stopping.source_norm2 = b2;
      stopping.seed_threshold2.resize(mrh);
      stopping.shift_threshold2.resize(S);
      stopping.seed_checks.resize(mrh);
      stopping.shift_checks.resize(S);
      const auto limit = opt.fixed_iterations ? MSCGStopReason::fixed_limit : MSCGStopReason::iteration_limit;
      stopping.seed_reason.assign(mrh, limit);
      stopping.shift_reason.assign(S, limit);
      stopping.shift_retired.assign(S, 0);
      stopping.effective_updates.assign(S, 0);
      for (Int h = 0; h < mrh; ++h) {
        stopping.seed_threshold2[h] = stop[0] * stop[0] * b2[h];
        for (size_t j = 0; j < J; ++j)
          stopping.shift_threshold2[j * mrh + h] = retirement_threshold2[j * mrh + h];
        if (done[h])
          stopping.seed_reason[h] = b2[h] == 0 ? MSCGStopReason::zero_source : MSCGStopReason::initial_target;
      }
    }
    Int pending_temporal = 0;
    const Int shift_groups = (J - 1 + opt.shift_batch - 1) / opt.shift_batch;
    w.window_work.resize(Long(shift_groups) * mrh);
    for (Int g = 0; g < shift_groups; ++g)
      for (Int h = 0; h < mrh; ++h)
        w.window_work[Long(g) * mrh + h] = {h, 1 + g * opt.shift_batch, 0, 0};
    bool dense_window = true;
    double* c = w.coefficients.data();
    // Launch one shifted-vector replay for the pending temporal history.
    auto launch_shift_window = [&](Int steps) {
      TIMERB("mcg shifted replay");
      MSCG_PROFILE_SCOPE(shifted_replay, true);


#ifdef QLAT_USE_ACC
      if (J <= 1)
        return;
      w.replay_work.clear();
      for (const auto& entry : w.window_work)
        if (entry.mask)
          w.replay_work.push_back(entry);

      if (w.replay_work.empty())
        return;
      if (!dense_window)
        {
        TIMERC("mcg shift schedule upload");
          Qassert(qacc_MemcpyAsync(w.pending_work.data(), w.replay_work.data(),
                                  w.replay_work.size() * sizeof(MSCGShiftWork),
                                  qacc_MemcpyHostToDevice) == qacc_Success);
        }
      const dim3 grid((field_extent + opt.vector_block - 1) / opt.vector_block,
                      dense_window ? mrh : w.replay_work.size(), dense_window ? shift_groups : 1);
      auto launch = [&](auto batch_tag) {
        constexpr int Batch = decltype(batch_tag)::value;
        const size_t shared_bytes = opt.temporal_batch == 1 ? 0 :
            mscg_coefficient_shared_bytes(steps, Batch, sizeof(mscg_history_scalar_t<U>));
        if (!dense_window) {
          auto sparse = [&](auto temporal_tag) {
            constexpr bool Temporal = decltype(temporal_tag)::value;
            mscg_shift_vectors_pending<Temporal, Batch, T, U, Borrowed, linear_fields><<<grid, opt.vector_block, shared_bytes>>>(
                w.solution_ptrs.data(), w.search_ptrs.data(),
                Temporal ? w.residual_history.data() : r, w.coefficient_history.data(), c,
                w.pending_work.data(), J, mrh, sites, 2 * mrh + 3 * S, layout, shared_bytes != 0);
          };
          if (opt.temporal_batch == 1)
            sparse(std::integral_constant<bool, false>{});
          else
            sparse(std::integral_constant<bool, true>{});
        } else if (opt.temporal_batch == 1)
          mscg_shift_vectors<Batch, T, U, Borrowed, linear_fields><<<grid, opt.vector_block>>>(
              w.solution_ptrs.data(), w.search_ptrs.data(), r, c, J, mrh, sites, layout);
        else {
          const Long stride = 2 * mrh + 3 * S;
          auto replay = [&](auto window_tag) {
            constexpr int Window = decltype(window_tag)::value;
            mscg_shift_vectors_temporal<Window, Batch, T, U, Borrowed, linear_fields><<<grid, opt.vector_block, shared_bytes>>>(
                w.solution_ptrs.data(), w.search_ptrs.data(), w.residual_history.data(),
                w.coefficient_history.data(), steps, J, mrh, sites, stride, layout, shared_bytes != 0);
          };
          if (opt.temporal_batch == 4)
            replay(std::integral_constant<int, 4>{});
          else if (opt.temporal_batch == 8)
            replay(std::integral_constant<int, 8>{});
          else if (opt.temporal_batch == 16)
            replay(std::integral_constant<int, 16>{});
          else
            replay(std::integral_constant<int, 0>{}); // Runtime window; same per-step arithmetic.
        }
      };
      {
        switch (opt.shift_batch) {
        case 1:
          launch(std::integral_constant<int, 1>{});
          break;
        case 2:
          launch(std::integral_constant<int, 2>{});
          break;
        case 4:
          launch(std::integral_constant<int, 4>{});
          break;
        case 6:
          launch(std::integral_constant<int, 6>{});
          break;
        }
        Qassert(qacc_GetLastError() == qacc_Success);
      }
      // Keep the kernel launch and its completion point visible separately
      // in the Qlattice timer while retaining the barrier required by the
      // host-side recurrence and the following seed update.
      { TIMERC("mcg shift barrier"); qacc_barrier(dummy); }
#else
      Qassert(opt.temporal_batch == 1);
      if (J <= 1)
        return;
      using Scalar = decltype(U{}.real());
      ScopedQaccNumThreads threads(internal_qacc_threads(opt));
      for (size_t j = 1; j < J; ++j) {
        auto pj = w.search_rows[j];
        const Long off = 2 * mrh + j * mrh;
        qGPU_for(i, N / 3, 0, {
          const Long site = i % sites, h = i / sites, base = h * L, v = off + h;
          const auto xx = Borrowed ? w.solution_rows[j * mrh + h] : MSCGRow<U>(w.xs[j].data() + base);
          const Scalar residual_coefficient = Scalar(c[v]);
          if (residual_coefficient != Scalar(0))
            for (Int color = 0; color < 3; ++color) {
              const Long it = base + layout.storage_index(site, color, sites),
                         id = layout.template public_index<U>(site, color, sites);
              const Scalar solution_coefficient = Scalar(c[v + S]);
              const Scalar search_coefficient = Scalar(c[v + 2 * S]);
              const U old = U(pj[it]);
              const U residual = U(r[it]);
              xx[id] += U(solution_coefficient * old);
              pj[it] = mscg_search_update<T, U, decltype(layout)>(T(residual), pj[it],
                                                               residual_coefficient, search_coefficient);
            }
        });
      }
#endif
      for (auto& entry : w.window_work)
        entry.mask = entry.steps = 0;
      dense_window = true;
    };
    for (Int k = 0; k < maxiter; ++k) {
      if(seed_rhs_changed) {
        w.seed_rhs.clear();
        for(Int h=0;h<mrh;++h)if(!done[h])w.seed_rhs.push_back(h);
        if(!w.seed_rhs.empty()) {
#ifdef QLAT_USE_ACC
          qacc_Errchk(qacc_MemcpyAsync(w.seed_rhs_indices.data(),w.seed_rhs.data(),
            w.seed_rhs.size()*sizeof(Int),qacc_MemcpyHostToDevice));
#else
          std::copy(w.seed_rhs.begin(),w.seed_rhs.end(),w.seed_rhs_indices.data());
#endif
        }
        seed_rhs_changed=false;
      }
      if(w.seed_rhs.empty())break;
      const MSCGActiveRHS selected{w.seed_rhs.data(),w.seed_rhs_indices.data(),Int(w.seed_rhs.size())};
      const Int* selected_ids=selected.indices(mrh);

      // Use the original solver RHS count, even after some streams finish.
      // Residual norms are computed every iteration; replay size is independent.
      const bool check_stopping = (k + 1) % (opt.stopping_check_interval > 0 ? opt.stopping_check_interval : mrh) == 0;
      using FusedSeed = decltype(mscg_apply_seed(mat, ap, p, shifts[0], 0));
      {
        TIMERB("mcg dslash");
        MSCG_PROFILE_SCOPE(dslash, true);
        mscg_apply_seed_rhs(mat, ap, p, shifts[0], w.seed_rhs, 0);
      }
      ++multi_count;
      if (!FusedSeed::value) {
        const Real sigma = Real(shifts[0]);
        {
          ScopedQaccNumThreads threads(internal_qacc_threads(opt));
          qGPU_for(i,L*selected.count,1,{const Long h=selected_ids?selected_ids[i/L]:i/L,index=h*L+i%L;
            mscg_trace_rhs_work(MSCGRHSWork::shift,h);ap[index]+=sigma*p[index];});
        }
      }
      // Count the Xpay once, including when it is fused into multi_seed.
      modeled_vector_flops += 4.0 * L*selected.count;
      auto pap = dot(p, ap,false,selected);
      Int effective_nonseed = 0;
      bool future_nonseed = false;
      std::fill(w.history_rhs.begin(), w.history_rhs.end(), 0);
      {
        TIMERB("mcg host recurrence");
        for (Int h = 0; h < mrh; ++h) {
          if (done[h])
            coeff[h] = 0;
          else {
            Qassert(std::isfinite(pap[h]) && pap[h] > 0);
            coeff[h] = rr[h] / pap[h];
          }
        }
      }
      {
        TIMERC("mcg coefficient upload");
        // In the temporal path, the residual kernel and following reduction
        // are ordered on the default stream.  The reduction's host readback
        // completes before coeff is updated again, so an extra device-wide
        // barrier after this upload is unnecessary.
        cpy_GPU(c, coeff.data(), mrh, 1, 0, opt.temporal_batch == 1 ? QTRUE : QFALSE);
      }
      std::vector<double> rn, beta_numerator;
      if (quda_beta) {
        // The modified beta needs both rounded residuals, so use the paired
        // update/reduction even when ordinary norm fusion was disabled.
        {
        TIMERB("mcg residual update cg norm");
          const double* values = reduction_config.precision == 1
                                     ? w.cg_dd_reduction.template residual_cg_norm<T, Real>(
                                           r, ap, c, L, mrh, reduction_config.color_sum, layout,selected)
                                     : w.cg_reduction.template residual_cg_norm<T, Real>(
                                           r, ap, c, L, mrh, reduction_config.color_sum, layout,selected);
          rn.assign(values, values + mrh);
          beta_numerator.assign(values + mrh, values + 2 * mrh);
        }
        ++reduction_count;
        modeled_vector_flops += 14.0 * L*selected.count; // residual axpy, norm, difference and real dot
      } else if (opt.fuse_residual_norm) {
        {
        TIMERB("mcg residual update norm");
          const double* values = nullptr;
          if (reduction_config.precision == 1)
            values = w.dd_reduction.template residual_norm<T, Real>(r, ap, c, L, mrh,
                                                                    reduction_config.color_sum, layout,selected);
          else if (reduction_config.color_sum)
            values = w.color_reduction.template residual_norm<T, Real>(r, ap, c, L, mrh, true, layout,selected);
          else
            values = w.reduction.template residual_norm<T, Real>(r, ap, c, L, mrh,selected);
          rn.assign(values, values + mrh);
        }
        ++reduction_count;
        modeled_vector_flops += 8.0 * L*selected.count; // residual axpy + norm
      } else {
        {
        TIMERB("mcg residual update");
          ScopedQaccNumThreads threads(internal_qacc_threads(opt));
          qGPU_for(i,L*selected.count,1,{const Long h=selected_ids?selected_ids[i/L]:i/L,index=h*L+i%L;
            mscg_trace_rhs_work(MSCGRHSWork::residual,h);r[index]-=Real(c[h])*ap[index];});
        }
        modeled_vector_flops += 4.0 * L*selected.count;
        rn = dot(r, r,false,selected);
      }
      {
        TIMERB("mcg host recurrence");
        for (Int h = 0; h < mrh; ++h) {
          if (done[h]) {
            coeff[mrh + h] = 0;
            continue;
          }
          Qassert(std::isfinite(rn[h]) && rn[h] >= 0);
          Int remaining = 0;
          const double a = coeff[h], beta = (quda_beta ? beta_numerator[h] : rn[h]) / rr[h];
          Qassert(std::isfinite(beta));
          coeff[mrh + h] = beta;
          for (size_t j = 0; j < J; ++j) {
            const size_t v = j * mrh + h;
            if (!active[v]) {
              coeff[2 * mrh + v] = 0;
              continue;
            }
            double zn = 1;
            if (j) {
              const double den =
                  a * bold[h] * (zo[v] - z[v]) + zo[v] * aold[h] * (1 + (shifts[j] - shifts[0]) * a);
              Qassert(std::isfinite(den) && den != 0);
              zn = z[v] * zo[v] * aold[h] / den;
            }
            const double ratio = zn / z[v];
            coeff[2 * mrh + v] = zn;
            coeff[2 * mrh + S + v] = a * ratio;
            coeff[2 * mrh + 2 * S + v] = beta * ratio * ratio;
            zo[v] = z[v];
            z[v] = zn;
            iterative_residual[v] = std::sqrt(rn[h] * zn * zn / b2[h]);
            // Match the actual shifted-kernel branch, including FP32
            // coefficient underflow; the seed kernel runs for every RHS.
            using UpdateReal = decltype(U{}.real());
            if (j && UpdateReal(zn) != UpdateReal(0)) {
              modeled_vector_flops += 10.0 * L;
              auto& entry = w.window_work[((j - 1) / opt.shift_batch) * mrh + h];
              entry.mask |= 1 << ((j - 1) % opt.shift_batch);
              entry.steps = pending_temporal + 1;
              w.history_rhs[h] = 1;
              ++effective_nonseed;
            }
            shift_iterations[v] = k + 1;
            ++shifted_update_count;
            // Keep this boundary iteration's coefficients for its vector update
            // (or temporal replay); inactive shifts are masked next iteration.
            if (!opt.fixed_iterations && check_stopping && j && rn[h] * zn * zn < retirement_threshold2[v])
              active[v] = 0;
            if (j && active[v])
              ++remaining;
            if (opt.stopping_diagnostics) {
              if (!j || UpdateReal(zn) != UpdateReal(0))
                ++stopping.effective_updates[v];
              if (!opt.fixed_iterations && check_stopping && j) {
                stopping.shift_checks[v].record(k + 1, rn[h] * zn * zn, stopping.shift_threshold2[v]);
                if (!active[v]) {
                  stopping.shift_reason[v] =
                      epsilon_retirement ? MSCGStopReason::epsilon : MSCGStopReason::target;
                  stopping.shift_retired[v] = 1;
                }
              }
            }
          }
          rr[h] = rn[h];
          aold[h] = a;
          bold[h] = beta;
          ++seed_update_count;
          if (rn[h] == 0 || (!opt.fixed_iterations && check_stopping && rn[h] < stop[0] * stop[0] * b2[h])) {
            done[h] = 1;
            seed_rhs_changed=true;
            coeff[2*mrh+h]=0; // Seed search stops after this accepted update.
          }
          if (!done[h] && remaining)
            future_nonseed = true;
          if (opt.stopping_diagnostics) {
            if (!opt.fixed_iterations && check_stopping)
              stopping.seed_checks[h].record(k + 1, rn[h], stopping.seed_threshold2[h]);
            if (done[h])
              stopping.seed_reason[h] = rn[h] == 0 ? MSCGStopReason::exact_zero : MSCGStopReason::target;
          }
        }
      }
      {
        TIMERC("mcg coefficient upload");
        cpy_GPU(c, coeff.data(), coeff.size(), 1, 0, QTRUE);
      }
      // Early exits skip only shifted work; the accepted seed update below
      // must still run for one shift, a retired window, or temporal_batch=1.
      [&] {
        if (J <= 1)
          return;
        if (!effective_nonseed) {
          if (pending_temporal) {
            launch_shift_window(pending_temporal);
            pending_temporal = 0;
          }
          return;
        }
        dense_window = dense_window && effective_nonseed == Long(J - 1) * mrh;
        if (opt.temporal_batch == 1) {
          launch_shift_window(1);
          return;
        }

        const Long coeff_size = 2 * mrh + 3 * S;
        {
          TIMERC("mcg history copy");
          // Copy contiguous live RHS ranges. Slots for other RHS are never
          // read by sparse replay, including when a RHS finishes mid-window.
          for (Int h = 0; h < mrh;) {
            if (!w.history_rhs[h]) {
              ++h;
              continue;
            }
            const Int first = h++;
            while (h < mrh && w.history_rhs[h])
              ++h;
            cpy_GPU(w.residual_history.data() + Long(pending_temporal) * N + Long(first) * L,
                    r + Long(first) * L, Long(h - first) * L, 1, 1, QFALSE);
          }
          const Long offset = Long(pending_temporal) * coeff_size;
          copy_coefficient_history<U>(w.coefficient_history.data() + offset, c, coeff_size);
          // Finish the batch here so its wait is charged to history copy.
          qacc_barrier(dummy);
        }
        ++pending_temporal;
        if (pending_temporal == opt.temporal_batch || k + 1 == maxiter || !future_nonseed) {
          launch_shift_window(pending_temporal);
          pending_temporal = 0;
        }
      }();
      U* x0 = Borrowed ? nullptr : w.xs[0].data();
      {
        TIMERB("mcg seed update");
#ifdef QLAT_USE_ACC
        mscg_seed_vectors<T, U, Borrowed, linear_fields>
            <<<dim3((field_extent + opt.vector_block - 1) / opt.vector_block, w.seed_rhs.size()), opt.vector_block>>>(
                x0, p, r, c, mrh, sites, layout, w.solution_ptrs.data(),w.seed_rhs_indices.data());
        Qassert(qacc_GetLastError() == qacc_Success);
        qacc_barrier(dummy);
#else
        ScopedQaccNumThreads threads(internal_qacc_threads(opt));
        const Int* seed_ids=w.seed_rhs.data();
        qGPU_for(i,sites*w.seed_rhs.size(),0,{
          const Long site=i%sites,h=seed_ids[i/sites],base=h*L;
          const auto xx = Borrowed ? w.solution_rows[h] : MSCGRow<U>(x0 + base);
          for(Int color=0;color<3;++color) {
            const Long it=base+layout.storage_index(site,color,sites),id=layout.template public_index<U>(site,color,sites);
            const U old=U(p[it]);xx[id]+=U(c[h]*old);
            p[it]=c[2*mrh+h]==0?T(0):mscg_search_update<T,U,decltype(layout)>(r[it],p[it],1.0,c[mrh+h]);
          }
        });
#endif
      }
      modeled_vector_flops += 8.0 * L*w.seed_rhs.size(); // Accepted seed work, including newly retired RHS
      // Mask finished RHS streams without stopping the remaining MRH sources.
      for (Int h = 0; h < mrh; ++h)
        if (done[h]) {
          coeff[h] = 0;
          for (size_t j = 0; j < J; ++j)
            coeff[2 * mrh + j * mrh + h] = 0;
        }
      iterations = k + 1;
    }
    if (pending_temporal > 0) {
      { launch_shift_window(pending_temporal); }
      pending_temporal = 0;
    }
    // Freeze base-MCG decisions before optional true-residual/internal-CG work
    // reuses done/rr. Retired shifts retain their own target stopping checks.
    if (opt.stopping_diagnostics)
      for (size_t j = 0; j < J; ++j)
        for (Int h = 0; h < mrh; ++h) {
          const size_t v = j * mrh + h;
          if (active[v])
            stopping.shift_reason[v] = stopping.seed_reason[h];
        }
    // Only packed float-in-double outputs require export before observation.
    // Direct same-type output rows can be checked/refined here.
    if (PackedFloat)
      return;

    observe_solution<Borrowed>(w, shifts, stop, mrh, maxiter, opt, b2, rr, done, b, r, p, ap, dot,
                               std::is_same<U, ComplexD>{});
  }

  template <bool Borrowed, class U, class Dot>
  void observe_solution(mscg_workspace<T, U>& w, const std::vector<double>& shifts,
      const std::vector<double>& stop, Int mrh, Int maxiter, const MSCGOptions& opt,
      const std::vector<double>& b2, std::vector<double>& rr, std::vector<char>& done,
      U* b, T* r, T* p, T* ap, Dot& dot, std::false_type) {
    const Long N = mat->get_vsize(), L = N / mrh;
    const size_t J = shifts.size();
    if (!opt.compute_true_res.value_or(false) && opt.refine_tolerance <= 0)
      return;
    const Int limit = opt.refine_maxiter >= 0 ? opt.refine_maxiter : maxiter;
    for (size_t j = 0; j < J; ++j) {
      const float sigma = float(shifts[j]);
      Int used = 0, stagnant = 0;
      double previous = std::numeric_limits<double>::infinity();
      while (true) {
        for (Int h = 0; h < mrh; ++h) {
          const auto xx = Borrowed ? w.solution_rows[j * mrh + h] : MSCGRow<U>(w.xs[j].data() + Long(h) * L);
          T *ph = p + Long(h) * L;
          qGPU_for(i, L, 1, { ph[i] = xx[i]; });
        }
        mat->multi(ap, p);
        ++multi_count;
        qGPU_for(i, N, 1, {
          r[i] = b[i] - ap[i] - sigma * p[i];
          p[i] = r[i];
        });
        modeled_vector_flops += 6.0 * N;
        auto residual = dot(r, r);
        bool all = true;
        for (Int h = 0; h < mrh; ++h) {
          const double target = opt.refine_tolerance > 0 ? std::min(opt.refine_tolerance, stop[j]) : stop[j];
          true_residual[j * mrh + h] = b2[h] == 0 ? std::sqrt(residual[h]) : std::sqrt(residual[h] / b2[h]);
          ++residual_check_count;
          done[h] = b2[h] == 0 || true_residual[j * mrh + h] <= target;
          all = all && done[h];
          if (done[h]) {
            T *ph = p + Long(h) * L;
            qGPU_for(i, L, 1, { ph[i] = 0.0f; });
          }
        }
        double worst = 0;
        for (Int h = 0; h < mrh; ++h)
          worst = std::max(worst, true_residual[j * mrh + h]);
        stagnant = worst >= previous * 0.999 ? stagnant + 1 : 0;
        previous = worst;
        if (opt.refine_tolerance <= 0 || all || used >= limit || stagnant >= 2)
          break;
        for (Int pass = 0; pass < 32 && used < limit; ++pass) {
          const auto selected=select_active_rhs(w,done);if(!selected.count)break;
          const Int* ids=selected.indices(mrh);
          mscg_apply_rhs(mat,ap,p,w.seed_rhs,0);
          ++multi_count;
          qGPU_for(i,L*selected.count,1,{const Long h=ids?ids[i/L]:i/L,index=h*L+i%L;
            mscg_trace_rhs_work(MSCGRHSWork::shift,h);ap[index]+=sigma*p[index];});
          modeled_vector_flops += 4.0 * L*selected.count;
          const auto pap = dot(p, ap,false,selected);
          bool breakdown = false;
          for (Int h = 0; h < mrh; ++h)
            if (!done[h]) {
              if (!(pap[h] > 0 && std::isfinite(pap[h]))) {
                breakdown = true;
                break;
              }
              const float alpha = float(residual[h] / pap[h]);
              const auto xh = Borrowed ? w.solution_rows[j * mrh + h] : MSCGRow<U>(w.xs[j].data() + Long(h) * L);
              T *rh = r + Long(h) * L, *ph = p + Long(h) * L, *ah = ap + Long(h) * L;
              qGPU_for(i, L, 1, {
                mscg_trace_rhs_work(MSCGRHSWork::correction,h);
                xh[i] += alpha * ph[i];
                rh[i] -= alpha * ah[i];
              });
              modeled_vector_flops += 8.0 * L;
            }
          if (breakdown) {
            used = limit;
            break;
          }
          auto next = dot(r, r,false,selected);
          bool finished = true;
          for (Int h = 0; h < mrh; ++h)
            if (!done[h]) {
              const float beta = float(next[h] / residual[h]);
              const double target = std::min(opt.refine_tolerance, stop[j]);
              done[h] = next[h] <= target * target * b2[h];
              finished = finished && done[h];
              T *rh = r + Long(h) * L, *ph = p + Long(h) * L;
              const float keep = done[h] ? 0.0f : 1.0f;
              qGPU_for(i, L, 1, { ph[i] = keep * (rh[i] + beta * ph[i]); });
              modeled_vector_flops += 6.0 * L;
            }
          residual = next;
          ++used;
          ++refine_iterations;
          if (finished)
            break;
        }
      }
    }

  }

  template <bool Borrowed, class U, class Dot>
  void observe_solution(mscg_workspace<T, U>& w, const std::vector<double>& shifts,
      const std::vector<double>& stop, Int mrh, Int maxiter, const MSCGOptions& opt,
      const std::vector<double>& b2, std::vector<double>& rr, std::vector<char>& done,
      U* b, T* r, T* p, T* ap, Dot& dot, std::true_type) {
    const Long N = mat->get_vsize(), L = N / mrh;
    const size_t J = shifts.size();
    if (!opt.compute_true_res.value_or(false) && opt.refine_tolerance <= 0)
      return;
    w.prepare_refinement(N);
    ComplexD *dr = w.refine_r.data(), *dp = w.refine_p.data(), *da = w.refine_ap.data();
    auto precise = [&](ComplexD* out, ComplexD* in,const std::vector<Int>* selected=nullptr) {
      {
        TIMERB("mcg precise dslash");
        auto fallback=[&](ComplexD* dst,ComplexD* src) {
          precise_fallback(dst,src,p,ap,N,std::integral_constant<bool,sizeof(T)==sizeof(ComplexD)>{});
        };
        if(selected)mscg_apply_precise_rhs(mat,out,in,*selected,fallback,0);
        else mscg_apply_precise(mat,out,in,fallback,0);
      }
      ++multi_count;
    };
    const Int limit = opt.refine_maxiter >= 0 ? opt.refine_maxiter : maxiter;
    ScopedQaccNumThreads refinement_threads(opt.qacc_threads_double);
    {
        TIMERB("mcg checks refinement");
      for (size_t j = 0; j < J; ++j) {
        const double sigma = shifts[j];
        Int used = 0, stagnant = 0;
        double previous = std::numeric_limits<double>::infinity();
        while (true) {
          for (Int h = 0; h < mrh; ++h) {
            const auto xx = Borrowed ? w.solution_rows[j * mrh + h] : MSCGRow<U>(w.xs[j].data() + Long(h) * L);
            ComplexD* ph = dp + Long(h) * L;
            qGPU_for(i, L, 1, { ph[i] = xx[i]; });
          }
          precise(da, dp);
          qGPU_for(i, N, 1, {
            dr[i] = b[i] - da[i] - sigma * dp[i];
            dp[i] = dr[i];
          });
          modeled_vector_flops += 6.0 * N;
          rr = dot(dr, dr, true);
          bool all = true;
          for (Int h = 0; h < mrh; ++h) {
            const double target =
                opt.refine_tolerance > 0 ? std::min(opt.refine_tolerance, stop[j]) : stop[j];
            true_residual[j * mrh + h] = b2[h] == 0 ? std::sqrt(rr[h]) : std::sqrt(rr[h] / b2[h]);
            ++residual_check_count;
            done[h] = b2[h] == 0 || true_residual[j * mrh + h] <= target;
            if (!done[h])
              all = false;
            else {
              ComplexD* ph = dp + h * L;
              qGPU_for(i, L, 1, { ph[i] = 0.0; });
            }
          }
          double worst = 0;
          for (Int h = 0; h < mrh; ++h)
            worst = std::max(worst, true_residual[j * mrh + h]);
          stagnant = worst >= previous * 0.999 ? stagnant + 1 : 0;
          previous = worst;
          if (opt.refine_tolerance <= 0 || all || used >= limit || stagnant >= 2)
            break;
          for (Int pass = 0; pass < 32 && used < limit; ++pass) {
            const auto selected=select_active_rhs(w,done);if(!selected.count)break;
            const Int* ids=selected.indices(mrh);
            precise(da, dp,&w.seed_rhs);
            qGPU_for(i,L*selected.count,1,{const Long h=ids?ids[i/L]:i/L,index=h*L+i%L;
              mscg_trace_rhs_work(MSCGRHSWork::shift,h);da[index]+=sigma*dp[index];});
            modeled_vector_flops += 4.0 * L*selected.count;
            auto pap = dot(dp, da, true,selected);
            bool breakdown = false;
            for (Int h = 0; h < mrh; ++h)
              if (!done[h]) {
                if (!(pap[h] > 0 && std::isfinite(pap[h]))) {
                  breakdown = true;
                  break;
                }
                const double a = rr[h] / pap[h];
                const auto xh = Borrowed ? w.solution_rows[j * mrh + h] : MSCGRow<U>(w.xs[j].data() + Long(h) * L);
                ComplexD *rh = dr + h * L, *ph = dp + h * L, *ah = da + h * L;
                qGPU_for(i, L, 1, {
                  mscg_trace_rhs_work(MSCGRHSWork::correction,h);
                  xh[i] += a * ph[i];
                  rh[i] -= a * ah[i];
                });
                modeled_vector_flops += 8.0 * L;
              }
            if (breakdown) {
              used = limit;
              break;
            }
            auto rn = dot(dr, dr, true,selected);
            bool finished = true;
            for (Int h = 0; h < mrh; ++h)
              if (!done[h]) {
                const double beta = rn[h] / rr[h], target = std::min(opt.refine_tolerance, stop[j]);
                done[h] = rn[h] <= target * target * b2[h];
                if (!done[h])
                  finished = false;
                const double keep = done[h] ? 0 : 1;
                ComplexD *rh = dr + h * L, *ph = dp + h * L;
                qGPU_for(i, L, 1, { ph[i] = keep * (rh[i] + beta * ph[i]); });
                modeled_vector_flops += 6.0 * L;
              }
            rr = rn;
            ++used;
            ++refine_iterations;
            if (finished)
              break;
          }
        }
      }
    }

  }

  void precise_fallback(ComplexD* out, ComplexD* in, T* p, T* ap, Long n, std::true_type) {
    qGPU_for(i, n, 1, { p[i] = in[i]; });
    mat->multi(ap, p);
    qGPU_for(i, n, 1, { out[i] = ap[i]; });
  }
  void precise_fallback(ComplexD*, ComplexD*, T*, T*, Long, std::false_type) {
    Qassert(false); // Float matrices must supply a precise operator.
  }
};
#undef MSCG_PROFILE_SCOPE

} // namespace qlat
#endif
