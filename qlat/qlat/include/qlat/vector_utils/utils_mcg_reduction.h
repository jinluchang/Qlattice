// Optional reduction arithmetic for the custom staggered multi-shift solver.
#ifndef UTILS_MCG_REDUCTION_H
#define UTILS_MCG_REDUCTION_H
#pragma once

#include <qlat-utils/type-traits.h>

// Custom-backend environment controls, both read/validated once per process:
//   qlat_mcg_reduction_precision=0: double; =1: RealDD products and sums.
//   qlat_mcg_color_sum=0: component sums; =1: scalar color-first site sums.
// Both accept only 0/1. Defaults retain the ordinary double reduction path;
// optional buffers are allocated lazily. Enabling these changes arithmetic
// and cost: RealDD expands operations/MPI work. Results enter the existing
// recurrence as double. No setting promotes vectors or the QUDA operator.
// Generic solver callers use the default path unless their matrix opts into
// these controls. See utils_staggered_multishift_mcg.h for the full
// flag/benchmark reference.

#include <algorithm>
#include <stdexcept>
#include <type_traits>

#include "general_funs.h"
#include "utils_mcg_split.h"
#include "utils_mcg_storage.h"
namespace qlat
{
// Storage stays at the original RHS width. Only execution uses selected IDs.
// count=-1 is the established dense path; explicit selections are ordered.
struct MSCGActiveRHS {
  const Int* host = nullptr;
  const Int* device = nullptr;
  Int count = -1;
  Int size(Int total) const { return count < 0 ? total : count; }
  const Int* indices(Int total) const
  {
    if (count < 0 || count == total) return nullptr;
#ifdef QLAT_USE_ACC
    return device;
#else
    return host;
#endif
  }
};
inline void mscg_trace_selection(const char* phase, const MSCGActiveRHS& active,
                                 Int total)
{
#ifdef QLAT_MCG_RHS_SELECTION_TEST_HOOK
  if (active.count >= 0) QLAT_MCG_RHS_SELECTION_TEST_HOOK(phase, active, total);
#else
  (void)phase;
  (void)active;
  (void)total;
#endif
}
enum class MSCGRHSWork {
  dot,
  residual,
  reduction,
  paired,
  shift,
  precise_input,
  precise_output,
  correction
};
#if defined(QLAT_MCG_RHS_WORK_TESTING) && defined(QLAT_USE_ACC)
static __device__ unsigned int* mscg_rhs_work_counter = nullptr;
inline void mscg_set_rhs_work_counter(unsigned int* pointer)
{
#ifdef __HIPCC__
  qacc_Errchk(qacc_MemcpyToSymbol(HIP_SYMBOL(mscg_rhs_work_counter), &pointer,
                                  sizeof(pointer), 0, qacc_MemcpyHostToDevice));
#else
  qacc_Errchk(qacc_MemcpyToSymbol(mscg_rhs_work_counter, &pointer,
                                  sizeof(pointer), 0, qacc_MemcpyHostToDevice));
#endif
}
#endif
qacc void mscg_trace_rhs_work(MSCGRHSWork phase, Int rhs)
{
#if defined(QLAT_MCG_RHS_WORK_TESTING) && \
    (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  if (mscg_rhs_work_counter && rhs < 64)
    atomicAdd(mscg_rhs_work_counter + Int(phase) * 64 + rhs, 1u);
#else
  (void)phase;
  (void)rhs;
#endif
}
qacc Int mscg_selected_row(const Int* ids, Int row, Int active, Int stride)
{
  return ids ? (row / active) * stride + ids[row % active] : row;
}
inline Long mscg_base_threads()
{
  static const Long threads = get_env_long_default("q_acc_num_threads", 32);
  return threads;
}

template <typename T>
inline Int mscg_threads()
{
  const Long base = mscg_base_threads();
  using Value = std::decay_t<T>;
  constexpr Int scale =
      std::is_same_v<Value, ComplexF> || std::is_same_v<Value, float> ? 2 : 1;
  Qassert(base > 0 && base <= 1024 / scale);
  return scale * base;
}

inline Long mscg_reduction_blocks(Long length, Int threads)
{
  static const Long factor =
      get_env_long_default("qlat_mcg_reduction_items_per_thread", 64);
  Qassert(factor > 0 && length > 0);
  return 1 + (length - 1) / threads / factor;
}

// The custom MCG reduction controls are read once per process.  This keeps the
// reduction path stable for the lifetime of a solver and avoids changing the
// arithmetic halfway through an HMC trajectory.  Precision 0 is the historic
// double path and 1 uses a scalar double-double (RealDD) accumulator.
struct MSCGReductionConfig {
  Int precision = 0;
  bool color_sum = false;
};

inline const MSCGReductionConfig& get_mscg_reduction_config()
{
  static const MSCGReductionConfig config = [] {
    MSCGReductionConfig value;
    const Long precision = qlat::get_env_long_default(
        std::string("qlat_mcg_reduction_precision"), 0);
    const Long color =
        qlat::get_env_long_default(std::string("qlat_mcg_color_sum"), 0);
    if (precision < 0 || precision > 1)
      throw std::invalid_argument(
          "qlat_mcg_reduction_precision must be 0 (double) or 1 (RealDD)");
    if (color < 0 || color > 1)
      throw std::invalid_argument("qlat_mcg_color_sum must be 0 or 1");
    value.precision = Int(precision);
    value.color_sum = color != 0;
    return value;
  }();
  return config;
}

// Accumulator arithmetic; preserve product and summation precision
qacc double mscg_acc_add(double a, double b) { return a + b; }

// Keep both components normalized at each reduction node, on host and device.
// Use an explicit TwoSum rather than relying on host/device-specific RealDD
// operator+= implementations in the external Qlattice installation.
qacc void mscg_two_sum(double a, double b, double& sum, double& error)
{
  sum = a + b;
  const double delta = sum - a;
  error = (a - (sum - delta)) + (b - delta);
}

qacc RealDD mscg_acc_add(const RealDD& a, const RealDD& b)
{
  double high, low, tail, tail_error;
  mscg_two_sum(a.Y(), b.Y(), high, low);
  mscg_two_sum(a.X(), b.X(), tail, tail_error);
  low += tail;
  mscg_two_sum(high, low, tail, low);
  low += tail_error;
  RealDD result;
  mscg_two_sum(tail, low, result.Y(), result.X());
  return result;
}

template <typename Acc, typename T>
qacc Acc mscg_dot_term(const T& a, const T& b)
{
  const Acc ar = Acc(a.real());
  const Acc ai = Acc(a.imag());
  const Acc br = Acc(b.real());
  const Acc bi = Acc(b.imag());
  return mscg_acc_add(ar * br, ai * bi);
}

template <typename Acc, typename T>
qacc Acc mscg_norm_term(const T& a)
{
  const Acc ar = Acc(a.real());
  const Acc ai = Acc(a.imag());
  return mscg_acc_add(ar * ar, ai * ai);
}

inline Int mscg_source_norm_group(Long length)
{
  for (Int group : {64, 32, 16, 11, 8, 7, 5, 3, 2}) {
    if (length % group == 0) return group;
  }
  return 1;
}

template <typename T, typename Acc>
void mscg_source_norm_groups(const T* source, Acc* terms, Long length,
                             Long stride, Int rhs, Int gpu)
{
  qGPU_for(i, stride * rhs, gpu, {
    const Long h = i / stride;
    const Long base = h * length;
    Acc sum = Acc(0.0);
    for (Long offset = i % stride; offset < length; offset += stride) {
      mscg_trace_rhs_work(MSCGRHSWork::dot, h);
      sum = mscg_acc_add(sum, mscg_norm_term<Acc>(source[base + offset]));
    }
    terms[i] = sum;
  });
}

// QUDA's axpyCGNorm uses the difference of the two rounded residuals,
// not -alpha*Ap. Subtract in vector precision before promoting the products.
template <typename Acc, typename T, typename Scalar>
qacc void mscg_cg_residual_term(T& residual, const T& ap, Scalar alpha,
                                Acc& norm, Acc& projection)
{
  const T old = residual;
  const T next = old - alpha * ap;
  const T delta = next - old;
  residual = next;
  norm = mscg_norm_term<Acc>(next);
  projection = mscg_dot_term<Acc>(next, delta);
}

// Each operation updates its register accumulator at one flat field index.
template <typename T>
struct MSCGDotTerm {
  const T *a, *b;
  template <typename Acc>
  qacc void operator()(Long i, Int h, Acc& sum, Acc&) const
  {
    mscg_trace_rhs_work(MSCGRHSWork::dot, h);
    sum = mscg_acc_add(sum, mscg_dot_term<Acc>(a[i], b[i]));
  }
};

template <typename T>
struct MSCGNormTerm {
  const T* field;
  template <typename Acc>
  qacc void operator()(Long i, Int h, Acc& sum, Acc&) const
  {
    mscg_trace_rhs_work(MSCGRHSWork::dot, h);
    sum = mscg_acc_add(sum, mscg_norm_term<Acc>(field[i]));
  }
};

template <typename T, typename Scalar>
struct MSCGResidualTerm {
  T* residual;
  const T* ap;
  const double* alpha;
  template <typename Acc>
  qacc void operator()(Long i, Int h, Acc& sum, Acc&) const
  {
    mscg_trace_rhs_work(MSCGRHSWork::residual, h);
    residual[i] -= Scalar(alpha[h]) * ap[i];
    sum = mscg_acc_add(sum, mscg_norm_term<Acc>(residual[i]));
  }
};

template <typename T, typename Scalar>
struct MSCGPairedTerm {
  T* residual;
  const T* ap;
  const double* alpha;
  template <typename Acc>
  qacc void operator()(Long i, Int h, Acc& norm, Acc& projection) const
  {
    Acc n, p;
    mscg_trace_rhs_work(MSCGRHSWork::paired, h);
    mscg_cg_residual_term<Acc>(residual[i], ap[i], Scalar(alpha[h]), n, p);
    norm = mscg_acc_add(norm, n);
    projection = mscg_acc_add(projection, p);
  }
};

template <typename T, typename Layout, typename Term>
struct MSCGColorTerms {
  Layout layout;
  Term term;
  Long sites;
  bool public_vectors;
  qacc Long index(Long site, Int color) const
  {
    return public_vectors ? layout.template public_index<T>(site, color, sites)
                          : layout.storage_index(site, color, sites);
  }
  template <typename Acc>
  qacc void operator()(Long i, Int h, Acc& sum, Acc& second) const
  {
    const Long base = Long(h) * 3 * sites, site = i - Long(h) * sites;
    Acc site_sum = Acc(0.0), site_second = Acc(0.0);
    term(base + index(site, 0), h, site_sum, site_second);
    term(base + index(site, 1), h, site_sum, site_second);
    term(base + index(site, 2), h, site_sum, site_second);
    sum = mscg_acc_add(sum, site_sum);
    second = mscg_acc_add(second, site_second);
  }
};

#ifdef QLAT_USE_ACC
template <Int channels = 1, typename Acc>
__device__ void mscg_block_sum(Acc* sums, Acc value, Acc second = Acc(0.0))
{
  sums[threadIdx.x] = value;
  if constexpr (channels == 2) sums[threadIdx.x + blockDim.x] = second;
  __syncthreads();
  for (Int count = blockDim.x; count > 1; count = (count + 1) / 2) {
    const Int half = (count + 1) / 2;
    if (threadIdx.x < count - half) {
      sums[threadIdx.x] =
          mscg_acc_add(sums[threadIdx.x], sums[threadIdx.x + half]);
      if constexpr (channels == 2) {
        const Int lane = threadIdx.x + blockDim.x;
        sums[lane] = mscg_acc_add(sums[lane], sums[lane + half]);
      }
    }
    __syncthreads();
  }
}

template <Int channels, typename Acc, typename Term>
__device__ void mscg_accumulate_blocks(Acc* partial, Acc* shared, Long length,
                                       Int rhs, const Int* ids, Term term)
{
  const Int h = ids ? ids[blockIdx.y] : blockIdx.y;
  const Long base = Long(h) * length;
  Acc sum = Acc(0.0), second = Acc(0.0);
  for (Long i = Long(blockIdx.x) * blockDim.x + threadIdx.x; i < length;
       i += Long(gridDim.x) * blockDim.x) {
    term(base + i, h, sum, second);
  }
  mscg_block_sum<channels>(shared, sum, second);
  if (threadIdx.x == 0) {
    partial[Long(h) * gridDim.x + blockIdx.x] = shared[0];
    if constexpr (channels == 2)
      partial[Long(rhs + h) * gridDim.x + blockIdx.x] = shared[blockDim.x];
  }
}

// Large blocks need a lower register budget. Dispatch the compiler's launch
// bound independently of the exact width selected by Qlattice.
template <Int usual_bound = 512, typename Launch>
inline void mscg_launch_bound(Int threads, Launch launch)
{
  if (threads > 512)
    launch(std::integral_constant<Int, 1024>{});
  else if (threads > usual_bound)
    launch(std::integral_constant<Int, 512>{});
  else
    launch(std::integral_constant<Int, usual_bound>{});
}

template <Int channels, Int max_threads = 512, typename Acc, typename Term>
__global__ void __launch_bounds__(max_threads)
    mscg_reduce_terms(Acc* partial, Long length, Int rhs, const Int* ids,
                      Term term)
{
  extern __shared__ double reduction_shared[];
  mscg_accumulate_blocks<channels>(partial,
                                   reinterpret_cast<Acc*>(reduction_shared),
                                   length, rhs, ids, term);
}

template <Int channels, typename Acc, typename Term>
inline void mscg_launch_terms(Acc* partial, Long length, Int rhs, Long blocks,
                              Int threads, const MSCGActiveRHS& active,
                              Term term)
{
  const dim3 grid(blocks, active.size(rhs));
  const size_t shared = channels * threads * sizeof(Acc);
  mscg_launch_bound(threads, [&](auto bound) {
    mscg_reduce_terms<channels, decltype(bound)::value>
        <<<grid, threads, shared>>>(partial, length, rhs, active.indices(rhs),
                                    term);
  });
  qacc_Errchk(qacc_GetLastError());
}

template <typename Acc>
__device__ void mscg_finish_row(const Acc* input, Acc* result, Acc* shared,
                                Long length, Int h, Int trace_rhs)
{
  Acc sum = Acc(0.0);
  for (Long i = threadIdx.x; i < length; i += blockDim.x) {
    mscg_trace_rhs_work(MSCGRHSWork::reduction, trace_rhs);
    sum = mscg_acc_add(sum, input[Long(h) * length + i]);
  }
  mscg_block_sum(shared, sum);
  if (threadIdx.x == 0) result[h] = shared[0];
}

template <typename Acc>
__global__ void mscg_sum_partial(const Acc* input, Acc* result, Long length,
                                 const Int* ids, Int active, Int rhs)
{
  extern __shared__ double reduction_shared[];
  const Int h = mscg_selected_row(ids, blockIdx.x, active, rhs);
  mscg_finish_row(input, result, reinterpret_cast<Acc*>(reduction_shared),
                  length, h, h % rhs);
}

template <Int channels, typename Acc>
inline void mscg_finish_block_terms(const Acc* partial, Acc* result,
                                    Long blocks, Int rhs,
                                    const MSCGActiveRHS& active, Int threads)
{
  const Int n = active.size(rhs);
  if (n != rhs)
    qacc_Errchk(qacc_MemsetAsync(
        result, 0, size_t(rhs) * channels * sizeof(Acc), nullptr));
  if (n) {
    mscg_sum_partial<<<channels * n, threads, threads * sizeof(Acc)>>>(
        partial, result, blocks, active.indices(rhs), n, rhs);
    qacc_Errchk(qacc_GetLastError());
  }
}
#endif

template <Int channels, typename Acc, typename Term>
inline void mscg_reduce_host(Acc* result, Long length, Int rhs,
                             const MSCGActiveRHS& active, Term term)
{
  std::fill_n(result, channels * rhs, Acc(0.0));
  const Int n = active.size(rhs);
  const Int* ids = n == rhs ? nullptr : active.host;
  for (Int row = 0; row < n; ++row) {
    const Int h = ids ? ids[row] : row;
    Acc sum = Acc(0.0), second = Acc(0.0);
    for (Long i = 0; i < length; ++i)
      term(Long(h) * length + i, h, sum, second);
    result[h] = sum;
    if constexpr (channels == 2) result[rhs + h] = second;
  }
}

// A reusable reduction with explicitly selected accumulation precision. It is
// separate from MSCGReduction so the old default kernels and other callers keep
// their arithmetic and launch order. Only the final globally summed value is
// narrowed to double for the existing host recurrence.
// Lazy reusable reduction storage and host-facing double results
template <typename Acc>
struct MSCGTypedReduction {
  MCGBuffer<Acc> partial, result, host;
  MCGBuffer<double> output;
#ifdef QLAT_USE_ACC
  static constexpr Int output_memory = -1;
#else
  static constexpr Int output_memory = 0;
#endif
  Long blocks = 0;
  Int mrh = 0;
  Long allocations = 0;
  MPI_Comm reduction_comm = MPI_COMM_NULL;
  static_assert(std::is_same_v<Acc, double> || std::is_same_v<Acc, RealDD>,
                "Unsupported solver precision");

  template <typename V>
  void resize_one(V& v, Long n, Int memory, const char* name)
  {
    if (v.size() < size_t(n) || v.GPU != memory) {
      v.resize(n, memory);
      MCG_TEST_NAME(v, name);
      ++allocations;
    }
  }

  void prepare(Long nblocks, Int rhs)
  {
    blocks = nblocks;
    mrh = rhs;
#ifdef QLAT_USE_ACC
    resize_one(partial, Long(blocks) * rhs, 1, "reduction.partial");
    resize_one(result, rhs, 1, "reduction.result");
#endif
#ifdef __NO_GPU_DIRECT__
    const Int host_memory = std::is_same_v<Acc, RealDD> ? 0 : output_memory;
#else
    const Int host_memory = output_memory;
#endif
    resize_one(host, rhs, host_memory, "reduction.host");
    if constexpr (!std::is_same_v<Acc, double>)
      resize_one(output, rhs, output_memory, "reduction.output");
  }

  template <Int channels>
  const double* finish(const MSCGActiveRHS& active, Int threads)
  {
    TIMERB("mcg reduction");
    const Int storage_rhs = mrh / channels;
    mscg_trace_selection("reduction_finish", active, storage_rhs);
    Acc* values = host.data();
//
#ifdef QLAT_USE_ACC
    {
      TIMERC("mcg reduction local completion");
      {
        mscg_finish_block_terms<channels>(partial.data(), result.data(), blocks,
                                          storage_rhs, active, threads);
      }
      {
        qacc_Errchk(qacc_StreamSynchronize(nullptr));
      }
      values = result.data();
    }
#ifdef __NO_GPU_DIRECT__
    // RealDD uses gather and broadcast, so give the shared sum a host buffer.
    if constexpr (std::is_same_v<Acc, RealDD>) {
      copy_mem(host.data(), MemType::Cpu, values, MemType::Acc,
               Long(mrh) * sizeof(Acc));
      values = host.data();
    }
#endif
#endif
    const MPI_Comm* comm =
        reduction_comm == MPI_COMM_NULL ? nullptr : &reduction_comm;
    {
      TIMERC("mcg reduction MPI");
      if constexpr (std::is_same_v<Acc, double>)
        sum_all_size(values, mrh, MemType::Acc, comm);
      else
        sum_all_mpi(values, mrh, comm);
    }
#ifdef QLAT_USE_ACC
    if (values != host.data()) {
      TIMERC("mcg reduction readback");
      copy_mem(host.data(), MemType::Uvm, values, MemType::Acc,
               Long(mrh) * sizeof(Acc));
    }
#endif
    if constexpr (std::is_same_v<Acc, double>) {
      return host.data();
    } else {
      for (Int h = 0; h < mrh; ++h) output[h] = double(host[h]);
      return output.data();
    }
  }

  template <Int channels, typename Term>
  void launch(Long length, Int rhs, const MSCGActiveRHS& active, Int threads,
              Term term)
  {
#ifdef QLAT_USE_ACC
    if (!active.size(rhs)) return;
    mscg_launch_terms<channels>(partial.data(), length, rhs, blocks, threads,
                                active, term);
#else
    mscg_reduce_host<channels>(host.data(), length, rhs, active, term);
#endif
  }

  template <typename T, Int channels = 1, typename Layout, typename Term>
  const double* fused(Long length, Int rhs, bool color_sum,
                      const Layout& layout, bool public_vectors,
                      const MSCGActiveRHS& active, const char* phase, Term term)
  {
    const Int threads = mscg_threads<T>();
    const Long entries = color_sum ? length / 3 : length;
    Qassert(!color_sum || length % 3 == 0);
    prepare(mscg_reduction_blocks(entries, threads), channels * rhs);
    mscg_trace_selection(phase, active, rhs);
    if (color_sum) {
      const MSCGColorTerms<T, Layout, Term> color_terms{layout, term, entries,
                                                        public_vectors};
      launch<channels>(entries, rhs, active, threads, color_terms);
    } else {
      launch<channels>(entries, rhs, active, threads, term);
    }
    return finish<channels>(active, threads);
  }

  template <typename T, typename Layout>
  const double* dot(const T* a, const T* b, Long length, Int rhs,
                    bool color_sum, const Layout& layout,
                    bool public_vectors = false,
                    const MSCGActiveRHS& active = {})
  {
    return fused<T>(length, rhs, color_sum, layout, public_vectors, active,
                    "dot", MSCGDotTerm<T>{a, b});
  }

  template <typename T, typename Scalar, typename Layout>
  const double* residual_norm(T* residual, const T* ap, const double* alpha,
                              Long length, Int rhs, bool color_sum,
                              const Layout& layout,
                              const MSCGActiveRHS& active = {})
  {
    return fused<T>(length, rhs, color_sum, layout, false, active, "residual",
                    MSCGResidualTerm<T, Scalar>{residual, ap, alpha});
  }
};

template <typename Acc>
struct MSCGPairedReduction : MSCGTypedReduction<Acc> {
  template <typename T, typename Scalar, typename Layout>
  const double* residual_cg_norm(T* residual, const T* ap, const double* alpha,
                                 Long length, Int rhs, bool color_sum,
                                 const Layout& layout,
                                 const MSCGActiveRHS& active = {})
  {
    return this->template fused<T, 2>(
        length, rhs, color_sum, layout, false, active, "paired",
        MSCGPairedTerm<T, Scalar>{residual, ap, alpha});
  }
};
}  // namespace qlat
#endif
