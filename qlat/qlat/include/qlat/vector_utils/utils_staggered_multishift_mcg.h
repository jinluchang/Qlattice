#ifndef UTILS_STAGGERED_MULTISHIFT_MCG_H
#define UTILS_STAGGERED_MULTISHIFT_MCG_H
#pragma once

/* Custom staggered multishift CG.
 * Public offsets are 4*m*m; output rows are shift-major then RHS-major.
 * Precision, temporal batching, shift retirement, and refinement retain their
 * existing options. Split transport uses cached bounded host MPI buffers.
 * Production calls print one completion summary by default; -1 is silent.
 * Startup reference tests and allocation bookkeeping are compiled only into
 * the retained Btest control with QLAT_MCG_TESTING.
 */

#include <color_spinor_field_order.h>
#include <malloc_quda.h>
#include <qlat-utils/type-traits.h>

#include <cctype>
#include <chrono>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>

#include "utils_multi_shift_cg.h"
#include "utils_multi_shift_cg_typed.h"
#include "utils_quda_inverter.h"
#include "utils_staggered_mcg_gauge.h"
#include "utils_staggered_mcg_transport.h"
#include "utils_staggered_simple.h"
#include "utils_vector_cs.h"

namespace qlat
{

/*
  export qlat_quda_mcg_type=0
  export qlat_splited_mrh_grid="2 2 1 1"
  export qlat_mcg_split_mass_threshold=0.05
  export qlat_multi_refine=0
  export qlat_mcg_compute_true_res=0
  export qlat_quda_verbos=0

  #
  export qlat_quda_mcg_type=0
  export qlat_splited_mrh_grid="2 2 1 1"

  # Split when the smallest mass is strictly below this threshold.
  # Set before constructing qinv. Unset/0 disables splitting.
  export qlat_mcg_split_mass_threshold=0.05

  # Batched RHS, temporal window scaled by the number of shifts, caller-specified iteration limit.
  export qlat_mcg_temporal_batch_factor=1
  export qlat_mcg_single_rhs=0
  export qlat_mcg_max_temporal_batch=0
  export qlat_mcg_validate_config=1
  export qlat_mcg_maxiter=0

  # Default arithmetic and application-owned storage.
  export qlat_mcg_allocator=0
  export qlat_mcg_shift_stop=1
  export qlat_mcg_beta=0
  export qlat_mcg_mixed_accumulation=0
  export qlat_mcg_reduction_precision=0
  export qlat_mcg_color_sum=0
  # The first reduction pass targets this many input entries per thread.
  export qlat_mcg_reduction_items_per_thread=64
  # Single-precision kernels launch with twice the configured width.
  export q_acc_num_threads=32

  # Residual checks/refinement: 0=off, 1=check, 2=check and refine.
  export qlat_multi_refine=0
  export qlat_multi_refine_iter=1000
  export qlat_mcg_compute_true_res=0

  # Geometry check; verbosity 0 prints the one-line MCG completion summary.
  export qlat_quda_check_geometry=1
  export qlat_quda_verbos=0

  # Memory output: 0=off, 1=end, 2=start/end, 3=parent-stage diagnostics too.
  export qlat_mcg_print_mem=0
*/

// Process settings and policy resolution
// Custom site storage is application-owned.  Keep explicit errors for retired
// opt-ins so old scripts cannot silently select different allocation semantics.
inline MCGAllocatorHooks staggered_mcg_allocator()
{
  static const bool validated = [] {
    const char* value = std::getenv("qlat_mcg_allocator");
    if (value && std::strcmp(value, "0"))
      throw std::invalid_argument(
          "qlat_mcg_allocator supports direct application storage only (unset "
          "or 0); QUDA pool allocation is retired");
    return true;
  }();
  (void)validated;
  MCGAllocatorHooks hooks;
  hooks.reserved_device_bytes = quda::device_allocated;
  return hooks;
}

inline Int staggered_mcg_print_mem_level()
{
  static const Long level = qlat::get_env_long_default("qlat_mcg_print_mem", 0);
  if (level < 0 || level > 3)
    throw std::invalid_argument("qlat_mcg_print_mem must be 0, 1, 2, or 3");
  return Int(level);
}

// Optional check-only work. Refinement always retains its required checks.
inline bool staggered_mcg_compute_true_res_enabled()
{
  static const bool enabled = [] {
    const Long value =
        qlat::get_env_long_default("qlat_mcg_compute_true_res", 0);
    if (value < 0 || value > 1)
      throw std::invalid_argument("qlat_mcg_compute_true_res must be 0 or 1");
    return value != 0;
  }();
  return enabled;
}

// Automatic GPU probes are diagnostic work, independent of the inexpensive
// layout contract checks cached by configuration. Explicit validate_* calls
// below still request a once-per-public-type probe, regardless of this flag.
inline bool staggered_mcg_layout_probe_enabled()
{
  static const bool enabled = [] {
    const Long value =
        qlat::get_env_long_default("qlat_mcg_validate_layout", 0);
    if (value < 0 || value > 1)
      throw std::invalid_argument("qlat_mcg_validate_layout must be 0 or 1");
    return value != 0;
  }();
  return enabled;
}

struct StaggeredMCGAlgorithmConfig {
  MSCGShiftStopPolicy shift_stop = MSCGShiftStopPolicy::precision_epsilon;
  MSCGBetaPolicy beta = MSCGBetaPolicy::norm_ratio;
  bool single_rhs = false;
  Int max_temporal_batch = 0;
};

inline const StaggeredMCGAlgorithmConfig& get_staggered_mcg_algorithm_config()
{
  static const StaggeredMCGAlgorithmConfig config = [] {
    const Long stop = qlat::get_env_long_default("qlat_mcg_shift_stop", 1);
    const Long beta = qlat::get_env_long_default("qlat_mcg_beta", 0);
    const Long single_rhs =
        qlat::get_env_long_default("qlat_mcg_single_rhs", 0);
    const Long max_temporal_batch =
        qlat::get_env_long_default("qlat_mcg_max_temporal_batch", 0);
    if (stop < 0 || stop > 1)
      throw std::invalid_argument(
          "qlat_mcg_shift_stop must be 0 (requested) or 1 (precision epsilon)");
    if (beta < 0 || beta > 1)
      throw std::invalid_argument(
          "qlat_mcg_beta must be 0 (norm ratio) or 1 (QUDA modified beta)");
    if (single_rhs < 0 || single_rhs > 1)
      throw std::invalid_argument(
          "qlat_mcg_single_rhs must be 0 (batched RHS) or 1 (single RHS)");
    if (max_temporal_batch < 0 ||
        max_temporal_batch > std::numeric_limits<Int>::max())
      throw std::invalid_argument(
          "qlat_mcg_max_temporal_batch must be 0 (no cap) or a positive value "
          "fitting Int");
    StaggeredMCGAlgorithmConfig value;
    value.shift_stop = stop ? MSCGShiftStopPolicy::precision_epsilon
                            : MSCGShiftStopPolicy::requested;
    value.beta = beta ? MSCGBetaPolicy::quda : MSCGBetaPolicy::norm_ratio;
    value.single_rhs = single_rhs != 0;
    value.max_temporal_batch = Int(max_temporal_batch);
    return value;
  }();
  return config;
}

inline bool staggered_mcg_single_accumulation(const MSCGOptions& options)
{
  return options.accumulation == MSCGAccumulationPolicy::single ||
         options.accumulation == MSCGAccumulationPolicy::inherit;
}

// Resolve accumulation options before determining the history precision.
// D/F single accumulation borrows float outputs even though public I/O is
// double.
template <typename Ty>
inline Int staggered_mcg_effective_temporal_cap(QudaPrecision krylov,
                                                const MSCGOptions& options)
{
  const Int cap = get_staggered_mcg_algorithm_config().max_temporal_batch;
  const bool single_histories = krylov == QUDA_SINGLE_PRECISION &&
                                (std::is_same_v<Ty, ComplexF> ||
                                 staggered_mcg_single_accumulation(options));
  if (single_histories && cap > 0)
    return cap > std::numeric_limits<Int>::max() / 2
               ? std::numeric_limits<Int>::max()
               : 2 * cap;
  return cap;
}

inline double staggered_mcg_temporal_batch_factor()
{
  static const double factor = [] {
    const char* text = std::getenv("qlat_mcg_temporal_batch_factor");
    if (!text) return 1.0;
    char* end = nullptr;
    const double value = std::strtod(text, &end);
    if (end == text) return std::numeric_limits<double>::quiet_NaN();
    while (std::isspace(static_cast<unsigned char>(*end))) ++end;
    return *end ? std::numeric_limits<double>::quiet_NaN() : value;
  }();
  return factor;
}

template <typename Ty>
inline Int resolve_staggered_mcg_temporal_batch(Int requested, size_t shifts,
                                                QudaPrecision krylov,
                                                const MSCGOptions& options)
{
  // Validate first, retaining host-only and single-shift behavior.
  Int window = resolve_mscg_temporal_batch(requested, shifts);
#ifdef QLAT_USE_ACC
  if (requested == 0 && shifts > 1) {
    const double factor = staggered_mcg_temporal_batch_factor();
    if (!std::isfinite(factor) || factor <= 0)
      throw std::invalid_argument("qlat_mcg_temporal_batch_factor must be finite and positive");
    const double scaled = std::floor(double(shifts) * factor);
    if (scaled > std::numeric_limits<Int>::max())
      throw std::invalid_argument("qlat_mcg_temporal_batch_factor yields a batch exceeding Int");
    window = std::max<Int>(1, Int(scaled));
  }
#endif
  const Int cap = staggered_mcg_effective_temporal_cap<Ty>(krylov, options);
  return cap > 0 ? std::min(window, cap) : window;
}

// Explicit caller policies override process settings; generic solver callers
// never read these environment variables. Resolve before solving AND logging.
inline MSCGOptions resolve_staggered_mcg_options(MSCGOptions options)
{
  const auto& config = get_staggered_mcg_algorithm_config();
  //
  const bool compute_true_res = staggered_mcg_compute_true_res_enabled();
  if (!options.compute_true_res.has_value())
    options.compute_true_res = compute_true_res;
  if (options.shift_stop == MSCGShiftStopPolicy::inherit)
    options.shift_stop = config.shift_stop;
  if (options.beta == MSCGBetaPolicy::inherit) options.beta = config.beta;
  const auto accumulation = get_mcg_mixed_accumulation();
  if (options.accumulation == MSCGAccumulationPolicy::inherit && accumulation)
    options.accumulation = accumulation == 1
                               ? MSCGAccumulationPolicy::single
                               : MSCGAccumulationPolicy::double_precision;
  return options;
}

// Keep native double and Krylov indices independent. The generic path uses
// QUDA's accessor, including native packing introduced by later QUDA versions.
// Native layout contracts and optional startup probes
template <Int Order, typename Accessor>
qacc Long staggered_mcg_index(const Accessor& accessor, bool generic, Long site,
                              Int color, Long sites, std::true_type)
{
  if (!generic) return mscg_native_index<Order>(site, color, sites);
  return accessor.index(0, site, 0, color, 0, sites);
}
template <Int Order, typename Accessor>
qacc Long staggered_mcg_index(const Accessor& accessor, bool, Long site,
                              Int color, Long sites, std::false_type)
{
  return accessor.index(0, site, 0, color, 0, sites);
}

template <typename T>
struct staggered_mcg_layout {
  using Scalar =
      std::conditional_t<sizeof(T) == sizeof(ComplexD), double, float>;
  quda::colorspinor::AccessorCB<double, 1, 3, 1, QUDA_NATIVE_FIELD_ORDER> d;
  quda::colorspinor::AccessorCB<Scalar, 1, 3, 1, QUDA_NATIVE_FIELD_ORDER> t;
  bool generic = false;
  static constexpr bool krylov_arithmetic = true;
  static constexpr Int double_order =
      quda::colorspinor::get_vector_order<double>(6);
  static constexpr Int storage_order =
      quda::colorspinor::get_vector_order<Scalar>(6);

  qacc Long double_index(Long site, Int color, Long sites) const
  {
    return staggered_mcg_index<double_order>(
        d, generic, site, color, sites, std::integral_constant < bool,
        double_order == 2 || double_order == 4 > {});
  }

  qacc Long storage_index(Long site, Int color, Long sites) const
  {
    return staggered_mcg_index<storage_order>(
        t, generic, site, color, sites, std::integral_constant < bool,
        storage_order == 2 || storage_order == 4 > {});
  }

  template <typename U>
  qacc Long public_index(Long site, Int color, Long sites) const
  {
    if (sizeof(U) == sizeof(T))
      return storage_index(site, color, sites);
    else
      return double_index(site, color, sites);
  }
};

inline void check_staggered_mcg_param(const quda::ColorSpinorParam& p,
                                      QudaPrecision precision, Long sites)
{
  auto fail = [&](const char* reason) {
    std::ostringstream out;
    out << "MCG ordering validation: " << reason
        << " (field_order=" << int(p.fieldOrder)
        << ", precision=" << int(p.Precision())
        << ", configured D/F=" << QUDA_ORDER_DOUBLE << "/" << QUDA_ORDER_SINGLE
        << ")";
    throw std::runtime_error(out.str());
  };
  if (p.fieldOrder != QUDA_NATIVE_FIELD_ORDER)
    fail("unsupported/unknown device field order");
  if (p.Precision() != precision || p.location != QUDA_CUDA_FIELD_LOCATION)
    fail("unexpected precision/location");
  if (p.nSpin != 1 || p.nColor != 3 || p.nVec != 1 || p.nVec_actual != 1)
    fail("expected one staggered vector");
  if (p.siteSubset != QUDA_PARITY_SITE_SUBSET ||
      p.siteOrder != QUDA_EVEN_ODD_SITE_ORDER)
    fail("unexpected parity/site ordering");
  if (p.pad != 0 || p.is_composite || p.is_component)
    fail("padded/composite fields are unsupported");
  if (p.nDim != 4) fail("expected four-dimensional staggered geometry");
  Long volume = 1;
  for (Int j = 0; j < p.nDim; ++j) {
    if (p.x[j] <= 0) fail("invalid field extent");
    volume *= p.x[j];
  }
  if (volume != sites) fail("field geometry does not match qinv parity volume");
}

// Expensive double-input native-layout self-test, including mixed D/F.
inline void probe_staggered_mcg_ordering(quda_inverter& qinv, Int mrh)
{
  MCGAllocatorScope allocator(qinv.mcg_type == 0 ? staggered_mcg_allocator()
                                                 : mcg_allocator_hooks());
  const Long sites = qinv.geo().local_volume() / 2, L = sites * 3, N = L * mrh;
  const auto start = std::chrono::steady_clock::now();
  MCGBuffer<ComplexD> nativeD(N);
  MCGBuffer<ComplexF> nativeF(N), converted(N);
  std::vector<ComplexD> host(L), back(L), rawD(N);
  std::vector<ComplexF> rawF(N), rawConverted(N);
  staggered_mcg_layout<ComplexF> layout;
  auto value = [&](Int h, Long site, Int color) {
    const Long index = Long(h) * L + site * 3 + color;
    // Pair of exactly representable floats, unique throughout the buffer.
    return ComplexD(double(index % 1048576 + 1), -double(index / 1048576 + 1));
  };
  auto mismatch = [&](const char* stage, Int h, Long site, Int color,
                      ComplexD expected, ComplexD actual) {
    std::ostringstream out;
    out << "MCG ordering validation failed at " << stage << ", rhs=" << h
        << ", site=" << site << ", color=" << color << ", expected=" << expected
        << ", actual=" << actual << ", configured D/F=" << QUDA_ORDER_DOUBLE
        << '/' << QUDA_ORDER_SINGLE << ", effective D/F=" << layout.double_order
        << '/' << layout.storage_order;
    throw std::runtime_error(out.str());
  };
  for (Int h = 0; h < mrh; ++h) {
    for (Long site = 0; site < sites; ++site)
      for (Int color = 0; color < 3; ++color)
        host[site * 3 + color] = value(h, site, color);
    auto hp = qinv.cs_gpuD;
    hp.location = QUDA_CPU_FIELD_LOCATION;
    hp.mem_type = QUDA_MEMORY_HOST;
    hp.fieldOrder = QUDA_SPACE_SPIN_COLOR_FIELD_ORDER;
    hp.create = QUDA_REFERENCE_FIELD_CREATE;
    hp.v = host.data();
    quda::ColorSpinorField hf(hp);
    hp.v = back.data();
    quda::ColorSpinorField output(hp);
    auto dp = qinv.cs_gpuD, fp = qinv.cs_gpuF;
    dp.create = fp.create = QUDA_REFERENCE_FIELD_CREATE;
    dp.v = nativeD.data() + h * L;
    fp.v = nativeF.data() + h * L;
    quda::ColorSpinorField df(dp), ff(fp);
    // copy() uses Bytes(). Reject alignment padding before a tightly packed
    // RHS buffer can be overrun; reference construction itself never writes.
    if (df.Bytes() != size_t(L) * sizeof(ComplexD) ||
        ff.Bytes() != size_t(L) * sizeof(ComplexF) ||
        df.Stride() != size_t(sites) || ff.Stride() != size_t(sites))
      throw std::runtime_error(
          "MCG ordering validation: native field bytes/stride exceed tightly "
          "packed RHS buffers");
    auto check_raw = [&](const char* stage, bool single) {
      if (single)
        cpy_GPU(rawF.data() + h * L, nativeF.data() + h * L, L, 0, 1);
      else
        cpy_GPU(rawD.data() + h * L, nativeD.data() + h * L, L, 0, 1);
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color) {
          const ComplexD expected = value(h, site, color);
          const ComplexD actual =
              single
                  ? ComplexD(
                        rawF[h * L + layout.storage_index(site, color, sites)])
                  : rawD[h * L + layout.double_index(site, color, sites)];
          if (actual != expected)
            mismatch(stage, h, site, color, expected, actual);
        }
    };
    df.copy(hf);
    ff.copy(hf);
    check_raw("host-to-native-double", false);
    check_raw("host-to-native-float", true);
    for (const auto* field : {&df, &ff}) {
      output.copy(*field);
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color)
          if (back[site * 3 + color] != value(h, site, color))
            mismatch("native-to-host", h, site, color, value(h, site, color),
                     back[site * 3 + color]);
    }
    ff.copy(df);
    check_raw("QUDA-double-to-float", true);
    df.copy(ff);
    check_raw("QUDA-float-to-double", false);
  }
  // Compare specialized and generic initialization against QUDA's raw result.
  for (bool generic : {false, true}) {
    layout.generic = generic;
#ifdef QLAT_USE_ACC
    const Int threads = mscg_threads<ComplexF>();
    mscg_initialize_vectors<<<dim3(1 + (L - 1) / threads, mrh), threads>>>(
        nativeD.data(), converted.data(), nativeF.data(),
        static_cast<ComplexF* const*>(nullptr), 1, sites, layout);
    Qassert(qacc_GetLastError() == qacc_Success);
    qacc_barrier(dummy);
#else
    for (Int h = 0; h < mrh; ++h)
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color)
          converted[h * L + layout.storage_index(site, color, sites)] =
              ComplexF(
                  nativeD[h * L + layout.double_index(site, color, sites)]);
#endif
    cpy_GPU(rawConverted.data(), converted.data(), N, 0, 1);
    for (Int h = 0; h < mrh; ++h)
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color) {
          const ComplexD actual = ComplexD(
              rawConverted[h * L + layout.storage_index(site, color, sites)]);
          if (actual != value(h, site, color))
            mismatch(generic ? "MCG-generic-conversion"
                             : "MCG-specialized-conversion",
                     h, site, color, value(h, site, color), actual);
        }
  }
  if (qinv.quda_verbos >= 2)
    qmessage(
        "BENCH_LAYOUT,%d,%d,%d,%d,%d,%.12e,1\n", QUDA_ORDER_DOUBLE,
        QUDA_ORDER_SINGLE, layout.double_order, layout.storage_order, mrh,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count());
}

// All-single input also probes its native public layout and both initialization
// paths, without constructing a double-I/O field or changing qinv precision.
inline void probe_staggered_mcg_ordering_single(quda_inverter& qinv, Int mrh)
{
  MCGAllocatorScope allocator(qinv.mcg_type == 0 ? staggered_mcg_allocator()
                                                 : mcg_allocator_hooks());
  const Long sites = qinv.geo().local_volume() / 2, L = sites * 3, N = L * mrh;
  const auto start = std::chrono::steady_clock::now();
  MCGBuffer<ComplexF> native(N), converted(N);
  std::vector<ComplexF> host(L), back(L), raw(N);
  staggered_mcg_layout<ComplexF> layout;
  auto value = [&](Int h, Long site, Int color) {
    const Long index = Long(h) * L + site * 3 + color;
    return ComplexF(float(index % 1048576 + 1), -float(index / 1048576 + 1));
  };
  auto check_raw = [&] {
    for (Int h = 0; h < mrh; ++h)
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color)
          if (raw[h * L + layout.storage_index(site, color, sites)] !=
              value(h, site, color))
            throw std::runtime_error(
                "MCG ordering validation: single native layout mismatch");
  };
  for (Int h = 0; h < mrh; ++h) {
    for (Long site = 0; site < sites; ++site)
      for (Int color = 0; color < 3; ++color)
        host[site * 3 + color] = value(h, site, color);
    auto hp = qinv.cs_gpuF;
    hp.location = QUDA_CPU_FIELD_LOCATION;
    hp.mem_type = QUDA_MEMORY_HOST;
    hp.fieldOrder = QUDA_SPACE_SPIN_COLOR_FIELD_ORDER;
    hp.create = QUDA_REFERENCE_FIELD_CREATE;
    hp.v = host.data();
    quda::ColorSpinorField hf(hp);
    hp.v = back.data();
    quda::ColorSpinorField output(hp);
    auto fp = qinv.cs_gpuF;
    fp.create = QUDA_REFERENCE_FIELD_CREATE;
    fp.v = native.data() + h * L;
    quda::ColorSpinorField ff(fp);
    if (ff.Bytes() != size_t(L) * sizeof(ComplexF) ||
        ff.Stride() != size_t(sites))
      throw std::runtime_error(
          "MCG ordering validation: native field bytes/stride exceed tightly "
          "packed RHS buffers");
    ff.copy(hf);
    output.copy(ff);
    for (Long i = 0; i < L; ++i)
      if (back[i] != host[i])
        throw std::runtime_error(
            "MCG ordering validation: single native round-trip mismatch");
  }
  cpy_GPU(raw.data(), native.data(), N, 0, 1);
  check_raw();
  for (bool generic : {false, true}) {
    layout.generic = generic;
#ifdef QLAT_USE_ACC
    const Int threads = mscg_threads<ComplexF>();
    mscg_initialize_vectors<<<dim3(1 + (L - 1) / threads, mrh), threads>>>(
        native.data(), converted.data(), native.data(),
        static_cast<ComplexF* const*>(nullptr), 1, sites, layout);
    Qassert(qacc_GetLastError() == qacc_Success);
    qacc_barrier(dummy);
#else
    for (Int h = 0; h < mrh; ++h)
      for (Long site = 0; site < sites; ++site)
        for (Int color = 0; color < 3; ++color)
          converted[h * L + layout.storage_index(site, color, sites)] =
              native[h * L + layout.template public_index<ComplexF>(site, color,
                                                                    sites)];
#endif
    cpy_GPU(raw.data(), converted.data(), N, 0, 1);
    check_raw();
  }
  if (qinv.quda_verbos >= 2)
    qmessage(
        "BENCH_LAYOUT,%d,%d,%d,%d,%d,%.12e,1\n", QUDA_ORDER_DOUBLE,
        QUDA_ORDER_SINGLE, layout.double_order, layout.storage_order, mrh,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count());
}

template <typename U>
inline bool staggered_mcg_ordering_self_test_once(quda_inverter& qinv, Int mrh)
{
  bool probed = false;
  static const bool ordering_validated = [&] {
    if (std::is_same_v<U, ComplexD>)
      probe_staggered_mcg_ordering(qinv, mrh);
    else
      probe_staggered_mcg_ordering_single(qinv, mrh);
    probed = true;
    return true;
  }();
  (void)ordering_validated;
  return probed;
}

// Local contract validators, invoked once per metadata configuration by the
// solve cache.
inline void check_staggered_mcg_ordering(quda_inverter& qinv, Int mrh = 1)
{
  const Long sites = qinv.geo().local_volume() / 2;
  if (mrh <= 0 || qinv.inv_param.dirac_order != QUDA_INTERNAL_DIRAC_ORDER ||
      qinv.inv_param.cpu_prec != QUDA_DOUBLE_PRECISION ||
      qinv.inv_param.cuda_prec != QUDA_DOUBLE_PRECISION ||
      (qinv.inv_param.cuda_prec_sloppy != QUDA_SINGLE_PRECISION &&
       qinv.inv_param.cuda_prec_sloppy != QUDA_DOUBLE_PRECISION))
    throw std::runtime_error(
        "MCG ordering validation: expected double native I/O and float/double "
        "sloppy precision");
  check_staggered_mcg_param(qinv.cs_gpuD, QUDA_DOUBLE_PRECISION, sites);
  check_staggered_mcg_param(qinv.cs_gpuF, QUDA_SINGLE_PRECISION, sites);
}

inline void check_staggered_mcg_ordering_single(quda_inverter& qinv,
                                                Int mrh = 1)
{
  const Long sites = qinv.geo().local_volume() / 2;
  if (mrh <= 0 || qinv.inv_param.dirac_order != QUDA_INTERNAL_DIRAC_ORDER ||
      qinv.inv_param.cpu_prec != QUDA_SINGLE_PRECISION ||
      qinv.inv_param.cuda_prec != QUDA_SINGLE_PRECISION ||
      qinv.inv_param.cuda_prec_sloppy != QUDA_SINGLE_PRECISION)
    throw std::runtime_error(
        "MCG ordering validation: expected single native I/O and single sloppy "
        "precision");
  check_staggered_mcg_param(qinv.cs_gpuF, QUDA_SINGLE_PRECISION, sites);
}

// Explicit validation requests the expensive probe once per public type and
// process, including across inverters, RHS changes and cache clears. Return
// true only for the call that actually performed it.
inline bool validate_staggered_mcg_ordering(quda_inverter& qinv, Int mrh = 1)
{
  check_staggered_mcg_ordering(qinv, mrh);
  return staggered_mcg_ordering_self_test_once<ComplexD>(qinv, mrh);
}

inline bool validate_staggered_mcg_ordering_single(quda_inverter& qinv,
                                                   Int mrh = 1)
{
  check_staggered_mcg_ordering_single(qinv, mrh);
  return staggered_mcg_ordering_self_test_once<ComplexF>(qinv, mrh);
}

using StaggeredMCGSignature = std::vector<unsigned long long>;
inline StaggeredMCGSignature staggered_mcg_ordering_signature(
    const quda_inverter& q, int public_bytes)
{
  StaggeredMCGSignature key{
      static_cast<unsigned long long>(public_bytes),
      static_cast<unsigned long long>(q.geo().local_volume()),
      static_cast<unsigned long long>(q.inv_param.dirac_order),
      static_cast<unsigned long long>(q.inv_param.cpu_prec),
      static_cast<unsigned long long>(q.inv_param.cuda_prec),
      static_cast<unsigned long long>(q.inv_param.cuda_prec_sloppy)};
  auto add = [&](const quda::ColorSpinorParam& p) {
    for (auto v :
         {int(p.fieldOrder), int(p.Precision()), int(p.location), p.nSpin,
          p.nColor, p.nVec, p.nVec_actual, int(p.siteSubset), int(p.siteOrder),
          p.pad, int(p.is_composite), int(p.is_component), p.nDim})
      key.push_back(v);
    for (int d = 0; d < 4; ++d) key.push_back(p.x[d]);
  };
  if (public_bytes == sizeof(ComplexD)) add(q.cs_gpuD);
  add(q.cs_gpuF);
  return key;
}
inline std::map<const void*, std::map<StaggeredMCGSignature, bool>>&
staggered_mcg_ordering_cache()
{
  static std::map<const void*, std::map<StaggeredMCGSignature, bool>> cache;
  return cache;
}
#ifdef QLAT_MCG_TESTING
inline size_t staggered_mcg_ordering_runs = 0;
#endif
template <typename U>
inline bool check_staggered_mcg_ordering_for_solve(quda_inverter& qinv, Int mrh)
{
  mcg_transport::require_local(mrh > 0, "invalid ordering RHS count");
  auto key = staggered_mcg_ordering_signature(qinv, sizeof(U));
  auto& cache = staggered_mcg_ordering_cache()[&qinv];
  if (cache.find(key) == cache.end()) {
    if (std::is_same_v<U, ComplexD>)
      check_staggered_mcg_ordering(qinv, mrh);
    else
      check_staggered_mcg_ordering_single(qinv, mrh);
    cache.emplace(std::move(key), true);
#ifdef QLAT_MCG_TESTING
    ++staggered_mcg_ordering_runs;
#endif
  }
#ifdef QLAT_MCG_TESTING
  if (staggered_mcg_layout_probe_enabled())
    return staggered_mcg_ordering_self_test_once<U>(qinv, mrh);
#endif
  return false;
}

// Local matrix follows utils_stagger_eigen.h's MRH Dslash/DslashXpay sequence.
// quda_inverter manages resident links and Dirac operators. This adapter owns
// only spinor views/workspace; refresh() prepares the inverter before a solve.
// QUDA matrix adapter, reusable fields and cache lifetime
template <typename T>
struct staggered_mcg_matrix {
  MCGBuffer<Int> precise_rhs_indices;
  std::unique_ptr<staggered_mcg_matrix<ComplexD>> precise_matrix;
  std::vector<std::vector<quda::ColorSpinorField>> fields;
  std::vector<Int> selected_rhs;
  std::array<quda::vector_ref<quda::ColorSpinorField>, 3> selected_fields;
  Int mrh = 0;
  Long length = 0;
  Geometry field_geometry;
  bool precise;
  // A ComplexF Krylov matrix can be used either by the all-single public
  // path (F/F) or by the mixed double-I/O path (D/F).  Keep that distinction
  // explicit because the ColorSpinor layout contract is different: D/F still
  // requires QUDA's double native field and single sloppy field.
  bool native_double;
  quda_inverter* qinvP;
  std::vector<MCGBuffer<T>> buf;
  Long allocations = 0;
  T* split_seed = nullptr;

  static constexpr bool staggered_reductions = true;

  staggered_mcg_matrix(quda_inverter* q, Int rhs, bool precise_ = false,
                       bool native_double_ = false)
      : precise(precise_), native_double(native_double_), qinvP(q)
  {
    if (rhs == 0)
      return;  // Reserve raw split scratch before creating child views.
    if (mcg_split_context()) {
      // Public layout was checked on the parent before entering the split.
    } else if (sizeof(T) == sizeof(ComplexD)) {
      check_staggered_mcg_ordering_for_solve<ComplexD>(*qinvP, rhs);
    } else if (native_double) {
      check_staggered_mcg_ordering_for_solve<ComplexD>(*qinvP, rhs);
    } else {
      check_staggered_mcg_ordering_for_solve<ComplexF>(*qinvP, rhs);
    }
    refresh();
    set_mrh(rhs);
  }

  ~staggered_mcg_matrix()
  {
    // Reference fields must be released before their backing buffers.
    clear_selected_rhs();
    fields.clear();
  }
  void clear_selected_rhs()
  {
    for (auto& refs : selected_fields) refs.clear();
    selected_rhs.clear();
  }
  T* seed_data() { return split_seed ? split_seed : buf[0].data(); }

  void refresh(bool prepare = true)
  {
    const auto& param = qinvP->inv_param;
    const QudaPrecision expected = sizeof(T) == sizeof(ComplexD)
                                       ? QUDA_DOUBLE_PRECISION
                                       : QUDA_SINGLE_PRECISION;
    Qassert((precise ? param.cuda_prec : param.cuda_prec_sloppy) == expected);
    if (mcg_split_context()) {
      // qinv owns child operators and reference views, as in the eigen adapter.
      // MCG retains only the application-owned raw workspace.
      Qassert(qinvP->split_setup && qinvP->split_comm_buff);
    } else if (prepare) {
      qinvP->prepare_staggered_dslash();
    }
    if (precise_matrix) precise_matrix->refresh(false);
  }

  staggered_mcg_layout<T> vector_layout(bool generic = false) const
  {
    staggered_mcg_layout<T> result;
    result.generic = generic;
    return result;
  }

  Int get_mrh() const { return mrh; }

  Long get_vsize() const { return length * mrh; }

  const Geometry& workspace_geometry() const
  {
    return mcg_split_context() ? mcg_split_context()->geometry : qinvP->geo();
  }

  void release_split_fields()
  {
    if (precise_matrix) precise_matrix->release_split_fields();
    if (mcg_split_context() && qinvP->split_comm_buff)
      qinvP->clear_split_field_views();
    clear_selected_rhs();
    fields.clear();
    mrh = 0;
    field_geometry.init();
  }

  quda::Dirac& dslash()
  {
    if (mcg_split_context()) return qinvP->split_staggered_dslash(precise);
    return qinvP->staggered_dslash(precise);
  }

  void reserve_storage(Int rhs)
  {
    const Long n = workspace_geometry().local_volume() * 3 / 2 * rhs;
    buf.resize(3);
    for (Int j = 0; j < 3; ++j) {
      if (buf[j].size() < size_t(n)) {
        buf[j].resize(n);
        ++allocations;
      }
      MCG_TEST_NAME(buf[j], "matrix." + std::to_string(j));
    }
  }

  void set_mrh(Int rhs)
  {
    Qassert(rhs > 0);
    const auto& geometry = workspace_geometry();
    const Long l = geometry.local_volume() * 3 / 2;
    // Geometry padding is not part of the field layout/cache identity.
    if (mrh == rhs && length == l && compare_geo(field_geometry, geometry))
      return;
    mrh = rhs;
    length = l;
    field_geometry = geometry;
    clear_selected_rhs();
    fields.clear();
    reserve_storage(rhs);
    if (mcg_split_context()) {
      if (precise_matrix) precise_matrix->set_mrh(rhs);
      return;  // qinv constructs child views on first use.
    }
    fields.resize(3);
    quda::ColorSpinorParam param =
        sizeof(T) == sizeof(ComplexD) ? qinvP->cs_gpuD : qinvP->cs_gpuF;
    param.create = QUDA_REFERENCE_FIELD_CREATE;
    for (Int j = 0; j < 3; ++j) {
      fields[j].resize(mrh);
      for (Int h = 0; h < mrh; ++h) {
        param.v = buf[j].data() + h * length;
        fields[j][h] = quda::ColorSpinorField(param);
        //
        if (fields[j][h].Bytes() != size_t(length) * sizeof(T) ||
            fields[j][h].Stride() != size_t(length / 3))
          throw std::runtime_error(
              "MCG ordering validation: native field bytes/stride exceed "
              "tightly packed RHS buffers");
      }
    }
    if (precise_matrix) precise_matrix->set_mrh(rhs);
  }

  void set_buf_pointers(vectorGeneric<T*>& pointers, Int rhs)
  {
    set_mrh(rhs);
    pointers.resize(3);
    for (Int j = 0; j < 3; ++j)
      pointers[j] = j == 0 ? seed_data() : buf[j].data();
  }

  void multi(T* out, T* in)
  {
    Qassert(out == buf[1].data() && in == seed_data());
    auto& dirac = dslash();
    auto& active_fields =
        mcg_split_context()
            ? qinvP->split_staggered_fields(
                  std::array<T*, 3>{seed_data(), buf[1].data(), buf[2].data()},
                  mrh)
            : fields;
    //
    {
      dirac.Dslash(active_fields[2], active_fields[0], QUDA_ODD_PARITY);
    }
    {
      dirac.DslashXpay(active_fields[1], active_fields[2], QUDA_EVEN_PARITY,
                       active_fields[0], 0.0);
    }
    mcg_synchronize_if_enabled();
  }

  void multi_seed(T* out, T* in, double sigma0)
  {
    Qassert(out == buf[1].data() && in == seed_data());
    Qassert(std::isfinite(sigma0) && sigma0 >= 0);
    // Match QUDA's staggered multi-shift driver, including the sqrt/multiply
    // rounding of 4*mass*mass, without changing the inverter-owned mass.
    const double mass = std::sqrt(sigma0 / 4.0);
    auto& dirac = dslash();
    auto& active_fields =
        mcg_split_context()
            ? qinvP->split_staggered_fields(
                  std::array<T*, 3>{seed_data(), buf[1].data(), buf[2].data()},
                  mrh)
            : fields;
    //
    {
      dirac.Dslash(active_fields[2], active_fields[0], QUDA_ODD_PARITY);
    }
    {
      dirac.DslashXpay(active_fields[1], active_fields[2], QUDA_EVEN_PARITY,
                       active_fields[0], 4 * mass * mass);
    }
    mcg_synchronize_if_enabled();
  }

  // Select existing reference fields without changing mrh, geometry or buffers.
  void multi_seed(T* out, T* in, double sigma0, const std::vector<Int>& rhs)
  {
    Qassert(!rhs.empty());
#ifdef QLAT_MCG_ACTIVE_RHS_TEST_HOOK
    QLAT_MCG_ACTIVE_RHS_TEST_HOOK(rhs, mrh);
#endif
    if (rhs.size() == size_t(mrh)) {
      multi_seed(out, in, sigma0);
      return;
    }
    Qassert(out == buf[1].data() && in == seed_data());
    auto& all =
        mcg_split_context()
            ? qinvP->split_staggered_fields(
                  std::array<T*, 3>{seed_data(), buf[1].data(), buf[2].data()},
                  mrh)
            : fields;
    if (selected_rhs != rhs) {
      clear_selected_rhs();
      selected_rhs = rhs;
      for (size_t j = 0; j < selected_fields.size(); ++j) {
        selected_fields[j].reserve(mrh);
        for (Int h : rhs) {
          Qassert(h >= 0 && h < mrh);
          selected_fields[j].push_back(all[j][h]);
        }
      }
    }
    const double mass = std::sqrt(sigma0 / 4.0);
    auto& dirac = dslash();
    dirac.Dslash(selected_fields[2], selected_fields[0], QUDA_ODD_PARITY);
    dirac.DslashXpay(selected_fields[1], selected_fields[2], QUDA_EVEN_PARITY,
                     selected_fields[0], 4 * mass * mass);
    mcg_synchronize_if_enabled();
  }

  void multi(T* out, T* in, const std::vector<Int>& rhs)
  {
    multi_seed(out, in, 0.0, rhs);
  }

  void multi_precise(ComplexD* out, ComplexD* in, const std::vector<Int>& rhs)
  {
    if (rhs.empty()) return;
    if (rhs.size() == size_t(mrh)) {
#ifdef QLAT_MCG_ACTIVE_RHS_TEST_HOOK
      QLAT_MCG_ACTIVE_RHS_TEST_HOOK(rhs, mrh);
#endif
      multi_precise(out, in);
      return;
    }
    if (!precise_matrix)
      precise_matrix =
          std::make_unique<staggered_mcg_matrix<ComplexD>>(qinvP, mrh, true);
    auto& m = *precise_matrix;
    const Long length = get_vsize() / mrh;
    ComplexD* p = m.buf[0].data();
    ComplexD* ap = m.buf[1].data();
    if (precise_rhs_indices.size() < size_t(mrh)) {
      precise_rhs_indices.resize(mrh);
      ++allocations;
    }
    const Long count = length * rhs.size();
    cpy_GPU(precise_rhs_indices.data(), rhs.data(), rhs.size(), 1, 0);
    const auto* ids = precise_rhs_indices.data();
    ScopedQaccNumThreads threads(mscg_threads<ComplexD>());
    qGPU_for(i, count, 1, {
      const Int h = ids[i / length];
      const Long index = Long(h) * length + i % length;
      mscg_trace_rhs_work(MSCGRHSWork::precise_input, h);
      p[index] = in[index];
    });
    m.multi(ap, p, rhs);
    qGPU_for(i, count, 1, {
      const Int h = ids[i / length];
      const Long index = Long(h) * length + i % length;
      mscg_trace_rhs_work(MSCGRHSWork::precise_output, h);
      out[index] = ap[index];
    });
  }

  void multi_precise(ComplexD* out, ComplexD* in)
  {
    if (!precise_matrix)
      precise_matrix =
          std::make_unique<staggered_mcg_matrix<ComplexD>>(qinvP, mrh, true);
    auto& m = *precise_matrix;
    const Long n = get_vsize();
    ComplexD* p = m.buf[0].data();
    ComplexD* ap = m.buf[1].data();
    ScopedQaccNumThreads threads(mscg_threads<ComplexD>());
    qGPU_for(i, n, 1, { p[i] = in[i]; });
    m.multi(ap, p);
    qGPU_for(i, n, 1, { out[i] = ap[i]; });
  }

  Long allocation_count() const
  {
    return allocations +
           (precise_matrix ? precise_matrix->allocation_count() : 0);
  }

  bool field_views_released() const
  {
    return fields.empty() &&
           (!precise_matrix || precise_matrix->field_views_released());
  }
};

template <typename T>
inline std::map<std::pair<quda_inverter*, Int>,
                std::shared_ptr<staggered_mcg_matrix<T>>>&
staggered_mcg_matrix_cache()
{
  static std::map<std::pair<quda_inverter*, Int>,
                  std::shared_ptr<staggered_mcg_matrix<T>>>
      c;
  return c;
}

template <typename T, typename U = ComplexD>
inline void clear_staggered_mcg_workspace(quda_inverter* qinv)
{
  get_owned_mscg_cache<T, U>().erase(qinv);
}

inline void clear_staggered_mcg_correction_cache(quda_inverter* qinv = nullptr);
inline void clear_staggered_mcg_communicators(quda_inverter* qinv = nullptr);

// Clear before inverter destruction/replacement. Gauge updates need no
// clearing: each adapter entry prepares the inverter's operators against
// current links.
inline void clear_staggered_multishift_mcg_cache()
{
  clear_staggered_mcg_communicators();
  mcg_transport::cleanup();
  staggered_mcg_ordering_cache().clear();
  clear_staggered_mcg_correction_cache();
  staggered_mcg_matrix_cache<ComplexD>().clear();
  staggered_mcg_matrix_cache<ComplexF>().clear();
  get_mscg_cache<ComplexD>().clear();
  get_mscg_cache<ComplexF>().clear();
  get_mscg_cache<ComplexF, ComplexF>().clear();
  get_owned_mscg_cache<ComplexD>().clear();
  get_owned_mscg_cache<ComplexF>().clear();
  get_owned_mscg_cache<ComplexF, ComplexF>().clear();
}

// Release the matrix wrappers and workspace capacity owned by one inverter. The
// wrappers contain reference ColorSpinorFields; leaving them
// in the process-wide cache until endQuda makes QUDA report their host-side
// object allocations as leaks. Workspace backing buffers are released too.
inline void clear_staggered_multishift_mcg_cache(quda_inverter* qinv)
{
  clear_staggered_mcg_communicators(qinv);
  mcg_transport::cleanup(qinv);
  staggered_mcg_ordering_cache().erase(qinv);
  clear_staggered_mcg_correction_cache(qinv);
  clear_staggered_mcg_workspace<ComplexD>(qinv);
  clear_staggered_mcg_workspace<ComplexF>(qinv);
  clear_staggered_mcg_workspace<ComplexF, ComplexF>(qinv);
  auto erase = [qinv](auto& cache) {
    for (auto it = cache.begin(); it != cache.end();) {
      if (it->first.first == qinv)
        it = cache.erase(it);
      else
        ++it;
    }
  };
  erase(staggered_mcg_matrix_cache<ComplexD>());
  erase(staggered_mcg_matrix_cache<ComplexF>());
}

inline void install_staggered_multishift_mcg_cache_cleanup(quda_inverter& qinv)
{
  if (!qinv.staggered_mcg_cache_cleanup)
    qinv.staggered_mcg_cache_cleanup = [&qinv] {
      clear_staggered_multishift_mcg_cache(&qinv);
    };
}

template <typename Solver, typename U>
inline void staggered_mcg_call_raw(Solver& solver, const std::vector<U*>& res,
                                   const std::vector<U*>& src,
                                   const std::vector<double>& shifts,
                                   double err, Int niter,
                                   const MSCGOptions& options, std::false_type)
{
  solver.call_raw(res, src, shifts, err, niter, options);
}
template <typename Solver, typename U>
inline void staggered_mcg_call_raw(Solver& solver, const std::vector<U*>& res,
                                   const std::vector<U*>& src,
                                   const std::vector<double>& shifts,
                                   double err, Int niter,
                                   const MSCGOptions& options, std::true_type)
{
  if (staggered_mcg_single_accumulation(options))
    solver.call_raw_mixed(res, src, shifts, err, niter, options);
  else
    solver.call_raw(res, src, shifts, err, niter, options);
}

template <typename T, typename U>
inline void staggered_multishift_mcg_dispatch(
    quda_inverter& qinv, const std::vector<U*>& res, const std::vector<U*>& src,
    const std::vector<double>& masses2, double err, Int niter,
    const MSCGOptions& options)
{
  MCGAllocatorScope allocator(staggered_mcg_allocator());
  install_staggered_multishift_mcg_cache_cleanup(qinv);
  const size_t logical_rhs = src.size() / options.storage_segments;
  if (!mcg_split_context())
    check_staggered_mcg_ordering_for_solve<U>(qinv, src.size());
  auto& cache = staggered_mcg_matrix_cache<T>();
  constexpr bool native_double = std::is_same_v<U, ComplexD>;
  const auto key = std::make_pair(&qinv, Int(native_double));
  auto it = cache.find(key);
  Long before = it == cache.end() ? 0 : it->second->allocation_count();
  const bool create = it == cache.end();
  {
    if (create) {
      // U selects the public vector precision.  D/F therefore has T=ComplexF
      // but still uses double native I/O; pass that fact to the matrix adapter
      // so its layout validation checks the correct QUDA fields.
      constexpr bool native_double = std::is_same_v<U, ComplexD>;
      it = cache
               .emplace(key, std::make_shared<staggered_mcg_matrix<T>>(
                                 &qinv, logical_rhs, false, native_double))
               .first;
    } else {
      it->second->refresh();
      it->second->set_mrh(logical_rhs);
    }
  }
  if (!mcg_split_context() && staggered_mcg_print_mem_level() == 3)
    print_mem_info("MCG matrix ready");
  //
  // Cached matrices retain only raw workspace between calculations.  Destroy
  // views (including precise-refinement views) before any later gauge reload.
  struct FieldPhase {
    staggered_mcg_matrix<T>& matrix;
    ~FieldPhase() { matrix.release_split_fields(); }
  } field_phase{*it->second};
  multi_shift_cg<staggered_mcg_matrix<T>, vector_cs<U>> solver(*it->second);
  MSCGOptions owned_options = options;
  owned_options.workspace_owner = &qinv;
  staggered_mcg_call_raw(
      solver, res, src, masses2, err, niter, owned_options,
      std::integral_constant<bool, (std::is_same_v<U, ComplexD> &&
                                    std::is_same_v<T, ComplexF>)>{});
  if (!mcg_split_context() && staggered_mcg_print_mem_level() == 3)
    print_mem_info("MCG local solve complete");
  if (options.stats) {
    options.stats->matrix_allocations = it->second->allocation_count() - before;
    // Two parity Dslashes: 570 (staggered) or 1146 (Asqtad) per full-volume
    // site/RHS, excluding reconstruction and communication arithmetic.
    const double site_flops =
        qinv.inv_param.dslash_type == QUDA_ASQTAD_DSLASH ? 1146.0 : 570.0;
    options.stats->modeled_operator_flops =
        site_flops * it->second->workspace_geometry().local_volume() *
        logical_rhs * options.stats->matrix_calls;
  }
}

// Combine independent single-RHS solves without changing the public shift-major
// indexing. Internal iterations remain the maximum; headline work is summed.
inline void merge_staggered_mcg_rhs_stats(MSCGStats& total,
                                          const MSCGStats& one, size_t rhs,
                                          size_t h, size_t segments = 1)
{
  total.iterations = std::max(total.iterations, one.iterations);
  total.refine_iterations += one.refine_iterations;
  total.matrix_calls += one.matrix_calls;
  total.reductions += one.reductions;
  total.seed_updates += one.seed_updates;
  total.shift_updates += one.shift_updates;
  total.residual_checks += one.residual_checks;
  total.workspace_allocations += one.workspace_allocations;
  total.matrix_allocations += one.matrix_allocations;
  total.modeled_vector_flops += one.modeled_vector_flops;
  total.modeled_operator_flops += one.modeled_operator_flops;
  total.solve_seconds += one.solve_seconds;
  total.borrowed_solutions = one.borrowed_solutions;
  total.accumulation_bytes = one.accumulation_bytes;
  total.retirement_epsilon = one.retirement_epsilon;
  total.reporting_partitions = one.reporting_partitions;
  total.reporting_partition = one.reporting_partition;
  total.reporting_representative = one.reporting_representative;
  auto scatter = [rhs, h, segments](auto& out, const auto& in) {
    out.resize(in.size() * rhs);
    for (size_t j = 0; j < in.size(); ++j)
      out[(j / segments) * rhs * segments + h * segments + j % segments] =
          in[j];
  };
  scatter(total.shift_iterations, one.shift_iterations);
  scatter(total.iterative_residual, one.iterative_residual);
  scatter(total.true_residual, one.true_residual);
  auto& d = total.stopping;
  const auto& s = one.stopping;
  d.maxiter = s.maxiter;
  scatter(d.source_norm2, s.source_norm2);
  scatter(d.seed_threshold2, s.seed_threshold2);
  scatter(d.shift_threshold2, s.shift_threshold2);
  scatter(d.seed_checks, s.seed_checks);
  scatter(d.shift_checks, s.shift_checks);
  scatter(d.seed_reason, s.seed_reason);
  scatter(d.shift_reason, s.shift_reason);
  scatter(d.shift_retired, s.shift_retired);
  scatter(d.effective_updates, s.effective_updates);
}

// Implementation shared by both public entries; neither nests a public logger.
// Optional experiment: split public sources into independent single-RHS solves.
template <typename Ty>
inline void staggered_mcg_dispatch_public(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& masses2, double err,
    Int niter, const MSCGOptions& options, std::false_type)
{
  Qassert(qinv.inv_param.cpu_prec == QUDA_SINGLE_PRECISION &&
          qinv.inv_param.cuda_prec == QUDA_SINGLE_PRECISION &&
          qinv.inv_param.cuda_prec_sloppy == QUDA_SINGLE_PRECISION);
  staggered_multishift_mcg_dispatch<ComplexF, ComplexF>(qinv, res, src, masses2,
                                                        err, niter, options);
}
template <typename Ty>
inline void staggered_mcg_dispatch_public(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& masses2, double err,
    Int niter, const MSCGOptions& options, std::true_type)
{
  Qassert(qinv.inv_param.cpu_prec == QUDA_DOUBLE_PRECISION &&
          qinv.inv_param.cuda_prec == QUDA_DOUBLE_PRECISION);
  Qassert(qinv.inv_param.cuda_prec_sloppy == QUDA_DOUBLE_PRECISION ||
          qinv.inv_param.cuda_prec_sloppy == QUDA_SINGLE_PRECISION);
  if (qinv.inv_param.cuda_prec_sloppy == QUDA_DOUBLE_PRECISION)
    staggered_multishift_mcg_dispatch<ComplexD, ComplexD>(
        qinv, res, src, masses2, err, niter, options);
  else
    staggered_multishift_mcg_dispatch<ComplexF, ComplexD>(
        qinv, res, src, masses2, err, niter, options);
}

template <typename Ty>
void staggered_multishift_even_mcg_local(quda_inverter& qinv,
                                         std::vector<Ty*> res,
                                         std::vector<Ty*> src,
                                         const std::vector<double>& masses2,
                                         double err, Int niter,
                                         const MSCGOptions& options = {})
{
  MCGAllocatorScope allocator(staggered_mcg_allocator());
  static_assert(std::is_same_v<Ty, ComplexD> || std::is_same_v<Ty, ComplexF>,
                "MCG public input/output must be ComplexD or ComplexF");

  Qassert(!src.empty() && !masses2.empty() &&
          res.size() == src.size() * masses2.size());
  Qassert(qinv.inv_param.use_sloppy_partial_accumulator == 0 &&
          qinv.inv_param.dagger == QUDA_DAG_NO);
  if (get_staggered_mcg_algorithm_config().single_rhs &&
      src.size() / options.storage_segments > 1) {
    if (!mcg_split_context())
      mcg_transport::require_local(
          mcg_transport::distinct_starts(src, res),
          "single-RHS buffers have null, duplicate destination or shared "
          "input/output starting addresses");
    if (options.stats) *options.stats = {};
    std::vector<Ty*> single_res(masses2.size() * options.storage_segments);
    for (size_t h = 0; h < src.size() / options.storage_segments; ++h) {
      std::vector<Ty*> single_src;
      for (Int seg = 0; seg < options.storage_segments; ++seg)
        single_src.push_back(src[h * options.storage_segments + seg]);
      for (size_t j = 0; j < masses2.size(); ++j)
        for (Int seg = 0; seg < options.storage_segments; ++seg)
          single_res[j * options.storage_segments + seg] =
              res[j * src.size() + h * options.storage_segments + seg];
      MSCGStats one;
      MSCGOptions single = options;
      single.stats = options.stats ? &one : nullptr;
      staggered_multishift_even_mcg_local(qinv, single_res, single_src, masses2,
                                          err, niter, single);
      if (options.stats)
        merge_staggered_mcg_rhs_stats(*options.stats, one,
                                      src.size() / options.storage_segments, h);
    }
    return;
  }
  staggered_mcg_dispatch_public(
      qinv, res, src, masses2, err, niter, options,
      std::integral_constant<bool, std::is_same_v<Ty, ComplexD>>{});
}

#include "utils_staggered_mcg_split.h"

// Completion summary
inline const char* staggered_mcg_precision_name(QudaPrecision p)
{
  return p == QUDA_DOUBLE_PRECISION   ? "double"
         : p == QUDA_SINGLE_PRECISION ? "single"
                                      : "other";
}

// Shared across public-vector types; IDs count diagnostic custom completions.
inline Long next_staggered_mcg_diagnostic_id()
{
  static Long id = 0;
  return ++id;
}

template <typename Ty>
void log_staggered_multishift_mcg(
    quda_inverter& qinv, const std::vector<double>& offsets, Int rhs,
    double target, const MSCGOptions& options, const MSCGStats& stats,
    double total_seconds, bool corrected = false, Int correction_iter = 0,
    double correction_seconds = 0, double correction_gflops = 0,
    Long completion_call = -1, Int requested_batch = -1)
{
  // Completion summaries are essential output at every verbosity level.
  const double seconds = stats.solve_seconds;
  total_seconds = seconds;
  const double cost = stats.global_modeled_flops / 1e9;
  bool finite = true;
  for (size_t i = 0; i < stats.iterative_residual.size(); ++i) {
    const double r = stats.iterative_residual[i];
    finite = finite && std::isfinite(r);
  }
  const bool checked =
      options.compute_true_res.value_or(false) || options.refine_tolerance > 0;
  if (checked) {
    Qassert(stats.true_residual.size() == offsets.size() * rhs);
    for (double r : stats.true_residual) finite = finite && std::isfinite(r);
  }
  // Aggregate endpoint estimates over RHS without hiding NaN/Inf values.
  auto worst = [&](size_t j) {
    double value = 0;
    for (Int h = 0; h < rhs; ++h) {
      const double r = stats.iterative_residual[j * rhs + h];
      if (!std::isfinite(r)) return r;
      value = std::max(value, r);
    }
    return value;
  };
  qmessage("  Donec : %ld iter + %d cor : m%d%c / %.6f secs; ",
           long(stats.seed_updates), stats.refine_iterations + correction_iter,
           rhs, stats.reporting_partitions > 1 ? 'S' : 'U', total_seconds);
  if (seconds > 0 && std::isfinite(seconds))
    qmessage("%.3f GFLOPs/GPU", cost / (seconds * get_num_node()));
  else
    qmessage("n/a GFLOPs/GPU");
  qmessage(", Cost %.6f GFLOP; massl %.6g; res lh(%ld)%s %.1e / %.1e", cost,
           std::sqrt(offsets.front() / 4.0), long(offsets.size()),
           corrected ? " pre-cor" : "", worst(0), worst(offsets.size() - 1));
  if (checked) {
    double maximum = 0;
    for (double r : stats.true_residual)
      maximum = std::isfinite(r) ? std::max(maximum, r)
                                 : std::numeric_limits<double>::infinity();
    qmessage("; custom true max %.3e target_met=%d", maximum,
             int(maximum <= target));
  }
  if (!finite) qmessage("; nonfinite-residual");
  qmessage("\n");
}

// Same six inputs as get_staggered_multishift_even. Optional controls do not
// override precision: qinv selects D/D, D/F, or F/F.
template <typename Ty>
void get_staggered_multishift_even_mcg(quda_inverter& qinv,
                                       std::vector<Ty*> res,
                                       std::vector<Ty*> src,
                                       const std::vector<double>& offsets,
                                       double err, Int niter,
                                       const MSCGOptions& options = {})
{
  MCGAllocatorScope allocator(staggered_mcg_allocator());
  const Int print_mem = staggered_mcg_print_mem_level();

  MSCGStats local_stats;
  MSCGOptions opt = resolve_staggered_mcg_options(options);

  if (!opt.stats) opt.stats = &local_stats;
  opt.stopping_diagnostics = false;
  Long completion_call = -1;

  if (print_mem >= 2) print_mem_info("MCG start");
  qacc_barrier(dummy);
  const auto start = std::chrono::steady_clock::now();
  staggered_multishift_even_mcg_impl(qinv, res, src, offsets, err, niter, opt);
  qacc_barrier(dummy);
  opt.stats->solve_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  finalize_staggered_mcg_stats(*opt.stats, src.size());

  log_staggered_multishift_mcg<Ty>(
      qinv, offsets, src.size(), err, opt, *opt.stats, opt.stats->solve_seconds,
      false, 0, 0, 0, completion_call, options.temporal_batch);
  quda::saveTuneCache();
  if (print_mem >= 1) print_mem_info("MCG end");
}

// Compatibility corrections can change QUDA's resident sloppy gauges. Reload on
// entry and on exit, and discard cached Dirac objects before their gauges
// disappear. The caller's complete configuration is restored; only solve
// counters escape. QUDA corrections and scoped inverter-state restoration
struct StaggeredCorrectionPrecisionGuard {
  quda_inverter& q;
  QudaInvertParam inv;
  QudaGaugeParam gauge;
  Int prec;
  double mass;

  StaggeredCorrectionPrecisionGuard(quda_inverter& q_, QudaPrecision p)
      : q(q_),
        inv(q.inv_param),
        gauge(q.gauge_param),
        prec(q.prec_type_check),
        mass(q.mass_mat)
  {
    q.inv_param.cpu_prec = p;
    q.inv_param.cuda_prec = q.inv_param.cuda_prec_sloppy = p;
    q.inv_param.cuda_prec_refinement_sloppy = p;
    q.inv_param.cuda_prec_precondition = q.inv_param.cuda_prec_eigensolver = p;
    q.gauge_param.cuda_prec = q.gauge_param.cuda_prec_sloppy = p;
    q.gauge_param.cuda_prec_refinement_sloppy = p;
    q.gauge_param.cuda_prec_precondition = q.gauge_param.cuda_prec_eigensolver =
        p;
    reload();
  }

  ~StaggeredCorrectionPrecisionGuard()
  {
    q.inv_param = inv;
    q.gauge_param = gauge;
    reload();
    q.inv_param = inv;
    q.gauge_param = gauge;
    q.prec_type_check = prec;
  }

  void reload()
  {
    clear_staggered_mcg_correction_cache();
    staggered_mcg_matrix_cache<ComplexD>().clear();
    staggered_mcg_matrix_cache<ComplexF>().clear();
    auto& links = q.qinv_twist_link == QTRUE ? q.quda_gf_default_twist
                                             : q.quda_gf_default;
    Qassert(links.size() != 0);
    q.setup_link_p(links.data(), 0, 0, q.qinv_twist_link);
    q.alloc_csfield_gpu();
    q.setup_mat_mass(mass, true);
  }
};

// Level 2 supplies bounded wrapper diagnostics, without native CG progress.
// Scope only the native call so setup/reload and caller verbosity are retained.
struct StaggeredCorrectionVerbosityGuard {
  quda_inverter& q;
  QudaVerbosity global, inverter;
  bool enabled;

  explicit StaggeredCorrectionVerbosityGuard(quda_inverter& q_)
      : q(q_),
        global(::getVerbosity()),
        inverter(q.inv_param.verbosity),
        enabled(q.quda_verbos == 2)
  {
    if (enabled) {
      ::setVerbosity(QUDA_SUMMARIZE);
      q.inv_param.verbosity = QUDA_SUMMARIZE;
    }
  }

  StaggeredCorrectionVerbosityGuard(const StaggeredCorrectionVerbosityGuard&) =
      delete;

  ~StaggeredCorrectionVerbosityGuard()
  {
    if (enabled) {
      q.inv_param.verbosity = inverter;
      ::setVerbosity(global);
    }
  }
  StaggeredCorrectionVerbosityGuard& operator=(
      const StaggeredCorrectionVerbosityGuard&) = delete;
};

template <typename Ty>
void staggered_multishift_cg_correction_legacy(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, double err)
{
  const Int limit = qlat::get_env_long_default("qlat_multi_refine_iter", 1000);
  if (limit < 0)
    throw std::invalid_argument("qlat_multi_refine_iter must be nonnegative");
  double seconds = 0, gflops = 0;
  Int iterations = 0;
  const Long L = qinv.geo().local_volume() * 3 / 2;
  // QUDA CG rejects zero RHS. The MCG result for these RHS stays zero.
  MSCGReduction reduction;
  std::vector<Int> active;
  for (Int h = 0; h < Int(src.size()); ++h) {
    const double norm = *reduction.dot(src[h], src[h], L, 1);
    if (!std::isfinite(norm))
      throw std::invalid_argument("nonfinite MCG source");
    if (norm > 0) active.push_back(h);
  }
  if (!active.empty() && limit > 0) {
    constexpr QudaPrecision precision = std::is_same_v<Ty, ComplexD>
                                            ? QUDA_DOUBLE_PRECISION
                                            : QUDA_SINGLE_PRECISION;
    StaggeredCorrectionPrecisionGuard guard(qinv, precision);
    auto& p = qinv.inv_param;
    p.inv_type = QUDA_CG_INVERTER;
    p.solution_type = QUDA_MATPC_SOLUTION;
    p.solve_type = QUDA_DIRECT_PC_SOLVE;
    p.matpc_type = QUDA_MATPC_EVEN_EVEN;
    p.input_location = p.output_location = QUDA_CUDA_FIELD_LOCATION;
    p.num_offset = 0;
    p.compute_true_res = 1;
    p.use_init_guess = QUDA_USE_INIT_GUESS_YES;
    p.tol = err;
    p.maxiter = limit;
    p.residual_type = QUDA_L2_RELATIVE_RESIDUAL;
    p.reliable_delta = 0.1;
    p.use_sloppy_partial_accumulator = 0;
    qlat::vectorGeneric<void*> sp(1), rp(1);
    for (size_t j = 0; j < offsets.size(); ++j) {
      p.mass = std::sqrt(offsets[j] / 4.0);
      for (Int h : active) {
        sp[0] = src[h];
        rp[0] = res[j * src.size() + h];
        {
          StaggeredCorrectionVerbosityGuard verbosity(qinv);
          qinv.callMultiSrcQuda(rp, sp);
        }
        seconds += p.secs;
        gflops += p.gflops;
        iterations += p.iter;
        if (qinv.quda_verbos >= 2)
          qmessage(
              "MCG_QUDA_CORRECTION,shift=%ld,rhs=%d,rhs_batch=1,precision=%d/"
              "%d/%d/"
              "%d,iter=%d,secs=%.12e,true=%.12e,target=%.12e\n",
              long(j), h, int(p.cpu_prec), int(p.cuda_prec),
              int(p.cuda_prec_sloppy), int(p.cuda_prec_refinement_sloppy),
              p.iter, p.secs, p.true_res[0], err);
      }
    }
  }
  qinv.inv_param.secs = seconds;
  qinv.inv_param.gflops = gflops;
  qinv.inv_param.iter = iterations;
}

// QUDA's public invert interface constructs matrices, fields and a new solver
// per call. Keep the same QUDA CG algorithm, but retain its setup for ordinary
// staggered corrections. All matrices use the resident precise gauge; no global
// precision change or resident-link replacement is necessary.
template <typename Ty>
struct StaggeredMCGCorrection {
  struct Source {
    MCGBuffer<Ty> data;
    quda::ColorSpinorField field;
  };
  Geometry geo;
  quda::ColorSpinorParam field_param;
  QudaDslashType dslash_type;
  QudaDagType dagger;
  std::vector<std::unique_ptr<Source>> sources;
  MCGBuffer<Ty> solution;
  quda::ColorSpinorField x;
  // Destruction order matters: CG holds references to parameters and matrix,
  // and DiracM holds a reference to Dirac.
  std::unique_ptr<quda::Dirac> dirac;
  std::unique_ptr<quda::DiracM> matrix;
  std::unique_ptr<quda::SolverParam> parameters;
  std::unique_ptr<quda::CG> cg;
  quda::TimeProfile profile{"MCG correction", false};
  std::vector<Int> active;
  std::vector<double> scale, source_norm;

  MSCGReduction reduction;
  Long allocations = 0, solver_creations = 0, dirac_creations = 0;

  explicit StaggeredMCGCorrection(const quda_inverter& q)
      : geo(q.geo()),
        field_param(native_param(q)),
        dslash_type(q.inv_param.dslash_type),
        dagger(q.inv_param.dagger)
  {
    field_param.create = QUDA_REFERENCE_FIELD_CREATE;
  }

  static quda::ColorSpinorParam native_param(const quda_inverter& q)
  {
    if (std::is_same_v<Ty, ComplexD>)
      return q.cs_gpuD;
    else
      return q.cs_gpuF;
  }

  bool compatible(const quda_inverter& q) const
  {
    const auto p = native_param(q);
    if (Compare_geo_less(geo, q.geo()) || Compare_geo_less(q.geo(), geo) ||
        dslash_type != q.inv_param.dslash_type ||
        dagger != q.inv_param.dagger ||
        p.Precision() != field_param.Precision() ||
        p.fieldOrder != field_param.fieldOrder || p.nDim != field_param.nDim ||
        p.pad != field_param.pad || p.siteSubset != field_param.siteSubset ||
        p.siteOrder != field_param.siteOrder || p.nSpin != field_param.nSpin ||
        p.nColor != field_param.nColor || p.nVec != field_param.nVec ||
        p.nVec_actual != field_param.nVec_actual)
      return false;
    for (Int d = 0; d < p.nDim; ++d)
      if (p.x[d] != field_param.x[d]) return false;
    return true;
  }

  void release_field_views()
  {
    for (auto& source : sources)
      if (source) source->field = quda::ColorSpinorField();
    x = quda::ColorSpinorField();
  }

  void apply(quda_inverter& q, const std::vector<Ty*>& res,
             const std::vector<Ty*>& src, const std::vector<double>& offsets,
             double err, Int limit)
  {
    struct FieldPhase {
      StaggeredMCGCorrection& correction;
      ~FieldPhase() { correction.release_field_views(); }
    } field_phase{*this};
    const Long L = q.geo().local_volume() * 3 / 2;
    const Long before = allocations, reduction_before = reduction.allocations;
    active.clear();
    active.reserve(src.size());
    scale.resize(src.size());
    source_norm.resize(src.size());
    // Preserve rejection of nonfinite sources and avoid QUDA's zero-source
    // rejection. This reduction's storage survives subsequent corrections.
    for (Int h = 0; h < Int(src.size()); ++h) {
      const double norm = *reduction.dot(src[h], src[h], L, 1);
      if (!std::isfinite(norm))
        throw std::invalid_argument("nonfinite MCG source");
      if (norm > 0) active.push_back(h);
    }
    allocations += reduction.allocations - reduction_before;
    if (active.empty()) {
      q.inv_param.secs = q.inv_param.gflops = 0;
      q.inv_param.iter = 0;
      return;
    }
    QudaInvertParam p = q.inv_param;
    constexpr QudaPrecision precision = std::is_same_v<Ty, ComplexD>
                                            ? QUDA_DOUBLE_PRECISION
                                            : QUDA_SINGLE_PRECISION;
    p.cpu_prec = p.cuda_prec = p.cuda_prec_sloppy = precision;
    p.cuda_prec_refinement_sloppy = p.cuda_prec_precondition =
        p.cuda_prec_eigensolver = precision;
    p.inv_type = QUDA_CG_INVERTER;
    p.solution_type = QUDA_MATPC_SOLUTION;
    p.solve_type = QUDA_DIRECT_PC_SOLVE;
    p.matpc_type = QUDA_MATPC_EVEN_EVEN;
    p.input_location = p.output_location = QUDA_CUDA_FIELD_LOCATION;
    p.num_src = 1;
    p.num_offset = 0;
    p.compute_true_res = 1;
    p.use_init_guess = QUDA_USE_INIT_GUESS_YES;
    p.tol = err;
    p.maxiter = limit;
    p.residual_type = QUDA_L2_RELATIVE_RESIDUAL;
    p.reliable_delta = 0.1;
    p.use_sloppy_partial_accumulator = 0;
    p.iter = 0;
    p.secs = p.gflops = 0;
    // Always rebind, even if a replacement gauge reuses the same address.
    // Mass is the only changing scalar in this even-even staggered operator.
    quda::DiracParam dp;
    quda::setDiracParam(dp, &p, true);
    if (!dirac) {
      dirac.reset(quda::Dirac::create(dp));
      matrix = std::make_unique<quda::DiracM>(*dirac);
      ++dirac_creations;
    } else
      dirac->updateFields(dp.gauge, dp.fatGauge, dp.longGauge, dp.clover);
    if (!parameters)
      parameters = std::make_unique<quda::SolverParam>(p);
    else
      *parameters = quda::SolverParam(p);
    if (!cg) {
      cg = std::make_unique<quda::CG>(*matrix, *matrix, *matrix, *matrix,
                                      *parameters);
      ++solver_creations;
    }
    auto reference = [&](Ty* pointer) {
      auto fp = field_param;
      fp.v = pointer;
      quda::ColorSpinorField field(fp);
      if (field.Bytes() != size_t(L) * sizeof(Ty) ||
          field.Stride() != size_t(L / 3))
        throw std::runtime_error(
            "MCG correction: padded native field cannot reference a packed "
            "vector");
      return field;
    };
    if (solution.size() != L) {
      solution.resize(L);
      MCG_TEST_NAME(solution, "correction.solution");
      ++allocations;
    }
    x = reference(solution.data());
    if (sources.size() < src.size()) sources.resize(src.size());
    // Normalize the source once per RHS, with the same QUDA BLAS operation as
    // its public interface. Copies of already normalized data can then serve
    // every mass without additional source conversions or allocations.
    for (Int h : active) {
      if (!sources[h]) {
        sources[h] = std::make_unique<Source>();
        sources[h]->data.resize(L);
        MCG_TEST_NAME(sources[h]->data,
                      "correction.source." + std::to_string(h));
        ++allocations;
      }
      sources[h]->field = reference(sources[h]->data.data());
      auto& b = sources[h]->field;
      cpy_GPU(sources[h]->data.data(), src[h], L, 1, 1,
              QFALSE);
      scale[h] = 1;
      if (p.solver_normalization == QUDA_SOURCE_NORMALIZATION) {
        source_norm[h] = std::sqrt(double(quda::blas::norm2(b)));
        scale[h] = 1.0 / source_norm[h];
        quda::blas::ax(scale[h], b);
      }
    }
    struct Verbosity {
      explicit Verbosity(QudaVerbosity value) { ::pushVerbosity(value); }
      ~Verbosity() { ::popVerbosity(); }
    } verbosity(q.quda_verbos == 2 ? QUDA_SUMMARIZE : p.verbosity);
    double seconds = 0, gflops = 0;
    Int iterations = 0;
    for (size_t j = 0; j < offsets.size(); ++j) {
      p.mass = std::sqrt(offsets[j] / 4.0);
      dirac->setMass(p.mass);
      for (Int h : active) {
        p.iter = parameters->iter = 0;
        p.secs = p.gflops = 0;
        {
          quda::pushProfile timer(profile, &p);
          cpy_GPU(solution.data(), res[j * src.size() + h], L, 1, 1,
                  QFALSE);
          if (p.solver_normalization == QUDA_SOURCE_NORMALIZATION)
            quda::blas::ax(scale[h], x);
          quda::cvector_ref<quda::ColorSpinorField> out(x);
          quda::cvector_ref<const quda::ColorSpinorField> in(sources[h]->field);
          {
            (*cg)(out, in);
          }
          parameters->updateInvertParam(p);
          if (p.solver_normalization == QUDA_SOURCE_NORMALIZATION) {
            quda::blas::ax(source_norm[h], x);
          }
          cpy_GPU(res[j * src.size() + h], solution.data(), L, 1, 1,
                  QFALSE);
        }
        seconds += p.secs;
        gflops += p.gflops;
        iterations += p.iter;
        if (q.quda_verbos >= 2)
          qmessage(
              "MCG_QUDA_CORRECTION,shift=%ld,rhs=%d,rhs_batch=1,precision=%d/"
              "%d/%d/"
              "%d,iter=%d,secs=%.12e,true=%.12e,target=%.12e,cached=1\n",
              long(j), h, int(p.cpu_prec), int(p.cuda_prec),
              int(p.cuda_prec_sloppy), int(p.cuda_prec_refinement_sloppy),
              p.iter, p.secs, p.true_res[0], err);
      }
    }
    q.inv_param.secs = seconds;
    q.inv_param.gflops = gflops;
    q.inv_param.iter = iterations;
    if (q.quda_verbos >= 2)
      qmessage(
          "MCG_QUDA_CORRECTION_CACHE,allocations=%ld,growth=%ld,solvers=%ld,"
          "dirac=%ld,"
          "source_capacity=%ld,gauge_reloads=0\n",
          long(allocations), long(allocations - before), long(solver_creations),
          long(dirac_creations), long(sources.size()));
  }
};

template <typename Ty>
inline std::map<quda_inverter*, std::unique_ptr<StaggeredMCGCorrection<Ty>>>&
staggered_mcg_correction_cache()
{
  static std::map<quda_inverter*, std::unique_ptr<StaggeredMCGCorrection<Ty>>>
      cache;
  return cache;
}

inline void clear_staggered_mcg_correction_cache(quda_inverter* qinv)
{
  auto clear = [qinv](auto& cache) {
    if (qinv)
      cache.erase(qinv);
    else
      cache.clear();
  };
  clear(staggered_mcg_correction_cache<ComplexD>());
  clear(staggered_mcg_correction_cache<ComplexF>());
}

// The general interface still handles split-grid redistribution and optional
// resident/deflation/chronological features. Never silently bypass them.
inline bool staggered_mcg_correction_reusable(const QudaInvertParam& p)
{
  return p.split_grid[0] == 1 && p.split_grid[1] == 1 && p.split_grid[2] == 1 &&
         p.split_grid[3] == 1 && !p.eig_param && !p.preconditioner &&
         !p.chrono_use_resident && !p.chrono_make_resident &&
         !p.use_resident_solution && !p.make_resident_solution &&
         p.dirac_order == QUDA_INTERNAL_DIRAC_ORDER &&
         p.mass_normalization == QUDA_MASS_NORMALIZATION &&
         (p.solver_normalization == QUDA_SOURCE_NORMALIZATION ||
          p.solver_normalization == QUDA_DEFAULT_NORMALIZATION) &&
         p.distance_pc_alpha0 == 0;
}

template <typename Ty>
inline bool staggered_mcg_correction_native(const quda_inverter& q)
{
  constexpr auto precision = std::is_same_v<Ty, ComplexD>
                                 ? QUDA_DOUBLE_PRECISION
                                 : QUDA_SINGLE_PRECISION;
  const auto& p = std::is_same_v<Ty, ComplexD> ? q.cs_gpuD : q.cs_gpuF;
  const size_t bytes = size_t(q.geo().local_volume() * 3 / 2) * sizeof(Ty);
  return q.inv_param.cuda_prec == precision && p.Precision() == precision &&
         p.location == QUDA_CUDA_FIELD_LOCATION &&
         p.fieldOrder == QUDA_NATIVE_FIELD_ORDER &&
         p.siteSubset == QUDA_PARITY_SITE_SUBSET &&
         p.siteOrder == QUDA_EVEN_ODD_SITE_ORDER && p.nDim == 4 &&
         p.nSpin == 1 && p.nColor == 3 && p.nVec == 1 && p.nVec_actual == 1 &&
         p.pad == 0 && !p.is_composite && !p.is_component &&
         ALIGNMENT_ADJUST(bytes) == bytes;
}

template <typename Ty>
void staggered_multishift_cg_correction(quda_inverter& qinv,
                                        const std::vector<Ty*>& res,
                                        const std::vector<Ty*>& src,
                                        const std::vector<double>& offsets,
                                        double err)
{
  const Long requested =
      qlat::get_env_long_default("qlat_multi_refine_iter", 1000);
  if (requested < 0 || requested > std::numeric_limits<Int>::max())
    throw std::invalid_argument(
        "qlat_multi_refine_iter must be nonnegative and fit Int");
  if (requested == 0) {
    qinv.inv_param.secs = qinv.inv_param.gflops = 0;
    qinv.inv_param.iter = 0;
    return;
  }
  if (!staggered_mcg_correction_reusable(qinv.inv_param) ||
      !staggered_mcg_correction_native<Ty>(qinv)) {
    staggered_multishift_cg_correction_legacy(qinv, res, src, offsets, err);
    return;
  }
  install_staggered_multishift_mcg_cache_cleanup(qinv);
  auto& context = staggered_mcg_correction_cache<Ty>()[&qinv];
  if (!context || !context->compatible(qinv))
    context = std::make_unique<StaggeredMCGCorrection<Ty>>(qinv);
  context->apply(qinv, res, src, offsets, err, Int(requested));
}

// Read once across input precisions, as with the custom reduction controls.
// Unset or zero leaves the caller's iteration limit unchanged.
// Experimental backend configuration and execution
inline Int get_staggered_mcg_maxiter()
{
  static const Int maxiter = [] {
    const Long value =
        qlat::get_env_long_default(std::string("qlat_mcg_maxiter"), 0);
    if (value < 0 || value > std::numeric_limits<Int>::max())
      throw std::invalid_argument(
          "qlat_mcg_maxiter must be 0 (caller limit) or a positive value "
          "fitting Int");
    return Int(value);
  }();
  return maxiter;
}

// Fixed-function diagnostic backends use this process-static damping value.
// It intentionally has no effect on the custom or legacy QUDA backends.
inline double get_staggered_mcg_type_rho()
{
  static const double rho = [] {
    const double value =
        qlat::get_env_double_default("qlat_quda_mcg_type_rho", 0.1);
    if (!std::isfinite(value) || value < 0)
      throw std::invalid_argument(
          "qlat_quda_mcg_type_rho must be finite and nonnegative");
    return value;
  }();
  return rho;
}

// A test-only tolerance override shared by DD/D/F and read on first type-5/6
// use. Unset preserves the caller's tolerance; zero is not a disable sentinel.
struct StaggeredType5ErrorConfig {
  bool overridden = false;
  double value = std::numeric_limits<double>::quiet_NaN();
};

inline const StaggeredType5ErrorConfig& get_staggered_type5_error_config()
{
  static const StaggeredType5ErrorConfig config = [] {
    StaggeredType5ErrorConfig result;
    const char* setting = std::getenv("qlat_mcg_type5_err");
    if (!setting) return result;
    char* end = nullptr;
    const double value = std::strtod(setting, &end);
    const bool parsed = end != setting;
    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (!parsed || *end || !std::isfinite(value) || value <= 0)
      throw std::invalid_argument(
          "qlat_mcg_type5_err must be a finite positive number, or unset to "
          "use the input err");
    result.overridden = true;
    result.value = value;
    return result;
  }();
  return config;
}

inline double get_staggered_type5_error(double requested)
{
  const auto& config = get_staggered_type5_error_config();
  const double effective = config.overridden ? config.value : requested;
  if (!std::isfinite(effective) || effective <= 0)
    throw std::invalid_argument(
        "Standalone type 5/6 requires a finite positive effective tolerance");
  return effective;
}

struct StaggeredMCGTypeStats {
  Int type = 0, steps = 0;
  double rho = 0, seconds = 0, gflops = 0;
  QudaPrecision io_precision = QUDA_DOUBLE_PRECISION;
  QudaPrecision krylov_precision = QUDA_DOUBLE_PRECISION;
  const char* internal_precision = nullptr;
  double requested_err = std::numeric_limits<double>::quiet_NaN();
  double effective_err = std::numeric_limits<double>::quiet_NaN();
  bool err_overridden = false;
  bool shift_epsilon = false;
  Int rhs_batch = 1, check_interval = 1;
  Long mass_rhs_iterations = 0, matrix_calls = 0;
  double retirement_target = std::numeric_limits<double>::quiet_NaN();
  std::vector<Int> last_poll;
  std::vector<char> retired;
  Long total_iterations = 0;
  std::vector<double> iterative_residual;
  std::vector<Int> iterations;
  std::vector<char> stop;
  // Post-function residuals (type 5 uses DD on exported double fields), never
  // recurrence estimates.
  std::vector<double> residual;
};

inline Int get_staggered_mcg_experiment_iterations(Int niter)
{
  const Int cap = get_staggered_mcg_maxiter();
  return cap > 0 ? std::min(niter, cap) : niter;
}

template <typename Ty>
inline void validate_staggered_mcg_type_input(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, double err,
    Int niter, Int backend = -1)
{
  static_assert(std::is_same_v<Ty, ComplexD> || std::is_same_v<Ty, ComplexF>,
                "Unsupported solver precision");
  if (backend < 0) backend = qinv.mcg_type;
  const double target = backend >= 5 ? get_staggered_type5_error(err) : err;
  if (src.empty() || offsets.empty() ||
      src.size() > size_t(std::numeric_limits<Int>::max()) ||
      offsets.size() > std::numeric_limits<size_t>::max() / src.size() ||
      res.size() != src.size() * offsets.size() || niter < 0 ||
      !std::isfinite(target) || target <= 0)
    throw std::invalid_argument(
        "MCG replacement: invalid vector counts, target or iteration limit");
  for (double offset : offsets)
    if (!std::isfinite(offset) || offset < 0)
      throw std::invalid_argument(
          "MCG replacement: offsets must be finite and nonnegative");
  if (backend == 6 &&
      (offsets.size() > size_t(std::numeric_limits<Int>::max()) ||
       !std::is_sorted(offsets.begin(), offsets.end())))
    throw std::invalid_argument(
        "Standalone type 6 requires nondecreasing offsets fitting Int");
  for (auto p : src)
    if (!p) throw std::invalid_argument("MCG replacement: null source");
  for (auto p : res)
    if (!p) throw std::invalid_argument("MCG replacement: null output");
  Qassert(qinv.inv_param.dagger == QUDA_DAG_NO);
  if (backend >= 5) {
    if (!std::is_same_v<Ty, ComplexD>)
      throw std::invalid_argument(
          "Standalone type 5/6 requires double public input/output");
    if (qinv.inv_param.cpu_prec != QUDA_DOUBLE_PRECISION ||
        qinv.inv_param.cuda_prec != QUDA_DOUBLE_PRECISION ||
        qinv.inv_param.dirac_order != QUDA_INTERNAL_DIRAC_ORDER)
      throw std::invalid_argument(
          "Standalone type 5/6 requires native double public fields");
    check_staggered_mcg_param(qinv.cs_gpuD, QUDA_DOUBLE_PRECISION,
                              qinv.geo().local_volume() / 2);
  } else {
    check_staggered_mcg_ordering_for_solve<Ty>(qinv, src.size());
  }
}

// Optional observation after all output vectors have been produced. Use the
// public/main precision and resident precise gauge even for a D/F recurrence.
// Neither this operator work nor its reductions enter time or cost accounting.
template <typename Ty>
inline void measure_staggered_mcg_type_residuals(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets,
    StaggeredMCGTypeStats& stats)
{
  staggered_mcg_matrix<Ty> matrix(&qinv, 1, true, std::is_same_v<Ty, ComplexD>);
  const Long L = matrix.get_vsize();
  Ty* x = matrix.buf[0].data();
  Ty* ap = matrix.buf[1].data();
  MSCGReduction reduction;
  for (size_t h = 0; h < src.size(); ++h) {
    Ty* b = src[h];
    const double b2 = reduction.dot(b, b, L, 1)[0];
    for (size_t j = 0; j < offsets.size(); ++j) {
      const size_t v = j * src.size() + h;
      Ty* out = res[v];
      qGPU_for(i, L, 1, { x[i] = out[i]; });
      matrix.multi_seed(ap, x, offsets[j]);
      qGPU_for(i, L, 1, { ap[i] = b[i] - ap[i]; });
      const double r2 = reduction.dot(ap, ap, L, 1)[0];
      // Preserve NaN/Inf rather than clamping them into a passing residual.
      stats.residual[v] = std::sqrt(b2 > 0 ? r2 / b2 : r2);
    }
  }
}

template <typename Ty>
inline StaggeredMCGTypeStats run_staggered_mcg_type2(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, double err,
    Int niter)
{
  quda_inverter::ResidentGaugeMutation resident_mutation;
  Qassert(!src.empty() && !offsets.empty() &&
          res.size() == src.size() * offsets.size());
  StaggeredMCGTypeStats stats;
  stats.type = 2;
  stats.steps = get_staggered_mcg_experiment_iterations(niter);
  stats.rho = std::numeric_limits<double>::quiet_NaN();
  const Int rhs = src.size();
  const size_t total = offsets.size() * size_t(rhs);
  stats.iterations.assign(total, 0);
  stats.stop.assign(total, 'Q');
  stats.residual.assign(total, std::numeric_limits<double>::quiet_NaN());
  QudaInvertParam param = qinv.inv_param;
  param.inv_type = QUDA_CG_INVERTER;
  param.solution_type = QUDA_MATPC_SOLUTION;
  param.solve_type = QUDA_DIRECT_PC_SOLVE;
  param.matpc_type = QUDA_MATPC_EVEN_EVEN;
  param.input_location = QUDA_CUDA_FIELD_LOCATION;
  param.output_location = QUDA_CUDA_FIELD_LOCATION;
  param.use_init_guess = QUDA_USE_INIT_GUESS_NO;
  param.num_offset = 0;
  param.num_src = 1;
  param.preserve_source = QUDA_PRESERVE_SOURCE_YES;
  param.inv_type_precondition = QUDA_INVALID_INVERTER;
  param.deflate = QUDA_BOOLEAN_FALSE;
  param.make_resident_solution = param.use_resident_solution = 0;
  param.chrono_make_resident = param.chrono_use_resident = 0;
  param.dagger = QUDA_DAG_NO;
  param.tol = err;
  param.maxiter = stats.steps;
  param.residual_type = QUDA_L2_RELATIVE_RESIDUAL;
  param.reliable_delta = 0;
  param.use_alternative_reliable = 0;
  param.use_sloppy_partial_accumulator = 0;
  param.solution_accumulator_pipeline = 1;
  param.pipeline = 0;
  // Diagnostic residuals are evaluated separately, outside QUDA's timing.
  param.compute_true_res = 0;
  stats.io_precision = param.cuda_prec;
  stats.krylov_precision = param.cuda_prec_sloppy;
  const Long L = qinv.geo().local_volume() * 3 / 2;
  MSCGReduction reduction;
  std::vector<bool> zero(rhs);
  for (Int h = 0; h < rhs; ++h)
    zero[h] = reduction.dot(src[h], src[h], L, 1)[0] == 0;
  double seconds = 0, gflops = 0;
  Long iterations = 0;
  for (size_t j = 0; j < offsets.size(); ++j) {
    Qassert(std::isfinite(offsets[j]) && offsets[j] >= 0);
    param.mass = std::sqrt(offsets[j] / 4.0);
    for (Int h = 0; h < rhs; ++h) {
      const size_t v = j * size_t(rhs) + h;
      if (zero[h] || stats.steps == 0) {
        Ty* out = res[v];
        qGPU_for(i, L, 1, { out[i] = Ty(0); });
        stats.stop[v] = zero[h] ? 'Z' : 'L';
        continue;
      }
      param.secs = param.gflops = 0;
      param.iter = 0;
      qacc_barrier(dummy);
      const auto start = std::chrono::steady_clock::now();
      invertQuda(res[j * size_t(rhs) + h], src[h], &param);
      qacc_barrier(dummy);
      seconds += std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - start)
                     .count();
      // The public single-CG API exposes the iteration count, but neither the
      // iterative residual nor an unambiguous stopping reason. Q records that
      // limitation instead of inferring convergence from a later true residual.
      stats.iterations[v] = param.iter;
      iterations += param.iter;
      gflops += param.gflops;
    }
  }
  stats.total_iterations = iterations;
  stats.seconds = seconds;
  stats.gflops = gflops;
  return stats;
}

// Read once: public fields remain double; this selects the complete local
// operator/CG arithmetic, independently of QUDA's sloppy-precision setting.
enum class StaggeredType5Precision { DD, D, F };

inline StaggeredType5Precision get_staggered_type5_precision()
{
  static const auto precision = [] {
    const char* setting = std::getenv("qlat_mcg_type5_precision");
    std::string value = setting ? setting : "D";
    for (char& c : value) c = char(std::toupper(static_cast<unsigned char>(c)));
    if (value == "DD") return StaggeredType5Precision::DD;
    if (value == "D") return StaggeredType5Precision::D;
    if (value == "F") return StaggeredType5Precision::F;
    throw std::invalid_argument("qlat_mcg_type5_precision must be DD, D, or F");
  }();
  return precision;
}

// Each batch shares a lowest-mass Krylov stream across all shifts. Public
// inputs/outputs remain double; all recurrence state stays in the chosen
// Scalar.
template <typename Scalar>
inline StaggeredMCGTypeStats run_staggered_mcg_type6_impl(
    quda_inverter& qinv, const std::vector<ComplexD*>& res,
    const std::vector<ComplexD*>& src, const std::vector<double>& offsets,
    double err, Int niter)
{
  using C = ComplexT<Scalar>;
  validate_staggered_mcg_type_input(qinv, res, src, offsets, err, niter, 6);
  const double effective = get_staggered_type5_error(err);
  const auto& config = get_staggered_mcg_algorithm_config();
  const bool overridden = get_staggered_type5_error_config().overridden;
  const bool epsilon =
      !overridden &&
      (config.shift_stop == MSCGShiftStopPolicy::cpu_epsilon ||
       config.shift_stop == MSCGShiftStopPolicy::precision_epsilon);
  const Int rhs = Int(src.size()), J = Int(offsets.size()),
            batch = config.single_rhs ? 1 : rhs;
  StaggeredSimpleOperator<Scalar> matrix(qinv);
  const Long L = matrix.get_vsize(), N = L * rhs;
  std::vector<Scalar> absolute(J), delta(J);
  for (Int j = 0; j < J; ++j) {
    matrix.set_shift(offsets[j]);
    absolute[j] = matrix.shift;
  }
  for (Int j = 0; j < J; ++j) delta[j] = cg_real_sub(absolute[j], absolute[0]);
  matrix.set_shift(offsets[0]);
  matrix.prepare_batch(batch);
  vector_gpu<C> b(N);
  vector_gpu<ComplexD> mask(N);
  staggered_mcg_layout<ComplexD> layout;
  for (Int h = 0; h < rhs; ++h) {
    matrix.import_public(b.data() + Long(h) * L, src[h], layout);
    const ComplexD* input = src[h];
    ComplexD* row = mask.data() + Long(h) * L;
    qacc_for(i, L, {
      row[i] = ComplexD(
          input[i].real() != 0.0 || input[i].imag() != 0.0 ? 1.0 : 0.0, 0.0);
    });
  }
  CGTypedBatchReduction<double> public_reduction;
  public_reduction.prepare(L, rhs);
  const auto nonzero = public_reduction.dot(mask.data(), mask.data(), L, rhs);
  TypedMultiShiftCG<Scalar> solver;
  solver.prepare(L, batch, J);
  StaggeredMCGTypeStats stats;
  stats.type = 6;
  stats.steps = get_staggered_mcg_experiment_iterations(niter);
  stats.rhs_batch = batch;
  stats.check_interval = batch;
  stats.rho = std::numeric_limits<double>::quiet_NaN();
  stats.requested_err = err;
  stats.effective_err = effective;
  stats.err_overridden = overridden;
  stats.shift_epsilon = epsilon;
  stats.retirement_target =
      epsilon ? (config.shift_stop == MSCGShiftStopPolicy::precision_epsilon
                     ? double(std::numeric_limits<Scalar>::epsilon())
                     : std::numeric_limits<double>::epsilon())
              : effective;
  stats.io_precision = QUDA_DOUBLE_PRECISION;
  stats.krylov_precision = std::is_same_v<Scalar, float>
                               ? QUDA_SINGLE_PRECISION
                               : QUDA_DOUBLE_PRECISION;
  stats.internal_precision = std::is_same_v<Scalar, RealDD>   ? "DD"
                             : std::is_same_v<Scalar, double> ? "D"
                                                              : "F";
  const size_t S = size_t(J) * rhs;
  stats.iterations.resize(S);
  stats.stop.resize(S);
  stats.iterative_residual.resize(S);
  stats.last_poll.resize(S);
  stats.retired.resize(S);
  stats.residual.assign(S, std::numeric_limits<double>::quiet_NaN());
  for (Int first = 0; first < rhs; first += batch) {
    std::vector<char> original(batch);
    for (Int h = 0; h < batch; ++h) original[h] = nonzero[first + h] > 0;
    qacc_barrier(dummy);
    const auto start = std::chrono::steady_clock::now();
    const auto result =
        solver.solve(matrix, b.data() + Long(first) * L, delta, effective,
                     stats.retirement_target, stats.steps, batch,
                     config.beta == MSCGBetaPolicy::quda, original, epsilon);
    qacc_barrier(dummy);
    stats.seconds +=
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    stats.total_iterations += result.iterations;
    stats.matrix_calls += result.matrix_calls;
    stats.gflops += (result.vector_flops +
                     double(result.matrix_calls) * batch *
                         (570.0 * qinv.geo().local_volume() + 4.0 * L)) *
                    1e-9;
    for (Int j = 0; j < J; ++j)
      for (Int h = 0; h < batch; ++h) {
        const size_t from = size_t(j) * batch + h,
                     to = size_t(j) * rhs + first + h;
        stats.iterations[to] = result.shift_iterations[from];
        stats.stop[to] = result.shift_reason[from];
        stats.iterative_residual[to] = result.iterative_residual[from];
        stats.last_poll[to] = result.last_poll[from];
        stats.retired[to] = result.retired[from];
        stats.mass_rhs_iterations += result.shift_iterations[from];
        matrix.export_public(res[to], solver.solution_data() + from * L,
                             layout);
      }
  }
  return stats;
}

template <typename Ty>
inline StaggeredMCGTypeStats run_staggered_mcg_type6(quda_inverter&,
                                                     const std::vector<Ty*>&,
                                                     const std::vector<Ty*>&,
                                                     const std::vector<double>&,
                                                     double, Int)
{
  throw std::invalid_argument(
      "Standalone type 6 requires double public input/output");
}
template <>
inline StaggeredMCGTypeStats run_staggered_mcg_type6<ComplexD>(
    quda_inverter& qinv, const std::vector<ComplexD*>& res,
    const std::vector<ComplexD*>& src, const std::vector<double>& offsets,
    double err, Int niter)
{
  switch (get_staggered_type5_precision()) {
    case StaggeredType5Precision::DD:
      return run_staggered_mcg_type6_impl<RealDD>(qinv, res, src, offsets, err,
                                                  niter);
    case StaggeredType5Precision::D:
      return run_staggered_mcg_type6_impl<double>(qinv, res, src, offsets, err,
                                                  niter);
    case StaggeredType5Precision::F:
      return run_staggered_mcg_type6_impl<float>(qinv, res, src, offsets, err,
                                                 niter);
  }
  throw std::logic_error("invalid standalone precision");
}

template <typename Scalar>
inline StaggeredMCGTypeStats run_staggered_mcg_type5_impl(
    quda_inverter& qinv, const std::vector<ComplexD*>& res,
    const std::vector<ComplexD*>& src, const std::vector<double>& offsets,
    double err, Int niter)
{
  using C = ComplexT<Scalar>;
  const double effective_err = get_staggered_type5_error(err);
  StaggeredSimpleOperator<Scalar> matrix(qinv);
  const Long L = matrix.get_vsize();
  vector_gpu<C> b(L), x(L), r(L), p(L), ap(L);
  vector_gpu<ComplexD> public_nonzero_mask(L);
  CGTypedReduction<Scalar> reduction;
  reduction.prepare(L);
  CGTypedReduction<double> public_reduction;
  public_reduction.prepare(L);
  cg_iter<StaggeredSimpleOperator<Scalar>> solver(&matrix, &matrix);
  staggered_mcg_layout<ComplexD> layout;
  StaggeredMCGTypeStats stats;
  stats.type = 5;
  stats.requested_err = err;
  stats.effective_err = effective_err;
  stats.err_overridden = get_staggered_type5_error_config().overridden;
  stats.steps = get_staggered_mcg_experiment_iterations(niter);
  stats.rho = std::numeric_limits<double>::quiet_NaN();
  stats.io_precision = QUDA_DOUBLE_PRECISION;
  stats.krylov_precision = std::is_same_v<Scalar, float>
                               ? QUDA_SINGLE_PRECISION
                               : QUDA_DOUBLE_PRECISION;
  stats.internal_precision = std::is_same_v<Scalar, RealDD>   ? "DD"
                             : std::is_same_v<Scalar, double> ? "D"
                                                              : "F";
  const size_t total = offsets.size() * src.size();
  stats.iterations.assign(total, 0);
  stats.stop.assign(total, 'L');
  stats.iterative_residual.assign(total,
                                  std::numeric_limits<double>::quiet_NaN());
  stats.residual.assign(total, std::numeric_limits<double>::quiet_NaN());
  for (size_t h = 0; h < src.size(); ++h) {
    // A boolean mask avoids underflow when testing a tiny public source before
    // float conversion. Norm-zero after conversion must not become stop=Z.
    const ComplexD* input = src[h];
    ComplexD* mask = public_nonzero_mask.data();
    qacc_for(i, L, {
      mask[i] = ComplexD(
          input[i].real() != 0.0 || input[i].imag() != 0.0 ? 1.0 : 0.0, 0.0);
    });
    const bool original_nonzero = public_reduction.dot(mask, mask, L) > 0.0;
    matrix.import_public(b.data(), src[h], layout);
    for (size_t j = 0; j < offsets.size(); ++j) {
      matrix.set_shift(offsets[j]);
      qacc_barrier(dummy);
      const auto start = std::chrono::steady_clock::now();
      const auto one = solver.template solve_typed<Scalar>(
          x.data(), b.data(), r.data(), p.data(), ap.data(), L, stats.steps,
          effective_err, original_nonzero, &reduction);
      qacc_barrier(dummy);
      stats.seconds += std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - start)
                           .count();
      const size_t v = j * src.size() + h;
      stats.iterations[v] = one.iterations;
      stats.total_iterations += one.iterations;
      stats.stop[v] = one.reason == TypedCGStop::zero_source           ? 'Z'
                      : one.reason == TypedCGStop::numerical_breakdown ? 'B'
                      : one.reason == TypedCGStop::converged
                          ? (cg_real_zero(one.residual_norm2) ? 'X' : 'T')
                          : 'L';
      stats.iterative_residual[v] = one.relative_residual();
      // Conventional real arithmetic, independent of DD instruction expansion.
      stats.gflops += (double(one.matrix_calls) *
                           (570.0 * qinv.geo().local_volume() + 4.0 * L) +
                       one.vector_flops) *
                      1e-9;
      matrix.export_public(res[v], x.data(), layout);
    }
  }
  return stats;
}

template <typename Ty>
inline StaggeredMCGTypeStats run_staggered_mcg_type5(quda_inverter&,
                                                     const std::vector<Ty*>&,
                                                     const std::vector<Ty*>&,
                                                     const std::vector<double>&,
                                                     double, Int)
{
  throw std::invalid_argument(
      "Standalone type 5 requires double public input/output");
}
template <>
inline StaggeredMCGTypeStats run_staggered_mcg_type5<ComplexD>(
    quda_inverter& qinv, const std::vector<ComplexD*>& res,
    const std::vector<ComplexD*>& src, const std::vector<double>& offsets,
    double err, Int niter)
{
  switch (get_staggered_type5_precision()) {
    case StaggeredType5Precision::DD:
      return run_staggered_mcg_type5_impl<RealDD>(qinv, res, src, offsets, err,
                                                  niter);
    case StaggeredType5Precision::D:
      return run_staggered_mcg_type5_impl<double>(qinv, res, src, offsets, err,
                                                  niter);
    case StaggeredType5Precision::F:
      return run_staggered_mcg_type5_impl<float>(qinv, res, src, offsets, err,
                                                 niter);
  }
  throw std::logic_error("invalid standalone precision");
}

// Observe the EXPORTED double solution using the full saved double links with
// DD arithmetic. This independently measures both recurrence and export error.
template <typename Ty>
inline void measure_staggered_mcg_type5_residuals(quda_inverter&,
                                                  const std::vector<Ty*>&,
                                                  const std::vector<Ty*>&,
                                                  const std::vector<double>&,
                                                  StaggeredMCGTypeStats&)
{
}

inline void measure_staggered_mcg_type5_residuals(
    quda_inverter& qinv, const std::vector<ComplexD*>& res,
    const std::vector<ComplexD*>& src, const std::vector<double>& offsets,
    StaggeredMCGTypeStats& stats)
{
  using C = ComplexT<RealDD>;
  StaggeredSimpleOperator<RealDD> matrix(qinv);
  const Long L = matrix.get_vsize();
  vector_gpu<C> b(L), x(L), ap(L);
  CGTypedReduction<RealDD> reduction;
  reduction.prepare(L);
  staggered_mcg_layout<ComplexD> layout;
  for (size_t h = 0; h < src.size(); ++h) {
    matrix.import_public(b.data(), src[h], layout);
    const RealDD b2 = reduction.dot(b.data(), b.data(), L);
    for (size_t j = 0; j < offsets.size(); ++j) {
      const size_t v = j * src.size() + h;
      matrix.set_shift(offsets[j]);
      matrix.import_public(x.data(), res[v], layout);
      matrix.multi(ap.data(), x.data());
      C* residual = ap.data();
      const C* source = b.data();
      qacc_for(i, L, { residual[i] = cg_complex_sub(source[i], residual[i]); });
      const RealDD r2 = reduction.dot(ap.data(), ap.data(), L);
      stats.residual[v] =
          std::sqrt(double(cg_real_positive(b2) ? cg_real_div(r2, b2) : r2));
    }
  }
}

template <typename T, typename Ty>
inline StaggeredMCGTypeStats run_staggered_mcg_type_fixed_impl(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, Int niter,
    Int type, bool native_double)
{
  Qassert(!src.empty() && !offsets.empty() &&
          res.size() == src.size() * offsets.size());
  const Int rhs = src.size(),
            steps = get_staggered_mcg_experiment_iterations(niter);
  const double rho = get_staggered_mcg_type_rho();
  staggered_mcg_matrix<T> matrix(&qinv, rhs, false, native_double);
  vectorGeneric<T*> pointers;
  matrix.set_buf_pointers(pointers, rhs);
  T* x = pointers[0];
  T* ap = pointers[1];
  const Long N = matrix.get_vsize(), L = N / rhs, sites = L / 3;
  vector_gpu<T> source(N);
  vector_gpu<T> momentum;
  if (type == 4) momentum.resize(N);
  T* b = source.data();
  T* pvec = type == 4 ? momentum.data() : nullptr;
  staggered_mcg_layout<T> layout = matrix.vector_layout();
  for (Int h = 0; h < rhs; ++h) {
    Ty* in = src[h];
    const Long base = Long(h) * L;
    qGPU_for(i, sites * 3, 1, {
      const Long site = i / 3;
      const Int color = Int(i % 3);
      const Long it = base + layout.storage_index(site, color, sites);
      const Long id = layout.template public_index<Ty>(site, color, sites);
      b[it] = T(in[id]);
    });
  }
  StaggeredMCGTypeStats stats;
  stats.type = type;
  stats.steps = steps;
  stats.rho = rho;
  stats.io_precision = qinv.inv_param.cuda_prec;
  stats.krylov_precision = qinv.inv_param.cuda_prec_sloppy;
  const size_t total = offsets.size() * size_t(rhs);
  stats.iterations.assign(total, steps);
  stats.stop.assign(total, 'F');
  stats.residual.assign(total, std::numeric_limits<double>::quiet_NaN());
  using Scalar = typename staggered_mcg_layout<T>::Scalar;
  const Scalar trho = Scalar(rho), tbeta = Scalar(0.5);
  for (size_t j = 0; j < offsets.size(); ++j) {
    Qassert(std::isfinite(offsets[j]) && offsets[j] >= 0);
    qacc_barrier(dummy);
    const auto start = std::chrono::steady_clock::now();
    // Every mass defines an independent function of b, with fresh state.
    qGPU_for(i, N, 1, {
      x[i] = T(0);
      if (type == 4) pvec[i] = T(0);
    });
    for (Int k = 0; k < steps; ++k) {
      matrix.multi_seed(ap, x, offsets[j]);
      qGPU_for(i, N, 1, {
        const T r = b[i] - ap[i];
        if (type == 3) {
          x[i] += trho * r;
        } else {
          pvec[i] = r + tbeta * pvec[i];
          x[i] += trho * pvec[i];
        }
      });
    }
    for (Int h = 0; h < rhs; ++h) {
      Ty* out = res[j * size_t(rhs) + h];
      const Long base = Long(h) * L;
      qGPU_for(i, sites * 3, 1, {
        const Long site = i / 3;
        const Int color = Int(i % 3);
        const Long it = base + layout.storage_index(site, color, sites);
        const Long id = layout.template public_index<Ty>(site, color, sites);
        out[id] = Ty(x[it]);
      });
    }
    qacc_barrier(dummy);
    stats.seconds +=
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
  }
  stats.total_iterations = Long(steps) * offsets.size() * rhs;
  // Conventional operator model (same convention as type 0), plus the massive
  // xpay and real vector updates. No setup, diagnostics or reductions counted.
  const double site_flops =
      qinv.inv_param.dslash_type == QUDA_ASQTAD_DSLASH ? 1146.0 : 570.0;
  stats.gflops = double(steps) * offsets.size() *
                 (site_flops * qinv.geo().local_volume() * rhs +
                  (type == 3 ? 10.0 : 14.0) * N) /
                 1e9;
  return stats;
}

template <typename Ty>
inline StaggeredMCGTypeStats staggered_mcg_fixed_public(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, Int niter,
    Int type, std::false_type)
{
  Qassert(qinv.inv_param.cpu_prec == QUDA_SINGLE_PRECISION &&
          qinv.inv_param.cuda_prec == QUDA_SINGLE_PRECISION &&
          qinv.inv_param.cuda_prec_sloppy == QUDA_SINGLE_PRECISION);
  return run_staggered_mcg_type_fixed_impl<ComplexF, Ty>(
      qinv, res, src, offsets, niter, type, false);
}
template <typename Ty>
inline StaggeredMCGTypeStats staggered_mcg_fixed_public(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, Int niter,
    Int type, std::true_type)
{
  Qassert(qinv.inv_param.cpu_prec == QUDA_DOUBLE_PRECISION &&
          qinv.inv_param.cuda_prec == QUDA_DOUBLE_PRECISION);
  Qassert(qinv.inv_param.cuda_prec_sloppy == QUDA_DOUBLE_PRECISION ||
          qinv.inv_param.cuda_prec_sloppy == QUDA_SINGLE_PRECISION);
  if (qinv.inv_param.cuda_prec_sloppy == QUDA_DOUBLE_PRECISION)
    return run_staggered_mcg_type_fixed_impl<ComplexD, Ty>(
        qinv, res, src, offsets, niter, type, true);
  return run_staggered_mcg_type_fixed_impl<ComplexF, Ty>(
      qinv, res, src, offsets, niter, type, true);
}

template <typename Ty>
inline StaggeredMCGTypeStats run_staggered_mcg_type_fixed(
    quda_inverter& qinv, const std::vector<Ty*>& res,
    const std::vector<Ty*>& src, const std::vector<double>& offsets, Int niter,
    Int type)
{
  Qassert(type == 3 || type == 4);
  if (get_staggered_mcg_algorithm_config().single_rhs && src.size() > 1) {
    StaggeredMCGTypeStats total;
    total.type = type;
    total.steps = get_staggered_mcg_experiment_iterations(niter);
    total.rho = get_staggered_mcg_type_rho();
    total.iterations.resize(res.size());
    total.stop.resize(res.size());
    total.residual.resize(res.size());
    std::vector<Ty*> one_res(offsets.size());
    for (size_t h = 0; h < src.size(); ++h) {
      for (size_t j = 0; j < offsets.size(); ++j)
        one_res[j] = res[j * src.size() + h];
      const auto one = run_staggered_mcg_type_fixed(
          qinv, one_res, std::vector<Ty*>{src[h]}, offsets, niter, type);
      total.seconds += one.seconds;
      total.gflops += one.gflops;
      total.total_iterations += one.total_iterations;
      for (size_t j = 0; j < offsets.size(); ++j) {
        const size_t v = j * src.size() + h;
        total.iterations[v] = one.iterations[j];
        total.stop[v] = one.stop[j];
        total.residual[v] = one.residual[j];
      }
    }
    return total;
  }
  return staggered_mcg_fixed_public(
      qinv, res, src, offsets, niter, type,
      std::integral_constant<bool, std::is_same_v<Ty, ComplexD>>{});
}

template <typename Ty>
inline void log_staggered_mcg_type(quda_inverter& qinv,
                                   const StaggeredMCGTypeStats& stats,
                                   const std::vector<double>& offsets, Int rhs,
                                   double target, Long call)
{
  if (stats.type < 2 || stats.type > 6) return;
  const char* method = stats.type == 2   ? "independent-cg"
                       : stats.type == 3 ? "richardson"
                       : stats.type == 4 ? "heavy-ball"
                       : stats.type == 5 ? "standalone-cg"
                                         : "standalone-multishift-cg";
  double seconds = stats.seconds;
  glb_max(seconds);
  double cost = stats.gflops;
  if (stats.type == 3 || stats.type == 4)
    sum_all_size(&cost, 1, MemType::Cpu);
  if (stats.type == 6)
    qmessage(
        "  Donec : %ld batch iter + 0 cor / %.6f secs; Cost %.6f GFLOP; type=6 "
        "method=%s "
        "mass_rhs_iterations=%ld matrix_calls=%ld\n",
        long(stats.total_iterations), seconds, cost, method,
        long(stats.mass_rhs_iterations), long(stats.matrix_calls));
  else
    qmessage(
        "  Donec : %ld total mass/RHS iter + 0 cor / %.6f secs; Cost %.6f "
        "GFLOP; type=%d method=%s\n",
        long(stats.total_iterations), seconds, cost, stats.type, method);
  if (qinv.quda_verbos < 2) return;
  if (stats.type == 6) {
    const auto& config = get_staggered_mcg_algorithm_config();
    qmessage(
        "  MCG_TYPE_CONFIG call=%ld type=6 method=standalone-multishift-cg "
        "operator=simple-staggered-ee "
        "steps=%d rhs=%d shifts=%ld rhs_batch=%d check_gap=%d io=double "
        "krylov=%s gauge=%s reduction=%s "
        "coefficients=%s requested_err=%.17e effective_err=%.17e err_source=%s "
        "shift_stop=%s "
        "retirement_target=%.17e beta=%s batch_iterations=%ld "
        "mass_rhs_iterations=%ld matrix_calls=%ld "
        "refine=bypassed reliable_updates=0 true=post-export-standalone-DD "
        "T=target E=epsilon "
        "I=initial-target X=exact-zero Z=zero-source L=iteration-limit "
        "B=numerical-breakdown\n",
        long(call), stats.steps, rhs, long(offsets.size()), stats.rhs_batch,
        stats.check_interval, stats.internal_precision,
        stats.internal_precision, stats.internal_precision,
        stats.internal_precision, stats.requested_err, stats.effective_err,
        stats.err_overridden ? "env" : "input",
        stats.err_overridden  ? "override"
        : stats.shift_epsilon ? "cpu-epsilon"
                              : "requested",
        stats.retirement_target,
        config.beta == MSCGBetaPolicy::quda ? "quda" : "norm-ratio",
        long(stats.total_iterations), long(stats.mass_rhs_iterations),
        long(stats.matrix_calls));
    for (Int h = 0; h < rhs; ++h)
      for (size_t j = 0; j < offsets.size(); ++j) {
        const size_t v = j * size_t(rhs) + h;
        const double r = stats.residual[v];
        const bool met = stats.stop[v] != 'B' && std::isfinite(r) &&
                         r <= stats.effective_err;
        qmessage(
            "  MCG_TYPE_RESULT call=%ld type=6 rhs=%d shift=%ld mass=%.12e "
            "iter=%d stop=%c iter_res=%.12e "
            "true_res=%.12e target_met=%d retirement_target=%.17e last_poll=%d "
            "retired=%d\n",
            long(call), h, long(j), std::sqrt(offsets[j] / 4.0),
            stats.iterations[v], stats.stop[v], stats.iterative_residual[v], r,
            int(met), j ? stats.retirement_target : stats.effective_err,
            stats.last_poll[v], int(stats.retired[v]));
      }
    return;
  }
  if (stats.type == 5) {
    qmessage(
        "  MCG_TYPE_CONFIG call=%ld type=5 method=standalone-cg "
        "operator=simple-staggered-ee steps=%d "
        "rhs=%d shifts=%ld rhs_batch=1 io=double krylov=%s gauge=%s "
        "reduction=%s coefficients=%s "
        "requested_err=%.17e effective_err=%.17e err_source=%s check_gap=1 "
        "refine=bypassed "
        "reliable_updates=0 true=post-export-standalone-DD T=target "
        "X=exact-zero Z=zero-source "
        "L=iteration-limit B=numerical-breakdown\n",
        long(call), stats.steps, rhs, long(offsets.size()),
        stats.internal_precision, stats.internal_precision,
        stats.internal_precision, stats.internal_precision, stats.requested_err,
        stats.effective_err, stats.err_overridden ? "env" : "input");
    for (Int h = 0; h < rhs; ++h)
      for (size_t j = 0; j < offsets.size(); ++j) {
        const size_t v = j * size_t(rhs) + h;
        const double r = stats.residual[v];
        const bool met = stats.stop[v] != 'B' && std::isfinite(r) &&
                         r <= stats.effective_err;
        qmessage(
            "  MCG_TYPE_RESULT call=%ld type=5 rhs=%d shift=%ld mass=%.12e "
            "iter=%d stop=%c "
            "iter_res=%.12e true_res=%.12e target_met=%d\n",
            long(call), h, long(j), std::sqrt(offsets[j] / 4.0),
            stats.iterations[v], stats.stop[v], stats.iterative_residual[v], r,
            int(met));
      }
    return;
  }
  qmessage(
      "  MCG_TYPE_CONFIG call=%ld type=%d method=%s rho=%.17e steps=%d rhs=%d "
      "shifts=%ld rhs_batch=%d "
      "io=%s krylov=%s refine=bypassed reliable_updates=0 "
      "true=post-function-public-precision "
      "Q=quda-stop-unavailable F=fixed-limit Z=zero-source L=iteration-limit\n",
      long(call), stats.type, method, stats.rho, stats.steps, rhs,
      long(offsets.size()),
      stats.type == 2 || get_staggered_mcg_algorithm_config().single_rhs ? 1
                                                                         : rhs,
      staggered_mcg_precision_name(stats.io_precision),
      staggered_mcg_precision_name(stats.krylov_precision));
  for (Int h = 0; h < rhs; ++h)
    for (size_t j = 0; j < offsets.size(); ++j) {
      const size_t v = j * size_t(rhs) + h;
      const double r = stats.residual[v];
      const bool met = std::isfinite(r) && r <= target;
      qmessage(
          "  MCG_TYPE_RESULT call=%ld type=%d rhs=%d shift=%ld mass=%.12e "
          "iter=%d stop=%c iter_res=n/a "
          "true_res=%.12e target_met=%d\n",
          long(call), stats.type, h, long(j), std::sqrt(offsets[j] / 4.0),
          stats.iterations[v], stats.stop[v], r, int(met));
    }
}

// Public dispatcher. Offset convention is sigma=4*m*m and results are
// shift-major then RHS-major, exactly as in the original QUDA entry point.
// Public backend dispatch
template <typename Ty>
void get_staggered_multishift_even(quda_inverter& qinv, std::vector<Ty*> res,
                                   std::vector<Ty*> src,
                                   const std::vector<double>& offsets,
                                   double err, Int niter)
{
  if (qinv.mcg_type < 0 || qinv.mcg_type > 6)
    throw std::invalid_argument(
        "qlat_quda_mcg_type must be 0 (custom), 1 (QUDA), 2 (independent CG), "
        "3 (Richardson), 4 "
        "(heavy-ball), 5 (standalone CG), or 6 (standalone multishift CG)");
  if (qinv.mcg_type == 1) {
    // Direct legacy QUDA dispatch: keep pointer order and arguments unchanged.
    get_staggered_multishift_even_quda(qinv, res, src, offsets, err, niter);
    return;
  }
  if (qinv.mcg_type >= 2) {
    if (qinv.mcg_type >= 5) check_staggered_simple_single_gpu_once();
    validate_staggered_mcg_type_input(qinv, res, src, offsets, err, niter);
    const Int experiment_niter = get_staggered_mcg_experiment_iterations(niter);
    Long completion_call = -1;
    //
    StaggeredMCGTypeStats stats =
        qinv.mcg_type == 6   ? run_staggered_mcg_type6(qinv, res, src, offsets,
                                                       err, experiment_niter)
        : qinv.mcg_type == 5 ? run_staggered_mcg_type5(qinv, res, src, offsets,
                                                       err, experiment_niter)
        : qinv.mcg_type == 2
            ? run_staggered_mcg_type2(qinv, res, src, offsets, err,
                                      experiment_niter)
            : run_staggered_mcg_type_fixed(qinv, res, src, offsets,
                                           experiment_niter, qinv.mcg_type);
    qacc_barrier(dummy);
    qinv.inv_param.secs = stats.seconds;
    qinv.inv_param.gflops = stats.gflops;
    // The public counter is Int; the diagnostic retains the full work count.
    qinv.inv_param.iter = Int(std::min<Long>(stats.total_iterations,
                                             std::numeric_limits<Int>::max()));
    if (qinv.quda_verbos >= 2) {
      if (qinv.mcg_type >= 5) {
        measure_staggered_mcg_type5_residuals(qinv, res, src, offsets, stats);
      } else
        measure_staggered_mcg_type_residuals(qinv, res, src, offsets, stats);
    }
    //
    const Long call = completion_call >= 0 ? completion_call
                                           : next_staggered_mcg_diagnostic_id();
    log_staggered_mcg_type<Ty>(qinv, stats, offsets, src.size(), err, call);
    return;
  }
  MCGAllocatorScope allocator(staggered_mcg_allocator());
  //
  // Apply an optional environment cap while preserving early stopping.
  const Int print_mem = staggered_mcg_print_mem_level();
  const Int experiment_maxiter = get_staggered_mcg_maxiter();
  if (experiment_maxiter > 0) niter = std::min(niter, experiment_maxiter);
  const Int refine = qlat::get_env_long_default("qlat_multi_refine", 0);
  if (refine < 0 || refine > 2)
    throw std::invalid_argument("qlat_multi_refine must be 0, 1 or 2");
  MSCGOptions options = resolve_staggered_mcg_options({});
  //
  MSCGStats stats;
  options.stats = &stats;
  options.stopping_diagnostics = false;
  // Type 0 owns all optional checks/corrections. Never enter QUDA CG here.
  options.compute_true_res =
      refine != 0 || options.compute_true_res.value_or(false);
  options.refine_tolerance = refine == 2 ? err : 0;
  if (refine == 2) {
    const Long limit =
        qlat::get_env_long_default("qlat_multi_refine_iter", 1000);
    if (limit < 0 || limit > std::numeric_limits<Int>::max())
      throw std::invalid_argument(
          "qlat_multi_refine_iter must be nonnegative and fit Int");
    options.refine_maxiter = Int(limit);
  }
  Long completion_call = -1;
  //
  if (print_mem >= 2) print_mem_info("MCG start");
  qacc_barrier(dummy);
  const auto start = std::chrono::steady_clock::now();
  staggered_multishift_even_mcg_impl(qinv, res, src, offsets, err, niter,
                                     options);
  qacc_barrier(dummy);
  stats.solve_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  finalize_staggered_mcg_stats(stats, src.size());
  //
  qinv.inv_param.iter = stats.iterations + stats.refine_iterations;
  qinv.inv_param.secs = stats.solve_seconds;
  qinv.inv_param.gflops =
      0;  // Native QUDA solver accounting; type 0 invokes no QUDA solver.
  log_staggered_multishift_mcg<Ty>(qinv, offsets, src.size(), err, options,
                                   stats, stats.solve_seconds, false, 0, 0, 0,
                                   completion_call, 0);
  quda::saveTuneCache();
  if (print_mem >= 1) print_mem_info("MCG end");
}
}  // namespace qlat
#endif
