#pragma once

#include <qlat/core.h>
#include <qlat/geometry.h>
#include <qlat/mpi.h>

#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <limits>
#include <type_traits>
#include <vector>

namespace qlat
{  //

// --------------------
// Memory-policy wrappers for FieldT / SelectedFieldT / SelectedPointsT.
//
// Policy (default MemType::Cpu in all builds):
// - GPU-kernel compute ops convert their operands in place to Acc with
//   ensure_acc() and allocate fresh outputs with init_for_compute().
// - Host-only ops preserve the container memory type and stage Cpu with
//   HostFieldRead (read-only) or with_host_field (read-modify-write).
// - Cheap ops (copy/assign/select) preserve the container memory type.
// - CPU-only builds: ensure_acc/ensure_cpu/init_for_compute are no-ops and
//   never select an Acc label; host staging is a plain alias.
// These wrappers are host-only and forward to the generic helpers
// is_host_accessible/is_device_accessible/is_both_dual_mem_type in
// qlat-utils memory.h.  The vector-level ensure_acc/ensure_cpu/HostReadView/
// with_host_write are owned by qlat-utils and are not redefined here.

namespace field_memory_detail
{  //

inline bool is_host_accessible_payload(const MemType mem_type)
// On CPU-only builds every container payload lives in host memory even if an
// explicit Acc label was requested, so treat it as host-accessible.
{
#ifdef QLAT_USE_ACC
  return is_host_accessible(mem_type);
#else
  (void)mem_type;
  return true;
#endif
}

template <typename M>
inline void init_cpu_copy(FieldT<M>& dst, const FieldT<M>& src)
// Owned Cpu deep copy of `src`; `src` is left untouched.
{
  dst.init(src);
  dst.set_mem_type(MemType::Cpu);
}

template <typename M>
inline void init_cpu_copy(SelectedFieldT<M>& dst, const SelectedFieldT<M>& src)
{
  dst = src;
  dst.set_mem_type(MemType::Cpu);
}

template <typename M>
inline void init_cpu_copy(SelectedPointsT<M>& dst,
                          const SelectedPointsT<M>& src)
{
  dst = src;
  dst.set_mem_type(MemType::Cpu);
}

}  // namespace field_memory_detail

template <typename M>
void ensure_acc(const FieldT<M>& f)
// Convert a compute operand (read-only input, in-place target or output) to
// Acc on CUDA/HIP builds.  Already device-accessible types (Acc, Both,
// Acc-side CommAcc) are left unchanged; CPU-only builds are a no-op.
{
#ifdef QLAT_USE_ACC
  if (not is_device_accessible(f.get_mem_type())) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_acc(FieldT<M>& f)
{
  ensure_acc(static_cast<const FieldT<M>&>(f));
}

template <typename M>
void ensure_acc(const SelectedFieldT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (not is_device_accessible(f.get_mem_type())) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_acc(SelectedFieldT<M>& f)
{
  ensure_acc(static_cast<const SelectedFieldT<M>&>(f));
}

template <typename M>
void ensure_acc(const SelectedPointsT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (not is_device_accessible(f.get_mem_type())) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_acc(SelectedPointsT<M>& f)
{
  ensure_acc(static_cast<const SelectedPointsT<M>&>(f));
}

template <typename M>
void ensure_cpu(const FieldT<M>& f)
// Make a container host-accessible while preserving its memory type:
// Both is synced to its Cpu side (the dual label stays); Acc is converted to
// Cpu; Cpu/Comm are unchanged.  CPU-only builds are a no-op.
{
#ifdef QLAT_USE_ACC
  const MemType mem_type = f.get_mem_type();
  if (is_both_dual_mem_type(mem_type)) {
    f.sync_to_cpu();
  } else if (not is_host_accessible(mem_type)) {
    f.set_mem_type(MemType::Cpu);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_cpu(FieldT<M>& f)
{
  ensure_cpu(static_cast<const FieldT<M>&>(f));
}

template <typename M>
void ensure_cpu(const SelectedFieldT<M>& f)
{
#ifdef QLAT_USE_ACC
  const MemType mem_type = f.get_mem_type();
  if (is_both_dual_mem_type(mem_type)) {
    f.sync_to_cpu();
  } else if (not is_host_accessible(mem_type)) {
    f.set_mem_type(MemType::Cpu);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_cpu(SelectedFieldT<M>& f)
{
  ensure_cpu(static_cast<const SelectedFieldT<M>&>(f));
}

template <typename M>
void ensure_cpu(const SelectedPointsT<M>& f)
{
#ifdef QLAT_USE_ACC
  const MemType mem_type = f.get_mem_type();
  if (is_both_dual_mem_type(mem_type)) {
    f.sync_to_cpu();
  } else if (not is_host_accessible(mem_type)) {
    f.set_mem_type(MemType::Cpu);
  }
#else
  (void)f;
#endif
}

template <typename M>
void ensure_cpu(SelectedPointsT<M>& f)
{
  ensure_cpu(static_cast<const SelectedPointsT<M>&>(f));
}

template <typename M>
void init_for_compute(FieldT<M>& f)
// Select Acc for an empty (uninitialized) compute output before init/resize,
// so the first allocation is already Acc (no Cpu allocation/copy).  Fresh
// outputs only; an initialized container is left alone (use ensure_acc).
{
#ifdef QLAT_USE_ACC
  if (not f.initialized) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void init_for_compute(FieldT<M>& f, const Geometry& geo, const Int multiplicity)
{
  init_for_compute(f);
  f.init(geo, multiplicity);
}

template <typename M>
void init_for_compute(SelectedFieldT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (not f.initialized) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void init_for_compute(SelectedFieldT<M>& f, const FieldSelection& fsel,
                      const Int multiplicity)
{
  init_for_compute(f);
  f.init(fsel, multiplicity);
}

template <typename M>
void init_for_compute(SelectedFieldT<M>& f, const Geometry& geo,
                      const Long n_elems, const Int multiplicity)
{
  init_for_compute(f);
  f.init(geo, n_elems, multiplicity);
}

template <typename M>
void init_for_compute(SelectedPointsT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (not f.initialized) {
    f.set_mem_type(MemType::Acc);
  }
#else
  (void)f;
#endif
}

template <typename M>
void init_for_compute(SelectedPointsT<M>& f, const PointsSelection& psel,
                      const Int multiplicity)
{
  init_for_compute(f);
  f.init(psel, multiplicity);
}

template <typename M>
void init_for_compute(
    SelectedPointsT<M>& f, const Long n_points, const Int multiplicity,
    const PointsDistType points_dist_type = PointsDistType::Global)
{
  init_for_compute(f);
  f.init(n_points, multiplicity, points_dist_type);
}

template <typename T>
struct HostFieldRead {
  // Read-only host view of a FieldT / SelectedFieldT / SelectedPointsT:
  // - Cpu/Comm (host-accessible): aliases the source
  // - Both: sync_to_cpu(), then aliases the host side (dual label preserved)
  // - Acc/Acc-side CommAcc: owns a Cpu copy (the source is untouched)
  const T* alias = NULL;
  T copy;
  HostFieldRead() {}
  explicit HostFieldRead(const T& f) { init(f); }
  void init(const T& f)
  {
    alias = NULL;
    if (field_memory_detail::is_host_accessible_payload(f.get_mem_type())) {
      alias = &f;
      if (is_both_dual_mem_type(f.get_mem_type())) {
        f.sync_to_cpu();
      }
      return;
    }
    field_memory_detail::init_cpu_copy(copy, f);
  }
  bool is_alias() const { return alias != NULL; }
  const T& get() const { return alias != NULL ? *alias : copy; }
};

template <typename T, typename Fn>
void with_host_field(T& f, Fn&& fn)
// Run a host-side read-modify-write functor `fn(T&)` on `f` while preserving
// `f`'s memory type: Cpu/Comm run directly; Both syncs Cpu -> fn ->
// sync Acc; Acc/Acc-side CommAcc run on a Cpu temporary seeded from the
// existing payload when `f` is initialized (or left empty for a fresh output
// that `fn` may initialize/resize), then assign it back with `f = tmp` (an
// initialized or explicitly typed Acc destination keeps its memory type; a
// fresh default destination adopts the Cpu temporary's type).
{
  const MemType mem_type = f.get_mem_type();
  if (field_memory_detail::is_host_accessible_payload(mem_type)) {
    if (is_both_dual_mem_type(mem_type)) {
      f.sync_to_cpu();
      fn(f);
      f.sync_to_acc();
    } else {
      fn(f);
    }
    return;
  }
  T tmp;
  if (f.initialized) {
    // Read-modify-write on an initialized output/input: seed the Cpu
    // temporary with the existing payload (and geometry) so functors that
    // read existing content/metadata keep working.  A fresh uninitialized
    // output stays empty so `fn` may initialize/resize it.
    field_memory_detail::init_cpu_copy(tmp, f);
  }
  fn(tmp);
  f = tmp;
}

template <typename M>
inline M* get_field_shift_raw_ptr(vector<M>& v)
{
#ifdef QLAT_USE_ACC
  if (v.size() == 0) {
    return NULL;
  }
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return (M*)v.data_acc();
  }
  if (is_both_dual_mem_type(v.get_mem_type())) {
    return (M*)v.memory_view.get_p_acc();
  }
#endif
  return (M*)v.data();
}

template <typename M>
inline const M* get_field_shift_raw_ptr(const vector<M>& v)
{
#ifdef QLAT_USE_ACC
  if (v.size() == 0) {
    return NULL;
  }
  if (get_eff_mem_type(v.get_mem_type()) == MemType::Acc) {
    return (const M*)v.data_acc();
  }
  if (is_both_dual_mem_type(v.get_mem_type())) {
    return (const M*)v.memory_view.get_p_acc();
  }
#endif
  return (const M*)v.data();
}

template <typename M>
inline void* get_field_shift_field_ptr(const FieldT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (get_eff_mem_type(f.field.get_mem_type()) == MemType::Acc) {
    return f.field.memory_view.get_p_acc();
  }
#endif
  return f.field.memory_view.p;
}

inline CoordinateD lattice_mom_mult(const Coordinate& total_site)
{
  return 2 * PI / CoordinateD(total_site);
}

inline CoordinateD lattice_mom_mult(const Geometry& geo)
{
  return lattice_mom_mult(geo.total_site());
}

void set_mom_phase_field(FieldM<ComplexD, 1>& f, const CoordinateD& mom);

void set_phase_field(FieldM<ComplexD, 1>& f, const CoordinateD& lmom);

// --------------------

template <typename M>
bool is_initialized(const FieldT<M>& f)
{
  return f.initialized;
}

template <typename M>
const FieldT<M>& operator+=(FieldT<M>& f, const FieldT<M>& f1)
{
  TIMER("field_operator+=");
  ensure_acc(f1);
  if (not is_initialized(f)) {
    f.init(f1);
    return f;
  }
  ensure_acc(f);
  Qassert(is_matching_geo(f.geo(), f1.geo()));
  Qassert(f.multiplicity == f1.multiplicity);
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    const ConstVector<M> v1 = f1.get_elems_const(xl);
    Vector<M> v = f.get_elems(xl);
    for (Int m = 0; m < f.multiplicity; ++m) {
      v[m] += v1[m];
    }
  });
  return f;
}

template <typename M>
const FieldT<M>& operator-=(FieldT<M>& f, const FieldT<M>& f1)
{
  TIMER("field_operator-=");
  ensure_acc(f1);
  if (not is_initialized(f)) {
    init_for_compute(f);
    f.init(f1.geo(), f1.multiplicity);
    set_zero(f);
    f -= f1;
    return f;
  }
  ensure_acc(f);
  Qassert(is_matching_geo(f.geo(), f1.geo()));
  if (f.multiplicity != f1.multiplicity) {
    qerr(fname +
         ssprintf(": f.mult=%d ; f1.mult=%d", f.multiplicity, f1.multiplicity));
  }
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    const ConstVector<M> v1 = f1.get_elems_const(xl);
    Vector<M> v = f.get_elems(xl);
    for (Int m = 0; m < f.multiplicity; ++m) {
      v[m] -= v1[m];
    }
  });
  return f;
}

template <typename M>
const FieldT<M>& operator*=(FieldT<M>& f, const FieldT<RealD>& f_factor)
{
  TIMER("field_operator*=(F,FD)");
  ensure_acc(f);
  ensure_acc(f_factor);
  Qassert(is_matching_geo(f.geo(), f_factor.geo()));
  const Int multiplicity_f = f_factor.multiplicity;
  Qassert(multiplicity_f == 1 or multiplicity_f == f.multiplicity);
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = f.get_elems(xl);
    if (multiplicity_f == 1) {
      const RealD fac = f_factor.get_elem(xl);
      for (Int m = 0; m < f.multiplicity; ++m) {
        v[m] *= fac;
      }
    } else {
      qassert(multiplicity_f == f.multiplicity);
      ConstVector<RealD> fac = f_factor.get_elems_const(xl);
      for (Int m = 0; m < f.multiplicity; ++m) {
        v[m] *= fac[m];
      }
    }
  });
  return f;
}

template <typename M>
const FieldT<M>& operator*=(FieldT<M>& f, const FieldT<ComplexD>& f_factor)
{
  TIMER("field_operator*=(F,FC)");
  ensure_acc(f);
  ensure_acc(f_factor);
  Qassert(is_matching_geo(f.geo(), f_factor.geo()));
  const Int multiplicity_f = f_factor.multiplicity;
  Qassert(multiplicity_f == 1 or multiplicity_f == f.multiplicity);
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = f.get_elems(xl);
    if (multiplicity_f == 1) {
      const ComplexD fac = f_factor.get_elem(xl);
      for (Int m = 0; m < f.multiplicity; ++m) {
        v[m] *= fac;
      }
    } else {
      qassert(multiplicity_f == f.multiplicity);
      const ConstVector<ComplexD> fac = f_factor.get_elems_const(xl);
      for (Int m = 0; m < f.multiplicity; ++m) {
        v[m] *= fac[m];
      }
    }
  });
  return f;
}

template <typename M>
const FieldT<M>& operator*=(FieldT<M>& f, const RealD factor)
{
  TIMER("field_operator*=(F,D)");
  ensure_acc(f);
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = f.get_elems(xl);
    for (Int m = 0; m < f.multiplicity; ++m) {
      v[m] *= factor;
    }
  });
  return f;
}

template <typename M>
const FieldT<M>& operator*=(FieldT<M>& f, const ComplexD& factor)
{
  TIMER("field_operator*=(F,C)");
  ensure_acc(f);
  qacc_for(index, f.geo().local_volume(), {
    const Geometry& geo = f.geo();
    const Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = f.get_elems(xl);
    for (Int m = 0; m < f.multiplicity; ++m) {
      v[m] *= factor;
    }
  });
  return f;
}

template <typename M>
RealD qnorm(const FieldT<M>& f)
{
  TIMER("qnorm(f)");
  HostFieldRead<FieldT<M>> f_read(f);
  const FieldT<M>& f0 = f_read.get();
  const Geometry& geo = f0.geo();
  RealD sum = 0.0;
#pragma omp parallel
  {
    RealD psum = 0.0;
#pragma omp for nowait
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate x = geo.coordinate_from_index(index);
      const ConstVector<M> fx = f0.get_elems_const(x);
      for (Int m = 0; m < f0.multiplicity; ++m) {
        psum += qnorm(fx[m]);
      }
    }
    for (Int i = 0; i < omp_get_num_threads(); ++i) {
#pragma omp barrier
      if (omp_get_thread_num() == i) {
        sum += psum;
      }
    }
  }
  glb_sum_in_place(sum);
  return sum;
}

template <typename M>
void qnorm_field(FieldT<RealD>& f, const FieldT<M>& f1)
{
  TIMER("qnorm_field(f,f1)");
  ensure_acc(f1);
  ensure_acc(f);
  f.init(f1.geo(), 1);
  qacc_for(index, f1.geo().local_volume(), {
    // const Geometry& geo = f1.geo();
    const ConstVector<M> f1v = f1.get_elems_const(index);
    f.get_elem(index) = qnorm(f1v);
  });
}

template <typename M>
RealD qnorm_double(const FieldT<M>& f1, const FieldT<M>& f2)
{
  const Geometry& geo = f1.geo();
  Qassert(geo.is_only_local);
  Qassert(geo == f2.geo());
  HostFieldRead<FieldT<M>> f1_read(f1);
  HostFieldRead<FieldT<M>> f2_read(f2);
  RealD sum = qnorm_double(get_data_const(f1_read.get()),
                           get_data_const(f2_read.get()));
  glb_sum_in_place(sum);
  return sum;
}

template <typename M>
qacc Long get_data_size(const FieldT<M>& f)
// NOT including the expended parts, only local volume data size
// only size on one node
{
  return f.geo().local_volume() * f.multiplicity * sizeof(M);
}

void set_sqrt_field(FieldT<RealD>& f, const FieldT<RealD>& f1);

// --------------------

template <typename M, typename N>
void assign(FieldT<N>& f, const FieldT<M>& f1)
{
  const Geometry& geo = f1.geo();
  Qassert(geo.is_only_local);
  ensure_acc(f1);
  f.init();
  ensure_acc(f);
  f.init(geo, f1.multiplicity * sizeof(M) / sizeof(N));
  Qassert(f.multiplicity * sizeof(N) == f1.multiplicity * sizeof(M));
  qacc_for(index, geo.local_volume(), {
    const ConstVector<M> v1 = f1.get_elems_const(index);
    Vector<N> v = f.get_elems(index);
    assign(v, v1);
  });
}

// --------------------
// Deterministic local field reductions.
//
// The sum/max/min reductions are bit-reproducible: their result depends only
// on the field geometry and multiplicity and on compile-time constants, never
// on `qacc_num_threads`, `OMP_NUM_THREADS`, the OpenMP schedule or the GPU
// model.  Device builds use a fixed block size and a grid that is a pure
// function of the local volume, with per-thread ascending sequential
// accumulation, a fixed shared-memory tree and a fixed block-order host
// finalization (no atomics).  Host builds use a fixed number of contiguous
// chunks and a fixed chunk-merge order.  Max/min use an order-independent
// comparator: any NaN yields a canonical quiet NaN, and for equal floats max
// prefers +0 while min prefers -0.
namespace field_reduce_detail
{  //

enum struct FieldReduceKind {
  Sum,
  Max,
  Min,
};

constexpr Int field_reduce_host_chunks = 64;
#ifdef QLAT_USE_ACC
constexpr Int field_reduce_block_size = 128;
constexpr Int field_reduce_items_per_thread = 4;
constexpr Int field_reduce_max_blocks = 128;
#endif

template <typename M>
qacc bool field_reduce_is_nan(const M& x)
{
  if constexpr (std::is_floating_point_v<M>) {
    return x != x;
  } else {
    return false;
  }
}

template <typename M>
qacc bool field_reduce_signbit(const M& x)
{
#ifdef QLAT_IN_ACC
  return signbit(x);
#else
  return std::signbit(x);
#endif
}

template <typename M>
qacc M field_reduce_max_value(const M& a, const M& b)
{
  if constexpr (std::is_floating_point_v<M>) {
    if (field_reduce_is_nan(a) or field_reduce_is_nan(b)) {
      return std::numeric_limits<M>::quiet_NaN();
    }
    if (a < b) {
      return b;
    }
    if (b < a) {
      return a;
    }
    if (field_reduce_signbit(a) and not field_reduce_signbit(b)) {
      return b;
    }
    return a;
  } else {
    return a < b ? b : a;
  }
}

template <typename M>
qacc M field_reduce_min_value(const M& a, const M& b)
{
  if constexpr (std::is_floating_point_v<M>) {
    if (field_reduce_is_nan(a) or field_reduce_is_nan(b)) {
      return std::numeric_limits<M>::quiet_NaN();
    }
    if (a < b) {
      return a;
    }
    if (b < a) {
      return b;
    }
    if (not field_reduce_signbit(a) and field_reduce_signbit(b)) {
      return b;
    }
    return a;
  } else {
    return a < b ? a : b;
  }
}

template <FieldReduceKind K, typename M>
qacc void field_reduce_combine(M& a, const M& b)
{
  if constexpr (K == FieldReduceKind::Sum) {
    a += b;
  } else if constexpr (K == FieldReduceKind::Max) {
    a = field_reduce_max_value(a, b);
  } else {
    a = field_reduce_min_value(a, b);
  }
}

template <FieldReduceKind K, typename Elem>
qacc Elem field_reduce_elem_combine(const Elem& a, const Elem& b)
{
  if constexpr (K == FieldReduceKind::Sum) {
    return a + b;
  } else if constexpr (K == FieldReduceKind::Max) {
    return field_reduce_max_value(a, b);
  } else {
    return field_reduce_min_value(a, b);
  }
}

template <FieldReduceKind K, typename Elem>
qacc Elem field_reduce_elem_identity()
{
  if constexpr (K == FieldReduceKind::Sum) {
    return Elem(0);
  } else if constexpr (K == FieldReduceKind::Max) {
    if constexpr (std::is_floating_point_v<Elem>) {
      return -std::numeric_limits<Elem>::infinity();
    } else {
      return std::numeric_limits<Elem>::lowest();
    }
  } else {
    if constexpr (std::is_floating_point_v<Elem>) {
      return std::numeric_limits<Elem>::infinity();
    } else {
      return std::numeric_limits<Elem>::max();
    }
  }
}

template <typename M>
std::vector<M> field_reduce_sum_host(const FieldT<M>& f0)
{
  const Geometry& geo = f0.geo();
  const Long n = geo.local_volume();
  const Int multiplicity = f0.multiplicity;
  std::vector<M> vec(multiplicity);
  set_zero(vec);
  if (n == 0 or multiplicity == 0) {
    return vec;
  }
  const Int chunks = (Int)std::min<Long>((Long)field_reduce_host_chunks, n);
  std::vector<M> pvec((size_t)chunks * (size_t)multiplicity);
  set_zero(pvec);
#pragma omp parallel for schedule(static)
  for (Int c = 0; c < chunks; ++c) {
    const Long i0 = (Long)c * n / (Long)chunks;
    const Long i1 = (Long)(c + 1) * n / (Long)chunks;
    for (Long index = i0; index < i1; ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const ConstVector<M> fvec = f0.get_elems_const(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        pvec[(size_t)c * (size_t)multiplicity + (size_t)m] += fvec[m];
      }
    }
  }
  for (Int m = 0; m < multiplicity; ++m) {
    for (Int c = 0; c < chunks; ++c) {
      vec[m] += pvec[(size_t)c * (size_t)multiplicity + (size_t)m];
    }
  }
  return vec;
}

template <FieldReduceKind K, typename M>
std::vector<M> field_reduce_extreme_host(const FieldT<M>& f0)
{
  const Geometry& geo = f0.geo();
  const Long n = geo.local_volume();
  const Int multiplicity = f0.multiplicity;
  const M identity = field_reduce_elem_identity<K, M>();
  std::vector<M> vec((size_t)multiplicity, identity);
  if (n == 0 or multiplicity == 0) {
    return vec;
  }
  const Int chunks = (Int)std::min<Long>((Long)field_reduce_host_chunks, n);
  std::vector<M> pvec((size_t)chunks * (size_t)multiplicity, identity);
#pragma omp parallel for schedule(static)
  for (Int c = 0; c < chunks; ++c) {
    const Long i0 = (Long)c * n / (Long)chunks;
    const Long i1 = (Long)(c + 1) * n / (Long)chunks;
    for (Long index = i0; index < i1; ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const ConstVector<M> fvec = f0.get_elems_const(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        M& p = pvec[(size_t)c * (size_t)multiplicity + (size_t)m];
        field_reduce_combine<K>(p, fvec[m]);
      }
    }
  }
  for (Int m = 0; m < multiplicity; ++m) {
    for (Int c = 0; c < chunks; ++c) {
      field_reduce_combine<K>(
          vec[m], pvec[(size_t)c * (size_t)multiplicity + (size_t)m]);
    }
  }
  return vec;
}

template <typename M>
std::vector<M> field_reduce_sum_tslice_host(const FieldT<M>& f0,
                                            const Int t_dir)
{
  const Geometry& geo = f0.geo();
  const Int t_size = geo.total_site()[t_dir];
  const Int t_size_local = geo.node_site[t_dir];
  const Int t_shift = t_size_local * geo.geon.coor_node[t_dir];
  const Int multiplicity = f0.multiplicity;
  const Long n = geo.local_volume();
  std::vector<M> vec((size_t)t_size * (size_t)multiplicity);
  set_zero(vec);
  if (n == 0 or multiplicity == 0 or t_size_local == 0) {
    return vec;
  }
  const Int chunks = (Int)std::min<Long>((Long)field_reduce_host_chunks, n);
  const size_t chunk_size = (size_t)t_size_local * (size_t)multiplicity;
  std::vector<M> pvec((size_t)chunks * chunk_size);
  set_zero(pvec);
#pragma omp parallel for schedule(static)
  for (Int c = 0; c < chunks; ++c) {
    const Long i0 = (Long)c * n / (Long)chunks;
    const Long i1 = (Long)(c + 1) * n / (Long)chunks;
    for (Long index = i0; index < i1; ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Int tl = xl[t_dir];
      qassert(0 <= tl and tl < t_size_local);
      const ConstVector<M> fvec = f0.get_elems_const(xl);
      for (Int m = 0; m < multiplicity; ++m) {
        pvec[(size_t)c * chunk_size + (size_t)tl * (size_t)multiplicity +
             (size_t)m] += fvec[m];
      }
    }
  }
  for (Int tl = 0; tl < t_size_local; ++tl) {
    const Int tg = tl + t_shift;
    qassert(0 <= tg and tg < t_size);
    for (Int m = 0; m < multiplicity; ++m) {
      for (Int c = 0; c < chunks; ++c) {
        vec[(size_t)tg * (size_t)multiplicity + (size_t)m] +=
            pvec[(size_t)c * chunk_size + (size_t)tl * (size_t)multiplicity +
                 (size_t)m];
      }
    }
  }
  return vec;
}

#ifdef QLAT_USE_ACC

template <FieldReduceKind K, typename M>
__global__ void field_reduce_kernel(const M* data, const Geometry* geo,
                                    const Long n, const Int multiplicity,
                                    const Int blocks, M* partial)
{
  using Elem = typename IsDataValueType<M>::ElementaryType;
  constexpr Int NC = (Int)(sizeof(M) / sizeof(Elem));
  __shared__ Elem smem[field_reduce_block_size];
  const Int m = (Int)blockIdx.y;
  if (m >= multiplicity) {
    return;
  }
  const Long tid =
      (Long)blockIdx.x * (Long)field_reduce_block_size + (Long)threadIdx.x;
  const Long total_threads = (Long)blocks * (Long)field_reduce_block_size;
  Elem acc[NC];
  bool has = false;
  for (Long i = tid; i < n; i += total_threads) {
    const Long offset = geo->offset_from_index(i, multiplicity) + m;
    const Elem* vp = reinterpret_cast<const Elem*>(&data[offset]);
    if (not has) {
      for (Int c = 0; c < NC; ++c) {
        acc[c] = vp[c];
      }
      has = true;
    } else {
      for (Int c = 0; c < NC; ++c) {
        acc[c] = field_reduce_elem_combine<K, Elem>(acc[c], vp[c]);
      }
    }
  }
  for (Int c = 0; c < NC; ++c) {
    smem[threadIdx.x] = has ? acc[c] : field_reduce_elem_identity<K, Elem>();
    __syncthreads();
    for (Int step = field_reduce_block_size / 2; step > 0; step /= 2) {
      if ((Int)threadIdx.x < step) {
        smem[threadIdx.x] = field_reduce_elem_combine<K, Elem>(
            smem[threadIdx.x], smem[threadIdx.x + step]);
      }
      __syncthreads();
    }
    if (threadIdx.x == 0) {
      reinterpret_cast<Elem*>(
          &partial[(Long)m * (Long)blocks + (Long)blockIdx.x])[c] = smem[0];
    }
    __syncthreads();
  }
}

template <FieldReduceKind K, typename M>
std::vector<M> field_reduce_device(const FieldT<M>& f)
{
  using Elem = typename IsDataValueType<M>::ElementaryType;
  static_assert(sizeof(M) % sizeof(Elem) == 0, "field_reduce_device");
  static_assert(std::is_trivially_copyable_v<M>, "field_reduce_device");
  const Geometry& geo = f.geo();
  const Long n = geo.local_volume();
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec((size_t)multiplicity);
  if constexpr (K == FieldReduceKind::Sum) {
    set_zero(vec);
  } else {
    for (Int m = 0; m < multiplicity; ++m) {
      vec[m] = field_reduce_elem_identity<K, M>();
    }
  }
  if (n == 0 or multiplicity == 0) {
    return vec;
  }
  qassert(0 <= multiplicity and multiplicity <= 65535);
  const Long per_block =
      (Long)field_reduce_block_size * (Long)field_reduce_items_per_thread;
  const Long needed = (n + per_block - 1) / per_block;
  const Int blocks = (Int)std::min<Long>((Long)field_reduce_max_blocks,
                                         std::max<Long>((Long)1, needed));
  vector<M> partial((Long)blocks * (Long)multiplicity, MemType::Acc);
  const Long partial_size = (Long)blocks * (Long)multiplicity;
  std::vector<M> host_partial((size_t)partial_size);
  const M* data = get_data_acc_const(f.field).data();
  const Geometry* geo_acc = get_data_acc_const(f.geo).data();
  M* partial_acc = partial.data_acc();
  field_reduce_kernel<K, M>
      <<<dim3(blocks, multiplicity, 1), dim3(field_reduce_block_size, 1, 1)>>>(
          data, geo_acc, n, multiplicity, blocks, partial_acc);
  {
    const qacc_Error err = qacc_GetLastError();
    qacc_Err(err, __FILE__, __LINE__);
  }
  {
    const qacc_Error err =
        qacc_Memcpy(host_partial.data(), partial_acc,
                    (size_t)partial_size * sizeof(M), qacc_MemcpyDeviceToHost);
    qacc_Err(err, __FILE__, __LINE__);
  }
  for (Int m = 0; m < multiplicity; ++m) {
    for (Int b = 0; b < blocks; ++b) {
      field_reduce_combine<K>(
          vec[m], host_partial[(size_t)m * (size_t)blocks + (size_t)b]);
    }
  }
  return vec;
}

#endif

template <FieldReduceKind K, typename M>
std::vector<M> field_reduce_local(const FieldT<M>& f)
{
#ifdef QLAT_USE_ACC
  if (is_device_accessible(f.get_mem_type())) {
    return field_reduce_device<K, M>(f);
  }
#endif
  HostFieldRead<FieldT<M>> f_read(f);
  const FieldT<M>& f0 = f_read.get();
  if constexpr (K == FieldReduceKind::Sum) {
    return field_reduce_sum_host<M>(f0);
  } else {
    return field_reduce_extreme_host<K, M>(f0);
  }
}

}  // namespace field_reduce_detail

template <typename M>
std::vector<M> field_sum(const FieldT<M>& f)
// length = multiplicity
{
  TIMER("field_sum");
  return field_reduce_detail::field_reduce_local<
      field_reduce_detail::FieldReduceKind::Sum>(f);
}

template <typename M>
std::vector<M> field_sum_tslice(const FieldT<M>& f, const Int t_dir = 3)
// length = t_size * multiplicity
{
  TIMER("field_sum_tslice");
  // Device reduction is deferred; the host path is deterministic.
  HostFieldRead<FieldT<M>> f_read(f);
  const FieldT<M>& f0 = f_read.get();
  return field_reduce_detail::field_reduce_sum_tslice_host<M>(f0, t_dir);
}

template <typename M>
std::vector<M> field_glb_sum(const FieldT<M>& f)
{
  TIMER("field_glb_sum");
  std::vector<M> vec = field_sum(f);
  glb_sum_in_place(vec);
  return vec;
}

template <typename M>
std::vector<M> field_glb_sum_tslice(const FieldT<M>& f, const Int t_dir = 3)
// length = t_size * multiplicity
{
  TIMER("field_glb_sum_tslice");
  std::vector<M> vec = field_sum_tslice(f, t_dir);
  glb_sum_in_place(get_data(vec));
  return vec;
}

template <typename M>
std::vector<M> field_max(const FieldT<M>& f)
// length = multiplicity
{
  TIMER("field_max");
  return field_reduce_detail::field_reduce_local<
      field_reduce_detail::FieldReduceKind::Max>(f);
}

template <typename M>
std::vector<M> field_glb_max(const FieldT<M>& f)
{
  TIMER("field_glb_max");
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_max(f);
  Qassert((Long)vec.size() == (Long)multiplicity);
  glb_max(vec);
  return vec;
}

template <typename M>
std::vector<M> field_min(const FieldT<M>& f)
// length = multiplicity
{
  TIMER("field_min");
  return field_reduce_detail::field_reduce_local<
      field_reduce_detail::FieldReduceKind::Min>(f);
}

template <typename M>
std::vector<M> field_glb_min(const FieldT<M>& f)
{
  TIMER("field_glb_min");
  const Int multiplicity = f.multiplicity;
  std::vector<M> vec = field_min(f);
  Qassert((Long)vec.size() == (Long)multiplicity);
  glb_min(vec);
  return vec;
}

template <typename M>
std::vector<M> field_project_mom(const FieldT<M>& f, const CoordinateD& mom)
// mom is in lattice unit (1/a)
// project to component with momentum 'mom'
// use glb_sum_double_vec to perform glb_sum
{
  TIMER("field_project_mom");
  HostFieldRead<FieldT<M>> f_read(f);
  const FieldT<M>& f0 = f_read.get();
  const Geometry& geo = f0.geo();
  std::vector<M> ret(f0.multiplicity);
  set_zero(ret);
  for (Long index = 0; index < geo.local_volume(); ++index) {
    const Coordinate xl = geo.coordinate_from_index(index);
    const Coordinate xg = geo.coordinate_g_from_l(xl);
    RealD phase = 0;
    for (Int k = 0; k < DIMN; ++k) {
      phase += mom[k] * xg[k];
    }
    const ComplexD factor = qpolar(1.0, -phase);
    const ConstVector<M> v = f0.get_elems_const(xl);
    for (Int m = 0; m < f0.multiplicity; ++m) {
      M x = v[m];
      x *= factor;
      ret[m] += x;
    }
  }
  glb_sum_in_place(ret);
  return ret;
}

template <typename M>
std::vector<M> field_get_elems(const FieldT<M>& f, const Coordinate& xg)
// xg is same on all the nodes
{
  const Geometry& geo = f.geo();
  const Coordinate xg_r = mod(xg, geo.total_site());
  const Coordinate xl = geo.coordinate_l_from_g(xg_r);
  std::vector<M> ret(f.multiplicity);
  if (geo.is_local(xl)) {
    HostFieldRead<FieldT<M>> f_read(f);
    assign(ret, f_read.get().get_elems_const(xl));
  } else {
    set_zero(ret);
  }
  glb_sum_in_place(get_data_char(ret));
  return ret;
}

template <typename M>
M field_get_elem(const FieldT<M>& f, const Coordinate& xg, const Int m)
// xg is same on all the nodes
{
  const Geometry& geo = f.geo();
  const Coordinate xg_r = mod(xg, geo.total_site());
  const Coordinate xl = geo.coordinate_l_from_g(xg_r);
  M ret;
  if (geo.is_local(xl)) {
    HostFieldRead<FieldT<M>> f_read(f);
    ret = f_read.get().get_elem(xl, m);
  } else {
    set_zero(ret);
  }
  glb_sum_in_place(get_data_char(ret));
  return ret;
}

template <typename M>
M field_get_elem(const FieldT<M>& f, const Coordinate& xg)
// xg is same on all the nodes
{
  Qassert(f.multiplicity == 1);
  return field_get_elem(f, xg, 0);
}

template <typename M>
void field_set_elems(FieldT<M>& f, const Coordinate& xg, const Vector<M> val)
// xg do not need to be the same on all the nodes
{
  const Geometry& geo = f.geo();
  const Coordinate xg_r = mod(xg, geo.total_site());
  const Coordinate xl = geo.coordinate_l_from_g(xg_r);
  if (geo.is_local(xl)) {
    with_host_field(f, [&](FieldT<M>& f0) { assign(f0.get_elems(xl), val); });
  }
}

template <typename M>
void field_set_elem(FieldT<M>& f, const Coordinate& xg, const Int m,
                    const M& val)
// xg do not need to be the same on all the nodes
{
  const Geometry& geo = f.geo();
  const Coordinate xg_r = mod(xg, geo.total_site());
  const Coordinate xl = geo.coordinate_l_from_g(xg_r);
  if (geo.is_local(xl)) {
    with_host_field(f, [&](FieldT<M>& f0) { f0.get_elem(xl, m) = val; });
  }
}

template <typename M>
void field_set_elem(FieldT<M>& f, const Coordinate& xg, const M& val)
// xg do not need to be the same on all the nodes
{
  const Geometry& geo = f.geo();
  const Coordinate xg_r = mod(xg, geo.total_site());
  const Coordinate xl = geo.coordinate_l_from_g(xg_r);
  if (geo.is_local(xl)) {
    with_host_field(f, [&](FieldT<M>& f0) { f0.get_elem(xl) = val; });
  }
}

template <typename M>
void field_shift_dir(FieldT<M>& f, const FieldT<M>& f1, const Int dir,
                     const Int shift)
// shift f1 in 'dir' direction for 'shift' steps
// roughly f[xg + shift * nvec] = f1[xg]
// where
// Coordinate nvec;
// nvec[dir] = 1;
// Host-only implementation (staged Cpu); a fresh output adopts f1's memory
// type and an initialized output keeps its own.
{
  TIMER("field_shift_dir");
  Qassert(0 <= dir and dir < 4);
  const Geometry geo = geo_resize(f1.geo());
  const Int multiplicity = f1.multiplicity;
  const Coordinate total_site = geo.total_site();
  const MemType result_mem_type =
      f.initialized ? f.get_mem_type() : f1.get_mem_type();
  Coordinate nvec;
  nvec[dir] = 1;
  FieldT<M> out, tmp, tmp1;
  out.init(geo, multiplicity);
  tmp.init(geo, multiplicity);
  tmp1.init(geo, multiplicity);
  {
    HostFieldRead<FieldT<M>> f1_read(f1);
    tmp1 = f1_read.get();
  }
  for (Int i = 0; i < geo.geon.size_node[dir]; ++i) {
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Coordinate xg1 =
          mod(xg - (shift + i * geo.node_site[dir]) * nvec, total_site);
      const Coordinate xl1 = geo.coordinate_l_from_g(xg1);
      if (geo.is_local(xl1)) {
        assign(out.get_elems(xl), tmp1.get_elems_const(xl1));
      }
    }
    if (i < geo.geon.size_node[dir] - 1) {
      get_data_plus_mu(get_data(tmp), get_data(tmp1), dir);
      qswap(tmp1, tmp);
    }
  }
  if (not f.initialized) {
    f.set_mem_type(result_mem_type);
  }
  out.set_mem_type(result_mem_type);
  f = out;
  Qassert(is_matching_geo(f.geo(), f1.geo()));
}

template <typename M>
void field_shift_steps(FieldT<M>& f, const FieldT<M>& f1,
                       const Coordinate& shift)
// shift f1 with 'shift'
{
  TIMER("field_shift_steps");
  FieldT<M> tmp, tmp1;
  field_shift_dir(tmp, f1, 0, shift[0]);
  field_shift_dir(tmp1, tmp, 1, shift[1]);
  field_shift_dir(tmp, tmp1, 2, shift[2]);
  field_shift_dir(f, tmp, 3, shift[3]);
}

template <typename M1, typename M2>
void vector_field_cast(std::vector<M1>& res, const std::vector<M2>& src)
// Shares the owned bank storage of src elements (byte cast to M1).
{
  res.resize(0);
  const Long num_field = src.size();
  if (num_field == 0) {
    return;
  }
  res.resize(num_field);
  qfor(id_field, num_field,
       { vector_share_cast(res[id_field], src[id_field]); });
}

template <typename M, typename N>
void vector_field_cast(std::vector<FieldT<M>>& res,
                       const std::vector<FieldT<N>>& src)
{
  res.resize(0);
  const Long num_field = src.size();
  if (num_field == 0) {
    return;
  }
  res.resize(num_field);
  qfor(id_field, num_field,
       { res[id_field] = src[id_field].template as_type<M>(); });
}

template <typename M>
void field_shift_local(FieldT<M>& fr, const FieldT<M>& fs,
                       const Coordinate& shift)
// fr and fs must be different
// node process local shift
// roughly fr[(xl + shift) % node_site] == fs[xl]
// Host-only implementation (staged Cpu); preserves the destination memory type
// (a fresh destination adopts the source memory type).
{
  TIMER("field_shift_no_comm");
  const Geometry& geo = fs.geo();
  if (shift == Coordinate()) {
    if (not fr.initialized) {
      fr.init(fs);
    } else {
      HostFieldRead<FieldT<M>> fs_read(fs);
      with_host_field(fr, [&](FieldT<M>& fr0) { fr0 = fs_read.get(); });
    }
    return;
  }
  if (not fr.initialized) {
    const MemType result_mem_type = fs.get_mem_type();
    fr.init();
    fr.set_mem_type(result_mem_type);
    fr.init(geo, fs.multiplicity);
  }
  HostFieldRead<FieldT<M>> fs_read(fs);
  with_host_field(fr, [&](FieldT<M>& fr0) {
    const FieldT<M>& fs0 = fs_read.get();
    qthread_for(index, geo.local_volume(), {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xl_s = mod(xl + shift, geo.node_site);
      Vector<M> fv = fr0.get_elems(xl_s);
      const ConstVector<M> f0v = fs0.get_elems_const(xl);
      assign(fv, f0v);
    });
  });
}

template <typename M>
void field_shift_directT(std::vector<FieldT<M>>& fr,
                         const std::vector<FieldT<M>>& fs,
                         const Coordinate& shift,
                         std::vector<vector<M>>& to_bufL)
// fr and fs can be the same
// shift fs with 'shift'
// roughly f[(xg + shift) % total_site] == fs[xg]
// use the fact that the ordering does not change
// UNLESS in some direction there is only one node,
// THEN periodic boundary condition shall mess up the order
// JUST do NOT shift in such direction
// shift it afterwards (in the final step of this function)
// to_bufL : buffers which should have the mem_type for communication
{
  TIMER("field_shift_direct");
  if (fs.size() == 0) {
    fr.resize(0);
    return;
  }
  const unsigned int Nvec = fs.size();
  //
  const Geometry& geo = fs[0].geo();
  Qassert(geo.is_only_local);
  Qassert(fr.size() == Nvec);
  const Long MULTI = fs[0].multiplicity;
  for (unsigned int iv = 0; iv < Nvec; iv++) {
    Qassert(fs[iv].geo() == fs[0].geo() and
            fs[iv].field.get_mem_type() == fs[0].field.get_mem_type());
    Qassert(fs[iv].multiplicity == fs[0].multiplicity);
    Qassert(fr[iv].initialized);  // in case a bad reference ?
    Qassert(fr[iv].geo() == fs[0].geo() and
            fr[iv].multiplicity == fs[iv].multiplicity);
  }
  // Compute policy: on CUDA the shift operands (including the output) are
  // converted in place to Acc while the communication path uses Acc buffers.
  // On CPU-only builds (and when communication is forced to host memory) the
  // existing host path is kept and no Acc label is selected.
#ifdef QLAT_USE_ACC
  if (get_mem_type_comm_use_acc()) {
    for (unsigned int iv = 0; iv < Nvec; iv++) {
      ensure_acc(fs[iv]);
      ensure_acc(fr[iv]);
    }
  }
#endif
  const MemType mem_type = fs[0].get_mem_type();
  const MemType mem_comm = get_comm_mem_type(mem_type);  // for buffer mem_type
  /*
    mem_type transfer for to_bufL currently not supported
    May try to have another buffer to hold the memeory for communications
  */
  Qassert(is_same_comm_mem_type(mem_type, mem_comm));
  //
  const Int num_node = geo.geon.num_node;
  const Coordinate& node_site = geo.node_site;
  const Coordinate& size_node = geo.geon.size_node;
  const Coordinate total_site = geo.total_site();
  Coordinate shift_corrected = shift;
  Coordinate shift_remain;
  for (Int mu = 0; mu < 4; ++mu) {
    Qassert(size_node[mu] >= 1);
    shift_corrected[mu] = shift[mu] % total_site[mu];
    if (size_node[mu] == 1) {
      shift_remain[mu] = shift_corrected[mu];
      shift_corrected[mu] = 0;
    }
  }
  if (shift_corrected == Coordinate()) {
    for (unsigned int iv = 0; iv < Nvec; iv++) {
      if (get_field_shift_field_ptr(fr[iv]) !=
          get_field_shift_field_ptr(fs[iv])) {
        field_shift_local(fr[iv], fs[iv], shift);
      } else {
        FieldT<M> buf;
        // Keep the local geometry host+device accessible while the data buffer
        // uses the communication memory type (Acc/CommAcc has no host pointer).
        buf.field.set_mem_type(mem_comm);
        set_geo_box(buf.geo, geo, MemType::Both);
        buf = fs[iv];
        field_shift_local(fr[iv], buf, shift);
      }
    }
    return;
  }
  std::vector<Long> to_send_size(num_node, 0);
  std::vector<Long> to_recv_size(num_node, 0);
  // Metadata tables read inside the kernels: Both (host-filled, synced to Acc)
  FieldM<Long, 2> f_send_idx, f_recv_idx;  // id_node, idx_for_that_node
  {
    TIMER("field_shift_direct setup");
    f_send_idx.set_mem_type(MemType::Both);
    f_recv_idx.set_mem_type(MemType::Both);
    f_send_idx.init(geo);
    f_recv_idx.init(geo);
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      const Coordinate xg_send = mod(xg + shift_corrected, total_site);
      const Coordinate xg_recv = mod(xg - shift_corrected, total_site);
      const Long id_node_send =
          index_from_coordinate(xg_send / node_site, size_node);
      const Long id_node_recv =
          index_from_coordinate(xg_recv / node_site, size_node);
      Vector<Long> fsv = f_send_idx.get_elems(index);
      Vector<Long> frv = f_recv_idx.get_elems(index);
      fsv[0] = id_node_send;
      frv[0] = id_node_recv;
      fsv[1] = to_send_size[id_node_send];
      frv[1] = to_recv_size[id_node_recv];
      to_send_size[id_node_send] += 1;
      to_recv_size[id_node_recv] += 1;
    }
    f_send_idx.sync_to_acc();
    f_recv_idx.sync_to_acc();
  }
  Long N_send = 0;
  Long N_recv = 0;
  vector<Long> to_send_offset(num_node, MemType::Both);
  vector<Long> to_recv_offset(num_node, MemType::Both);
  {
    TIMER("field_shift_direct setup");
    for (Int i = 0; i < num_node; ++i) {
      to_send_offset[i] = N_send;
      to_recv_offset[i] = N_recv;
      const Long size_s = to_send_size[i];
      const Long size_r = to_recv_size[i];
      N_send += size_s;
      N_recv += size_r;
    }
    to_send_offset.sync_to_acc();
    to_recv_offset.sync_to_acc();
  }
  //
  if (to_bufL.size() != 2 * Nvec) {
    to_bufL.resize(2 * Nvec);
  }
  for (unsigned int iv = 0; iv < to_bufL.size(); iv++) {
    const Long Nd = iv < Nvec ? N_send : N_recv;
    if (to_bufL[iv].get_mem_type() != mem_comm or
        to_bufL[iv].size() < Nd * MULTI) {
      to_bufL[iv].resize_zero(Nd * MULTI,
                              mem_comm);  // may detach from the given buffer
    }
    Qassert(is_same_comm_mem_type(to_bufL[0].get_mem_type(), mem_comm));
  }
  // Plain pointer tables (Both: host-filled, synced to Acc) replace the
  // former non-plain vectorGeneric<vector<M>> / vectorGeneric<FieldT<M>>
  // handle tables.  The kernels dereference raw payload/buffer pointers on
  // the side selected by mem_comm.
  vectorGeneric<const M*> fs_ptr;
  vectorGeneric<M*> fr_ptr;
  vectorGeneric<M*> buf_ptr;
  fs_ptr.resize(Nvec, MemType::Both);
  fr_ptr.resize(Nvec, MemType::Both);
  buf_ptr.resize(2 * Nvec, MemType::Both);
  for (unsigned int iv = 0; iv < Nvec; iv++) {
    fs_ptr[iv] = get_field_shift_raw_ptr(fs[iv].field);
    fr_ptr[iv] = get_field_shift_raw_ptr(fr[iv].field);
  }
  for (unsigned int iv = 0; iv < 2 * Nvec; iv++) {
    buf_ptr[iv] = get_field_shift_raw_ptr(to_bufL[iv]);
  }
  fs_ptr.sync_to_acc();
  fr_ptr.sync_to_acc();
  buf_ptr.sync_to_acc();
  // copy to send
  {
    TIMER("field_shift_direct copy");
    qmem_for(index, geo.local_volume(), mem_comm, {
      const ConstVector<Long> fsv = f_send_idx.get_elems_const(index);
      const Int id_node = fsv[0];
      const Long offset = fsv[1] * MULTI;
      const Long off_send = to_send_offset[id_node] * MULTI;
      for (unsigned int iv = 0; iv < Nvec; iv++) {
        const ConstVector<M> fv(fs_ptr[iv] + index * MULTI, MULTI);
        Vector<M> to_send(buf_ptr[iv] + off_send + offset, MULTI);
        assign(to_send, fv);
      }
    });
  }
  // comm send to recv
  {
    TIMER_FLOPS("field_shift_direct-commT");
    std::vector<MPI_Request> reqs_send;
    std::vector<MPI_Request> reqs_recv;
    const Int rank = qlat::get_id_node();
    for (unsigned int iv = 0; iv < Nvec; iv++) {
      timer.flops += geo.local_volume() * (Long)MULTI * (Long)sizeof(M);
      const Int mpi_tag = 11 + iv;
      for (Int id_node = 0; id_node < num_node; id_node++) {
        const Long off_send = to_send_offset[id_node] * MULTI;
        const Long off_recv = to_recv_offset[id_node] * MULTI;
        if (to_recv_size[id_node] > 0 and id_node != rank) {
          mpi_irecv(get_field_shift_raw_ptr(to_bufL[Nvec + iv]) + off_recv,
                    to_recv_size[id_node] * MULTI * sizeof(M), MPI_BYTE,
                    id_node, mpi_tag, get_comm(), reqs_recv);
        }
        //
        if (to_send_size[id_node] > 0 and id_node != rank) {
          mpi_isend(get_field_shift_raw_ptr(to_bufL[iv]) + off_send,
                    to_send_size[id_node] * MULTI * sizeof(M), MPI_BYTE,
                    id_node, mpi_tag, get_comm(), reqs_send);
        }
      }
    }
    // within node copy
    {
      const Int id_node = rank;
      const size_t Nd = to_recv_size[id_node] * MULTI * sizeof(M);
      if (Nd > 0) {
        for (unsigned int iv = 0; iv < Nvec; iv++) {
          TIMER("field_shift_direct node copy");
          const Long off_send = to_send_offset[id_node] * MULTI;
          const Long off_recv = to_recv_offset[id_node] * MULTI;
          Qassert(Nd == to_send_size[id_node] * MULTI * sizeof(M));
          copy_mem(get_field_shift_raw_ptr(to_bufL[Nvec + iv]) + off_recv,
                   mem_comm, get_field_shift_raw_ptr(to_bufL[iv]) + off_send,
                   mem_comm, Nd);
        }
      }
    }
    //
    mpi_waitall(reqs_recv);  ////receive done and write
    mpi_waitall(reqs_send);
  }
  // copy to f
  {
    TIMER("field_shift_direct copy");
    qmem_for(index, geo.local_volume(), mem_comm, {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xl_s = mod(xl + shift_remain, total_site);
      const Long index_s = geo.index_from_coordinate(xl_s);
      const ConstVector<Long> frv = f_recv_idx.get_elems_const(index);
      const Int id_node = frv[0];
      const Long offset = frv[1] * MULTI;
      const Long off_recv = to_recv_offset[id_node] * MULTI;
      for (unsigned int iv = 0; iv < Nvec; iv++) {
        Vector<M> fv(fr_ptr[iv] + index_s * MULTI, MULTI);
        const ConstVector<M> to_recv(buf_ptr[Nvec + iv] + off_recv + offset,
                                     MULTI);
        assign(fv, to_recv);
      }
    });
  }
}

template <typename M>
void field_shift_direct(std::vector<FieldT<M>>& fr,
                        const std::vector<FieldT<M>>& fs,
                        const Coordinate& shift,
                        std::vector<vector<M>>& to_bufL)
{
  if (sizeof(M) % sizeof(Long) == 0) {
    std::vector<FieldT<Long>> f0;
    std::vector<FieldT<Long>> f1;
    std::vector<vector<Long>> tb;
    vector_field_cast(f0, fr);
    vector_field_cast(f1, fs);
    vector_field_cast(tb, to_bufL);
    field_shift_directT(f0, f1, shift, tb);
  } else {
    std::vector<FieldT<Char>> f0;
    std::vector<FieldT<Char>> f1;
    std::vector<vector<Char>> tb;
    vector_field_cast(f0, fr);
    vector_field_cast(f1, fs);
    vector_field_cast(tb, to_bufL);
    field_shift_directT(f0, f1, shift, tb);
  }
}

template <typename M>
void field_shift_direct(FieldT<M>& fr, const FieldT<M>& fs,
                        const Coordinate& shift)
{
  if (!fr.initialized) {
    fr.init(fs.geo(), fs.multiplicity);
  }
  std::vector<FieldT<M>> frL;
  std::vector<FieldT<M>> fsL;
  frL.resize(1);
  fsL.resize(1);
  frL[0] = FieldT<M>(fr);
  fsL[0] = FieldT<M>(fs);
  std::vector<vector<M>> to_bufL;
  field_shift_direct(frL, fsL, shift, to_bufL);
}

template <typename M>
void field_shift(FieldT<M>& f, const FieldT<M>& f1, const Coordinate& shift)
{
  // field_shift_steps(f, f1, shift);
  // field_shift_shuffle(f, f1, shift);
  field_shift_direct(f, f1, shift);
}

// --------------------

void set_xg_field(FieldT<Int>& f, const Geometry& geo_);

// --------------------

#ifdef QLAT_INSTANTIATE_FIELD
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                         \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator+=                      \
      <TYPENAME>(FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f1);            \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator-=                      \
      <TYPENAME>(FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f1);            \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator*=(                     \
      FieldT<TYPENAME>& f, const FieldT<RealD>& f_factor);                     \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator*=(                     \
      FieldT<TYPENAME>& f, const FieldT<ComplexD>& f_factor);                  \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator*=                      \
      <TYPENAME>(FieldT<TYPENAME> & f, const double factor);                   \
                                                                               \
  QLAT_EXTERN template const FieldT<TYPENAME>& operator*=                      \
      <TYPENAME>(FieldT<TYPENAME> & f, const ComplexD& factor);                \
                                                                               \
  QLAT_EXTERN template RealD qnorm<TYPENAME>(const FieldT<TYPENAME>& f);       \
                                                                               \
  QLAT_EXTERN template void qnorm_field<TYPENAME>(FieldT<RealD> & f,           \
                                                  const FieldT<TYPENAME>& f1); \
                                                                               \
  QLAT_EXTERN template RealD qnorm_double<TYPENAME>(                           \
      const FieldT<TYPENAME>& f1, const FieldT<TYPENAME>& f2);                 \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_sum<TYPENAME>(              \
      const FieldT<TYPENAME>& f);                                              \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_sum_tslice<TYPENAME>(       \
      const FieldT<TYPENAME>& f, const Int t_dir);                             \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_glb_sum<TYPENAME>(          \
      const FieldT<TYPENAME>& f);                                              \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_glb_sum_tslice<TYPENAME>(   \
      const FieldT<TYPENAME>& f, const Int t_dir);                             \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_project_mom<TYPENAME>(      \
      const FieldT<TYPENAME>& f, const CoordinateD& mom);                      \
                                                                               \
  QLAT_EXTERN template std::vector<TYPENAME> field_get_elems<TYPENAME>(        \
      const FieldT<TYPENAME>& f, const Coordinate& xg);                        \
                                                                               \
  QLAT_EXTERN template TYPENAME field_get_elem<TYPENAME>(                      \
      const FieldT<TYPENAME>& f, const Coordinate& xg, const Int m);           \
                                                                               \
  QLAT_EXTERN template TYPENAME field_get_elem<TYPENAME>(                      \
      const FieldT<TYPENAME>& f, const Coordinate& xg);                        \
                                                                               \
  QLAT_EXTERN template void field_set_elems<TYPENAME>(                         \
      FieldT<TYPENAME> & f, const Coordinate& xg, const Vector<TYPENAME> val); \
                                                                               \
  QLAT_EXTERN template void field_set_elem<TYPENAME>(                          \
      FieldT<TYPENAME> & f, const Coordinate& xg, const Int m,                 \
      const TYPENAME& val);                                                    \
                                                                               \
  QLAT_EXTERN template void field_set_elem<TYPENAME>(                          \
      FieldT<TYPENAME> & f, const Coordinate& xg, const TYPENAME& val);        \
                                                                               \
  QLAT_EXTERN template void field_shift_dir<TYPENAME>(                         \
      FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f1, const Int dir,         \
      const Int shift);                                                        \
                                                                               \
  QLAT_EXTERN template void field_shift_steps<TYPENAME>(                       \
      FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f1,                        \
      const Coordinate& shift);                                                \
                                                                               \
  QLAT_EXTERN template void field_shift_direct<TYPENAME>(                      \
      FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f1,                        \
      const Coordinate& shift);                                                \
                                                                               \
  QLAT_EXTERN template void field_shift<TYPENAME>(FieldT<TYPENAME> & f,        \
                                                  const FieldT<TYPENAME>& f1,  \
                                                  const Coordinate& shift)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#define QLAT_EXTERN_TEMPLATE_2(TYPENAME1, TYPENAME2)     \
  QLAT_EXTERN template void assign(FieldT<TYPENAME1>& f, \
                                   const FieldT<TYPENAME2>& f1)

QLAT_CALL_WITH_TYPES_2(QLAT_EXTERN_TEMPLATE_2);
#undef QLAT_EXTERN_TEMPLATE_2

QLAT_EXTERN template std::vector<RealD> field_max(const FieldT<RealD>& f);
QLAT_EXTERN template std::vector<RealF> field_max(const FieldT<RealF>& f);
QLAT_EXTERN template std::vector<Long> field_max(const FieldT<Long>& f);
QLAT_EXTERN template std::vector<Int> field_max(const FieldT<Int>& f);

QLAT_EXTERN template std::vector<RealD> field_min(const FieldT<RealD>& f);
QLAT_EXTERN template std::vector<RealF> field_min(const FieldT<RealF>& f);
QLAT_EXTERN template std::vector<Long> field_min(const FieldT<Long>& f);
QLAT_EXTERN template std::vector<Int> field_min(const FieldT<Int>& f);

QLAT_EXTERN template std::vector<RealD> field_glb_max(const FieldT<RealD>& f);
QLAT_EXTERN template std::vector<RealF> field_glb_max(const FieldT<RealF>& f);
QLAT_EXTERN template std::vector<Long> field_glb_max(const FieldT<Long>& f);
QLAT_EXTERN template std::vector<Int> field_glb_max(const FieldT<Int>& f);

QLAT_EXTERN template std::vector<RealD> field_glb_min(const FieldT<RealD>& f);
QLAT_EXTERN template std::vector<RealF> field_glb_min(const FieldT<RealF>& f);
QLAT_EXTERN template std::vector<Long> field_glb_min(const FieldT<Long>& f);
QLAT_EXTERN template std::vector<Int> field_glb_min(const FieldT<Int>& f);

#undef QLAT_EXTERN

}  // namespace qlat
