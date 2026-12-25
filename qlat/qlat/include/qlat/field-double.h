#pragma once

#include <qlat/field.h>

namespace qlat
{  //

// Field-double compute helpers.  Under the approved default-Cpu memory policy
// the conversions/arithmetic below are GPU-kernel compute operations: on
// CUDA/HIP builds every operand (including const read-only inputs and the
// pre-initialized in-place outputs) is passed through ensure_acc before the
// qacc_for kernel runs, so Cpu payloads become Acc in place while already
// device-accessible Acc/Both/Uvm payloads keep their type.  These functions
// never allocate or initialize a field (callers pass initialized, in-place
// targets), so there is no fresh compute output to set up with
// init_for_compute.  CPU-only builds make ensure_acc a no-op and keep Cpu
// payloads, so no Acc label leaks.

template <typename M>
void set_checkers_double(FieldT<M>& f)
// Host-parallel helper (not a qacc kernel).  Stage through with_host_field so
// an explicit Acc payload is read-modify-written on the host side and keeps
// its memory type; Cpu/Uvm/Comm run directly and Both syncs around the functor.
{
  TIMER("set_checkers");
  with_host_field(f, [](FieldT<M>& f0) {
    const Geometry& geo = f0.geo();
#pragma omp parallel for
    for (Long index = 0; index < geo.local_volume(); ++index) {
      const Coordinate xl = geo.coordinate_from_index(index);
      const Coordinate xg = geo.coordinate_g_from_l(xl);
      Vector<M> v = f0.get_elems(xl);
      Vector<RealD> dv((RealD*)v.data(), v.data_size() / sizeof(RealD));
      for (Int m = 0; m < dv.size(); ++m) {
        if ((xg[0] + xg[1] + xg[2] + xg[3]) % 2 == 0)
          dv[m] = 1.0;
        else
          dv[m] = -1.0;
      }
    }
  });
}

template <typename M>
void set_complex_from_double(FieldT<M>& cf, const FieldT<RealD>& sf)
{
  TIMER("set_complex_from_double");
  ensure_acc(cf);
  ensure_acc(sf);
  const Geometry geo = sf.geo();
  // cf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = cf.get_elems(xl);
    Vector<ComplexD> cf_v((ComplexD*)v.data(),
                          v.data_size() / sizeof(ComplexD));
    Int N = cf_v.size();
    qassert(N == sf.multiplicity);
    for (Int m = 0; m < N; ++m) {
      cf_v[m] = ComplexD(sf.get_elem(xl, m));
    }
  });
}

template <typename M>
void set_double_from_complex(FieldT<M>& sf, const FieldT<ComplexD>& cf)
{
  TIMER("set_double_from_complex");
  ensure_acc(sf);
  ensure_acc(cf);
  const Geometry geo = cf.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = sf.get_elems(xl);
    Vector<RealD> sf_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    Int N = sf_v.size();
    qassert(N == cf.multiplicity);
    for (Int m = 0; m < N; ++m) {
      sf_v[m] = cf.get_elem(xl, m).real();
    }
  });
}

template <typename M>
void set_abs_from_complex(FieldT<M>& sf, const FieldT<ComplexD>& cf)
{
  TIMER("set_mod_sq_from_complex");
  ensure_acc(sf);
  ensure_acc(cf);
  const Geometry geo = cf.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = sf.get_elems(xl);
    Vector<RealD> sf_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    Int N = sf_v.size();
    qassert(N == cf.multiplicity);
    for (Int m = 0; m < N; ++m) {
      RealD r = cf.get_elem(xl, m).real();
      RealD i = cf.get_elem(xl, m).imag();
      sf_v[m] = std::pow(r * r + i * i, 0.5);
    }
  });
}

template <typename M>
void set_ratio_double(FieldT<M>& sf, const FieldT<RealD>& sf1,
                      const FieldT<RealD>& sf2)
{
  TIMER("set_ratio_double");
  ensure_acc(sf);
  ensure_acc(sf1);
  ensure_acc(sf2);
  const Geometry geo = sf.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = sf.get_elems(xl);
    Vector<RealD> sf_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    Int N = sf_v.size();
    qassert(N == sf.multiplicity);
    for (Int m = 0; m < N; ++m) {
      sf_v[m] = sf1.get_elem(xl, m) / sf2.get_elem(xl, m);
    }
  });
}

template <typename M>
void less_than_double(FieldT<M>& sf1, const FieldT<RealD>& sf2,
                      FieldT<RealD>& mask)
{
  TIMER("less_than");
  ensure_acc(sf1);
  ensure_acc(sf2);
  ensure_acc(mask);
  const Geometry geo = sf1.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    const Vector<M> v = sf1.get_elems(xl);
    Vector<RealD> mask_v = mask.get_elems(xl);
    const Vector<RealD> sf1_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    Int N = sf1_v.size();
    qassert(N == sf1.multiplicity);
    for (Int m = 0; m < N; ++m) {
      mask_v[m] = sf1_v[m] < sf2.get_elem(xl, m);
    }
  });
}

template <typename M>
void invert_double(FieldT<M>& sf)
{
  TIMER("invert");
  ensure_acc(sf);
  const Geometry geo = sf.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = sf.get_elems(xl);
    Vector<RealD> sf_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    for (Int m = 0; m < sf.multiplicity; ++m) {
      sf_v[m] = 1 / sf_v[m];
    }
  });
}

template <typename M>
void multiply_double(FieldT<M>& sf, const FieldT<RealD>& factor)
{
  TIMER("invert");
  ensure_acc(sf);
  ensure_acc(factor);
  const Geometry geo = factor.geo();
  // sf.init(geo);
  qacc_for(index, geo.local_volume(), {
    Coordinate xl = geo.coordinate_from_index(index);
    Vector<M> v = sf.get_elems(xl);
    Vector<RealD> sf_v((RealD*)v.data(), v.data_size() / sizeof(RealD));
    Int N = sf_v.size();
    qassert(N == factor.multiplicity);
    for (Int m = 0; m < factor.multiplicity; ++m) {
      sf_v[m] *= factor.get_elem(xl, m);
    }
  });
}

}  // namespace qlat
