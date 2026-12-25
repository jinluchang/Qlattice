#include <qlat/field-fft.h>
#include <qlat/field-ops.h>
#include <qlat/qlat.h>
#include <qlat/selected-shuffle.h>

#include <cmath>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

using namespace qlat;

namespace
{
int n_failures = 0;

void check(const bool cond, const std::string& msg)
{
  if (not cond) {
    ++n_failures;
    std::cerr << "FAIL: " << msg << std::endl;
  }
}

template <typename F>
bool expect_invalid(const std::string& label, F&& f)
{
  try {
    f();
  } catch (const std::invalid_argument& e) {
    if (std::string(e.what()).rfind("ValueError", 0) != 0) {
      check(false, label + " lacks ValueError tag: " + e.what());
    }
    return true;
  } catch (const std::exception& e) {
    check(false, label + " wrong exception: " + e.what());
    return false;
  }
  check(false, label + " did not throw");
  return false;
}

template <typename M>
RealD diff_qnorm(FieldT<M> a, FieldT<M> b)
{
  // Host-side comparison.  FieldT copies share the payload slot, so the
  // conversion to Cpu below also updates the caller's shared slot when it is
  // still Acc (compute outputs are Acc on CUDA/HIP builds); a no-op for Cpu.
  a.set_mem_type(MemType::Cpu);
  b.set_mem_type(MemType::Cpu);
  Qassert(a.multiplicity == b.multiplicity);
  FieldT<M> d;
  d.init(a.geo(), a.multiplicity);
  for (Long idx = 0; idx < a.geo().local_volume(); ++idx) {
    for (Int m = 0; m < a.multiplicity; ++m) {
      d.get_elem(idx, m) = a.get_elem(idx, m) - b.get_elem(idx, m);
    }
  }
  return qnorm(d);
}

template <typename M>
void test_split_merge_type(const std::string& label, const Geometry& geo,
                           const Geometry& geo2)
{
  FieldT<M> f0;
  f0.init_zero(geo, 4);
  Field fh = Field::from_typed(f0);
  std::vector<Field> parts(2);
  split_fields(parts, fh);
  for (Int i = 0; i < 2; ++i) {
    check(parts[i].elem_type == fh.elem_type, label + " split elem_type");
    check(parts[i].get_multiplicity() == 2, label + " split mult");
    check(parts[i].get_total_site() == fh.get_total_site(),
          label + " split total_site");
  }
  FieldT<M> bad;
  bad.init_zero(geo2, 7);
  Field out = Field::from_typed(bad);
  merge_fields(out, parts);
  check(out.elem_type == fh.elem_type, label + " merge elem_type");
  check(out.get_multiplicity() == 4, label + " merge mult");
  check(out.get_total_site() == fh.get_total_site(),
        label + " merge overwrite geometry");
}

void test_split_merge(const Geometry& geo, const Geometry& geo2)
{
  using SplitFn = void (*)(std::vector<Field>&, const Field&);
  using MergeFn = void (*)(Field&, const std::vector<Field>&);
  using MergeMsFn =
      void (*)(Field&, const std::vector<Field>&, const std::vector<Int>&);
  using FftFn = void (*)(std::vector<Field>&, const std::vector<Int>&,
                         const std::vector<bool>&, bool);
  SplitFn split_fn = &split_fields;
  MergeFn merge_fn = &merge_fields;
  MergeMsFn merge_ms_fn = &merge_fields_ms;
  FftFn fft_fn = static_cast<FftFn>(&fft_complex_fields);
  (void)split_fn;
  (void)merge_fn;
  (void)merge_ms_fn;
  (void)fft_fn;
  //
  FieldT<ComplexD> f;
  f.init(geo, 4);
  for (Long idx = 0; idx < geo.local_volume(); ++idx) {
    for (Int m = 0; m < 4; ++m) {
      f.get_elem(idx, m) = ComplexD(idx + 1000 * m + 1, -idx - 7 * m);
    }
  }
  Field fh = Field::from_typed(f);
  std::vector<Field> parts(2);
  split_fields(parts, fh);
  for (Int i = 0; i < 2; ++i) {
    const FieldT<ComplexD>& out = parts[i].as_typed<ComplexD>();
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < 2; ++m) {
        check(out.get_elem(idx, m) == f.get_elem(idx, m + i * 2),
              "split ComplexD mapping");
      }
    }
  }
  FieldT<ComplexD> out_bad;
  out_bad.init_zero(geo2, 7);
  Field out_h = Field::from_typed(out_bad);
  merge_fields(out_h, parts);
  check(out_h.get_multiplicity() == 4, "merge ComplexD output mult");
  check(diff_qnorm(out_h.as_typed<ComplexD>(), f) < 1e-30,
        "merge ComplexD values");
  //
  FieldT<ComplexD> f0, f1;
  f0.init(geo, 2);
  f1.init(geo, 1);
  for (Long idx = 0; idx < geo.local_volume(); ++idx) {
    for (Int m = 0; m < 2; ++m)
      f0.get_elem(idx, m) = ComplexD(idx + 100 * m, 3);
    f1.get_elem(idx, 0) = ComplexD(-idx - 5, 11);
  }
  FieldT<ComplexD> f0_orig = f0;
  FieldT<ComplexD> f1_orig = f1;
  Field mf = Field::from_typed(FieldT<ComplexD>());
  {
    FieldT<ComplexD> tmp;
    tmp.init_zero(geo, 9);
    mf = Field::from_typed(tmp);
  }
  std::vector<Field> ms_parts{Field::from_typed(f0), Field::from_typed(f1),
                              Field::from_typed(f0), Field::from_typed(f1)};
  std::vector<Int> mvec{1, 0, 0, 0};
  merge_fields_ms(mf, ms_parts, mvec);
  {
    const FieldT<ComplexD>& out = mf.as_typed<ComplexD>();
    check(out.multiplicity == 4, "merge_ms output mult");
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      check(out.get_elem(idx, 0) == f0.get_elem(idx, 1), "merge_ms m0");
      check(out.get_elem(idx, 1) == f1.get_elem(idx, 0), "merge_ms m1");
      check(out.get_elem(idx, 2) == f0.get_elem(idx, 0), "merge_ms m2");
      check(out.get_elem(idx, 3) == f1.get_elem(idx, 0), "merge_ms m3");
    }
  }
  check(diff_qnorm(f0, f0_orig) == 0, "merge_ms f0 unchanged");
  check(diff_qnorm(f1, f1_orig) == 0, "merge_ms f1 unchanged");
  //
  expect_invalid("split empty vec", [&]() {
    std::vector<Field> empty;
    split_fields(empty, fh);
  });
  expect_invalid("split uninitialized", [&]() {
    FieldT<ComplexD> uninit;
    Field h = Field::from_typed(uninit);
    std::vector<Field> v(1);
    split_fields(v, h);
  });
  expect_invalid("split nf not divide mult", [&]() {
    FieldT<ComplexD> f3;
    f3.init_zero(geo, 3);
    Field h = Field::from_typed(f3);
    std::vector<Field> v(2);
    split_fields(v, h);
  });
  expect_invalid("merge empty", [&]() {
    Field out = fh;
    merge_fields(out, std::vector<Field>{});
  });
  expect_invalid("merge geometry mismatch", [&]() {
    FieldT<ComplexD> fg;
    fg.init_zero(geo2, 4);
    std::vector<Field> v{Field::from_typed(f0), Field::from_typed(fg)};
    Field out = fh;
    merge_fields(out, v);
  });
  expect_invalid("merge multiplicity mismatch", [&]() {
    FieldT<ComplexD> f3;
    f3.init_zero(geo, 3);
    std::vector<Field> v{Field::from_typed(f0), Field::from_typed(f3)};
    Field out = fh;
    merge_fields(out, v);
  });
  expect_invalid("merge uninitialized input", [&]() {
    FieldT<ComplexD> uninit;
    std::vector<Field> v{Field::from_typed(f0), Field::from_typed(uninit)};
    Field out = fh;
    merge_fields(out, v);
  });
  expect_invalid("merge_ms empty", [&]() {
    Field out = fh;
    merge_fields_ms(out, std::vector<Field>{}, {});
  });
  expect_invalid("merge_ms mvec size mismatch", [&]() {
    Field out = fh;
    std::vector<Field> v{Field::from_typed(f0)};
    merge_fields_ms(out, v, {1, 2});
  });
  expect_invalid("merge_ms index out of range", [&]() {
    Field out = fh;
    std::vector<Field> v{Field::from_typed(f0)};
    merge_fields_ms(out, v, {2});
  });
  expect_invalid("merge_ms negative index", [&]() {
    Field out = fh;
    std::vector<Field> v{Field::from_typed(f0)};
    merge_fields_ms(out, v, {-1});
  });
  expect_invalid("merge_ms geometry mismatch", [&]() {
    FieldT<ComplexD> fg;
    fg.init_zero(geo2, 1);
    std::vector<Field> v{Field::from_typed(f0), Field::from_typed(fg)};
    Field out = fh;
    merge_fields_ms(out, v, {0, 0});
  });
  //
  test_split_merge_type<ComplexD>("ComplexD", geo, geo2);
  test_split_merge_type<ComplexF>("ComplexF", geo, geo2);
  test_split_merge_type<RealD>("RealD", geo, geo2);
  test_split_merge_type<RealF>("RealF", geo, geo2);
  test_split_merge_type<ColorMatrix>("ColorMatrix", geo, geo2);
  test_split_merge_type<ColorMatrixF>("ColorMatrixF", geo, geo2);
  test_split_merge_type<WilsonMatrix>("WilsonMatrix", geo, geo2);
  test_split_merge_type<Long>("Long", geo, geo2);
  test_split_merge_type<Int>("Int", geo, geo2);
  test_split_merge_type<Char>("Char", geo, geo2);
  test_split_merge_type<Coordinate>("Coordinate", geo, geo2);
  test_split_merge_type<CoordinateD>("CoordinateD", geo, geo2);
  test_split_merge_type<AdjointColorMatrix>("AdjointColorMatrix", geo, geo2);
  test_split_merge_type<AdjointColorMatrixF>("AdjointColorMatrixF", geo, geo2);
}

void test_fft(const Geometry& geo, const Geometry& geo2)
{
  // ComplexD forward/backward normalized roundtrip.
  {
    FieldT<ComplexD> f;
    f.init(geo, 3);
    set_g_rand(f, RngState("qlat-fft-contract-cd"));
    FieldT<ComplexD> f_orig = f;
    std::vector<Field> vec{Field::from_typed(f)};
    std::vector<Int> dirs{0, 1, 2, 3};
    std::vector<bool> fwd{true, true, true, true};
    fft_complex_fields(vec, dirs, fwd, true);
    check(vec[0].elem_type == Field::from_typed(f_orig).elem_type,
          "FFT ComplexD output elem_type");
    check(vec[0].get_multiplicity() == 3, "FFT ComplexD output mult");
    std::vector<bool> bwd{false, false, false, false};
    fft_complex_fields(vec, dirs, bwd, true);
    check(diff_qnorm(vec[0].as_typed<ComplexD>(), f_orig) < 1e-9,
          "FFT ComplexD roundtrip");
  }
  // RealD expands to ComplexD with the same multiplicity.
  {
    FieldT<RealD> fr;
    fr.init(geo, 3);
    set_g_rand(fr, RngState("qlat-fft-contract-reald"));
    std::vector<Field> vec{Field::from_typed(fr)};
    std::vector<Int> dirs{0, 1, 2, 3};
    std::vector<bool> fwd{true, true, true, true};
    fft_complex_fields(vec, dirs, fwd, true);
    FieldT<ComplexD> probe;
    check(vec[0].elem_type == Field::from_typed(probe).elem_type,
          "FFT RealD output elem_type ComplexD");
    check(vec[0].get_multiplicity() == 3, "FFT RealD output mult");
    std::vector<bool> bwd{false, false, false, false};
    fft_complex_fields(vec, dirs, bwd, true);
    // Host reads of the compute output need the Cpu side (the RealD input
    // was converted to Acc in place on CUDA/HIP builds and shares its slot
    // with fr).
    vec[0].as_typed<ComplexD>().set_mem_type(MemType::Cpu);
    fr.set_mem_type(MemType::Cpu);
    const FieldT<ComplexD>& out = vec[0].as_typed<ComplexD>();
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < 3; ++m) {
        ComplexD v = out.get_elem(idx, m);
        check(std::abs(v.real() - fr.get_elem(idx, m)) < 1e-9,
              "FFT RealD real part");
        check(std::abs(v.imag()) < 1e-9, "FFT RealD zero imag");
      }
    }
  }
  // ColorMatrix preserves composite dtype and multiplicity.
  {
    FieldT<ColorMatrix> fc;
    fc.init(geo, 1);
    set_g_rand(fc, RngState("qlat-fft-contract-cm"));
    FieldT<ColorMatrix> fc_orig = fc;
    std::vector<Field> vec{Field::from_typed(fc)};
    std::vector<Int> dirs{0, 1, 2, 3};
    std::vector<bool> fwd{true, true, true, true};
    fft_complex_fields(vec, dirs, fwd, true);
    check(vec[0].elem_type == Field::from_typed(fc_orig).elem_type,
          "FFT ColorMatrix output elem_type");
    check(vec[0].get_multiplicity() == 1, "FFT ColorMatrix output mult");
    std::vector<bool> bwd{false, false, false, false};
    fft_complex_fields(vec, dirs, bwd, true);
    check(diff_qnorm(vec[0].as_typed<ColorMatrix>(), fc_orig) < 1e-9,
          "FFT ColorMatrix roundtrip");
  }
  // Mixed multiplicity batches are supported.
  {
    FieldT<ComplexD> fa, fb;
    fa.init(geo, 1);
    fb.init(geo, 3);
    set_g_rand(fa, RngState("qlat-fft-contract-mix1"));
    set_g_rand(fb, RngState("qlat-fft-contract-mix3"));
    FieldT<ComplexD> fa_orig = fa;
    FieldT<ComplexD> fb_orig = fb;
    std::vector<Field> vec{Field::from_typed(fa), Field::from_typed(fb)};
    std::vector<Int> dirs{0, 1, 2, 3};
    std::vector<bool> fwd{true, true, true, true};
    fft_complex_fields(vec, dirs, fwd, true);
    std::vector<bool> bwd{false, false, false, false};
    fft_complex_fields(vec, dirs, bwd, true);
    check(vec[0].get_multiplicity() == 1, "FFT mixed mult 0");
    check(vec[1].get_multiplicity() == 3, "FFT mixed mult 1");
    check(diff_qnorm(vec[0].as_typed<ComplexD>(), fa_orig) < 1e-9,
          "FFT mixed mult roundtrip 0");
    check(diff_qnorm(vec[1].as_typed<ComplexD>(), fb_orig) < 1e-9,
          "FFT mixed mult roundtrip 1");
  }
  auto test_unsupported = [&](auto tag, const std::string& label) {
    using M = decltype(tag);
    FieldT<M> f;
    f.init_zero(geo, 1);
    std::vector<Field> vec{Field::from_typed(f)};
    std::vector<Int> dirs{0};
    std::vector<bool> fwd{true};
    expect_invalid("FFT unsupported " + label,
                   [&]() { fft_complex_fields(vec, dirs, fwd, false); });
  };
  test_unsupported(Long{}, "Long");
  test_unsupported(Int{}, "Int");
  test_unsupported(Char{}, "Char");
  test_unsupported(Coordinate{}, "Coordinate");
  test_unsupported(CoordinateD{}, "CoordinateD");
  {
    FieldT<ComplexD> a;
    FieldT<ComplexF> b;
    a.init_zero(geo, 1);
    b.init_zero(geo, 1);
    std::vector<Field> vec{Field::from_typed(a), Field::from_typed(b)};
    std::vector<Int> dirs{0};
    std::vector<bool> fwd{true};
    expect_invalid("FFT mixed dtype",
                   [&]() { fft_complex_fields(vec, dirs, fwd, false); });
  }
  {
    FieldT<ComplexD> a, b;
    a.init_zero(geo, 1);
    b.init_zero(geo2, 1);
    std::vector<Field> vec{Field::from_typed(a), Field::from_typed(b)};
    std::vector<Int> dirs{0};
    std::vector<bool> fwd{true};
    expect_invalid("FFT mixed geometry",
                   [&]() { fft_complex_fields(vec, dirs, fwd, false); });
  }
}

void test_adjoint_expansion(const Geometry& geo)
{
  {
    FieldT<AdjointColorMatrix> fa;
    fa.init(geo, 2);
    FieldT<RealD> fr = fa.as_type<RealD>();
    check(fr.multiplicity == 2 * 64, "Adjoint D real view mult");
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < fr.multiplicity; ++m) {
        fr.get_elem(idx, m) = RealD((idx * 13 + m * 7 + 3) % 97) / 11.0 -
                              RealD((idx * 5 + m * 3) % 17);
      }
    }
    {
      std::vector<Field> vec{Field::from_typed(fa)};
      std::vector<Int> dirs{};
      std::vector<bool> fwd{};
      fft_complex_fields(vec, dirs, fwd, false);
      FieldT<ComplexD> probe;
      check(vec[0].elem_type == Field::from_typed(probe).elem_type,
            "Adjoint D expansion elem_type");
      check(vec[0].get_multiplicity() == 2 * 64, "Adjoint D expansion mult");
      vec[0].as_typed<ComplexD>().set_mem_type(MemType::Cpu);
      fr.set_mem_type(MemType::Cpu);
      const FieldT<ComplexD>& out = vec[0].as_typed<ComplexD>();
      for (Long idx = 0; idx < geo.local_volume(); ++idx) {
        for (Int m = 0; m < 2 * 64; ++m) {
          ComplexD v = out.get_elem(idx, m);
          check(std::abs(v.imag()) < 1e-12, "Adjoint D expansion zero imag");
          check(std::abs(v.real() - fr.get_elem(idx, m)) < 1e-12,
                "Adjoint D expansion values");
        }
      }
    }
    {
      std::vector<Field> vec{Field::from_typed(fa)};
      std::vector<Int> dirs{0, 1, 2, 3};
      std::vector<bool> fwd{true, true, true, true};
      fft_complex_fields(vec, dirs, fwd, true);
      FieldT<ComplexD> probe;
      check(vec[0].elem_type == Field::from_typed(probe).elem_type,
            "Adjoint D FFT elem_type");
      check(vec[0].get_multiplicity() == 2 * 64, "Adjoint D FFT mult");
      std::vector<bool> bwd{false, false, false, false};
      fft_complex_fields(vec, dirs, bwd, true);
      vec[0].as_typed<ComplexD>().set_mem_type(MemType::Cpu);
      fr.set_mem_type(MemType::Cpu);
      const FieldT<ComplexD>& out = vec[0].as_typed<ComplexD>();
      for (Long idx = 0; idx < geo.local_volume(); ++idx) {
        for (Int m = 0; m < 2 * 64; ++m) {
          ComplexD v = out.get_elem(idx, m);
          check(std::abs(v.imag()) < 1e-9, "Adjoint D FFT roundtrip zero imag");
          check(std::abs(v.real() - fr.get_elem(idx, m)) < 1e-9,
                "Adjoint D FFT roundtrip values");
        }
      }
    }
  }
  {
    FieldT<AdjointColorMatrixF> fa;
    fa.init(geo, 1);
    FieldT<RealF> fr = fa.as_type<RealF>();
    check(fr.multiplicity == 64, "Adjoint F real view mult");
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < fr.multiplicity; ++m) {
        fr.get_elem(idx, m) = RealF((idx * 13 + m * 7 + 3) % 97) / 11.0f;
      }
    }
    {
      std::vector<Field> vec{Field::from_typed(fa)};
      std::vector<Int> dirs{0, 1, 2, 3};
      std::vector<bool> fwd{true, true, true, true};
      fft_complex_fields(vec, dirs, fwd, true);
      FieldT<ComplexF> probe;
      check(vec[0].elem_type == Field::from_typed(probe).elem_type,
            "Adjoint F FFT elem_type");
      check(vec[0].get_multiplicity() == 64, "Adjoint F FFT mult");
      std::vector<bool> bwd{false, false, false, false};
      fft_complex_fields(vec, dirs, bwd, true);
      vec[0].as_typed<ComplexF>().set_mem_type(MemType::Cpu);
      fr.set_mem_type(MemType::Cpu);
      const FieldT<ComplexF>& out = vec[0].as_typed<ComplexF>();
      for (Long idx = 0; idx < geo.local_volume(); ++idx) {
        for (Int m = 0; m < 64; ++m) {
          ComplexF v = out.get_elem(idx, m);
          check(std::abs(v.imag()) < 1e-4f,
                "Adjoint F FFT roundtrip zero imag");
          check(std::abs(v.real() - fr.get_elem(idx, m)) < 1e-4f,
                "Adjoint F FFT roundtrip values");
        }
      }
    }
  }
}

std::string mem_type_name(const MemType mt) { return show(mt); }

MemType expected_fft_output_mem_type(const std::vector<MemType>& raw)
// FFT is a GPU-kernel compute operation: on CUDA/HIP builds every input is
// converted to Acc and every output is Acc regardless of the raw input type
// (legacy Uvm inputs are staged through an owned Acc working copy).  CPU-only
// builds keep Cpu inputs and outputs.
{
  (void)raw;
#ifdef QLAT_USE_ACC
  return MemType::Acc;
#else
  return MemType::Cpu;
#endif
}

MemType expected_fft_input_mem_type(const MemType raw)
// FFT input policy: on CUDA/HIP builds FFT converts Cpu inputs in place to
// Acc (including read-only inputs; the value is never modified), Both stays
// Both (synced to Acc), Acc stays Acc and a legacy Uvm input stays Uvm (it is
// read through an owned Acc working copy).  CPU-only builds leave inputs
// unchanged.
{
#ifdef QLAT_USE_ACC
  if (raw == MemType::Cpu) {
    return MemType::Acc;
  }
  return raw;
#else
  return raw;
#endif
}

MemType expected_split_merge_output_mem_type(const std::vector<MemType>& raw)
// Cheap split/merge output policy: Acc only when the source is explicitly
// Acc (split) or every input is explicitly Acc (merge); Cpu, Both, legacy
// Uvm/Comm and mixed inputs all produce Cpu.  CPU-only builds always use Cpu.
{
  (void)raw;
#ifdef QLAT_USE_ACC
  if (raw.empty()) {
    return MemType::Cpu;
  }
  for (const MemType mt : raw) {
    if (mt != MemType::Acc) {
      return MemType::Cpu;
    }
  }
  return MemType::Acc;
#else
  return MemType::Cpu;
#endif
}

std::vector<MemType> allowed_raw_mem_types()
{
  std::vector<MemType> out;
#ifdef QLAT_USE_ACC
  out.push_back(MemType::Cpu);
  out.push_back(MemType::Acc);
  out.push_back(MemType::Both);
  out.push_back(MemType::Uvm);
#else
  out.push_back(MemType::Cpu);
  out.push_back(MemType::Both);
  out.push_back(MemType::Uvm);
#endif
  return out;
}

template <typename M>
void fill_mem_pattern(FieldT<M>& f, const Long seed)
{
  if constexpr (std::is_same_v<M, ComplexD> || std::is_same_v<M, ComplexF>) {
    using R = typename M::value_type;
    for (Long idx = 0; idx < f.get_geo().local_volume(); ++idx) {
      for (Int m = 0; m < f.multiplicity; ++m) {
        const Long p = (seed * 17 + idx * 13 + m * 7 + 3) % 97;
        const Long q = (seed * 11 + idx * 5 + m * 19 + 7) % 89;
        f.get_elem(idx, m) =
            M(static_cast<R>((p - 48) / 16.0), static_cast<R>((q - 44) / 16.0));
      }
    }
  } else if constexpr (std::is_same_v<M, RealD> || std::is_same_v<M, RealF>) {
    for (Long idx = 0; idx < f.get_geo().local_volume(); ++idx) {
      for (Int m = 0; m < f.multiplicity; ++m) {
        const Long p = (seed * 17 + idx * 13 + m * 7 + 3) % 97;
        f.get_elem(idx, m) = static_cast<M>((p - 48) / 16.0);
      }
    }
  } else if constexpr (std::is_same_v<M, ColorMatrix>) {
    FieldT<ComplexD> view = f.template as_type<ComplexD>();
    fill_mem_pattern(view, seed);
  } else if constexpr (std::is_same_v<M, ColorMatrixF>) {
    FieldT<ComplexF> view = f.template as_type<ComplexF>();
    fill_mem_pattern(view, seed);
  } else if constexpr (std::is_same_v<M, AdjointColorMatrix>) {
    FieldT<RealD> view = f.template as_type<RealD>();
    fill_mem_pattern(view, seed);
  } else if constexpr (std::is_same_v<M, AdjointColorMatrixF>) {
    FieldT<RealF> view = f.template as_type<RealF>();
    fill_mem_pattern(view, seed);
  } else {
    static_assert(!std::is_same_v<M, M>, "unsupported memory test field type");
  }
}

template <typename M>
void set_field_mem_type(FieldT<M>& f, const MemType mt)
{
  if (mt == MemType::Cpu) {
    return;
  }
  if (mt == MemType::Uvm) {
    f.set_mem_type(MemType::Uvm);
    return;
  }
  if (mt == MemType::Both) {
    f.set_mem_type(MemType::Both);
#ifdef QLAT_USE_ACC
    f.sync_to_acc();
#endif
    return;
  }
  if (mt == MemType::Acc) {
    f.set_mem_type(MemType::Acc);
    return;
  }
  qassert(false);
}

template <typename M>
FieldT<M> make_mem_field(const Geometry& geo, const Int mult, const MemType raw,
                         const Long seed)
{
  FieldT<M> f;
  f.init(geo, mult);
  f.set_mem_type(MemType::Cpu);
  fill_mem_pattern(f, seed);
  set_field_mem_type(f, raw);
  return f;
}

template <typename M>
FieldT<M> deep_cpu_copy(const FieldT<M>& src)
{
  FieldT<M> dst;
  dst.init(src.get_geo(), src.multiplicity);
  dst.set_mem_type(MemType::Cpu);
  dst = src;
  return dst;
}

template <typename M>
RealD diff_qnorm_cpu(const FieldT<M>& a, const FieldT<M>& b)
{
  Qassert(a.multiplicity == b.multiplicity);
  FieldT<M> d;
  d.init(a.get_geo(), a.multiplicity);
  d.set_mem_type(MemType::Cpu);
  for (Long idx = 0; idx < a.get_geo().local_volume(); ++idx) {
    for (Int m = 0; m < a.multiplicity; ++m) {
      d.get_elem(idx, m) = a.get_elem(idx, m) - b.get_elem(idx, m);
    }
  }
  return qnorm(d);
}

template <typename M>
RealD mem_tolerance()
{
  if constexpr (std::is_same_v<M, ComplexF> ||
                std::is_same_v<M, ColorMatrixF> ||
                std::is_same_v<M, AdjointColorMatrixF> ||
                std::is_same_v<M, RealF>) {
    return 1e-3;
  } else {
    return 1e-8;
  }
}

template <typename M>
void check_output_mem_and_values(FieldT<M> out, const FieldT<M>& baseline,
                                 const MemType exp_mt, const std::string& label)
{
  const MemType got = out.get_mem_type();
  check(got == exp_mt, label + " output mem_type got " + mem_type_name(got) +
                           " expected " + mem_type_name(exp_mt));
  check(got != MemType::Uvm, label + " output mem_type is Uvm");
  const RealD tol = mem_tolerance<M>();
  if (got == MemType::Both) {
    const RealD d_host = diff_qnorm_cpu(out, baseline);
    check(d_host <= tol,
          label + " Both output host-side mismatch: " + std::to_string(d_host));
#ifdef QLAT_USE_ACC
    check(out.field.memory_view.get_p_acc() != nullptr,
          label + " Both output has no acc pointer");
    out.sync_to_cpu();
    const RealD d_acc = diff_qnorm_cpu(out, baseline);
    check(d_acc <= tol,
          label + " Both output acc-side mismatch: " + std::to_string(d_acc));
#endif
  } else if (got == MemType::Acc) {
    out.set_mem_type(MemType::Cpu);
    const RealD d = diff_qnorm_cpu(out, baseline);
    check(d <= tol, label + " FFT output mismatch: " + std::to_string(d));
  } else {
    const RealD d = diff_qnorm_cpu(out, baseline);
    check(d <= tol, label + " FFT output mismatch: " + std::to_string(d));
  }
}

template <typename M>
void check_mem_input_policy(FieldT<M>& input, const FieldT<M>& expected,
                            const MemType raw, const MemType expected_mt,
                            const std::string& label)
{
  const MemType got = input.get_mem_type();
  check(got == expected_mt, label + " input mem_type changed: got " +
                                mem_type_name(got) + " expected " +
                                mem_type_name(expected_mt));
  (void)raw;
  const RealD tol = mem_tolerance<M>();
  if (got == MemType::Both) {
    const RealD d_host = diff_qnorm_cpu(input, expected);
    check(d_host <= tol,
          label + " input Both host-side changed: " + std::to_string(d_host));
#ifdef QLAT_USE_ACC
    input.sync_to_cpu();
    const RealD d_acc = diff_qnorm_cpu(input, expected);
    check(d_acc <= tol,
          label + " input Both acc-side changed: " + std::to_string(d_acc));
#endif
  } else if (got == MemType::Acc) {
    input.set_mem_type(MemType::Cpu);
    const RealD d = diff_qnorm_cpu(input, expected);
    check(d <= tol, label + " input values changed: " + std::to_string(d));
  } else {
    const RealD d = diff_qnorm_cpu(input, expected);
    check(d <= tol, label + " input values changed: " + std::to_string(d));
  }
}

template <typename M, typename OutM>
FieldT<OutM> reference_fft_cpu(const Geometry& geo, const Int mult,
                               const Long seed, const std::vector<Int>& dirs,
                               const bool is_normalizing)
{
  FieldT<M> base = make_mem_field<M>(geo, mult, MemType::Cpu, seed);
  std::vector<Field> vec{Field::from_typed(base)};
  const std::vector<bool> fwd(dirs.size(), true);
  fft_complex_fields(vec, dirs, fwd, is_normalizing);
  FieldT<OutM> out = vec[0].as_typed<OutM>();
  check(out.get_mem_type() == expected_fft_output_mem_type({MemType::Cpu}),
        "reference FFT output mem_type is not the expected FFT output type");
  if (out.get_mem_type() == MemType::Acc) {
    // Return a host-readable baseline for the host-side comparisons.
    out.set_mem_type(MemType::Cpu);
  }
  return out;
}

template <typename M, typename OutM>
void test_fft_mem_case(const Geometry& geo, const std::string& label,
                       const MemType raw, const Long seed,
                       const std::vector<Int>& dirs, const bool is_normalizing)
{
  const Int mult = 2;
  FieldT<M> input = make_mem_field<M>(geo, mult, raw, seed);
  FieldT<M> expected_input = make_mem_field<M>(geo, mult, MemType::Cpu, seed);
  FieldT<OutM> baseline =
      reference_fft_cpu<M, OutM>(geo, mult, seed, dirs, is_normalizing);
  std::vector<Field> vec{Field::from_typed(input)};
  const std::vector<bool> fwd(dirs.size(), true);
  fft_complex_fields(vec, dirs, fwd, is_normalizing);
  FieldT<OutM> out = vec[0].as_typed<OutM>();
  check_output_mem_and_values<OutM>(out, baseline,
                                    expected_fft_output_mem_type({raw}), label);
  check_mem_input_policy(input, expected_input, raw,
                         expected_fft_input_mem_type(raw), label);
}

template <typename M, typename OutM>
void test_fft_mem_family(const Geometry& geo, const std::string& label)
{
  Long seed = 1;
  for (const MemType raw : allowed_raw_mem_types()) {
    const std::string base = label + "/" + mem_type_name(raw);
    test_fft_mem_case<M, OutM>(geo, base + "/full-fwd", raw, seed,
                               std::vector<Int>{0, 1, 2, 3}, true);
    test_fft_mem_case<M, OutM>(geo, base + "/spatial-fwd", raw, seed + 1,
                               std::vector<Int>{0, 1, 2}, true);
    test_fft_mem_case<M, OutM>(geo, base + "/empty-dirs", raw, seed + 2, {},
                               false);
    seed += 3;
  }
}

void test_fft_mem_mixed(const Geometry& geo, const std::vector<MemType>& raws,
                        const std::string& label)
{
  const Int mult = 2;
  const Long seed = 30 + static_cast<Long>(raws.size());
  const std::vector<Int> dirs{0, 1, 2, 3};
  const std::vector<bool> fwd(4, true);
  std::vector<FieldT<ComplexD>> inputs;
  std::vector<FieldT<ComplexD>> expected_inputs;
  std::vector<FieldT<ComplexD>> baselines;
  for (std::size_t i = 0; i < raws.size(); ++i) {
    const Long s = seed + static_cast<Long>(i);
    inputs.push_back(make_mem_field<ComplexD>(geo, mult, raws[i], s));
    expected_inputs.push_back(
        make_mem_field<ComplexD>(geo, mult, MemType::Cpu, s));
    baselines.push_back(
        reference_fft_cpu<ComplexD, ComplexD>(geo, mult, s, dirs, true));
  }
  std::vector<Field> vec;
  for (FieldT<ComplexD>& f : inputs) {
    vec.push_back(Field::from_typed(f));
  }
  fft_complex_fields(vec, dirs, fwd, true);
  const MemType exp_mt = expected_fft_output_mem_type(raws);
  for (std::size_t i = 0; i < raws.size(); ++i) {
    const std::string ilabel =
        label + "/" + std::to_string(i) + "/" + mem_type_name(raws[i]);
    FieldT<ComplexD> out = vec[i].as_typed<ComplexD>();
    check_output_mem_and_values<ComplexD>(out, baselines[i], exp_mt, ilabel);
    check_mem_input_policy(inputs[i], expected_inputs[i], raws[i],
                           expected_fft_input_mem_type(raws[i]), ilabel);
  }
}

template <typename M>
void test_split_mem(const Geometry& geo, const std::string& label)
{
  Long seed = 100;
  for (const MemType raw : allowed_raw_mem_types()) {
    const std::string ilabel = label + "/split/" + mem_type_name(raw);
    FieldT<M> input = make_mem_field<M>(geo, 4, raw, seed);
    FieldT<M> expected_input = make_mem_field<M>(geo, 4, MemType::Cpu, seed);
    FieldT<M> base = make_mem_field<M>(geo, 4, MemType::Cpu, seed);
    std::vector<Field> base_parts(2);
    Field base_field = Field::from_typed(base);
    split_fields(base_parts, base_field);
    std::vector<Field> parts(2);
    Field input_field = Field::from_typed(input);
    split_fields(parts, input_field);
    const MemType exp_mt = expected_split_merge_output_mem_type({raw});
    for (Int i = 0; i < 2; ++i) {
      const std::string plabel = ilabel + "/" + std::to_string(i);
      FieldT<M> part = parts[i].as_typed<M>();
      check(part.multiplicity == 2, plabel + " part multiplicity");
      FieldT<M> base_part = base_parts[i].as_typed<M>();
      check_output_mem_and_values<M>(part, base_part, exp_mt, plabel);
    }
    // Split is cheap data movement: inputs keep their types and values.
    check_mem_input_policy(input, expected_input, raw, raw, ilabel);
    seed += 3;
  }
}

template <typename M, typename MergeFn>
void test_merge_mem_with(const Geometry& geo, const std::vector<MemType>& raws,
                         const std::string& label, MergeFn&& merge_fn)
{
  Qassert(raws.size() == 2);
  const Long seed = 200;
  FieldT<M> base = make_mem_field<M>(geo, 4, MemType::Cpu, seed);
  std::vector<Field> base_parts(2);
  Field base_field = Field::from_typed(base);
  split_fields(base_parts, base_field);
  Field merged_ref_field;
  merge_fn(merged_ref_field, base_parts);
  FieldT<M> merged_ref = merged_ref_field.as_typed<M>();
  check(merged_ref.get_mem_type() ==
            expected_split_merge_output_mem_type({MemType::Cpu, MemType::Cpu}),
        label + " base merged mem_type");
  std::vector<Field> parts(2);
  std::vector<FieldT<M>> expected_parts;
  for (Int i = 0; i < 2; ++i) {
    base = make_mem_field<M>(geo, 4, MemType::Cpu, seed);
    std::vector<Field> tmp(2);
    Field tmpf = Field::from_typed(base);
    split_fields(tmp, tmpf);
    FieldT<M> part = tmp[i].as_typed<M>();
    expected_parts.push_back(deep_cpu_copy(part));
    set_field_mem_type(part, raws[i]);
    parts[i] = Field::from_typed(part);
  }
  Field out;
  merge_fn(out, parts);
  FieldT<M> got = out.as_typed<M>();
  const MemType exp_mt = expected_split_merge_output_mem_type(raws);
  check_output_mem_and_values<M>(got, merged_ref, exp_mt, label);
  for (Int i = 0; i < 2; ++i) {
    FieldT<M> part = parts[i].as_typed<M>();
    check_mem_input_policy(part, expected_parts[i], raws[i], raws[i],
                           label + "/src" + std::to_string(i));
  }
}

template <typename M>
void test_merge_ms_mem(const Geometry& geo, const std::vector<MemType>& raws,
                       const std::string& label)
{
  Qassert(raws.size() == 2);
  const Long seed = 300;
  std::vector<Field> base_sources;
  std::vector<FieldT<M>> expected_sources;
  for (std::size_t i = 0; i < raws.size(); ++i) {
    FieldT<M> f = make_mem_field<M>(geo, 3, MemType::Cpu, seed + i);
    expected_sources.push_back(f);
    base_sources.push_back(Field::from_typed(f));
  }
  const std::vector<Int> m_vec{0, 1};
  Field merged_ref_field;
  merge_fields_ms(merged_ref_field, base_sources, m_vec);
  FieldT<M> merged_ref = merged_ref_field.as_typed<M>();
  std::vector<Field> sources;
  std::vector<FieldT<M>> live_sources;
  for (std::size_t i = 0; i < raws.size(); ++i) {
    FieldT<M> live = make_mem_field<M>(geo, 3, raws[i], seed + i);
    live_sources.push_back(live);
    sources.push_back(Field::from_typed(live));
  }
  Field out;
  merge_fields_ms(out, sources, m_vec);
  FieldT<M> got = out.as_typed<M>();
  const MemType exp_mt = expected_split_merge_output_mem_type(raws);
  check_output_mem_and_values<M>(got, merged_ref, exp_mt, label + "/merge_ms");
  for (std::size_t i = 0; i < raws.size(); ++i) {
    FieldT<M> live = live_sources[i];
    check_mem_input_policy(live, expected_sources[i], raws[i], raws[i],
                           label + "/ms-src" + std::to_string(i));
  }
}

void test_memory_policy(const Geometry& geo)
{
  // FFT input/output memory-type matrix + exactness + caller immutability.
  test_fft_mem_family<ComplexD, ComplexD>(geo, "memory/ComplexD");
  test_fft_mem_family<ComplexF, ComplexF>(geo, "memory/ComplexF");
  test_fft_mem_family<RealD, ComplexD>(geo, "memory/RealD");
  test_fft_mem_family<RealF, ComplexF>(geo, "memory/RealF");
  test_fft_mem_family<ColorMatrix, ColorMatrix>(geo, "memory/ColorMatrix");
  test_fft_mem_family<ColorMatrixF, ColorMatrixF>(geo, "memory/ColorMatrixF");
  test_fft_mem_family<AdjointColorMatrix, ComplexD>(
      geo, "memory/AdjointColorMatrix");
  test_fft_mem_family<AdjointColorMatrixF, ComplexF>(
      geo, "memory/AdjointColorMatrixF");
  // Mixed batches.
  const std::vector<MemType> raws = allowed_raw_mem_types();
  for (const MemType a : raws) {
    for (const MemType b : raws) {
      test_fft_mem_mixed(
          geo, {a, b},
          "memory/mixed/" + mem_type_name(a) + "+" + mem_type_name(b));
    }
  }
  // Explicit split/merge/merge_scaled/merge_ms output memory types.
  const std::vector<std::vector<MemType>> merge_combos = {
      {MemType::Cpu, MemType::Cpu},  {MemType::Both, MemType::Both},
      {MemType::Uvm, MemType::Uvm},
#ifdef QLAT_USE_ACC
      {MemType::Acc, MemType::Acc},  {MemType::Cpu, MemType::Acc},
      {MemType::Cpu, MemType::Both}, {MemType::Cpu, MemType::Uvm},
#endif
  };
  test_split_mem<ComplexD>(geo, "memory/ComplexD");
  test_split_mem<RealD>(geo, "memory/RealD");
  test_split_mem<ColorMatrix>(geo, "memory/ColorMatrix");
  test_split_mem<AdjointColorMatrix>(geo, "memory/AdjointColorMatrix");
  test_split_mem<ColorMatrixF>(geo, "memory/ColorMatrixF");
  for (const std::vector<MemType>& combo : merge_combos) {
    const std::string label = "memory/merge/" + mem_type_name(combo[0]) + "+" +
                              mem_type_name(combo[1]);
    auto merge_plain = [](Field& f, const std::vector<Field>& v) {
      merge_fields(f, v);
    };
    auto merge_scaled = [](Field& f, const std::vector<Field>& v) {
      merge_fields_scaled(f, v, 2.0);
    };
    test_merge_mem_with<ComplexD>(geo, combo, label + "/ComplexD", merge_plain);
    test_merge_mem_with<ColorMatrixF>(geo, combo, label + "/ColorMatrixF",
                                      merge_plain);
    test_merge_mem_with<ComplexD>(geo, combo, label + "/scaled/ComplexD",
                                  merge_scaled);
    test_merge_ms_mem<ComplexD>(geo, combo, label + "/ComplexD");
  }
}

void test_plan_builder_char(const Geometry& geo)
{
  const Long local_volume = geo.local_volume();
  const Long total_volume = volume(geo.total_site());
  const Int mult_char = 16;
  for (Long U = 1; U <= 3; ++U) {
    std::vector<Int> owner(U, 0);
    std::vector<Int> n_recv_slots(1, (Int)U);
    SelectedShufflePlan ssp;
    ssp.init();
    set_selected_shuffle_plan_fft_fields(ssp, geo, U, owner, n_recv_slots);
    check(ssp.num_selected_points_send == U, "P=1 plan send count");
    check(ssp.num_selected_points_recv == U, "P=1 plan recv count");
    check((Long)ssp.n_points_selected_points_send.size() == U,
          "P=1 plan n_points_send size");
    for (Long i = 0; i < U; ++i) {
      check(ssp.n_points_selected_points_send[i] == local_volume,
            "P=1 plan n_points_send value");
    }
    check((Long)ssp.n_points_selected_points_recv.size() == U,
          "P=1 plan n_points_recv size");
    for (Long i = 0; i < U; ++i) {
      check(ssp.n_points_selected_points_recv[i] == total_volume,
            "P=1 plan n_points_recv value");
      check(ssp.size_node_recv[i] == Coordinate(1, 1, 1, 1),
            "P=1 plan recv size_node full");
      check(ssp.coor_node_recv[i] == Coordinate(0, 0, 0, 0),
            "P=1 plan recv coor_node full");
    }
    check(ssp.total_count_local == U * local_volume, "P=1 plan total local");
    check(ssp.total_count_send == 0, "P=1 plan total send");
    check(ssp.total_count_recv == 0, "P=1 plan total recv");
    for (Int i = 0; i < (Int)ssp.sendcounts.size(); ++i) {
      check(ssp.sendcounts[i] == 0, "P=1 sendcounts zero");
      check(ssp.recvcounts[i] == 0, "P=1 recvcounts zero");
      check(ssp.sdispls[i] == 0, "P=1 sdispls zero");
      check(ssp.rdispls[i] == 0, "P=1 rdispls zero");
    }
    std::vector<SelectedPointsT<Char>> sp0_vec(U);
    for (Long u = 0; u < U; ++u) {
      sp0_vec[u].init(local_volume, mult_char, PointsDistType::Full);
      for (Long li = 0; li < local_volume; ++li) {
        const Coordinate xg =
            geo.coordinate_g_from_l(geo.coordinate_from_index(li));
        const Long gi = index_from_coordinate(xg, geo.total_site());
        Vector<Char> v = sp0_vec[u].get_elems(li);
        for (Int j = 0; j < mult_char; ++j) {
          v[j] = (Char)((u * 37 + gi * 13 + j * 7 + 11) % 97);
        }
      }
    }
    std::vector<SelectedPointsT<Char>> recv_vec;
    shuffle_selected_points_char(recv_vec, sp0_vec, ssp);
    check((Long)recv_vec.size() == U, "P=1 char forward recv size");
    for (Long u = 0; u < U; ++u) {
      check(recv_vec[u].n_points == total_volume, "P=1 char forward n_points");
      check(recv_vec[u].multiplicity == mult_char, "P=1 char forward mult");
      check(recv_vec[u].points_dist_type == PointsDistType::Full,
            "P=1 char forward dist type");
      for (Long gi = 0; gi < total_volume; ++gi) {
        Vector<Char> v = recv_vec[u].get_elems(gi);
        for (Int j = 0; j < mult_char; ++j) {
          if (v[j] != (Char)((u * 37 + gi * 13 + j * 7 + 11) % 97)) {
            check(false, "P=1 char forward bytes");
            break;
          }
        }
      }
    }
    std::vector<SelectedPointsT<Char>> back_vec;
    shuffle_selected_points_back_char(back_vec, recv_vec, ssp);
    check((Long)back_vec.size() == U, "P=1 char reverse size");
    for (Long u = 0; u < U; ++u) {
      for (Long li = 0; li < local_volume; ++li) {
        Vector<Char> a = back_vec[u].get_elems(li);
        for (Int j = 0; j < mult_char; ++j) {
          if (a[j] != sp0_vec[u].get_elems(li)[j]) {
            check(false, "P=1 char reverse bytes");
            break;
          }
        }
      }
    }
  }
}
}  // namespace

int main(int argc, char* argv[])
{
  begin(&argc, &argv, Coordinate(1, 1, 1, 1));
  Geometry geo, geo2;
  geo.init(Coordinate(4, 4, 4, 4));
  geo2.init(Coordinate(4, 4, 4, 2));
  test_split_merge(geo, geo2);
  test_fft(geo, geo2);
  test_adjoint_expansion(geo);
  test_memory_policy(geo);
  test_plan_builder_char(geo);
  const bool ok = n_failures == 0;
  if (ok) {
    std::cout << "CHECK: fft C++ contract passed" << std::endl;
  } else {
    std::cerr << "fft C++ contract failures: " << n_failures << std::endl;
  }
  end();
  return ok ? 0 : 1;
}
