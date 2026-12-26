// Direct C++ contract for the default-Cpu memory policy (task-18).
//
// Complements test_fft_cpp_contract.cpp (FFT/split/merge) and
// test_geometry_cow.cpp (geometry boxes) with the remaining public C++ policy
// surface: default container types, cheap handle copies, host-only compute
// type preservation, selection metadata, constant boxes, LatData host-only
// payloads, the view-count guard, the erased field-double wrappers and
// Acc/Both collective staging.

#include <qlat-utils/lat-data-func.h>
#include <qlat-utils/lat-data.h>
#include <qlat/field-ops.h>
#include <qlat/qcd.h>
#include <qlat/qlat.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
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
void expect_buffer_error(F&& f, const std::string& label)
{
  try {
    f();
  } catch (const std::exception& e) {
    const std::string msg = e.what();
    if (msg.find("BufferError") == std::string::npos) {
      check(false, label + " lacks BufferError tag: " + msg);
    }
    return;
  }
  check(false, label + " did not throw");
}

template <typename M>
void to_cpu(FieldT<M>& f)
{
  f.set_mem_type(MemType::Cpu);
}

bool close_real(const RealD a, const RealD b, const RealD eps = 1e-11)
{
  return std::abs(a - b) <= eps * (1.0 + std::abs(a) + std::abs(b));
}

void test_defaults_and_selection_metadata(const Geometry& geo)
{
  check(get_default_mem_type() == MemType::Cpu,
        "process default memory type is Cpu");
  vector<RealD> empty_vec;
  check(empty_vec.get_mem_type() == MemType::Cpu,
        "empty vector defaults to Cpu");
  FieldT<ComplexD> empty_field;
  check(empty_field.get_mem_type() == MemType::Cpu,
        "empty FieldT defaults to Cpu");
  FieldT<ComplexD> field;
  field.init(geo, 2);
  check(field.get_mem_type() == MemType::Cpu,
        "initialized FieldT defaults to Cpu");
  check(field.geo.get_mem_type() == MemType::Both,
        "FieldT geometry box stays Both");
  SelectedFieldT<ComplexD> empty_sf;
  check(empty_sf.get_mem_type() == MemType::Cpu,
        "empty SelectedFieldT defaults to Cpu");
  SelectedPointsT<ComplexD> empty_sp;
  check(empty_sp.get_mem_type() == MemType::Cpu,
        "empty SelectedPointsT defaults to Cpu");
  //
  // Selection metadata uses selection_metadata_mem_type(): Both on CUDA/HIP,
  // Cpu on CPU-only builds.
  PointsSelection psel(geo.total_site(), 2);
  check(psel.get_mem_type() == selection_metadata_mem_type(),
        "PointsSelection metadata uses selection_metadata_mem_type()");
  check(
      psel.get_mem_type() ==
          (is_both_dual_mem_type(MemType::Both) ? MemType::Both : MemType::Cpu),
      "selection_metadata_mem_type matches the build's dual-buffer trait");
  // SelectedPoints payload is a normal container: default Cpu.
  SelectedPointsT<ComplexD> sp;
  sp.init(psel, 2);
  check(sp.get_mem_type() == MemType::Cpu,
        "initialized SelectedPointsT payload defaults to Cpu");
}

void test_constant_boxes()
{
  const auto& smc_box = get_spin_matrix_constants();
  check(smc_box.get_mem_type() == MemType::Both,
        "SpinMatrixConstants instance box is Both");
  const auto& cmc_box = ColorMatrixConstants::get_instance_box();
  check(cmc_box.get_mem_type() == MemType::Both,
        "ColorMatrixConstants instance box is Both");
}

void test_latdata_host_only_cpu()
{
  LatDataT<ComplexD> ld;
  ld.res.resize(2);
  check(ld.res.get_mem_type() == MemType::Cpu,
        "LatDataT payload is host-only Cpu");
  LatData ld_any;
  check(ld_any.get_view_count() == 0, "fresh LatData has no views");
  ld_any.acquire_view();
  check(ld_any.get_view_count() == 1, "LatData records a live view");
  ld_any.release_view();
  check(ld_any.get_view_count() == 0, "LatData releases the view count");
}

void test_cheap_copies_and_view_guard(const Geometry& geo)
{
  FieldT<ComplexD> f;
  f.init(geo, 2);
  f.set_mem_type(MemType::Acc);
  check(f.get_mem_type() == MemType::Acc, "explicit Acc label is kept");
  // Copy construction and erasure share the payload slot and preserve type.
  FieldT<ComplexD> f_copy(f);
  check(f_copy.get_mem_type() == MemType::Acc,
        "FieldT copy construction preserves Acc");
  Field f_h = Field::from_typed(f);
  check(f_h.get_mem_type() == MemType::Acc, "Field::from_typed preserves Acc");
  Field f_h2 = Field::from_typed(f_copy);
  check(f_h2.get_mem_type() == MemType::Acc,
        "Field::from_typed of a copy preserves Acc");
  FieldT<ComplexD> f_cast = f.as_type<ComplexD>();
  check(f_cast.get_mem_type() == MemType::Acc, "FieldT::as_type preserves Acc");
  // View-count guard on a normal Cpu field.
  FieldT<ComplexD> fv;
  fv.init(geo, 2);
  fv.acquire_view();
  check(fv.get_view_count() == 1, "FieldT records a live host view");
  expect_buffer_error([&]() { fv.set_mem_type(MemType::Acc); },
                      "FieldT::set_mem_type under a live host view");
  // Same-type request is a no-op even while viewed.
  fv.set_mem_type(MemType::Cpu);
  check(fv.get_mem_type() == MemType::Cpu,
        "same-type request keeps Cpu while viewed");
  check(fv.get_view_count() == 1, "same-type request keeps the view");
  fv.release_view();
  check(fv.get_view_count() == 0, "FieldT releases the view count");
}

void test_host_only_compute_preserves_type(const Geometry& geo)
{
  // unitarize() is a host-only field operation: it stages to Cpu internally
  // but must preserve the caller's memory type (Cpu/Acc/Both).
  const MemType types[] = {MemType::Cpu, MemType::Acc, MemType::Both};
  for (const MemType mt : types) {
    FieldT<ColorMatrix> g;
    g.init(geo, 4);
    set_g_rand(g, RngState("memory-policy-unitarize"));
    g.set_mem_type(mt);
    unitarize(g);
    check(g.get_mem_type() == mt,
          std::string("unitarize preserves ") + show(mt));
  }
}

void test_field_double_wrappers(const Geometry& geo)
{
  const Long nl = geo.local_volume();
  const Int mult = 2;
  // Values the host sees in the Cpu-side snapshots, independent of whatever
  // in-place conversion the wrappers perform on CUDA/HIP builds.
  std::vector<RealD> base_real((std::size_t)(nl * mult));
  for (Long i = 0; i < nl; ++i) {
    for (Int m = 0; m < mult; ++m) {
      base_real[(std::size_t)(i * mult + m)] = (RealD)(i + 10 * m + 1);
    }
  }
  std::vector<RealD> base_cmplx_real = base_real;
  std::vector<RealD> base_cmplx_imag = base_real;
  for (std::size_t k = 0; k < base_cmplx_imag.size(); ++k) {
    base_cmplx_imag[k] = -0.5 * (RealD)(k + 1);
  }
  auto make_real_field = [&](const std::vector<RealD>& vals) {
    FieldT<RealD> f;
    f.init(geo, mult);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        f.get_elem(i, m) = vals[(std::size_t)(i * mult + m)];
      }
    }
    return f;
  };
  auto make_complex_field = [&](const std::vector<RealD>& re,
                                const std::vector<RealD>& im) {
    FieldT<ComplexD> f;
    f.init(geo, mult);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        f.get_elem(i, m) = ComplexD(re[k], im[k]);
      }
    }
    return f;
  };
  // set_complex_from_double: real -> complex (imaginary part zero).
  {
    FieldT<RealD> sf = make_real_field(base_real);
    FieldT<ComplexD> cf;
    cf.init(geo, mult);
    Field cf_h = Field::from_typed(cf);
    Field sf_h = Field::from_typed(sf);
    set_complex_from_double(cf_h, sf_h);
    FieldT<ComplexD> out = cf_h.as_typed<ComplexD>();
    to_cpu(out);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        const ComplexD v = out.get_elem(i, m);
        check(close_real(v.real(), base_real[k]) and close_real(v.imag(), 0.0),
              "set_complex_from_double values");
      }
    }
    to_cpu(sf);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        if (not close_real(sf.get_elem(i, m), base_real[k])) {
          check(false, "set_complex_from_double leaves input values");
          break;
        }
      }
    }
  }
  // set_double_from_complex: complex -> real part.
  {
    FieldT<ComplexD> cf = make_complex_field(base_cmplx_real, base_cmplx_imag);
    FieldT<RealD> sf;
    sf.init(geo, mult);
    Field sf_h = Field::from_typed(sf);
    Field cf_h = Field::from_typed(cf);
    set_double_from_complex(sf_h, cf_h);
    FieldT<RealD> out = sf_h.as_typed<RealD>();
    to_cpu(out);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        check(close_real(out.get_elem(i, m), base_cmplx_real[k]),
              "set_double_from_complex values");
      }
    }
    to_cpu(cf);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        const ComplexD v = cf.get_elem(i, m);
        if (not close_real(v.real(), base_cmplx_real[k]) or
            not close_real(v.imag(), base_cmplx_imag[k])) {
          check(false, "set_double_from_complex leaves input values");
          break;
        }
      }
    }
  }
  // set_abs_from_complex: sqrt(re^2 + im^2).
  {
    FieldT<ComplexD> cf = make_complex_field(base_cmplx_real, base_cmplx_imag);
    FieldT<RealD> sf;
    sf.init(geo, mult);
    Field sf_h = Field::from_typed(sf);
    Field cf_h = Field::from_typed(cf);
    set_abs_from_complex(sf_h, cf_h);
    FieldT<RealD> out = sf_h.as_typed<RealD>();
    to_cpu(out);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        const RealD re = base_cmplx_real[k];
        const RealD im = base_cmplx_imag[k];
        check(close_real(out.get_elem(i, m), std::sqrt(re * re + im * im)),
              "set_abs_from_complex values");
      }
    }
  }
  // invert_double: 1 / value.
  {
    FieldT<RealD> sf = make_real_field(base_real);
    Field sf_h = Field::from_typed(sf);
    invert_double(sf_h);
    FieldT<RealD> out = sf_h.as_typed<RealD>();
    to_cpu(out);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        check(close_real(out.get_elem(i, m), 1.0 / base_real[k]),
              "invert_double values");
      }
    }
  }
  // multiply_double: elementwise product with a real factor field.
  {
    FieldT<RealD> sf = make_real_field(base_real);
    std::vector<RealD> factors(base_real.size());
    for (std::size_t k = 0; k < factors.size(); ++k) {
      factors[k] = (RealD)(0.5 + 0.25 * (RealD)(k % 5));
    }
    FieldT<RealD> factor = make_real_field(factors);
    Field sf_h = Field::from_typed(sf);
    Field factor_h = Field::from_typed(factor);
    multiply_double(sf_h, factor_h);
    FieldT<RealD> out = sf_h.as_typed<RealD>();
    to_cpu(out);
    for (Long i = 0; i < nl; ++i) {
      for (Int m = 0; m < mult; ++m) {
        const std::size_t k = (std::size_t)(i * mult + m);
        check(close_real(out.get_elem(i, m), base_real[k] * factors[k]),
              "multiply_double values");
      }
    }
  }
}

void test_collective_staging(const Geometry& geo)
{
  (void)geo;
  const Long n = 3;
  const RealD n_node = (RealD)get_num_node();
  const MemType types[] = {MemType::Cpu, MemType::Acc, MemType::Both};
  for (const MemType mt : types) {
    vector<ComplexD> base(n, MemType::Cpu);
    for (Long i = 0; i < n; ++i) {
      base[i] = ComplexD((RealD)(1 + 2 * i), (RealD)(3 - i));
    }
    // glb_sum_in_place stages Acc/Both through owned Cpu storage and must
    // preserve the container's memory type.
    vector<ComplexD> v(n, MemType::Cpu);
    for (Long i = 0; i < n; ++i) {
      v[i] = base[i];
    }
    v.set_mem_type(mt);
    glb_sum_in_place(v);
    check(v.get_mem_type() == mt,
          std::string("glb_sum_in_place preserves ") + show(mt));
    v.set_mem_type(MemType::Cpu);
    for (Long i = 0; i < n; ++i) {
      const ComplexD expected = base[i] * n_node;
      if (not close_real(v[i].real(), expected.real()) or
          not close_real(v[i].imag(), expected.imag())) {
        check(false, std::string("glb_sum_in_place values for ") + show(mt));
        break;
      }
    }
    // bcast stages the same way and preserves the type and values.
    vector<ComplexD> b(n, MemType::Cpu);
    for (Long i = 0; i < n; ++i) {
      b[i] = base[i];
    }
    b.set_mem_type(mt);
    bcast(b, 0);
    check(b.get_mem_type() == mt, std::string("bcast preserves ") + show(mt));
    b.set_mem_type(MemType::Cpu);
    for (Long i = 0; i < n; ++i) {
      if (not close_real(b[i].real(), base[i].real()) or
          not close_real(b[i].imag(), base[i].imag())) {
        check(false, std::string("bcast values for ") + show(mt));
        break;
      }
    }
  }
}

void test_selected_points_global_gather(const Geometry& geo)
{
  const Coordinate total_site = geo.total_site();
  std::vector<Coordinate> xgs;
  xgs.push_back(Coordinate(0, 0, 0, 0));
  xgs.push_back(Coordinate(1, 2, 3, 0));
  xgs.push_back(Coordinate(2, 1, 0, 1));
  FieldT<ComplexD> f;
  f.init(geo, 2);
  check(f.get_mem_type() == MemType::Cpu, "gather source field is Cpu");
  set_zero(f);
  for (Long index = 0; index < geo.local_volume(); ++index) {
    for (Int m = 0; m < f.multiplicity; ++m) {
      f.get_elem(index, m) =
          ComplexD(1.0 + 0.01 * (RealD)(index * 2 + m),
                   2.0 + 0.01 * (RealD)((index % 7) * 2 + m));
    }
  }
  for (const PointsDistType pdt :
       {PointsDistType::Global, PointsDistType::Local}) {
    PointsSelection psel;
    psel.init(total_site, xgs);
    psel.points_dist_type = pdt;
    SelectedPointsT<ComplexD> sp;
    sp.set_mem_type(MemType::Both);
    sp.init(psel, 2);
    set_zero(sp);
    set_selected_points(sp, f, psel);
    HostFieldRead<SelectedPointsT<ComplexD>> sp_read(sp);
    for (Long idx = 0; idx < (Long)psel.size(); ++idx) {
      const Coordinate xl = geo.coordinate_l_from_g(psel[idx]);
      check(geo.is_local(xl), "gather point is local");
      const ConstVector<ComplexD> fv = f.get_elems_const(xl);
      for (Int m = 0; m < sp.multiplicity; ++m) {
        const ComplexD actual = sp_read.get().get_elem(idx, m);
        if (not close_real(actual.real(), fv[m].real()) or
            not close_real(actual.imag(), fv[m].imag())) {
          check(false, std::string("Both ") + show(pdt) +
                           " gather preserves Both output values");
          break;
        }
      }
    }
  }
  PointsSelection psel;
  psel.init(total_site, xgs);
  SelectedPointsT<ComplexD> sp_m;
  sp_m.set_mem_type(MemType::Both);
  sp_m.init(psel, 1);
  set_zero(sp_m);
  set_selected_points(sp_m, f, psel, 1);
  HostFieldRead<SelectedPointsT<ComplexD>> sp_m_read(sp_m);
  for (Long idx = 0; idx < (Long)psel.size(); ++idx) {
    const Coordinate xl = geo.coordinate_l_from_g(psel[idx]);
    check(geo.is_local(xl), "m-gather point is local");
    const ComplexD actual = sp_m_read.get().get_elem(idx, 0);
    const ComplexD expected = f.get_elem(xl, 1);
    if (not close_real(actual.real(), expected.real()) or
        not close_real(actual.imag(), expected.imag())) {
      check(false, "Both Global m-gather preserves Both output values");
      break;
    }
  }
}

}  // namespace

int main(int argc, char* argv[])
{
  begin(&argc, &argv, Coordinate(1, 1, 1, 1));
  Geometry geo;
  geo.init(Coordinate(4, 4, 4, 4));
  test_defaults_and_selection_metadata(geo);
  test_constant_boxes();
  test_latdata_host_only_cpu();
  test_cheap_copies_and_view_guard(geo);
  test_host_only_compute_preserves_type(geo);
  test_field_double_wrappers(geo);
  test_collective_staging(geo);
  test_selected_points_global_gather(geo);
  const bool ok = n_failures == 0;
  if (ok) {
    std::cout << "CHECK: memory policy C++ contract passed" << std::endl;
  } else {
    std::cerr << "memory-policy C++ contract failures: " << n_failures
              << std::endl;
  }
  end();
  return ok ? 0 : 1;
}
