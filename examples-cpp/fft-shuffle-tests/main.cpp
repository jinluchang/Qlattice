#include <qlat/field-fft.h>
#include <qlat/field-ops.h>
#include <qlat/qlat.h>
#include <qlat/selected-shuffle.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

using namespace qlat;

namespace
{
int n_failures = 0;

void check(bool cond, const std::string& msg)
{
  if (not cond) {
    ++n_failures;
    std::cerr << "FAIL: " << msg << std::endl;
  }
}

void note(const std::string& msg) { std::cout << "NOTE: " << msg << std::endl; }

std::string show_exc(const std::exception& e)
{
  return std::string(typeid(e).name()) + ": " + e.what();
}

template <typename F>
bool expect_invalid(const std::string& label, F&& f)
{
  try {
    f();
  } catch (const std::invalid_argument& e) {
    if (std::string(e.what()).rfind("ValueError", 0) != 0) {
      check(false,
            label + " invalid_argument lacks ValueError tag: " + e.what());
    }
    return true;
  } catch (const std::exception& e) {
    check(false, label + " wrong exception: " + show_exc(e));
    return false;
  }
  check(false, label + " did not throw");
  return false;
}

template <typename M>
RealD diff_qnorm(FieldT<M> a, FieldT<M> b)
{
  // Host-side comparison.  FieldT copies share the payload slot, so the
  // conversion below also updates a shared Acc slot (compute outputs are Acc
  // on CUDA/HIP builds); a no-op for Cpu.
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
void test_erased_split_merge_type(const std::string& label, const Geometry& geo,
                                  const Geometry& geo2)
{
  FieldT<M> f0;
  f0.init_zero(geo, 4);
  Field fh = Field::from_typed(f0);
  check(fh.is_initialized(), label + " source initialized");
  check(fh.get_multiplicity() == 4, label + " source mult");
  std::vector<Field> fs(2);
  split_fields(fs, fh);
  for (Int i = 0; i < 2; ++i) {
    check(fs[i].is_initialized(), label + " split output initialized");
    check(fs[i].elem_type == fh.elem_type, label + " split elem_type");
    check(fs[i].get_multiplicity() == 2, label + " split mult");
    check(fs[i].get_total_site() == fh.get_total_site(),
          label + " split total_site");
  }
  Field bad = Field::from_typed(FieldT<M>());
  {
    FieldT<M> tmp;
    tmp.init_zero(geo2, 7);
    bad = Field::from_typed(tmp);
  }
  merge_fields(bad, fs);
  check(bad.is_initialized(), label + " merge output initialized");
  check(bad.elem_type == fh.elem_type, label + " merge elem_type");
  check(bad.get_multiplicity() == 4, label + " merge mult");
  check(bad.get_total_site() == fh.get_total_site(),
        label + " merge overwritten geometry");
}

void test_erased_split_merge(const Geometry& geo, const Geometry& geo2)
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
  // Value mapping on ComplexD.
  FieldT<ComplexD> f;
  f.init(geo, 4);
  for (Long idx = 0; idx < geo.local_volume(); ++idx) {
    for (Int m = 0; m < 4; ++m) {
      f.get_elem(idx, m) = ComplexD(idx + 1000 * m + 1, -idx - 7 * m);
    }
  }
  Field fh = Field::from_typed(f);
  std::vector<Field> fs(2);
  split_fields(fs, fh);
  for (Int i = 0; i < 2; ++i) {
    const FieldT<ComplexD>& out = fs[i].as_typed<ComplexD>();
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < 2; ++m) {
        check(out.get_elem(idx, m) == f.get_elem(idx, m + i * 2),
              "split ComplexD mapping");
      }
    }
  }
  {
    FieldT<ComplexD> out_bad;
    out_bad.init_zero(geo2, 7);
    Field out_h = Field::from_typed(out_bad);
    merge_fields(out_h, fs);
    check(out_h.get_multiplicity() == 4, "merge ComplexD output mult");
    const FieldT<ComplexD>& out_t = out_h.as_typed<ComplexD>();
    check(diff_qnorm(out_t, f) < 1e-30, "merge ComplexD values");
  }
  //
  // merge_fields_ms mapping/duplicates + output overwrite.
  FieldT<ComplexD> f0, f1;
  f0.init(geo, 2);
  f1.init(geo, 1);
  for (Long idx = 0; idx < geo.local_volume(); ++idx) {
    for (Int m = 0; m < 2; ++m)
      f0.get_elem(idx, m) = ComplexD(idx + 100 * m, 3);
    f1.get_elem(idx, 0) = ComplexD(-idx - 5, 11);
  }
  Field mf = Field::from_typed(FieldT<ComplexD>());
  {
    FieldT<ComplexD> tmp;
    tmp.init_zero(geo, 9);
    mf = Field::from_typed(tmp);
  }
  std::vector<Field> parts{Field::from_typed(f0), Field::from_typed(f1),
                           Field::from_typed(f0), Field::from_typed(f1)};
  std::vector<Int> mvec{1, 0, 0, 0};
  FieldT<ComplexD> f0_orig = f0;
  FieldT<ComplexD> f1_orig = f1;
  merge_fields_ms(mf, parts, mvec);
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
  check(diff_qnorm(f0, f0_orig) == 0, "merge_ms f0 input unchanged");
  check(diff_qnorm(f1, f1_orig) == 0, "merge_ms f1 input unchanged");
  note("erased split/merge runtime mapping and overwrite exercised");
  //
  // Error cases.
  {
    std::vector<Field> empty;
    expect_invalid("split empty vec", [&]() { split_fields(empty, fh); });
  }
  {
    FieldT<ComplexD> uninit;
    Field h = Field::from_typed(uninit);
    std::vector<Field> out(1);
    expect_invalid("split uninitialized", [&]() { split_fields(out, h); });
  }
  {
    FieldT<ComplexD> f3;
    f3.init_zero(geo, 3);
    Field h = Field::from_typed(f3);
    std::vector<Field> out(2);
    expect_invalid("split nf not divide mult", [&]() { split_fields(out, h); });
  }
  {
    std::vector<Field> empty;
    Field out = fh;
    expect_invalid("merge empty", [&]() { merge_fields(out, empty); });
  }
  {
    FieldT<ComplexD> fgeo2;
    fgeo2.init_zero(geo2, 4);
    std::vector<Field> parts2{Field::from_typed(f0), Field::from_typed(fgeo2)};
    Field out = fh;
    expect_invalid("merge geom mismatch", [&]() { merge_fields(out, parts2); });
  }
  {
    FieldT<ComplexD> f3;
    f3.init_zero(geo, 3);
    std::vector<Field> parts2{Field::from_typed(f0), Field::from_typed(f3)};
    Field out = fh;
    expect_invalid("merge multiplicity mismatch",
                   [&]() { merge_fields(out, parts2); });
  }
  {
    FieldT<ComplexD> uninit;
    std::vector<Field> parts2{Field::from_typed(f0), Field::from_typed(uninit)};
    Field out = fh;
    expect_invalid("merge uninitialized input",
                   [&]() { merge_fields(out, parts2); });
  }
  {
    Field out = fh;
    expect_invalid("merge_ms empty",
                   [&]() { merge_fields_ms(out, std::vector<Field>{}, {}); });
  }
  {
    Field out = fh;
    std::vector<Field> parts2{Field::from_typed(f0)};
    std::vector<Int> mv{1, 2};
    expect_invalid("merge_ms mvec size mismatch",
                   [&]() { merge_fields_ms(out, parts2, mv); });
  }
  {
    Field out = fh;
    std::vector<Field> parts2{Field::from_typed(f0)};
    std::vector<Int> mv{2};
    expect_invalid("merge_ms index out of range",
                   [&]() { merge_fields_ms(out, parts2, mv); });
  }
  {
    Field out = fh;
    std::vector<Field> parts2{Field::from_typed(f0)};
    std::vector<Int> mv{-1};
    expect_invalid("merge_ms negative index",
                   [&]() { merge_fields_ms(out, parts2, mv); });
  }
  {
    FieldT<ComplexD> fgeo2;
    fgeo2.init_zero(geo2, 1);
    std::vector<Field> parts2{Field::from_typed(f0), Field::from_typed(fgeo2)};
    Field out = fh;
    expect_invalid("merge_ms geom mismatch",
                   [&]() { merge_fields_ms(out, parts2, {0, 0}); });
  }
  //
  // Representative erased type matrix.
  test_erased_split_merge_type<ComplexD>("ComplexD", geo, geo2);
  test_erased_split_merge_type<ComplexF>("ComplexF", geo, geo2);
  test_erased_split_merge_type<RealD>("RealD", geo, geo2);
  test_erased_split_merge_type<RealF>("RealF", geo, geo2);
  test_erased_split_merge_type<ColorMatrix>("ColorMatrix", geo, geo2);
  test_erased_split_merge_type<ColorMatrixF>("ColorMatrixF", geo, geo2);
  test_erased_split_merge_type<WilsonMatrix>("WilsonMatrix", geo, geo2);
  test_erased_split_merge_type<WilsonMatrixF>("WilsonMatrixF", geo, geo2);
  test_erased_split_merge_type<Long>("Long", geo, geo2);
  test_erased_split_merge_type<Int>("Int", geo, geo2);
  test_erased_split_merge_type<Char>("Char", geo, geo2);
  test_erased_split_merge_type<Coordinate>("Coordinate", geo, geo2);
  test_erased_split_merge_type<CoordinateD>("CoordinateD", geo, geo2);
  test_erased_split_merge_type<AdjointColorMatrix>("AdjointColorMatrix", geo,
                                                   geo2);
  test_erased_split_merge_type<AdjointColorMatrixF>("AdjointColorMatrixF", geo,
                                                    geo2);
  note("erased split/merge representative type matrix done");
}

void test_erased_fft(const Geometry& geo, const Geometry& geo2)
{
  auto make_complex = [&](Int mult, const std::string& tag) {
    FieldT<ComplexD> f;
    f.init(geo, mult);
    RngState rs("cpp-probe-" + tag);
    set_g_rand(f, rs);
    return f;
  };
  // ComplexD forward/back normalized roundtrip.
  {
    FieldT<ComplexD> f = make_complex(3, "cd");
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
    FieldT<ComplexD>& out = vec[0].as_typed<ComplexD>();
    check(diff_qnorm(out, f_orig) < 1e-9, "FFT ComplexD normalized roundtrip");
  }
  // RealD expansion to ComplexD, same multiplicity, roundtrip real part.
  {
    FieldT<RealD> fr;
    fr.init(geo, 3);
    RngState rs_real("cpp-probe-reald");
    set_g_rand(fr, rs_real);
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
    // Host reads of the compute output and the RealD input (converted in
    // place to Acc on CUDA/HIP builds) need the Cpu side.
    vec[0].as_typed<ComplexD>().set_mem_type(MemType::Cpu);
    fr.set_mem_type(MemType::Cpu);
    const FieldT<ComplexD>& out = vec[0].as_typed<ComplexD>();
    for (Long idx = 0; idx < geo.local_volume(); ++idx) {
      for (Int m = 0; m < 3; ++m) {
        ComplexD v = out.get_elem(idx, m);
        check(std::abs(v.real() - fr.get_elem(idx, m)) < 1e-9,
              "FFT RealD roundtrip real part");
        check(std::abs(v.imag()) < 1e-9, "FFT RealD roundtrip imag");
      }
    }
  }
  // ColorMatrix roundtrip preserves composite dtype/multiplicity.
  {
    FieldT<ColorMatrix> fc;
    fc.init(geo, 1);
    RngState rs_cm("cpp-probe-cm");
    set_g_rand(fc, rs_cm);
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
    FieldT<ColorMatrix>& out = vec[0].as_typed<ColorMatrix>();
    check(diff_qnorm(out, fc_orig) < 1e-9,
          "FFT ColorMatrix normalized roundtrip");
  }
  // Mixed multiplicity batch supported.
  {
    FieldT<ComplexD> fa = make_complex(1, "mix1");
    FieldT<ComplexD> fb = make_complex(3, "mix3");
    FieldT<ComplexD> fa_orig = fa;
    FieldT<ComplexD> fb_orig = fb;
    std::vector<Field> vec{Field::from_typed(fa), Field::from_typed(fb)};
    std::vector<Int> dirs{0, 1, 2, 3};
    std::vector<bool> fwd{true, true, true, true};
    fft_complex_fields(vec, dirs, fwd, true);
    check(vec[0].get_multiplicity() == 1, "FFT mixed mult output 0 mult");
    check(vec[1].get_multiplicity() == 3, "FFT mixed mult output 1 mult");
    std::vector<bool> bwd{false, false, false, false};
    fft_complex_fields(vec, dirs, bwd, true);
    check(diff_qnorm(vec[0].as_typed<ComplexD>(), fa_orig) < 1e-9,
          "FFT mixed mult roundtrip 0");
    check(diff_qnorm(vec[1].as_typed<ComplexD>(), fb_orig) < 1e-9,
          "FFT mixed mult roundtrip 1");
  }
  // Unsupported element types.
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
  // Mixed dtype and mixed geometry.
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
  note("erased FFT direct contract exercised");
}

void test_plan_builder_and_char_shuffle(const Geometry& geo)
{
  const Int P = get_num_node();
  const Int rank = get_id_node();
  const Coordinate total_site = geo.total_site();
  const Long local_volume = geo.local_volume();
  const Long total_volume = volume(total_site);
  const Int mult_char = 16;  // ComplexD unit payload bytes per site.
  const std::vector<Long> u_list{1, 2, 3, 4, 5, 7};
  for (Long U : u_list) {
    std::vector<Int> owner(U);
    std::vector<Int> n_recv_slots(P, 0);
    for (Long u = 0; u < U; ++u) {
      owner[u] = (Int)(u % P);
      n_recv_slots[owner[u]] += 1;
    }
    SelectedShufflePlan ssp;
    ssp.init();
    set_selected_shuffle_plan_fft_fields(ssp, geo, U, owner, n_recv_slots);
    check(ssp.num_selected_points_send == U, "plan send count");
    check(ssp.num_selected_points_recv == (Long)n_recv_slots[rank],
          "plan recv count");
    check((Long)ssp.n_points_selected_points_send.size() == U,
          "plan n_points_send size");
    for (Long i = 0; i < U; ++i) {
      check(ssp.n_points_selected_points_send[i] == local_volume,
            "plan n_points_send value");
    }
    check((Long)ssp.n_points_selected_points_recv.size() ==
              (Long)n_recv_slots[rank],
          "plan n_points_recv size");
    for (Long i = 0; i < (Long)ssp.n_points_selected_points_recv.size(); ++i) {
      check(ssp.n_points_selected_points_recv[i] == total_volume,
            "plan n_points_recv value");
    }
    check(ssp.total_count_local == (Long)n_recv_slots[rank] * local_volume,
          "plan total_count_local");
    check(ssp.total_count_send == (U - (Long)n_recv_slots[rank]) * local_volume,
          "plan total_count_send");
    check(ssp.total_count_recv ==
              (Long)n_recv_slots[rank] * (total_volume - local_volume),
          "plan total_count_recv");
    check((Long)ssp.size_node_send.size() == U, "plan size_node_send size");
    for (Long i = 0; i < U; ++i) {
      check(ssp.size_node_send[i] == geo.geon.size_node, "plan size_node_send");
      check(ssp.coor_node_send[i] == geo.geon.coor_node, "plan coor_node_send");
    }
    check((Long)ssp.size_node_recv.size() == (Long)n_recv_slots[rank],
          "plan size_node_recv size");
    for (Long i = 0; i < (Long)ssp.size_node_recv.size(); ++i) {
      check(ssp.size_node_recv[i] == Coordinate(1, 1, 1, 1),
            "plan size_node_recv full");
      check(ssp.coor_node_recv[i] == Coordinate(0, 0, 0, 0),
            "plan coor_node_recv full");
    }
    check(ssp.total_site == total_site, "plan total_site");
    if (n_recv_slots[rank] == 0) {
      check(ssp.n_points_selected_points_recv.size() == 0,
            "idle rank recv points empty");
      check(ssp.size_node_recv.size() == 0, "idle rank recv size_node empty");
      check(ssp.coor_node_recv.size() == 0, "idle rank recv coor_node empty");
      for (Long i = 0; i < (Long)ssp.recvcounts.size(); ++i) {
        check(ssp.recvcounts[i] == 0, "idle rank recvcounts zero");
      }
      for (Long i = 0; i < (Long)ssp.rdispls.size(); ++i) {
        check(ssp.rdispls[i] == 0, "idle rank rdispls zero");
      }
    }
    // Build local send units with values keyed by (u, global_index, byte).
    std::vector<SelectedPointsT<Char>> sp0_vec(U);
    for (Long u = 0; u < U; ++u) {
      sp0_vec[u].init(local_volume, mult_char, PointsDistType::Full);
      for (Long li = 0; li < local_volume; ++li) {
        const Coordinate xl = geo.coordinate_from_index(li);
        const Coordinate xg = geo.coordinate_g_from_l(xl);
        const Long gi = index_from_coordinate(xg, total_site);
        Vector<Char> v = sp0_vec[u].get_elems(li);
        for (Int j = 0; j < mult_char; ++j) {
          v[j] = (Char)((u * 37 + gi * 13 + j * 7 + 11) % 97);
        }
      }
    }
    std::vector<SelectedPointsT<Char>> recv_vec;
    shuffle_selected_points_char(recv_vec, sp0_vec, ssp);
    check((Long)recv_vec.size() == (Long)n_recv_slots[rank],
          "char forward recv vector size");
    {
      Int slot = 0;
      for (Long u = 0; u < U; ++u) {
        if (owner[u] != rank) {
          continue;
        }
        check(recv_vec[slot].n_points == total_volume,
              "char forward recv n_points");
        check(recv_vec[slot].multiplicity == mult_char,
              "char forward recv mult");
        check(recv_vec[slot].points_dist_type == PointsDistType::Full,
              "char forward recv dist type");
        for (Long gi = 0; gi < total_volume; ++gi) {
          Vector<Char> v = recv_vec[slot].get_elems(gi);
          for (Int j = 0; j < mult_char; ++j) {
            const Char expected = (Char)((u * 37 + gi * 13 + j * 7 + 11) % 97);
            if (v[j] != expected) {
              check(false, "char forward complete-field bytes (u=" +
                               std::to_string(u) + " gi=" + std::to_string(gi) +
                               " j=" + std::to_string(j) + ")");
              break;
            }
          }
        }
        ++slot;
      }
      check(slot == n_recv_slots[rank], "char forward slot count");
    }
    std::vector<SelectedPointsT<Char>> back_vec;
    shuffle_selected_points_back_char(back_vec, recv_vec, ssp);
    check((Long)back_vec.size() == U, "char reverse send vector size");
    for (Long u = 0; u < U; ++u) {
      check(back_vec[u].n_points == local_volume, "char reverse n_points");
      check(back_vec[u].multiplicity == mult_char, "char reverse mult");
      check(back_vec[u].points_dist_type == PointsDistType::Full,
            "char reverse dist type");
      for (Long li = 0; li < local_volume; ++li) {
        Vector<Char> a = back_vec[u].get_elems(li);
        for (Int j = 0; j < mult_char; ++j) {
          if (a[j] != sp0_vec[u].get_elems(li)[j]) {
            check(false, "char reverse bytes (u=" + std::to_string(u) +
                             " li=" + std::to_string(li) + ")");
            break;
          }
        }
      }
    }
  }
  note("plan builder counts + char gather/reverse U<P/U>P layouts exercised");
}

std::string mem_type_name(const MemType mt) { return show(mt); }

MemType expected_fft_output_mem_type(const std::vector<MemType>& raw)
// FFT is a GPU-kernel compute operation: CUDA/HIP builds make every output
// Acc (and convert inputs to Acc); CPU-only builds keep Cpu.
{
  (void)raw;
#ifdef QLAT_USE_ACC
  return MemType::Acc;
#else
  return MemType::Cpu;
#endif
}

MemType expected_fft_input_mem_type(const MemType raw)
// CUDA/HIP FFT converts Cpu inputs in place to Acc; Both stays Both (synced
// to Acc), Acc stays Acc, legacy Uvm stays Uvm (owned Acc working copy).
// CPU-only builds leave inputs unchanged.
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
// Cheap split/merge: Acc only for an Acc split source or all-Acc merge inputs;
// Cpu, Both, legacy Uvm/Comm and mixed inputs produce Cpu; CPU-only -> Cpu.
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

std::vector<MemType> allowed_mem_raw()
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
void set_mem_field(FieldT<M>& f, const MemType mt)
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
  set_mem_field(f, raw);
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
RealD diff_mem_qnorm(const FieldT<M>& a, const FieldT<M>& b)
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
RealD mem_tol()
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
void check_mem_output(FieldT<M> out, const FieldT<M>& baseline,
                      const MemType exp_mt, const std::string& label)
{
  const MemType got = out.get_mem_type();
  check(got == exp_mt, label + " output mem_type got " + mem_type_name(got) +
                           " expected " + mem_type_name(exp_mt));
  check(got != MemType::Uvm, label + " output mem_type is Uvm");
  const RealD tol = mem_tol<M>();
  if (got == MemType::Both) {
    const RealD d_host = diff_mem_qnorm(out, baseline);
    check(d_host <= tol,
          label + " Both host-side mismatch: " + std::to_string(d_host));
#ifdef QLAT_USE_ACC
    check(out.field.memory_view.get_p_acc() != nullptr,
          label + " Both output has no acc pointer");
    out.sync_to_cpu();
    const RealD d_acc = diff_mem_qnorm(out, baseline);
    check(d_acc <= tol,
          label + " Both acc-side mismatch: " + std::to_string(d_acc));
#endif
  } else if (got == MemType::Acc) {
    out.set_mem_type(MemType::Cpu);
    const RealD d = diff_mem_qnorm(out, baseline);
    check(d <= tol, label + " output mismatch: " + std::to_string(d));
  } else {
    const RealD d = diff_mem_qnorm(out, baseline);
    check(d <= tol, label + " output mismatch: " + std::to_string(d));
  }
}

template <typename M>
void check_mem_input(FieldT<M>& input, const FieldT<M>& expected,
                     const MemType expected_mt, const std::string& label)
{
  const MemType got = input.get_mem_type();
  check(got == expected_mt, label + " input mem_type changed: got " +
                                mem_type_name(got) + " expected " +
                                mem_type_name(expected_mt));
  const RealD tol = mem_tol<M>();
  if (got == MemType::Both) {
    const RealD d_host = diff_mem_qnorm(input, expected);
    check(d_host <= tol,
          label + " input Both host-side changed: " + std::to_string(d_host));
#ifdef QLAT_USE_ACC
    input.sync_to_cpu();
    const RealD d_acc = diff_mem_qnorm(input, expected);
    check(d_acc <= tol,
          label + " input Both acc-side changed: " + std::to_string(d_acc));
#endif
  } else if (got == MemType::Acc) {
    input.set_mem_type(MemType::Cpu);
    const RealD d = diff_mem_qnorm(input, expected);
    check(d <= tol, label + " input values changed: " + std::to_string(d));
  } else {
    const RealD d = diff_mem_qnorm(input, expected);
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
    // Host-readable baseline for the host-side comparisons.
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
  check_mem_output<OutM>(out, baseline, expected_fft_output_mem_type({raw}),
                         label);
  check_mem_input(input, expected_input, expected_fft_input_mem_type(raw),
                  label);
}

void test_mem_mixed(const Geometry& geo, const std::vector<MemType>& raws,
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
    check_mem_output<ComplexD>(out, baselines[i], exp_mt, ilabel);
    check_mem_input(inputs[i], expected_inputs[i],
                    expected_fft_input_mem_type(raws[i]), ilabel);
  }
}

void test_split_merge_mem(const Geometry& geo)
{
  Long seed = 100;
  for (const MemType raw : allowed_mem_raw()) {
    const std::string ilabel = "memory/split/" + mem_type_name(raw);
    FieldT<ComplexD> input = make_mem_field<ComplexD>(geo, 4, raw, seed);
    FieldT<ComplexD> expected_input =
        make_mem_field<ComplexD>(geo, 4, MemType::Cpu, seed);
    FieldT<ComplexD> base =
        make_mem_field<ComplexD>(geo, 4, MemType::Cpu, seed);
    std::vector<Field> base_parts(2);
    Field base_field = Field::from_typed(base);
    split_fields(base_parts, base_field);
    std::vector<Field> parts(2);
    Field input_field = Field::from_typed(input);
    split_fields(parts, input_field);
    const MemType exp_mt = expected_split_merge_output_mem_type({raw});
    for (Int i = 0; i < 2; ++i) {
      const std::string plabel = ilabel + "/" + std::to_string(i);
      FieldT<ComplexD> part = parts[i].as_typed<ComplexD>();
      check(part.multiplicity == 2, plabel + " part mult");
      FieldT<ComplexD> base_part = base_parts[i].as_typed<ComplexD>();
      check_mem_output<ComplexD>(part, base_part, exp_mt, plabel);
    }
    // Split is cheap data movement: input type/values unchanged.
    check_mem_input(input, expected_input, raw, ilabel);
    seed += 3;
  }
  std::vector<std::vector<MemType>> combos = {
      {MemType::Cpu, MemType::Cpu}, {MemType::Both, MemType::Both},
      {MemType::Uvm, MemType::Uvm}, {MemType::Cpu, MemType::Uvm},
#ifdef QLAT_USE_ACC
      {MemType::Acc, MemType::Acc}, {MemType::Cpu, MemType::Acc},
#endif
  };
  for (const std::vector<MemType>& raws : combos) {
    const std::string label =
        "memory/merge/" + mem_type_name(raws[0]) + "+" + mem_type_name(raws[1]);
    FieldT<ComplexD> base = make_mem_field<ComplexD>(geo, 4, MemType::Cpu, 200);
    std::vector<Field> base_parts(2);
    Field base_field = Field::from_typed(base);
    split_fields(base_parts, base_field);
    Field merged_ref_field;
    merge_fields(merged_ref_field, base_parts);
    FieldT<ComplexD> merged_ref = merged_ref_field.as_typed<ComplexD>();
    std::vector<Field> parts(2);
    std::vector<FieldT<ComplexD>> expected_parts;
    for (Int i = 0; i < 2; ++i) {
      base = make_mem_field<ComplexD>(geo, 4, MemType::Cpu, 200);
      std::vector<Field> tmp(2);
      Field tmpf = Field::from_typed(base);
      split_fields(tmp, tmpf);
      FieldT<ComplexD> part = tmp[i].as_typed<ComplexD>();
      expected_parts.push_back(deep_cpu_copy(part));
      set_mem_field(part, raws[i]);
      parts[i] = Field::from_typed(part);
    }
    Field out;
    merge_fields(out, parts);
    FieldT<ComplexD> got = out.as_typed<ComplexD>();
    check_mem_output<ComplexD>(
        got, merged_ref, expected_split_merge_output_mem_type(raws), label);
    for (Int i = 0; i < 2; ++i) {
      FieldT<ComplexD> part = parts[i].as_typed<ComplexD>();
      check_mem_input(part, expected_parts[i], raws[i],
                      label + "/src" + std::to_string(i));
    }
  }
}

void test_memory_policy(const Geometry& geo)
{
  const std::vector<MemType> raws = allowed_mem_raw();
  Long seed = 1;
  for (const MemType raw : raws) {
    const std::string base = "memory/" + mem_type_name(raw);
    test_fft_mem_case<ComplexD, ComplexD>(geo, base + "/ComplexD/full", raw,
                                          seed++, std::vector<Int>{0, 1, 2, 3},
                                          true);
    test_fft_mem_case<RealD, ComplexD>(geo, base + "/RealD/full", raw, seed++,
                                       std::vector<Int>{0, 1, 2, 3}, true);
    test_fft_mem_case<AdjointColorMatrix, ComplexD>(
        geo, base + "/Adjoint/full", raw, seed++, std::vector<Int>{0, 2, 3},
        true);
    test_fft_mem_case<ComplexD, ComplexD>(geo, base + "/ComplexD/empty", raw,
                                          seed++, {}, false);
    test_fft_mem_case<AdjointColorMatrix, ComplexD>(
        geo, base + "/Adjoint/empty", raw, seed++, {}, false);
  }
  std::vector<std::vector<MemType>> mixed_combos = {
      {MemType::Cpu, MemType::Cpu},
      {MemType::Uvm, MemType::Uvm},
      {MemType::Cpu, MemType::Uvm},
      {MemType::Both, MemType::Both},
  };
#ifdef QLAT_USE_ACC
  mixed_combos.push_back({MemType::Acc, MemType::Acc});
  mixed_combos.push_back({MemType::Cpu, MemType::Acc});
#endif
  for (const std::vector<MemType>& combo : mixed_combos) {
    test_mem_mixed(geo, combo,
                   "memory/mixed/" + mem_type_name(combo[0]) + "+" +
                       mem_type_name(combo[1]));
  }
  test_split_merge_mem(geo);
}

}  // namespace

int main(int argc, char* argv[])
{
  begin(&argc, &argv, std::vector<Coordinate>{Coordinate(1, 1, 1, 4)});
  const Coordinate total_site(4, 4, 4, 8);
  Geometry geo;
  geo.init(total_site);
  const Coordinate total_site2(4, 4, 4, 4);
  Geometry geo2;
  geo2.init(total_site2);
  test_erased_split_merge(geo, geo2);
  test_erased_fft(geo, geo2);
  test_plan_builder_and_char_shuffle(geo);
  test_memory_policy(geo);
  const Long total_failures = f_glb_sum((Long)n_failures);
  if (get_id_node() == 0) {
    if (total_failures == 0) {
      std::cout << "CHECK: erased Field split/merge: passed" << std::endl;
      std::cout << "CHECK: erased Field FFT types and errors: passed"
                << std::endl;
      std::cout << "CHECK: full-field SelectedShufflePlan gather/reverse: "
                   "passed (U<P included)"
                << std::endl;
      std::cout << "CHECK: finished successfully." << std::endl;
    } else {
      std::cerr << "fft-shuffle-tests failures: " << total_failures
                << std::endl;
    }
  }
  end();
  return total_failures == 0 ? 0 : 1;
}
