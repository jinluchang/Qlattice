#include <qlat-utils/sha256.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "qlat-setup.h"

namespace qlat
{  //

inline void demo_c()
{
  const Long n_tsep = 4;
  const Long n_op = 2;
  LatDataT<ComplexD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, n_tsep - 1));
  ld.info.push_back(lat_dim_number("op", 0, n_op - 1));
  ld.info.push_back(lat_dim_string("type", make_array<std::string>("a", "b")));
  lat_data_alloc(ld);
  set_zero(ld);
  for (int i = 0; i < n_tsep; ++i) {
    for (int j = 0; j < n_op; ++j) {
      Vector<ComplexD> v = lat_data_get(ld, make_array<Long>(i, j));
      v[0] = (ComplexD)i + ii * (ComplexD)j;
      v[1] = (ComplexD)j + ii * (ComplexD)i;
    }
  }
  const LatData any = LatData::from_typed(ld);
  any.save_node("results-data-c.lat");
  LatData any1;
  any1.load_node("results-data-c.lat");
  const LatDataT<ComplexD>& view = any1.as_typed<ComplexD>();
  displayln_info(show(view));
}

inline void demo_r()
{
  const Long n_tsep = 4;
  const Long n_op = 2;
  LatDataT<RealD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, n_tsep - 1));
  ld.info.push_back(lat_dim_number("op", 0, n_op - 1));
  ld.info.push_back(lat_dim_string("type", make_array<std::string>("a", "b")));
  lat_data_alloc(ld);
  set_zero(ld);
  for (int i = 0; i < n_tsep; ++i) {
    for (int j = 0; j < n_op; ++j) {
      Vector<RealD> v = lat_data_get(ld, make_array<Long>(i, j));
      v[0] = i;
      v[1] = j;
    }
  }
  const LatData any = LatData::from_typed(ld);
  any.save_node("results-data-r.lat");
  LatData any1;
  any1.load_node("results-data-r.lat");
  const LatDataT<RealD>& view = any1.as_typed<RealD>();
  displayln_info(show(view));
}

namespace
{  //

static const std::string PROBE_GOLDEN_D = std::string(
    "#!/usr/bin/env lat-io-glimpse\ndata_size\n16\nndim: 1\n\"re-im\"[2]: "
    "\"re\" \"im\"\ncrc32: "
    "ECBB4B55\nEND_"
    "HEADER\n\000\000\000\000\000\000\000\000\000\000\000\000\000\000\000\000",
    116);
static const char* const PROBE_GOLDEN_D_SHA =
    "16b33e2a4e1ace6ffcd1506132f58dbea0d133b1873421e98469314b94667269";
static const std::string PROBE_GOLDEN_S = std::string(
    "#!/usr/bin/env lat-io-int-glimpse\ndata_size\n4\nndim: 0\ncrc32: "
    "2144DF1C\nEND_HEADER\n\000\000\000\000",
    85);
static const char* const PROBE_GOLDEN_S_SHA =
    "4e50deec5af45254b106e2935ac70e5b548820308fdbd3fdae41ed21679f8be4";
static const std::string PROBE_GOLDEN_E = std::string(
    "#!/usr/bin/env lat-io-glimpse\ndata_size\n0\nndim: 1\n\"t\"[0]:\ncrc32: "
    "00000000\nEND_HEADER\n",
    85);
static const char* const PROBE_GOLDEN_E_SHA =
    "af1243a42f87a1169aed3935d7aad2bad54b604c7ea3936612970e0ea72917f6";
static const std::string PROBE_GOLDEN_R1 = std::string(
    "#!/usr/bin/env lat-io-int-glimpse\ndata_size\n8\nndim: 1\n\"t\"[2]: "
    "\"t0\" \"t1\"\ncrc32: "
    "CF8F9871\nEND_HEADER\n\001\000\000\000\376\377\377\377",
    107);
static const char* const PROBE_GOLDEN_R1_SHA =
    "5b6fe9550ff05a0d714b37512442bbf9a87f51acb1381724a85f10db6c786d17";
static const std::string PROBE_GOLDEN_R2 = std::string(
    "#!/usr/bin/env lat-io-real-f-glimpse\ndata_size\n16\nndim: "
    "2\n\"t\"[2]:\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
    "3A41A4C6\nEND_HEADER\n\000\000\200?\000\000\000@\000\000@"
    "\300\000\000\200@",
    131);
static const char* const PROBE_GOLDEN_R2_SHA =
    "1ea491867e13ae9104da57f34724c04e6650a0a814efe39623a68c2232c5a659";

static const char* const PROBE_OLD_WRITER_NAMES[] = {
    "real_d-default-scalar-real.lat",
    "real_f-default-scalar-real.lat",
    "int-default-scalar-real.lat",
    "long-default-scalar-real.lat",
    "real_d-scalar-complex.lat",
    "real_f-scalar-complex.lat",
    "int-regular-labels.lat",
    "real_d-regular-complex-labels.lat",
    "real_d-empty-0-complex.lat",
    "meta-re-im-middle-complex.lat",
    "meta-re-im-trailing-exact-complex.lat",
    "meta-tilde-name-complex.lat",
    "meta-unicode-name-labels.lat",
};

static const std::string PROBE_OLD_WRITER_BYTES[] = {
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n8\nndim: 0\ncrc32: "
                "6522DF69\nEND_HEADER\n\000\000\000\000\000\000\000\000",
                85),
    std::string("#!/usr/bin/env lat-io-real-f-glimpse\ndata_size\n4\nndim: "
                "0\ncrc32: 2144DF1C\nEND_HEADER\n\000\000\000\000",
                88),
    std::string("#!/usr/bin/env lat-io-int-glimpse\ndata_size\n4\nndim: "
                "0\ncrc32: 2144DF1C\nEND_HEADER\n\000\000\000\000",
                85),
    std::string(
        "#!/usr/bin/env lat-io-long-glimpse\ndata_size\n8\nndim: 0\ncrc32: "
        "6522DF69\nEND_HEADER\n\000\000\000\000\000\000\000\000",
        90),
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n16\nndim: "
                "1\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
                "E1A08F8F\nEND_HEADER\n\000\000\000\000\000\000\370?"
                "\000\000\000\000\000\000\004\300",
                116),
    std::string("#!/usr/bin/env lat-io-real-f-glimpse\ndata_size\n8\nndim: "
                "1\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
                "51AF07C2\nEND_HEADER\n\000\000\240?\000\000 \300",
                114),
    std::string("#!/usr/bin/env lat-io-int-glimpse\ndata_size\n12\nndim: "
                "1\n\"t\"[3]: \"a\" \"b\" \"c\"\ncrc32: "
                "A4B205E6\nEND_"
                "HEADER\n\001\000\000\000\376\377\377\377\003\000\000\000",
                114),
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n64\nndim: "
                "3\n\"t\"[2]: \"t0\" \"t1\"\n\"x\"[2]: \"x0\" "
                "\"x1\"\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
                "87C43217\nEND_HEADER\n\000\000\000\000\000\000\360?"
                "\000\000\000\000\000\000\000@"
                "\000\000\000\000\000\000\010\300\000\000\000\000\000\000\020@"
                "\000\000\000\000\000\000\024@"
                "\000\000\000\000\000\000\030\300\000\000\000\000\000\000\034@"
                "\000\000\000\000\000\000 @",
                200),
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n0\nndim: "
                "2\n\"t\"[0]:\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
                "00000000\nEND_HEADER\n",
                107),
    std::string(
        "#!/usr/bin/env lat-io-glimpse\ndata_size\n64\nndim: 3\n\"re-im\"[2]: "
        "\"x\" \"y\"\n\"t\"[2]:\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
        "4C2D0200\nEND_HEADER\n\000\000\000\000\000\000\360?"
        "\000\000\000\000\000\000\000@\000\000\000\000\000\000\010@"
        "\000\000\000\000\000\000\020@"
        "\000\000\000\000\000\000\024\300\000\000\000\000\000\000\030@"
        "\000\000\000\000\000\000\034\300\000\000\000\000\000\000 @",
        192),
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n64\nndim: "
                "3\n\"t\"[2]:\n\"re-im\"[2]: \"re\" \"im\"\n\"re-im\"[2]: "
                "\"re\" \"im\"\ncrc32: "
                "4C2D0200\nEND_HEADER\n\000\000\000\000\000\000\360?"
                "\000\000\000\000\000\000\000@\000\000\000\000\000\000\010@"
                "\000\000\000\000\000\000\020@"
                "\000\000\000\000\000\000\024\300\000\000\000\000\000\000\030@"
                "\000\000\000\000\000\000\034\300\000\000\000\000\000\000 @",
                194),
    std::string(
        "#!/usr/bin/env lat-io-glimpse\ndata_size\n32\nndim: 2\n\"~foo\"[2]: "
        "\"a\" \"b\"\n\"re-im\"[2]: \"re\" \"im\"\ncrc32: "
        "759EEA48\nEND_HEADER\n\000\000\000\000\000\000\370?"
        "\000\000\000\000\000\000\340?"
        "\000\000\000\000\000\000\004\300\000\000\000\000\000\000\370\277",
        151),
    std::string("#!/usr/bin/env lat-io-glimpse\ndata_size\n16\nndim: "
                "1\n\"\317\204\"[2]: \"\316\261\" \"\316\262\"\ncrc32: "
                "8F5B1CE6\nEND_HEADER\n\000\000\000\000\000\000\320?"
                "\000\000\000\000\000\000\350\277",
                113),
};

static const size_t PROBE_OLD_WRITER_COUNT =
    sizeof(PROBE_OLD_WRITER_BYTES) / sizeof(PROBE_OLD_WRITER_BYTES[0]);

int probe_failures = 0;

inline void check_into(bool& ok, const bool condition, const std::string& what)
{
  if (not condition) {
    ok = false;
    probe_failures += 1;
    displayln_info("CHECK: probe failure: " + what);
  }
}

inline LatDim make_dim(const std::string& name, const Long size,
                       const std::vector<std::string>& labels = {})
{
  LatDim dim;
  dim.name = name;
  dim.size = size;
  dim.indices = labels;
  return dim;
}

inline bool same_info(const LatInfo& a, const LatInfo& b)
{
  if (a.size() != b.size()) {
    return false;
  }
  for (Long ii = 0; ii < (Long)a.size(); ++ii) {
    if (a[ii].name != b[ii].name or a[ii].size != b[ii].size or
        a[ii].indices != b[ii].indices) {
      return false;
    }
  }
  return true;
}

template <class F>
inline bool expect_invalid_kind(F f, const LatDataErrorKind kind)
{
  try {
    f();
  } catch (const LatDataInvalidArgument& e) {
    return e.kind() == kind;
  } catch (...) {
    return false;
  }
  return false;
}

template <class F>
inline bool expect_runtime_kind(F f, const LatDataErrorKind kind)
{
  try {
    f();
  } catch (const LatDataRuntimeError& e) {
    return e.kind() == kind;
  } catch (...) {
    return false;
  }
  return false;
}

inline std::uint32_t mpi_status_value(const LatDataMpiStatus status) noexcept
{
  return static_cast<std::uint32_t>(status);
}

template <class F>
inline bool expect_collective_status(F f, const std::uint32_t status,
                                     const LatDataErrorKind kind)
{
  try {
    f();
  } catch (const LatDataCollectiveError& e) {
    return e.status() == status and e.kind() == kind;
  } catch (...) {
    return false;
  }
  return false;
}

inline LatInfo make_probe_regular_info(const std::string& tag,
                                       const bool with_labels,
                                       const bool with_x)
{
  LatInfo info;
  std::vector<std::string> labels;
  if (with_labels) {
    labels.push_back(tag + "a");
    labels.push_back(tag + "b");
  }
  info.push_back(make_dim("t", 2, labels));
  if (with_x) {
    info.push_back(make_dim("x", 2));
  }
  return info;
}

inline LatInfo make_probe_empty_info()
{
  LatInfo info;
  info.push_back(make_dim("e", 0));
  return info;
}

inline LatData make_any_with_info(const DataType dtype, const LatInfo& info,
                                  const Long seed)
{
  std::uint64_t count = 1;
  for (Long ii = 0; ii < (Long)info.size(); ++ii) {
    count *= (std::uint64_t)info[ii].size;
  }
  switch (dtype) {
    case DataType::ComplexD: {
      LatDataT<ComplexD> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] = ComplexD((RealD)seed + 0.25 * (RealD)(Long)(2 * k),
                              (RealD)seed + 0.25 * (RealD)(Long)(2 * k + 1));
      }
      return LatData::from_typed(raw);
    }
    case DataType::RealD: {
      LatDataT<RealD> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] = (RealD)seed + 0.25 * (RealD)(Long)k;
      }
      return LatData::from_typed(raw);
    }
    case DataType::ComplexF: {
      LatDataT<ComplexF> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] =
            ComplexF((RealF)((RealD)seed + 0.25 * (RealD)(Long)(2 * k)),
                     (RealF)((RealD)seed + 0.25 * (RealD)(Long)(2 * k + 1)));
      }
      return LatData::from_typed(raw);
    }
    case DataType::RealF: {
      LatDataT<RealF> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] = (RealF)((RealD)seed + 0.25 * (RealD)(Long)k);
      }
      return LatData::from_typed(raw);
    }
    case DataType::Int: {
      LatDataT<Int> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] = (Int)(seed + (Long)k * 3);
      }
      return LatData::from_typed(raw);
    }
    case DataType::Long: {
      LatDataT<Long> raw;
      raw.info = info;
      raw.res.resize((std::size_t)count);
      for (std::size_t k = 0; k < raw.res.size(); ++k) {
        raw.res[k] = (Long)(seed + (Long)k * 3);
      }
      return LatData::from_typed(raw);
    }
  }
  return LatData();
}

inline LatData make_const_any(const DataType dtype, const LatInfo& info,
                              const RealD re, const RealD im, const Long ival)
{
  LatData result = make_any_with_info(dtype, info, 0);
  switch (dtype) {
    case DataType::ComplexD: {
      LatDataT<ComplexD>& view = result.as_typed<ComplexD>();
      for (auto& value : view.res) {
        value = ComplexD(re, im);
      }
      break;
    }
    case DataType::RealD: {
      LatDataT<RealD>& view = result.as_typed<RealD>();
      for (auto& value : view.res) {
        value = re;
      }
      break;
    }
    case DataType::ComplexF: {
      LatDataT<ComplexF>& view = result.as_typed<ComplexF>();
      for (auto& value : view.res) {
        value = ComplexF((RealF)re, (RealF)im);
      }
      break;
    }
    case DataType::RealF: {
      LatDataT<RealF>& view = result.as_typed<RealF>();
      for (auto& value : view.res) {
        value = (RealF)re;
      }
      break;
    }
    case DataType::Int: {
      LatDataT<Int>& view = result.as_typed<Int>();
      for (auto& value : view.res) {
        value = (Int)ival;
      }
      break;
    }
    case DataType::Long: {
      LatDataT<Long>& view = result.as_typed<Long>();
      for (auto& value : view.res) {
        value = ival;
      }
      break;
    }
  }
  return result;
}

inline bool same_any_full(const LatData& a, const LatData& b)
{
  return a.dtype() == b.dtype() and same_info(a.info(), b.info()) and
         latdata::encode_payload(a) == latdata::encode_payload(b);
}

inline void write_probe_lat(const std::string& path, const LatData& ld)
{
  if (get_id_node() == 0) {
    std::remove(path.c_str());
    ld.save_node(path);
  }
}

inline void write_probe_junk(const std::string& path)
{
  if (get_id_node() == 0) {
    std::remove(path.c_str());
    std::ofstream out(path, std::ios::binary);
    out << "not a .lat file\n";
    out.close();
  }
}

inline void write_probe_bytes(const std::string& path, const std::string& bytes)
{
  if (get_id_node() == 0) {
    std::remove(path.c_str());
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), (std::streamsize)bytes.size());
    out.close();
  }
}

inline void remove_probe_file(const std::string& path)
{
  if (get_id_node() == 0) {
    std::remove(path.c_str());
  }
}

inline void report_mpi_group(const bool local_ok, const char* label)
{
  Int failures = local_ok ? 0 : 1;
  glb_sum_val(failures);
  if (get_id_node() == 0) {
    displayln_info(ssprintf("CHECK: MPI %s: ok=%s", label,
                            failures == 0 ? "True" : "False"));
  }
}

inline std::string sha256_hex(const std::string& data)
{
  std::uint32_t hash[sha256::HashValues];
  sha256::computeHash(hash, data.data(), data.size());
  return sha256::showHash(hash);
}

inline std::string dtype_label(const DataType dtype)
{
  return latdata::dtype_name(dtype);
}

inline bool is_complex_dtype(const DataType dtype)
{
  return latdata::dtype_is_complex(dtype);
}

inline size_t element_bytes(const DataType dtype)
{
  switch (dtype) {
    case DataType::ComplexD:
    case DataType::RealD:
    case DataType::Long:
      return 8;
    case DataType::ComplexF:
    case DataType::RealF:
    case DataType::Int:
      return 4;
    default:
      return 0;
  }
}

inline bool file_exists(const std::string& path)
{
  std::ifstream in(path, std::ios::binary);
  return in.good();
}

inline LatData golden_D() { return LatData(); }

inline LatData golden_S() { return LatData(DataType::Int); }

inline LatData golden_E()
{
  LatDataT<RealD> raw;
  raw.info.clear();
  raw.res.clear();
  raw.info.push_back(make_dim("t", 0));
  return LatData::from_typed(raw);
}

inline LatData golden_R1()
{
  LatDataT<Int> raw;
  raw.info.clear();
  raw.res = {1, -2};
  raw.info.push_back(make_dim("t", 2, {"t0", "t1"}));
  return LatData::from_typed(raw);
}

inline LatData golden_R2()
{
  LatDataT<ComplexF> raw;
  raw.info.clear();
  raw.res = {ComplexF(1.0f, 2.0f), ComplexF(-3.0f, 4.0f)};
  raw.info.push_back(make_dim("t", 2));
  return LatData::from_typed(raw);
}

inline bool check_golden_case(const char* name, const char* expected_sha256,
                              const size_t expected_size,
                              const std::string& bytes, const LatData& expected,
                              bool& ok)
{
  const std::string digest = sha256_hex(bytes);
  const LatData built = expected;
  const std::string built_bytes = built.save_str();
  const bool save_equal = built_bytes == bytes;
  LatData loaded;
  std::string content = bytes;
  loaded.load_str(content);
  const bool dtype_equal = loaded.dtype() == expected.dtype();
  const bool info_equal = same_info(loaded.info(), expected.info());
  const bool payload_equal =
      latdata::encode_payload(loaded) == latdata::encode_payload(expected);
  const bool load_equal = dtype_equal and info_equal and payload_equal and
                          loaded.save_str() == bytes;
  check_into(ok, save_equal, std::string("golden save bytes ") + name);
  check_into(ok, dtype_equal, std::string("golden dtype ") + name);
  check_into(ok, info_equal, std::string("golden info ") + name);
  check_into(ok, payload_equal, std::string("golden payload ") + name);
  check_into(ok, load_equal, std::string("golden load ") + name);
  check_into(ok, digest == expected_sha256,
             std::string("golden sha256 ") + name);
  check_into(ok, bytes.size() == expected_size,
             std::string("golden size ") + name);
  displayln_info(ssprintf(
      "CHECK: golden %s: size=%ld sha256=%s save_bytes_equal=%s load_equal=%s",
      name, (Long)bytes.size(), digest.c_str(), save_equal ? "True" : "False",
      load_equal ? "True" : "False"));
  return save_equal and load_equal;
}

inline bool check_old_writer_case(const char* name, const std::string& bytes,
                                  bool& ok)
{
  LatData loaded;
  std::string content = bytes;
  loaded.load_str(content);
  const bool roundtrip_equal = loaded.save_str() == bytes;
  check_into(ok, roundtrip_equal, std::string("old-writer roundtrip ") + name);
  displayln_info(ssprintf(
      "CHECK: old-writer %s: size=%ld load_ok=True roundtrip_bytes_equal=%s",
      name, (Long)bytes.size(), roundtrip_equal ? "True" : "False"));
  return roundtrip_equal;
}

inline void probe_constructors()
{
  bool ok = true;
  const DataType all_dtypes[] = {
      DataType::ComplexD, DataType::RealD, DataType::ComplexF,
      DataType::RealF,    DataType::Int,   DataType::Long,
  };
  for (const DataType dtype : all_dtypes) {
    LatData a(dtype);
    check_into(ok, a.dtype() == dtype, "explicit dtype " + dtype_label(dtype));
    check_into(ok, a.is_complex() == is_complex_dtype(dtype),
               "explicit is_complex " + dtype_label(dtype));
    check_into(ok, a.is_scalar(), "explicit scalar " + dtype_label(dtype));
    check_into(ok, not a.is_empty(),
               "explicit not empty " + dtype_label(dtype));
    check_into(ok, a.info().empty(),
               "explicit empty info " + dtype_label(dtype));
    const size_t nbytes =
        element_bytes(dtype) * (is_complex_dtype(dtype) ? 2 : 1);
    const std::string payload = latdata::encode_payload(a);
    check_into(ok, payload.size() == nbytes,
               "explicit payload length " + dtype_label(dtype));
    check_into(ok, latdata::qnorm_double(a) == 0.0,
               "explicit zero qnorm " + dtype_label(dtype));
    if (latdata::dtype_is_integer(dtype)) {
      check_into(ok, latdata::qnorm_int_decimal(a) == "0",
                 "explicit integer qnorm zero " + dtype_label(dtype));
    }
  }
  {
    LatData a;
    check_into(ok, a.dtype() == DataType::ComplexD, "default dtype");
    check_into(ok, a.is_complex(), "default is_complex");
    check_into(ok, a.is_scalar(), "default scalar");
    check_into(ok, not a.is_empty(), "default not empty");
    check_into(ok, a.info().empty(), "default info empty");
    check_into(ok, a.save_str() == PROBE_GOLDEN_D, "default golden D bytes");
  }
  {
    LatData a(DataType::Int);
    a.as_typed<Int>().res[0] = 42;
    LatData b = a;
    b.as_typed<Int>().res[0] = 7;
    check_into(ok, a.as_typed<Int>().res[0] == 42, "copy independent");
    LatData c;
    c = a;
    c.as_typed<Int>().res[0] = 9;
    check_into(ok, a.as_typed<Int>().res[0] == 42, "copy assign independent");
    LatData d = std::move(b);
    check_into(ok, d.as_typed<Int>().res[0] == 7, "move ctor");
    LatData e;
    e = std::move(d);
    check_into(ok, e.as_typed<Int>().res[0] == 7, "move assign");
    check_into(ok, e.dtype() == DataType::Int, "move dtype");
  }
  displayln_info(ssprintf("CHECK: LatData constructors and copy/move: ok=%s",
                          ok ? "True" : "False"));
}

inline void probe_shapes_and_views()
{
  bool ok = true;
  const DataType all_dtypes[] = {
      DataType::ComplexD, DataType::RealD, DataType::ComplexF,
      DataType::RealF,    DataType::Int,   DataType::Long,
  };
  for (const DataType dtype : all_dtypes) {
    LatInfo empty_info;
    empty_info.push_back(make_dim("t", 0));
    LatData empty = latdata::from_payload(empty_info, dtype, "");
    check_into(ok, empty.dtype() == dtype, "empty dtype " + dtype_label(dtype));
    check_into(ok, empty.is_empty(), "empty is_empty " + dtype_label(dtype));
    check_into(ok, not empty.is_scalar(),
               "empty not scalar " + dtype_label(dtype));
    check_into(ok, same_info(empty.info(), empty_info),
               "empty info " + dtype_label(dtype));
    LatInfo regular_info;
    regular_info.push_back(make_dim("t", 2, {"t0", "t1"}));
    const size_t n_scalars =
        2 * (is_complex_dtype(dtype) ? (size_t)2 : (size_t)1);
    const std::string zeros(n_scalars * element_bytes(dtype), '\0');
    LatData regular = latdata::from_payload(regular_info, dtype, zeros);
    check_into(ok, regular.dtype() == dtype,
               "regular dtype " + dtype_label(dtype));
    check_into(ok, not regular.is_empty(),
               "regular not empty " + dtype_label(dtype));
    check_into(ok, not regular.is_scalar(),
               "regular not scalar " + dtype_label(dtype));
    check_into(ok, same_info(regular.info(), regular_info),
               "regular info " + dtype_label(dtype));
    check_into(ok, latdata::encode_payload(regular) == zeros,
               "regular payload " + dtype_label(dtype));
    LatData reloaded;
    std::string content = regular.save_str();
    reloaded.load_str(content);
    check_into(ok,
               reloaded.dtype() == dtype and
                   same_info(reloaded.info(), regular_info) and
                   latdata::encode_payload(reloaded) == zeros,
               "regular save/load " + dtype_label(dtype));
  }
  {
    LatData a(DataType::Int);
    a.as_typed<Int>().res[0] = 11;
    const LatDataT<Int>& view = a.as_typed<Int>();
    check_into(ok,
               view.res.size() == 1 and view.res[0] == 11 and
                   a.dtype() == DataType::Int and not a.is_complex(),
               "typed view nonconst");
    const LatData& ca = a;
    const LatDataT<Int>& cview = ca.as_typed<Int>();
    check_into(ok,
               &cview == &view and cview.res.size() == 1 and
                   cview.res[0] == 11 and ca.dtype() == DataType::Int,
               "typed view const");
    check_into(ok,
               expect_runtime_kind([&] { a.as_typed<RealF>(); },
                                   LatDataErrorKind::WrongElementKind),
               "typed view wrong kind");
    check_into(ok,
               expect_runtime_kind([&] { ca.as_typed<RealF>(); },
                                   LatDataErrorKind::WrongElementKind),
               "const typed view wrong kind");
  }
  {
    const LatInfo scalar_info;
    LatDataT<ComplexD> c128;
    c128.info = scalar_info;
    c128.res = {ComplexD(0.0, 0.0)};
    check_into(ok, LatData::from_typed(c128).dtype() == DataType::ComplexD,
               "from_typed ComplexD");
    LatDataT<RealD> r64;
    r64.info = scalar_info;
    r64.res = {0.0};
    const LatData a = LatData::from_typed(r64);
    check_into(ok, a.dtype() == DataType::RealD, "from_typed real scalar");
    LatDataT<ComplexF> c64;
    c64.info = scalar_info;
    c64.res = {ComplexF(0.0f, 0.0f)};
    check_into(ok, LatData::from_typed(c64).dtype() == DataType::ComplexF,
               "from_typed ComplexF");
    LatDataT<RealF> r32;
    r32.info = scalar_info;
    r32.res = {0.0f};
    check_into(ok, LatData::from_typed(r32).dtype() == DataType::RealF,
               "from_typed RealF");
    LatDataT<Int> i32;
    i32.info = scalar_info;
    i32.res = {0};
    check_into(ok, LatData::from_typed(i32).dtype() == DataType::Int,
               "from_typed Int");
    LatDataT<Long> i64;
    i64.info = scalar_info;
    i64.res = {0};
    check_into(ok, LatData::from_typed(i64).dtype() == DataType::Long,
               "from_typed Long");
    const LatData b = LatData::from_typed<RealD>(r64);
    check_into(ok, b.dtype() == DataType::RealD, "from_typed template base");
    LatDataT<RealD> bads;
    bads.info.clear();
    bads.res = {1.0};
    bads.info.push_back(make_dim("t", 2));
    check_into(ok,
               expect_invalid_kind([&] { LatData::from_typed(bads); },
                                   LatDataErrorKind::InvalidMetadata),
               "from_typed res mismatch");
    LatDataT<ComplexD> comp;
    comp.info.clear();
    comp.res = {ComplexD(1.0, 2.0), ComplexD(3.0, 4.0)};
    comp.info.push_back(make_dim("t", 2));
    const LatData ca = LatData::from_typed(comp);
    check_into(ok,
               same_info(ca.info(), comp.info) and
                   ca.as_typed<ComplexD>().info.size() == 1 and
                   ca.as_typed<ComplexD>().res.size() == 2,
               "complex in-memory metadata has no hidden dim");
    LatDataT<ComplexD> comp_re_im;
    comp_re_im.info.clear();
    comp_re_im.res = {ComplexD(1.0, 2.0), ComplexD(3.0, 4.0),
                      ComplexD(5.0, 6.0), ComplexD(7.0, 8.0)};
    comp_re_im.info.push_back(make_dim("t", 2));
    comp_re_im.info.push_back(make_dim("re-im", 2));
    const LatData cre = LatData::from_typed(comp_re_im);
    check_into(ok, same_info(cre.info(), comp_re_im.info),
               "complex logical re-im dim preserved");
    LatData cback;
    std::string ccontent = cre.save_str();
    cback.load_str(ccontent);
    check_into(
        ok,
        same_info(cback.info(), comp_re_im.info) and
            latdata::encode_payload(cback) == latdata::encode_payload(cre),
        "complex logical re-im dim save/load");
  }
  displayln_info(ssprintf(
      "CHECK: scalar/empty/regular all six dtypes and typed views: ok=%s",
      ok ? "True" : "False"));
}

inline void probe_metadata()
{
  bool ok = true;
  {
    LatDataT<RealD> raw;
    raw.info.clear();
    raw.res = {1.0, 2.0, 3.0, 4.0};
    raw.info.push_back(make_dim("~name", 2));
    raw.info.push_back(make_dim("re-im", 2));
    raw.info.push_back(make_dim("tail", 1));
    const LatData a = LatData::from_typed(raw);
    check_into(ok, a.as_typed<RealD>().info[0].name == "~name",
               "in-memory logical ~name");
    check_into(ok, a.as_typed<RealD>().info[1].name == "re-im",
               "in-memory logical re-im");
    check_into(ok, a.info()[0].name == "~name", "logical ~name");
    check_into(ok, a.info()[1].name == "re-im", "logical re-im");
    const std::string saved = a.save_str();
    check_into(ok, saved.find("\"~name\"[2]") != std::string::npos,
               "legacy wire tilde name");
    check_into(ok, saved.find("\"re-im\"[2]") != std::string::npos,
               "legacy wire re-im name");
    LatData b;
    std::string content = saved;
    b.load_str(content);
    check_into(ok, same_info(b.info(), a.info()), "metadata load info");
    check_into(ok, b.save_str() == saved, "metadata roundtrip");
  }
  {
    LatDataT<ComplexD> raw;
    raw.info.clear();
    raw.res = {ComplexD(0.0, 0.0)};
    const LatData a = LatData::from_typed(raw);
    check_into(ok, a.as_typed<ComplexD>().info.empty(),
               "complex in-memory info empty");
    check_into(ok, a.as_typed<ComplexD>().res.size() == 1,
               "complex in-memory one element");
    check_into(ok, a.info().empty(), "complex scalar logical info empty");
    check_into(ok, a.is_scalar() and not a.is_empty(),
               "complex scalar shape queries");
    const std::string saved = a.save_str();
    check_into(ok, saved.find("\"re-im\"[2]") != std::string::npos,
               "complex scalar legacy wire hidden dim");
  }
  {
    LatDataT<RealD> raw;
    raw.info.clear();
    raw.res = {1.0};
    raw.info.push_back(make_dim("~foo", 1));
    const LatData a = LatData::from_typed(raw);
    check_into(ok, a.info()[0].name == "~foo", "logical tilde name kept");
    const std::string saved = a.save_str();
    check_into(ok, saved.find("\"~foo\"[1]") != std::string::npos,
               "legacy wire tilde name not doubled");
    LatData b;
    std::string content = saved;
    b.load_str(content);
    check_into(ok, same_info(b.info(), a.info()),
               "legacy wire tilde name roundtrip");
  }
  {
    const std::string bad_names[] = {
        "a\"b",
        "a\nb",
        std::string("a\0b", 3),
    };
    for (const std::string& bad_name : bad_names) {
      LatDataT<RealD> raw;
      raw.info.clear();
      raw.res = {1.0};
      raw.info.push_back(make_dim(bad_name, 1));
      const LatData a = LatData::from_typed(raw);
      check_into(ok,
                 expect_invalid_kind([&] { a.save_str(); },
                                     LatDataErrorKind::InvalidMetadata),
                 "reject unrepresentable name");
    }
    LatDataT<RealD> raw;
    raw.info.clear();
    raw.res = {1.0, 2.0};
    raw.info.push_back(make_dim("t", 2, {"a\"b", "z"}));
    const LatData a = LatData::from_typed(raw);
    check_into(ok,
               expect_invalid_kind([&] { a.save_str(); },
                                   LatDataErrorKind::InvalidMetadata),
               "reject unrepresentable label");
  }
  {
    LatDataT<RealD> raw;
    raw.info.clear();
    raw.res = {1.0, 2.0};
    raw.info.push_back(make_dim("re-im", 2));
    const LatData a = LatData::from_typed(raw);
    check_into(ok, a.info().back().name == "re-im",
               "non-complex logical trailing re-im");
    check_into(ok,
               expect_invalid_kind([&] { a.save_str(); },
                                   LatDataErrorKind::InvalidMetadata),
               "reject non-complex trailing re-im save_str");
    const std::string path = "results-probe-rejected.lat";
    std::remove(path.c_str());
    check_into(ok,
               expect_invalid_kind([&] { a.save_node(path); },
                                   LatDataErrorKind::InvalidMetadata),
               "reject non-complex trailing re-im save_node");
    check_into(ok, not file_exists(path), "no file on rejected save");
  }
  {
    LatInfo too_many;
    for (int ii = 0; ii < 33; ++ii) {
      too_many.push_back(make_dim("d", 1));
    }
    check_into(
        ok,
        not latdata::check_logical_metadata(too_many, DataType::RealD, nullptr),
        "reject logical ndim > 32");
    LatInfo overflow;
    overflow.push_back(make_dim("a", 2147483647));
    overflow.push_back(make_dim("b", 2147483647));
    check_into(
        ok,
        not latdata::check_logical_metadata(overflow, DataType::RealD, nullptr),
        "reject dimension product overflow");
    LatInfo nonutf8;
    nonutf8.push_back(make_dim(std::string("\xff", 1), 1));
    check_into(
        ok,
        not latdata::check_logical_metadata(nonutf8, DataType::RealD, nullptr),
        "reject non UTF-8 name");
  }
  displayln_info(
      ssprintf("CHECK: metadata escaping and public/raw views: ok=%s",
               ok ? "True" : "False"));
}

inline void probe_golden_and_old_writer()
{
  bool ok = true;
  check_golden_case("D.lat", PROBE_GOLDEN_D_SHA, 116, PROBE_GOLDEN_D,
                    golden_D(), ok);
  check_golden_case("S.lat", PROBE_GOLDEN_S_SHA, 85, PROBE_GOLDEN_S, golden_S(),
                    ok);
  check_golden_case("E.lat", PROBE_GOLDEN_E_SHA, 85, PROBE_GOLDEN_E, golden_E(),
                    ok);
  check_golden_case("R1.lat", PROBE_GOLDEN_R1_SHA, 107, PROBE_GOLDEN_R1,
                    golden_R1(), ok);
  check_golden_case("R2.lat", PROBE_GOLDEN_R2_SHA, 131, PROBE_GOLDEN_R2,
                    golden_R2(), ok);
  for (size_t ii = 0; ii < PROBE_OLD_WRITER_COUNT; ++ii) {
    check_old_writer_case(PROBE_OLD_WRITER_NAMES[ii],
                          PROBE_OLD_WRITER_BYTES[ii], ok);
  }
  displayln_info(
      ssprintf("CHECK: old-writer representative fixtures: count=%ld ok=%s",
               (Long)PROBE_OLD_WRITER_COUNT, ok ? "True" : "False"));
}

inline void probe_file_io()
{
  bool ok = true;
  const std::string path = "results-probe-roundtrip.lat";
  std::remove(path.c_str());
  {
    LatData a;
    a.as_typed<ComplexD>().res = {ComplexD(1.25, -2.5)};
    a.save(path);
    check_into(ok, file_exists(path), "save writes file");
    LatData b;
    b.load_node(path);
    check_into(ok, b.save_str() == a.save_str(), "load_node roundtrip");
    lat_data_save_info(path, a);
    LatData e;
    e.load_node(path);
    check_into(ok, e.save_str() == a.save_str(), "lat_data_save_info");
    std::string content = PROBE_GOLDEN_D;
    QFile qfile =
        qfopen(QFileType::String, "/probe/", QFileMode::Read, content);
    LatData f;
    f.load(qfile);
    qfclose(qfile);
    check_into(ok, f.save_str() == PROBE_GOLDEN_D, "load(QFile&)");
    a.save_node("results-probe-save-node.lat");
    LatData g;
    g.load_node("results-probe-save-node.lat");
    check_into(ok, g.save_str() == a.save_str(), "save_node roundtrip");
    std::remove("results-probe-save-node.lat");
  }
  {
    LatData a;
    check_into(
        ok,
        expect_runtime_kind([&] { a.load_node("results-probe-missing.lat"); },
                            LatDataErrorKind::FileNotFound),
        "missing file FileNotFound");
  }
  std::remove(path.c_str());
  displayln_info(ssprintf("CHECK: local save/load and wrapper helpers: ok=%s",
                          ok ? "True" : "False"));
}

inline void probe_legacy_parser()
{
  bool ok = true;
  {
    LatData a;
    std::string content = PROBE_GOLDEN_S + "TRAILING";
    a.load_str(content);
    check_into(ok,
               a.dtype() == DataType::Int and a.save_str() == PROBE_GOLDEN_S,
               "trailing bytes ignored");
    std::string c2 = PROBE_GOLDEN_S;
    a.load_str(c2, DataType::RealD);
    check_into(ok,
               a.dtype() == DataType::RealD and latdata::qnorm_double(a) == 0.0,
               "target cast Int to RealD");
    std::string c3 = PROBE_GOLDEN_S;
    a.load_str(c3, DataType::ComplexD);
    check_into(
        ok, a.dtype() == DataType::ComplexD and latdata::qnorm_double(a) == 0.0,
        "target cast Int to ComplexD");
    std::string c4 = PROBE_GOLDEN_D;
    check_into(ok,
               expect_invalid_kind([&] { a.load_str(c4, DataType::RealD); },
                                   LatDataErrorKind::InvalidTargetCast),
               "illegal target cast complex to float");
    std::string c5 = PROBE_GOLDEN_S;
    check_into(
        ok,
        expect_invalid_kind([&] { a.load_str(c5, static_cast<DataType>(0)); },
                            LatDataErrorKind::InvalidDtype),
        "invalid target dtype");
  }
  {
    LatData a;
    std::string empty;
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(empty); },
                                   LatDataErrorKind::InvalidContent),
               "reject empty content");
    std::string truncated = PROBE_GOLDEN_D.substr(0, PROBE_GOLDEN_D.size() - 1);
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(truncated); },
                                   LatDataErrorKind::InvalidContent),
               "reject truncated payload");
    std::string bad_crc = PROBE_GOLDEN_D;
    const size_t payload_pos = bad_crc.find("END_HEADER\n");
    bad_crc[payload_pos + std::string("END_HEADER\n").size()] = '\x01';
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(bad_crc); },
                                   LatDataErrorKind::InvalidContent),
               "reject CRC mismatch");
    std::string bad_size = PROBE_GOLDEN_D;
    const size_t pos = bad_size.find("data_size\n16\n");
    bad_size.replace(pos, 13, "data_size\n15\n");
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(bad_size); },
                                   LatDataErrorKind::InvalidContent),
               "reject data_size mismatch");
    std::string bad_header = PROBE_GOLDEN_D;
    bad_header.replace(0, lat_data_header.size(), lat_data_int_header);
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(bad_header); },
                                   LatDataErrorKind::InvalidContent),
               "reject complex int header");
    std::string ambiguous = PROBE_GOLDEN_E;
    const size_t tpos = ambiguous.find("\"t\"[0]:");
    ambiguous.replace(tpos, 7, "\"re-im\"[0]:");
    check_into(ok,
               expect_runtime_kind([&] { a.load_str(ambiguous); },
                                   LatDataErrorKind::InvalidContent),
               "reject ambiguous trailing re-im");
  }
  displayln_info(
      ssprintf("CHECK: legacy parser rejections and trailing bytes: ok=%s",
               ok ? "True" : "False"));
}

inline void probe_qnorm_cast_payload()
{
  bool ok = true;
  {
    LatData a;  // ComplexD scalar zero
    check_into(ok, latdata::qnorm_double(a) == 0.0, "qnorm complex zero");
    LatData r2 = golden_R2();
    check_into(ok, latdata::qnorm_double(r2) == 30.0,
               "qnorm ComplexF (1+2i, -3+4i)");
  }
  {
    LatDataT<Int> r;
    r.info.clear();
    r.res = {std::numeric_limits<Int>::min(), std::numeric_limits<Int>::max(),
             -1, 0, 1};
    r.info.push_back(make_dim("t", 5));
    const LatData a = LatData::from_typed(r);
    check_into(ok, latdata::qnorm_int_decimal(a) == "9223372032559808515",
               "qnorm Int boundary");
    LatDataT<Long> r64;
    r64.info.clear();
    r64.res = {std::numeric_limits<Long>::min(),
               std::numeric_limits<Long>::max(), -1, 1};
    r64.info.push_back(make_dim("t", 4));
    const LatData b = LatData::from_typed(r64);
    check_into(ok,
               latdata::qnorm_int_decimal(b) ==
                   "170141183460469231713240559642174554115",
               "qnorm Long boundary");
    LatDataT<Int> s;
    s.info.clear();
    s.res = {1, -2, 3};
    s.info.push_back(make_dim("t", 3));
    const LatData c = LatData::from_typed(s);
    check_into(ok, latdata::qnorm_int_decimal(c) == "14", "qnorm Int simple");
    const std::vector<std::uint32_t> limbs = latdata::qnorm_int_limbs(c);
    check_into(ok, limbs.size() == 1 and limbs[0] == 14, "qnorm limbs");
    LatDataT<Int> z;
    z.info.clear();
    z.info.push_back(make_dim("t", 0));
    z.res.clear();
    const LatData dz = LatData::from_typed(z);
    check_into(ok,
               latdata::qnorm_int_decimal(dz) == "0" and
                   latdata::qnorm_int_limbs(dz).empty(),
               "qnorm zero");
  }
  {
    check_into(ok, latdata::can_cast(DataType::Int, DataType::RealD, false),
               "can_cast int to float");
    check_into(ok,
               latdata::can_cast(DataType::RealF, DataType::ComplexD, false),
               "can_cast float to complex");
    check_into(
        ok, not latdata::can_cast(DataType::ComplexD, DataType::RealD, false),
        "same_kind rejects complex to float");
    check_into(ok, latdata::can_cast(DataType::ComplexD, DataType::RealD, true),
               "unsafe allows complex to float");
    check_into(
        ok,
        not latdata::can_cast(static_cast<DataType>(0), DataType::RealD, true),
        "can_cast invalid dtype");
    LatDataT<Int> r;
    r.info.clear();
    r.res = {1, -2, 3};
    r.info.push_back(make_dim("t", 3));
    const LatData a = LatData::from_typed(r);
    const LatData f = latdata::cast(a, DataType::RealD, false);
    check_into(
        ok, f.dtype() == DataType::RealD and latdata::qnorm_double(f) == 14.0,
        "cast Int to RealD");
    const LatData c = latdata::cast(a, DataType::ComplexD, false);
    check_into(
        ok,
        c.dtype() == DataType::ComplexD and latdata::qnorm_double(c) == 14.0,
        "cast Int to ComplexD");
    LatDataT<RealD> f2;
    f2.info.clear();
    f2.res = {1.9, -2.9};
    f2.info.push_back(make_dim("t", 2));
    const LatData ff = LatData::from_typed(f2);
    const LatData fi = latdata::cast(ff, DataType::Int, true);
    check_into(
        ok,
        fi.dtype() == DataType::Int and latdata::qnorm_int_decimal(fi) == "5",
        "unsafe cast RealD to Int truncates");
    check_into(
        ok,
        expect_invalid_kind([&] { latdata::cast(ff, DataType::Int, false); },
                            LatDataErrorKind::InvalidTargetCast),
        "same_kind rejects RealD to Int");
    LatDataT<ComplexD> f3;
    f3.info.clear();
    f3.res = {ComplexD(1.5, 0.0)};
    f3.info.push_back(make_dim("t", 1));
    const LatData fc = LatData::from_typed(f3);
    const LatData fr = latdata::cast(fc, DataType::RealD, true);
    check_into(ok,
               fr.dtype() == DataType::RealD and
                   latdata::encode_payload(fr).size() == 8,
               "unsafe cast ComplexD to RealD");
  }
  {
    const std::string payload = latdata::encode_payload(golden_D());
    check_into(ok, payload.size() == 16 and payload == std::string(16, '\0'),
               "encode payload complex scalar");
    LatInfo empty_info;
    const LatData back =
        latdata::from_payload(empty_info, DataType::ComplexD, payload);
    check_into(ok, back.save_str() == PROBE_GOLDEN_D,
               "from_payload complex scalar");
  }
  displayln_info(ssprintf("CHECK: qnorm, cast and payload helpers: ok=%s",
                          ok ? "True" : "False"));
}

inline void probe_latdata()
{
  probe_constructors();
  probe_shapes_and_views();
  probe_metadata();
  probe_golden_and_old_writer();
  probe_file_io();
  probe_legacy_parser();
  probe_qnorm_cast_payload();
  displayln_info(ssprintf("CHECK: probe failures = %d", probe_failures));
}

inline void probe_mpi_bcast()
{
  const Int id = get_id_node();
  const Int num_node = get_num_node();
  const DataType dtypes[6] = {
      DataType::ComplexD, DataType::RealD, DataType::ComplexF,
      DataType::RealF,    DataType::Int,   DataType::Long,
  };
  bool cases_ok = true;
  for (int ii = 0; ii < 6; ++ii) {
    const DataType dtype = dtypes[ii];
    LatInfo root_info;
    LatInfo recv_info;
    if (ii % 3 == 0) {
      root_info = make_probe_regular_info("root", true, true);
      recv_info = make_probe_empty_info();
    } else if (ii % 3 == 1) {
      root_info = LatInfo();
      recv_info = make_probe_regular_info("recv", true, true);
    } else {
      root_info = make_probe_empty_info();
      recv_info = LatInfo();
    }
    const DataType recv_dtype = dtypes[(ii + 1) % 6];
    const Int root = (num_node > 1 and ii == 1) ? 1 : 0;
    LatData root_expected = make_any_with_info(dtype, root_info, 100 + ii);
    LatData local = (id == root)
                        ? root_expected
                        : make_any_with_info(recv_dtype, recv_info, 200 + ii);
    local.bcast(root);
    check_into(cases_ok, same_any_full(local, root_expected),
               "MPI bcast dtype/shape/labels case " + std::to_string(ii));
    check_into(cases_ok, local.dtype() == dtype,
               "MPI bcast dtype preservation case " + std::to_string(ii));
  }
  report_mpi_group(cases_ok, "bcast cases");
  bool errors_ok = true;
  {
    LatData a = make_any_with_info(
        DataType::ComplexD, make_probe_regular_info("root", true, true), 1);
    const bool threw = expect_collective_status(
        [&] { a.bcast(num_node); },
        mpi_status_value(LatDataMpiStatus::InvalidRequest),
        LatDataErrorKind::InvalidDtype);
    check_into(errors_ok, threw, "MPI bcast invalid root status 1");
  }
  if (num_node > 1) {
    {
      LatData a = make_any_with_info(
          DataType::ComplexD, make_probe_regular_info("root", true, true), 2);
      const bool threw = expect_collective_status(
          [&] { a.bcast(id == 0 ? 0 : 1); },
          mpi_status_value(LatDataMpiStatus::Disagreement),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI bcast root disagreement status 5");
    }
    {
      LatData root_obj = make_any_with_info(
          DataType::ComplexD, make_probe_regular_info("root", true, true), 3);
      LatData recv_obj = make_any_with_info(DataType::Int, LatInfo(), 4);
      LatData& obj = (id == 0) ? root_obj : recv_obj;
      const std::uint32_t local_status =
          (id == 1) ? mpi_status_value(LatDataMpiStatus::LiveView) : 0u;
      const bool threw = expect_collective_status(
          [&] {
            latdata::bcast_with_local_status(obj, 0, local_status,
                                             "bcast: receiver has a live view");
          },
          mpi_status_value(LatDataMpiStatus::LiveView),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI bcast receiver live view status 2");
    }
    {
      LatData root_obj = make_any_with_info(
          DataType::ComplexD, make_probe_regular_info("root", true, true), 5);
      LatData recv_obj = make_any_with_info(DataType::Int, LatInfo(), 6);
      LatData& obj = (id == 0) ? root_obj : recv_obj;
      const std::uint32_t local_status =
          (id == 1) ? mpi_status_value(LatDataMpiStatus::InvalidRequest) : 0u;
      const bool threw = expect_collective_status(
          [&] {
            latdata::bcast_with_local_status(
                obj, 0, local_status, "bcast: injected local request error");
          },
          mpi_status_value(LatDataMpiStatus::InvalidRequest),
          LatDataErrorKind::InvalidDtype);
      check_into(errors_ok, threw, "MPI bcast nonzero-rank error detail");
    }
  }
  report_mpi_group(errors_ok, "bcast errors");
}

inline void probe_mpi_load()
{
  const Int id = get_id_node();
  const Int num_node = get_num_node();
  const std::string path_valid = "results-mpi-load-int.lat";
  const std::string path_missing = "results-mpi-load-missing.lat";
  const std::string path_corrupt = "results-mpi-load-corrupt.lat";
  const std::string path_float = "results-mpi-load-float.lat";
  const std::string path_old = "results-mpi-load-old.lat";
  const LatInfo source_info = make_probe_regular_info("load", true, true);
  const LatData source_expected =
      make_const_any(DataType::Int, source_info, 0, 0, 7);
  const std::optional<DataType> target_i64 =
      std::optional<DataType>(DataType::Long);
  const LatData expected_i64 =
      latdata::cast(source_expected, DataType::Long, false);
  write_probe_lat(path_valid, source_expected);
  bool cases_ok = true;
  {
    LatData obj =
        make_const_any(DataType::RealD, make_probe_empty_info(), 1.0, 0.0, 0);
    obj.load(path_valid, target_i64);
    check_into(cases_ok, same_any_full(obj, expected_i64),
               "MPI load Int->Long conversion");
  }
  {
    LatData obj = make_const_any(DataType::ComplexF, LatInfo(), 1.0, 2.0, 0);
    obj.load(path_valid);
    check_into(cases_ok, same_any_full(obj, source_expected),
               "MPI load inferred dtype and labels");
  }
  {
    LatData out;
    lat_data_load_sync_node(out, path_valid, target_i64);
    check_into(cases_ok, same_any_full(out, expected_i64),
               "MPI load_sync_node out");
    LatData ret = lat_data_load_sync_node(path_valid, target_i64);
    check_into(cases_ok, same_any_full(ret, expected_i64),
               "MPI load_sync_node return");
  }
  write_probe_bytes(path_old, PROBE_GOLDEN_R1);
  {
    LatData obj = make_const_any(DataType::ComplexF, LatInfo(), 1.0, 2.0, 0);
    obj.load(path_old);
    check_into(cases_ok, same_any_full(obj, golden_R1()),
               "MPI load old writer .lat");
  }
  report_mpi_group(cases_ok, "load cases");
  bool errors_ok = true;
  remove_probe_file(path_missing);
  {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 11);
    const std::string before = obj.save_str();
    const bool threw =
        expect_collective_status([&] { obj.load(path_missing); },
                                 mpi_status_value(LatDataMpiStatus::FileError),
                                 LatDataErrorKind::FileNotFound);
    check_into(errors_ok, threw, "MPI load missing file status 4");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load missing target unchanged");
  }
  write_probe_junk(path_corrupt);
  {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 12);
    const std::string before = obj.save_str();
    const bool threw = expect_collective_status(
        [&] { obj.load(path_corrupt); },
        mpi_status_value(LatDataMpiStatus::InvalidContent),
        LatDataErrorKind::InvalidContent);
    check_into(errors_ok, threw, "MPI load corrupt content status 3");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load corrupt target unchanged");
  }
  const LatData source_float =
      make_const_any(DataType::RealD, source_info, 1.5, 0.0, 0);
  write_probe_lat(path_float, source_float);
  {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 13);
    const std::string before = obj.save_str();
    const bool threw = expect_collective_status(
        [&] { obj.load(path_float, std::optional<DataType>(DataType::Int)); },
        mpi_status_value(LatDataMpiStatus::InvalidCast),
        LatDataErrorKind::InvalidTargetCast);
    check_into(errors_ok, threw, "MPI load illegal conversion status 6");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load illegal conversion target unchanged");
  }
  {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 17);
    const std::string before = obj.save_str();
    const bool threw = expect_collective_status(
        [&] {
          obj.load(path_valid,
                   std::optional<DataType>(static_cast<DataType>(0)));
        },
        mpi_status_value(LatDataMpiStatus::InvalidRequest),
        LatDataErrorKind::InvalidDtype);
    check_into(errors_ok, threw, "MPI load invalid target status 1");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load invalid target unchanged");
  }
  if (num_node > 1) {
    const std::optional<DataType> req =
        (id == 0) ? target_i64 : std::optional<DataType>(DataType::RealD);
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 14);
    const std::string before = obj.save_str();
    const bool threw = expect_collective_status(
        [&] { obj.load(path_valid, req); },
        mpi_status_value(LatDataMpiStatus::Disagreement),
        LatDataErrorKind::InvalidState);
    check_into(errors_ok, threw, "MPI load target disagreement status 5");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load target disagreement unchanged");
  }
  {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 15);
    const std::string before = obj.save_str();
    const std::uint32_t local_status =
        (id == 0) ? mpi_status_value(LatDataMpiStatus::LiveView) : 0u;
    const bool threw = expect_collective_status(
        [&] {
          latdata::load_with_local_status(
              obj, path_valid, target_i64, local_status,
              "load: node-0 target has a live view");
        },
        mpi_status_value(LatDataMpiStatus::LiveView),
        LatDataErrorKind::InvalidState);
    check_into(errors_ok, threw, "MPI load node-0 live view status 2");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load node-0 view target unchanged");
  }
  if (num_node > 1) {
    LatData obj = make_const_any(DataType::Int, source_info, 0, 0, 16);
    const std::string before = obj.save_str();
    const std::uint32_t local_status =
        (id == 1) ? mpi_status_value(LatDataMpiStatus::LiveView) : 0u;
    const bool threw = expect_collective_status(
        [&] {
          latdata::load_with_local_status(
              obj, path_valid, target_i64, local_status,
              "load: receiver target has a live view");
        },
        mpi_status_value(LatDataMpiStatus::LiveView),
        LatDataErrorKind::InvalidState);
    check_into(errors_ok, threw, "MPI load receiver live view status 2");
    check_into(errors_ok, obj.save_str() == before,
               "MPI load receiver view target unchanged");
  }
  report_mpi_group(errors_ok, "load errors");
  remove_probe_file(path_valid);
  remove_probe_file(path_missing);
  remove_probe_file(path_corrupt);
  remove_probe_file(path_float);
  remove_probe_file(path_old);
}

inline void probe_mpi_glb_sum()
{
  const Int id = get_id_node();
  const Int num_node = get_num_node();
  const DataType dtypes[6] = {
      DataType::ComplexD, DataType::RealD, DataType::ComplexF,
      DataType::RealF,    DataType::Int,   DataType::Long,
  };
  const RealD re0 = 1.5;
  const RealD re_step = 3.25;
  const RealD im0 = -2.5;
  const RealD im_step = 4.5;
  const Long int0 = 5;
  const Long int_step = 7;
  const RealD local_re = re0 + re_step * (RealD)id;
  const RealD local_im = im0 + im_step * (RealD)id;
  const Long local_int = int0 + int_step * (Long)id;
  const Long n = (Long)num_node;
  const RealD total_re =
      re0 * (RealD)n + re_step * ((RealD)n * (RealD)(n - 1) / 2.0);
  const RealD total_im =
      im0 * (RealD)n + im_step * ((RealD)n * (RealD)(n - 1) / 2.0);
  const Long total_int = int0 * n + int_step * (n * (n - 1) / 2);
  bool cases_ok = true;
  for (int ii = 0; ii < 6; ++ii) {
    const DataType dtype = dtypes[ii];
    LatInfo local_info;
    LatInfo rank0_info;
    if (ii % 3 == 0) {
      rank0_info = make_probe_regular_info("r0", true, true);
      if (id == 0) {
        local_info = rank0_info;
      } else {
        local_info.push_back(make_dim("t", 2, {"a", "longer-label"}));
        local_info.push_back(make_dim("x", 2));
      }
    } else if (ii % 3 == 1) {
      local_info = LatInfo();
      rank0_info = LatInfo();
    } else {
      local_info = make_probe_empty_info();
      rank0_info = make_probe_empty_info();
    }
    LatData local =
        make_const_any(dtype, local_info, local_re, local_im, local_int);
    LatData expected_out =
        make_const_any(dtype, rank0_info, total_re, total_im, total_int);
    LatData summed = local.glb_sum();
    check_into(cases_ok, same_any_full(summed, expected_out),
               "MPI glb_sum out-of-place case " + std::to_string(ii));
    LatData local2 =
        make_const_any(dtype, local_info, local_re, local_im, local_int);
    local2.glb_sum_in_place();
    LatData expected_in =
        make_const_any(dtype, local_info, total_re, total_im, total_int);
    check_into(cases_ok, same_any_full(local2, expected_in),
               "MPI glb_sum in-place case " + std::to_string(ii));
  }
  report_mpi_group(cases_ok, "glb_sum cases");
  bool errors_ok = true;
  if (num_node >= 2) {
    {
      LatData a = make_const_any(DataType::Int, LatInfo(), 0, 0, 1);
      LatData b = make_const_any(DataType::RealD, LatInfo(), 0, 0, 0);
      LatData& local = (id == 0) ? a : b;
      const bool threw = expect_collective_status(
          [&] { (void)local.glb_sum(); },
          mpi_status_value(LatDataMpiStatus::Disagreement),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI glb_sum dtype disagreement status 5");
    }
    {
      const LatInfo info0 = make_probe_regular_info("m", false, false);
      const LatInfo info1;
      LatData a = make_const_any(DataType::Int, info0, 0, 0, 1);
      LatData b = make_const_any(DataType::Int, info1, 0, 0, 1);
      LatData& local = (id == 0) ? a : b;
      const std::string before = local.save_str();
      const bool threw = expect_collective_status(
          [&] { local.glb_sum_in_place(); },
          mpi_status_value(LatDataMpiStatus::Disagreement),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI glb_sum ndim disagreement status 5");
      check_into(errors_ok, local.save_str() == before,
                 "MPI glb_sum ndim disagreement unchanged");
    }
    {
      LatInfo info0;
      info0.push_back(make_dim("name0", 2));
      LatInfo info1;
      info1.push_back(make_dim("name1", 2));
      LatData a = make_const_any(DataType::Int, info0, 0, 0, 1);
      LatData b = make_const_any(DataType::Int, info1, 0, 0, 1);
      LatData& local = (id == 0) ? a : b;
      const std::string before = local.save_str();
      const bool threw = expect_collective_status(
          [&] { local.glb_sum_in_place(); },
          mpi_status_value(LatDataMpiStatus::Disagreement),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI glb_sum name disagreement status 5");
      check_into(errors_ok, local.save_str() == before,
                 "MPI glb_sum name disagreement unchanged");
    }
    {
      LatInfo info0;
      info0.push_back(make_dim("same", 2));
      LatInfo info1;
      info1.push_back(make_dim("same", 3));
      LatData a = make_const_any(DataType::Int, info0, 0, 0, 1);
      LatData b = make_const_any(DataType::Int, info1, 0, 0, 1);
      LatData& local = (id == 0) ? a : b;
      const std::string before = local.save_str();
      const bool threw = expect_collective_status(
          [&] { local.glb_sum_in_place(); },
          mpi_status_value(LatDataMpiStatus::Disagreement),
          LatDataErrorKind::InvalidState);
      check_into(errors_ok, threw, "MPI glb_sum size disagreement status 5");
      check_into(errors_ok, local.save_str() == before,
                 "MPI glb_sum size disagreement unchanged");
    }
  }
  report_mpi_group(errors_ok, "glb_sum errors");
}

inline void probe_mpi_latdata()
{
  probe_mpi_bcast();
  probe_mpi_load();
  probe_mpi_glb_sum();
}

}  // namespace

}  // namespace qlat

int main(int argc, char* argv[])
{
  using namespace qlat;
  std::vector<Coordinate> size_node_list;
  size_node_list.push_back(Coordinate(1, 1, 1, 1));
  begin(&argc, &argv, size_node_list);
  display_geometry_node();
  setup_log_idx();
  setup();
  if (get_id_node() == 0) {
    demo_c();
    demo_r();
    probe_latdata();
  }
  probe_failures = 0;
  probe_mpi_latdata();
  Int mpi_probe_failures = probe_failures;
  glb_sum_val(mpi_probe_failures);
  if (get_id_node() == 0) {
    displayln_info(
        ssprintf("CHECK: MPI probe failures = %d", mpi_probe_failures));
  }
  displayln_info("CHECK: finished successfully.");
  Timer::display();
  end();
  return 0;
}
