#pragma once

#include <qlat-utils/matrix-hmc.h>
#include <qlat-utils/matrix.h>
#include <qlat/field-archive.h>
#include <qlat/field-expand.h>
#include <qlat/field-io-ops.h>

#include <cmath>
#include <sstream>
#include <string>

namespace qlat
{  //

RealD gf_avg_spatial_plaq(const GaugeField& gf);

RealD gf_avg_plaq(const GaugeField& gf);

RealD gf_avg_link_trace(const GaugeField& gf);

void gf_plaq_field(FieldT<RealD>& f_plaq, const GaugeField& gf);

RealD gf_local_avg_plaq(const GaugeField& gf, const Coordinate& block_site);

struct U1GaugeTransform : FieldM<ComplexF, 1> {
};

// Rebuild every ColorMatrix link into an SU(3) matrix with the Gram-Schmidt
// unitarization of matrix-hmc.h.
//
// This (library compiled) function is the single shared instance of the
// unitarization math: anything whose result is compared bit-for-bit against
// `unitarize(FieldT<ColorMatrix>&)` (e.g. the 2-row CPS gauge-field round-trip
// in examples-cpp/dist-io) must call it instead of inlining the per-element
// `unitarize(ColorMatrix&)` from matrix-hmc.h.  Two independently compiled
// copies of the inline routine can contract FP operations differently when
// FMA is enabled (-march=x86-64-v3) and then differ in the last bits.
template <typename T>
void unitarize(FieldT<ColorMatrixT<T>>& gf);

void unitarize(FieldT<ColorMatrix>& gf);

void make_tr_less_anti_herm_matrix(FieldT<ColorMatrix>& fc);

// GaugeField IO

struct API GaugeFieldInfo {
  std::string ensemble_id;
  std::string ensemble_label;
  std::string creator;
  std::string date;
  std::string datatype;
  std::string floating_point;
  Long sequence_num;
  double beta;
  double plaq, trace;
  crc32_t simple_checksum, crc32;
  Coordinate total_site;
  //
  GaugeFieldInfo()
  {
    ensemble_id = "42";
    ensemble_label = "default-ensemble";
    creator = "Qlat";
    time_t now = std::time(NULL);
    date = shows(std::ctime(&now));
    datatype = "4D_SU3_GAUGE";
    floating_point = "IEEE64BIG";
    sequence_num = 0;
    beta = 0.0;
    plaq = 1.0;
    trace = 0.0;
    simple_checksum = 0;
    crc32 = 0;
  }
};

API Long save_gauge_field(const Field& gf, const std::string& path,
                          const GaugeFieldInfo& gfi_ = GaugeFieldInfo());

API Long load_gauge_field(Field& gf, const std::string& path);

API Long load_gauge_field_cps3x3(Field& gf, const std::string& path);

API Long load_gauge_field_milc(Field& gf, const std::string& path,
                               const bool par_read = false);

inline std::string make_gauge_field_header(
    const GaugeFieldInfo& gfi = GaugeFieldInfo())
{
  std::ostringstream out;
  // const std::string todo = "NOT yet implemented";
  out << "BEGIN_HEADER" << std::endl;
  out << "HDR_VERSION = 1.0" << std::endl;
  out << "DATATYPE = 4D_SU3_GAUGE" << std::endl;
  out << "DIMENSION_1 = " << gfi.total_site[0] << std::endl;
  out << "DIMENSION_2 = " << gfi.total_site[1] << std::endl;
  out << "DIMENSION_3 = " << gfi.total_site[2] << std::endl;
  out << "DIMENSION_4 = " << gfi.total_site[3] << std::endl;
  out << ssprintf("LINK_TRACE = %.12f", gfi.trace) << std::endl;
  out << ssprintf("PLAQUETTE = %.12f", gfi.plaq) << std::endl;
  out << ssprintf("CHECKSUM = %08x", gfi.simple_checksum) << std::endl;
  out << ssprintf("CRC32HASH = %08x", gfi.crc32) << std::endl;
  out << "CREATOR = " << gfi.creator << std::endl;
  out << "ARCHIVE_DATE = " << gfi.date;
  out << "ENSEMBLE_ID = " << gfi.ensemble_id << std::endl;
  out << "ENSEMBLE_LABEL = " << gfi.ensemble_label << std::endl;
  out << ssprintf("BETA = %.12f", gfi.beta) << std::endl;
  out << ssprintf("SEQUENCE_NUMBER = %ld", gfi.sequence_num) << std::endl;
  out << "FLOATING_POINT = IEEE64BIG" << std::endl;
  out << "END_HEADER" << std::endl;
  return out.str();
}

inline void read_gauge_field_header(GaugeFieldInfo& gfi,
                                    const std::string& path)
{
  TIMER("read_gauge_field_header");
  if (get_id_node() == 0) {
    QFile qfile = qfopen(path, "r");
    if (not qfile.null()) {
      const std::string header = "BEGIN_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, qfile)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          std::vector<std::string> infos;
          infos.push_back(header);
          while (infos.back() != "END_HEADER\n" && infos.back() != "") {
            infos.push_back(qgetline(qfile));
          }
          for (Int m = 0; m < 4; ++m) {
            reads(gfi.total_site[m],
                  info_get_prop(infos, ssprintf("DIMENSION_%d = ", m + 1)));
          }
          reads(gfi.trace, info_get_prop(infos, "LINK_TRACE = "));
          reads(gfi.plaq, info_get_prop(infos, "PLAQUETTE = "));
          std::string info;
          info = info_get_prop(infos, "CHECKSUM = ");
          if (info != "") {
            gfi.simple_checksum = read_crc32(info);
          }
          info = info_get_prop(infos, "CRC32HASH = ");
          if (info != "") {
            gfi.crc32 = read_crc32(info);
          }
          gfi.datatype = info_get_prop(infos, "DATATYPE = ");
          gfi.datatype = remove_trailing_newline(gfi.datatype);
          gfi.floating_point = info_get_prop(infos, "FLOATING_POINT = ");
          gfi.floating_point = remove_trailing_newline(gfi.floating_point);
        }
      }
    }
    qfclose(qfile);
  }
  bcast(gfi.total_site);
  bcast(gfi.trace);
  bcast(gfi.plaq);
  bcast(gfi.simple_checksum);
  bcast(gfi.crc32);
  bcast(gfi.floating_point);
  bcast(gfi.datatype);
}

template <typename T>
void twist_boundary_at_boundary(GaugeFieldT<T>& gf, double lmom, Int mu)
{
  TIMER_VERBOSE_FLOPS("twist_boundary_at_boundary");
  const Geometry& geo = gf.geo();
  const double amp = 2.0 * PI * lmom;
  const Int len = geo.total_site()[mu];
  // Host-only mutation: preserve gf's memory type and stage Cpu when needed.
  with_host_field(gf, [&](GaugeFieldT<T>& gf_host) {
    for (Int index = 0; index < geo.local_volume(); index++) {
      Coordinate xl = geo.coordinate_from_index(index);
      Coordinate xg = geo.coordinate_g_from_l(xl);
      if (xg[mu] == len - 1) {
        ColorMatrixT<T>& mat = gf_host.get_elem(xl, mu);
        mat *= ComplexT<T>(qpolar(1.0, amp));
      }
    }
  });
}

// GaugeTransform IO

struct API GaugeTransformInfo {
  std::string hdr_version;
  std::string storage_format;
  Coordinate total_site;
  crc32_t simple_checksum;
  std::string floating_point;
  Int data_per_site;
  std::string gf_type;
  double gf_accuracy;
  //
  GaugeTransformInfo() { init(); }
  //
  void init()
  {
    hdr_version = "1.0";
    storage_format = "1.0";
    total_site = Coordinate();
    simple_checksum = 0;
    floating_point = "IEEE64BIG";
    data_per_site = 18;
    gf_type = "COULOMB_T";
    gf_accuracy = 1e-14;
  }
};

API Long save_gauge_transform_cps(
    const Field& gt, const std::string& path,
    const GaugeTransformInfo& info_ = GaugeTransformInfo());

API Long load_gauge_transform_cps(Field& gt, const std::string& path);

inline std::string make_gauge_transform_header(
    const GaugeTransformInfo& info = GaugeTransformInfo())
{
  std::ostringstream out;
  // const std::string todo = "NOT yet implemented";
  out << "BEGIN_HEADER" << std::endl;
  out << "HDR_VERSION = " << info.hdr_version << std::endl;
  out << "STORAGE_FORMAT = " << info.storage_format << std::endl;
  out << "DIMENSION_1 = " << info.total_site[0] << std::endl;
  out << "DIMENSION_2 = " << info.total_site[1] << std::endl;
  out << "DIMENSION_3 = " << info.total_site[2] << std::endl;
  out << "DIMENSION_4 = " << info.total_site[3] << std::endl;
  out << "CHECKSUM = " << show_crc32(info.simple_checksum) << std::endl;
  out << "FLOATING_POINT = " << info.floating_point << std::endl;
  out << "DATA_PER_SITE = " << info.data_per_site << std::endl;
  out << "GF_TYPE = " << info.gf_type << std::endl;
  out << "GF_ACCURACY = " << info.gf_accuracy << std::endl;
  out << "END_HEADER" << std::endl;
  return out.str();
}

inline void read_gauge_transform_header(GaugeTransformInfo& info,
                                        const std::string& path)
{
  TIMER("read_gauge_transform_header");
  if (get_id_node() == 0) {
    QFile qfile = qfopen(path, "r");
    if (not qfile.null()) {
      const std::string header = "BEGIN_HEADER\n";
      std::vector<char> check_line(header.size(), 0);
      if (1 == qfread(check_line.data(), header.size(), 1, qfile)) {
        if (std::string(check_line.data(), check_line.size()) == header) {
          std::vector<std::string> infos;
          infos.push_back(header);
          while (infos.back() != "END_HEADER\n" && infos.back() != "") {
            infos.push_back(qgetline(qfile));
          }
          info.hdr_version =
              remove_trailing_newline(info_get_prop(infos, "HDR_VERSION = "));
          info.storage_format = remove_trailing_newline(
              info_get_prop(infos, "STORAGE_FORMAT = "));
          for (Int m = 0; m < 4; ++m) {
            reads(info.total_site[m],
                  info_get_prop(infos, ssprintf("DIMENSION_%d = ", m + 1)));
          }
          info.simple_checksum =
              read_crc32(info_get_prop(infos, "CHECKSUM = "));
          info.floating_point = remove_trailing_newline(
              info_get_prop(infos, "FLOATING_POINT = "));
          info.data_per_site =
              read_long(info_get_prop(infos, "DATA_PER_SITE = "));
          info.gf_type =
              remove_trailing_newline(info_get_prop(infos, "GF_TYPE = "));
          info.gf_accuracy = read_double(
              info_get_prop(infos, "GF_ACCURACY = ", "GF_ACCRUACY = "));
        }
      }
    }
    qfclose(qfile);
  }
  bcast(info.hdr_version);
  bcast(info.storage_format);
  bcast(info.total_site);
  bcast(info.simple_checksum);
  bcast(info.floating_point);
  bcast(info.data_per_site);
  bcast(info.gf_type);
  bcast(info.gf_accuracy);
}

}  // namespace qlat
