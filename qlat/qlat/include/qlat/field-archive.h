// vim: set ts=2 sw=2 expandtab:

#pragma once

// Template-free shuffled-fields archive support API (index/bit-set/metadata).

#include <errno.h>
#include <qlat-utils/qar.h>
#include <qlat-utils/qendian.h>
#include <qlat-utils/utils-io.h>
#include <qlat/field-format.h>
#include <qlat/field-shuffle.h>
#include <qlat/selected-field.h>
#include <qlat/selected-points.h>

namespace qlat
{  //

inline Coordinate get_default_serial_new_size_node(const Geometry& geo,
                                                   const Int max_num_ = 0)
{
  const Int num_node = geo.geon.num_node;
  const Int max_num =
      (max_num_ <= 0) or (max_num_ > num_node) ? num_node : max_num_;
  const Coordinate total_site = geo.total_site();
  Coordinate new_size_node = Coordinate(1, 1, 1, total_site[3]);
  while (max_num < new_size_node[3]) {
    if (new_size_node[3] % 2 == 0) {
      new_size_node[3] /= 2;
    } else if (new_size_node[3] % 3 == 0) {
      new_size_node[3] /= 3;
    } else if (new_size_node[3] % 5 == 0) {
      new_size_node[3] /= 5;
    } else if (new_size_node[3] % 7 == 0) {
      new_size_node[3] /= 7;
    } else if (new_size_node[3] % 11 == 0) {
      new_size_node[3] /= 11;
    } else if (new_size_node[3] % 13 == 0) {
      new_size_node[3] /= 13;
    } else {
      new_size_node[3] = 1;
    }
  }
  qassert(total_site % new_size_node == Coordinate());
  return new_size_node;
}

const Int DATA_READ_WRITE_NUMBER_OF_DIRECTORIES = 32;

API Int& dist_write_par_limit();

API Int& dist_read_par_limit();

API Int& get_force_field_write_sizeof_M();

API Int& get_incorrect_field_read_sizeof_M();

API bool& is_checksum_mismatch();

inline crc32_t dist_crc32(const std::vector<crc32_t>& crcs)
{
  std::vector<crc32_t> d = crcs;
  to_from_big_endian(get_data(d));
  return crc32(get_data_const(d));
}

inline Int dist_mkdir(const std::string& path, const Int num_node,
                      const mode_t mode = default_dir_mode())
{
  Int ret = 0;
  qmkdir_p(path, mode);
  for (Int i = 0; i < std::min(num_node, DATA_READ_WRITE_NUMBER_OF_DIRECTORIES);
       ++i) {
    const std::string dir = path + ssprintf("/%02d", i);
    ret += qmkdir(dir, mode);
  }
  return ret;
}

inline Int compute_dist_file_dir_id(const Int id_node, const Int num_node)
{
  const Int ndir = std::min(num_node, DATA_READ_WRITE_NUMBER_OF_DIRECTORIES);
  const Int dir_size = (num_node - 1) / ndir + 1;
  const Int id_dir = id_node / dir_size;
  qassert(0 <= id_dir && id_dir < ndir);
  return id_dir;
}

inline std::string dist_file_name(const std::string& path, const Int id_node,
                                  const Int num_node)
{
  return path + ssprintf("/%02d/%010d",
                         compute_dist_file_dir_id(id_node, num_node), id_node);
}

// ---------------------------------------------------

struct API BitSet {
  std::vector<unsigned char> bytes;
  size_t N;   // number of uncompressed elements
  size_t cN;  // number of compressed elements
  //
  BitSet()
  {
    N = 0;
    cN = 0;
  }
  BitSet(const size_t N_)
  {
    N = N_;
    cN = 0;
    clear(bytes);
    bytes.resize(1 + (N - 1) / 8, 0);
  }
  //
  void set(const void* pbytes, const size_t nbytes);
  //
  void set(const size_t idx, const bool v)
  {
    qassert(idx < N);
    if (v) {
      if (!get(idx)) {
        cN++;
      }
      bytes[idx / 8] |= 1 << (idx % 8);
    } else {
      if (get(idx)) {
        qassert(cN > 0);
        cN--;
      }
      bytes[idx / 8] &= ~(1 << (idx % 8));
    }
  }
  //
  bool get(const size_t idx) const
  {
    qassert(idx < N);
    return (bytes[idx / 8] & (1 << (idx % 8))) != 0;
  }
  //
  void set_f_rank(FieldRank& f_rank, const int64_t rank = 0);
  //
  bool check_f_rank(const FieldRank& f_rank);
  //
  void compress(const void* src, void* dst, size_t block_size) const;
  //
  void decompress(const void* src, void* dst, size_t block_size) const;
};

std::vector<char> bitset_decompress(const std::vector<char>& data,
                                    const Long local_volume);

BitSet mk_bitset_from_field_rank(const FieldRank& f_rank);

// ---------------------------------------------------

struct API FieldsSegmentInfo {
  Long offset_start;
  Long offset_stop;
  bool is_sparse_field;
  //
  FieldsSegmentInfo() { init(); }
  FieldsSegmentInfo(const Long offset_start_, const Long offset_stop_,
                    const bool is_sparse_field_)
  {
    init(offset_start_, offset_stop_, is_sparse_field_);
  }
  //
  void init()
  {
    offset_start = 0;
    offset_stop = 0;
    is_sparse_field = false;
  }
  void init(const Long offset_start_, const Long offset_stop_,
            const bool is_sparse_field_)
  {
    offset_start = offset_start_;
    offset_stop = offset_stop_;
    is_sparse_field = is_sparse_field_;
  }
};

struct API FieldsWriter {
  //
  // should only use ShuffledFieldsWriter
  //
  std::string path;
  GeometryNode geon;
  QFile qfile;
  bool is_little_endian;  // should be true
  //
  std::vector<std::string> fn_list;
  std::map<std::string, FieldsSegmentInfo> offsets_map;
  Long max_offset;
  //
  FieldsWriter() { init(); }
  //
  void init();
  void init(const std::string& path_, const GeometryNode& geon_,
            const bool is_append = false);
  //
  void close() { qfclose(qfile); }
};

struct API FieldsReader {
  //
  // should only use ShuffledFieldsReader
  //
  std::string path;
  GeometryNode geon;
  QFile qfile;
  bool is_little_endian;  // should be true
  //
  bool is_read_through;
  std::vector<std::string> fn_list;
  std::map<std::string, FieldsSegmentInfo> offsets_map;
  Long max_offset;
  //
  Long file_size;
  //
  FieldsReader() { init(); }
  //
  void init();
  void init(const std::string& path_, const GeometryNode& geon_);
  //
  void close() { qfclose(qfile); }
};

void fields_writer_dirs_geon_info(const GeometryNode& geon,
                                  const std::string& path,
                                  const mode_t mode = default_dir_mode());

Coordinate shuffled_fields_reader_size_node_info(const std::string& path);

void mkfile(FieldsReader& fr);

std::string get_file_path(FieldsReader& fr);

Long qfwrite_convert_endian(void* ptr, const size_t size, const size_t nmemb,
                            QFile& qfile, const bool is_little_endian);

Long write(FieldsWriter& fw, const std::string& fn, const Geometry& geo,
           const Vector<char> data, const bool is_sparse_field = false);

Long qfread_convert_endian(void* ptr, const size_t size, const size_t nmemb,
                           QFile& qfile, const bool is_little_endian);

bool read_tag(FieldsReader& fr, std::string& fn, Coordinate& total_site,
              crc32_t& crc, int64_t& data_len, bool& is_sparse_field);

Long read_data(FieldsReader& fr, std::vector<char>& data,
               const int64_t data_len, const crc32_t crc);

Long read_next(FieldsReader& fr, std::string& fn, Coordinate& total_site,
               std::vector<char>& data, bool& is_sparse_field);

Long read_skip_next(FieldsReader& fr, std::string& fn);

void read_through(FieldsReader& fr);

bool does_file_exist(const FieldsReader& fr, const std::string& fn);

bool does_file_exist(const FieldsWriter& fr, const std::string& fn);

Long read(FieldsReader& fr, const std::string& fn, Coordinate& total_site,
          std::vector<char>& data, bool& is_sparse_field);

Long read_skip(FieldsReader& fr, const std::string& fn);

Long check_file(FieldsReader& fr, const std::string& fn,
                const bool is_check_data);

Int flush(FieldsWriter& fw);

// -----------------

struct API ShuffledBitSet {
  FieldSelection fsel;
  ShufflePlan sp;
  std::vector<FieldSelection> fsels;
  std::vector<BitSet> vbs;
};

ShuffledBitSet mk_shuffled_bitset(const FieldRank& f_rank,
                                  const Coordinate& new_size_node);

ShuffledBitSet mk_shuffled_bitset(const FieldSelection& fsel,
                                  const Coordinate& new_size_node);

ShuffledBitSet mk_shuffled_bitset(const Coordinate& total_site,
                                  const PointsSelection& psel,
                                  const Coordinate& new_size_node);

ShuffledBitSet mk_shuffled_bitset(const FieldRank& f_rank,
                                  const PointsSelection& psel,
                                  const Coordinate& new_size_node);

// -----------------

struct API ShuffledFieldsWriter {
  std::string path;
  Coordinate new_size_node;
  std::vector<FieldsWriter> fws;
  QarFile qar_index;
  Long qar_index_idx;
  //
  ShuffledFieldsWriter() { init(); }
  ShuffledFieldsWriter(const std::string& path_,
                       const Coordinate& new_size_node_,
                       const bool is_append = false,
                       const bool is_removing_old = false)
  // interface function
  {
    init(path_, new_size_node_, is_append, is_removing_old);
  }
  //
  ~ShuffledFieldsWriter() { close(); }
  //
  void init();
  void init(const std::string& path_, const Coordinate& new_size_node_,
            const bool is_append = false, const bool is_removing_old = false);
  //
  void close();
};

struct API ShuffledFieldsReader {
  std::string path;
  Coordinate new_size_node;
  std::vector<FieldsReader> frs;
  //
  ShuffledFieldsReader()
  // interface function
  {
    init();
  }
  ShuffledFieldsReader(const std::string& path_,
                       const Coordinate& new_size_node_ = Coordinate())
  // interface function
  {
    init(path_, new_size_node_);
  }
  //
  ~ShuffledFieldsReader() { close(); }
  //
  void init();
  void init(const std::string& path_,
            const Coordinate& new_size_node_ = Coordinate());
  //
  void close();
};

// --------------------------------------------

std::string show(const ShuffledFieldsWriter& sfw);

using ShuffledFieldsWriterMap =
    std::map<Long, HandleGeneric<ShuffledFieldsWriter>>;

API ShuffledFieldsWriterMap& get_all_shuffled_fields_writer();

std::vector<std::string> show_all_shuffled_fields_writer();

void add_shuffled_fields_writer(ShuffledFieldsWriter& sfw);

void remove_shuffled_fields_writer(ShuffledFieldsWriter& sfw);

void close_all_shuffled_fields_writer();

// --------------------------------------------

std::string show(const ShuffledFieldsReader& sfr);

using ShuffledFieldsReaderMap =
    std::map<Long, HandleGeneric<ShuffledFieldsReader>>;

API ShuffledFieldsReaderMap& get_all_shuffled_fields_reader();

std::vector<std::string> show_all_shuffled_fields_reader();

void add_shuffled_fields_reader(ShuffledFieldsReader& sfr);

void remove_shuffled_fields_reader(ShuffledFieldsReader& sfr);

void close_all_shuffled_fields_reader();

// --------------------------------------------

typedef Cache<std::string, ShuffledFieldsReader> ShuffledFieldsReaderCache;

typedef Cache<std::string, ShuffledFieldsWriter> ShuffledFieldsWriterCache;

API ShuffledFieldsReaderCache& get_shuffled_fields_reader_cache();

API ShuffledFieldsWriterCache& get_shuffled_fields_writer_cache();

ShuffledFieldsReader& get_shuffled_fields_reader(
    const std::string& path, const Coordinate& new_size_node = Coordinate());

ShuffledFieldsWriter& get_shuffled_fields_writer(
    const std::string& path,
    const Coordinate& new_size_node = Coordinate(2, 2, 2, 4),
    const bool is_append = false, const bool is_removing_old = false);

inline void close_shuffled_fields_reader(const std::string& path)
{
  TIMER("close_all_shuffled_fields_reader");
  get_shuffled_fields_reader_cache().erase(path);
}

inline void close_shuffled_fields_writer(const std::string& path)
{
  TIMER("close_all_shuffled_fields_writer");
  get_shuffled_fields_writer_cache().erase(path);
}

inline void clear_shuffled_fields_reader_cache()
{
  TIMER_VERBOSE("clear_shuffled_fields_reader_cache");
  get_shuffled_fields_reader_cache().clear();
}

inline void clear_shuffled_fields_writer_cache()
{
  TIMER_VERBOSE("clear_shuffled_fields_writer_cache");
  get_shuffled_fields_writer_cache().clear();
}

// --------------------------------------------

Long flush(ShuffledFieldsWriter& sfw);

void read_through_sync_node(ShuffledFieldsReader& sfr);

bool does_file_exist_sync_node(const ShuffledFieldsReader& sfr,
                               const std::string& fn);

bool does_file_exist_sync_node(const ShuffledFieldsWriter& sfw,
                               const std::string& fn);

bool is_sparse_field_sync_node(const ShuffledFieldsReader& sfr,
                               const std::string& fn);

bool check_file_sync_node(ShuffledFieldsReader& sfr, const std::string& fn,
                          const bool is_check_data,
                          std::vector<Long>& final_offsets);

std::vector<std::string> list_fields(const ShuffledFieldsReader& sfr,
                                     bool is_skipping_check = false);

std::vector<std::string> list_fields(const ShuffledFieldsWriter& sfw,
                                     bool is_skipping_check = false);

Int truncate_fields_sync_node(const std::string& path,
                              const std::vector<std::string>& fns_keep,
                              const Coordinate& new_size_node = Coordinate());

void properly_truncate_fields_sync_node(
    std::vector<std::string>& fn_list,
    std::vector<std::vector<FieldsSegmentInfo>>& offsets_list,
    const std::string& path, const bool is_check_all, const bool is_only_check,
    const Coordinate& new_size_node);

std::vector<std::string> properly_truncate_fields_sync_node(
    const std::string& path, const bool is_check_all = false,
    const bool is_only_check = false,
    const Coordinate& new_size_node = Coordinate());

bool has_duplicates(const ShuffledFieldsReader& sfr);

// -----------------

std::string show_field_index(const std::string& fn,
                             const std::vector<FieldsSegmentInfo>& offsets);

void parse_field_index(std::string& fn,
                       std::vector<FieldsSegmentInfo>& all_offsets,
                       const std::string& field_index_content);

std::vector<FieldsSegmentInfo> collect_fields_offsets(
    const ShuffledFieldsWriter& sfw, const std::string& fn);

std::vector<FieldsSegmentInfo> collect_fields_offsets(
    const ShuffledFieldsReader& sfr, const std::string& fn);

bool populate_fields_offsets(ShuffledFieldsReader& sfr, const std::string& fn,
                             const std::vector<FieldsSegmentInfo>& offsets);

void load_all_fields_index(
    std::vector<std::string>& fn_list,
    std::vector<std::vector<FieldsSegmentInfo>>& all_offsets_list,
    QarFile& qar_index);

void save_fields_index(QarFile& qar_index, const Long idx,
                       const std::string& fn,
                       const std::vector<FieldsSegmentInfo>& offsets);

void save_fields_index(ShuffledFieldsWriter& sfw, const std::string& fn);

void fields_build_index(const ShuffledFieldsReader& sfr);

void fields_build_index(const std::string& path);

// -----------------

bool does_file_exist_sync_node(const std::string& path, const std::string& fn);

// --------------------

}  // namespace qlat
