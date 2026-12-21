#include <qlat-utils/mpi-auto.h>

#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "qlat-utils/rng-state.h"

namespace qlat
{  //

namespace
{  //

// Fixed-size wire record: one allgather exchanges lengths and priorities; the
// selected message is broadcast only when at least one rank supplied an error.
struct MpiAutoErrorRecord {
  std::uint64_t length;
  std::int64_t priority;
};

}  // namespace

void sync_node(const Long shift)
{
  TIMER("sync_node(shift)");
  RngState& rs = get_sync_node_rs();
  const Long rand_limit = 1024L * 1024L * 1024L;
  const Long v = rand_gen(rs) % rand_limit + shift;
  Long s = v;
  glb_sum_val(s);
  qassert(s == v * get_num_node());
}

void sync_node(const std::string& tag)
{
  TIMER("sync_node(tag)");
  RngState& rs = get_sync_node_rs();
  RngState rs_tag = rs.split(tag);
  const Long rand_limit = 1024L * 1024L * 1024L;
  const Long v = rand_gen(rs) % rand_limit + rand_gen(rs_tag) % rand_limit;
  Long s = v;
  glb_sum_val(s);
  qassert(s == v * get_num_node());
}

std::string mpi_auto_error(const std::string& local_error, const Int priority)
{
  if (get_num_node() <= 1) {
    return local_error;
  }
  const Int num_node = get_num_node();
  MpiAutoErrorRecord local{};
  local.length = (std::uint64_t)local_error.size();
  local.priority = (std::int64_t)priority;
  std::vector<MpiAutoErrorRecord> records((std::size_t)num_node);
  Int ret = allgather_byte_vec(records.data(), &local,
                               (Long)sizeof(MpiAutoErrorRecord));
  if (ret != 0) {
    throw std::runtime_error("mpi_auto_error: error allgather failed");
  }
  std::size_t best = records.size();
  for (std::size_t i = 0; i < records.size(); ++i) {
    if (records[i].length == 0) {
      continue;
    }
    if (best == records.size() or
        records[i].priority > records[best].priority) {
      best = i;
    }
  }
  if (best == records.size()) {
    return std::string();
  }
  const std::uint64_t n = records[best].length;
  if (n >= (std::uint64_t)std::numeric_limits<Int>::max()) {
    throw std::runtime_error("mpi_auto_error: agreed error message too large");
  }
  std::string selected;
  if ((std::size_t)get_id_node() == best) {
    selected = local_error;
  } else {
    selected.resize((std::size_t)n);
  }
  ret = bcast_byte_vec(selected.empty() ? nullptr : &selected[0], (Long)n,
                       (Int)best);
  if (ret != 0) {
    throw std::runtime_error("mpi_auto_error: error message bcast failed");
  }
  return selected;
}

// ----------------------------

Int glb_sum_long_vec_local(void* ptr, const Long size)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  return 0;
}

Int glb_sum_long_vec(void* ptr, const Long size)
{
  return get_glb_sum_long_vec_ptr()(ptr, size);
}

Int glb_sum_vec(Vector<Long> vec)
{
  return glb_sum_long_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(Long& x) { return glb_sum_long_vec(&x, sizeof(Long)); }

// ----------------------------

Int glb_sum_int_vec_local(void* ptr, const Long size)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  return 0;
}

Int glb_sum_int_vec(void* ptr, const Long size)
{
  return get_glb_sum_int_vec_ptr()(ptr, size);
}

Int glb_sum_vec(Vector<Int> vec)
{
  return glb_sum_int_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(Int& x) { return glb_sum_int_vec(&x, sizeof(Int)); }

// ----------------------------

Int glb_sum_real_d_vec_local(void* ptr, const Long size)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  return 0;
}

Int glb_sum_real_d_vec(void* ptr, const Long size)
{
  return get_glb_sum_real_d_vec_ptr()(ptr, size);
}

Int glb_sum_vec(Vector<RealD> vec)
{
  return glb_sum_real_d_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(RealD& x) { return glb_sum_real_d_vec(&x, sizeof(RealD)); }

// -------------------

Int glb_sum_real_f_vec_local(void* ptr, const Long size)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  return 0;
}

Int glb_sum_real_f_vec(void* ptr, const Long size)
{
  return get_glb_sum_real_f_vec_ptr()(ptr, size);
}

Int glb_sum_vec(Vector<RealF> vec)
{
  return glb_sum_real_f_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(RealF& x) { return glb_sum_real_f_vec(&x, sizeof(RealF)); }

// -------------------

Int glb_sum_vec(Vector<ComplexD> vec)
{
  return glb_sum_real_d_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(ComplexD& x)
{
  return glb_sum_real_d_vec(&x, sizeof(ComplexD));
}

Int glb_sum_vec(Vector<ComplexF> vec)
{
  return glb_sum_real_f_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(ComplexF& x)
{
  return glb_sum_real_f_vec(&x, sizeof(ComplexF));
}

// -------------------

Int glb_sum_byte_vec_local(void* ptr, const Long size)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  return 0;
}

Int glb_sum_byte_vec(void* ptr, const Long size)
{
  return get_glb_sum_byte_vec_ptr()(ptr, size);
}

Int glb_sum_vec(Vector<Char> vec)
{
  return glb_sum_byte_vec(vec.data(), vec.data_size());
}

Int glb_sum_val(Char& x) { return glb_sum_byte_vec(&x, sizeof(Char)); }

// ----------------------------

Int allgather_byte_vec_local(void* recvbuf, const void* sendbuf,
                             const Long size)
{
  assert(recvbuf != NULL);
  assert(sendbuf != NULL or size == 0);
  assert(size >= 0);
  assert(get_num_node() == 1);
  if (size > 0 and recvbuf != sendbuf) {
    std::memcpy(recvbuf, sendbuf, (size_t)size);
  }
  return 0;
}

Int allgather_byte_vec(void* recvbuf, const void* sendbuf, const Long size)
{
  return get_allgather_byte_vec_ptr()(recvbuf, sendbuf, size);
}

// ----------------------------

Int allgatherv_byte_vec_local(void* recvbuf, const void* sendbuf,
                              const Long size, const Long* recv_sizes)
{
  assert(recvbuf != NULL);
  assert(sendbuf != NULL or size == 0);
  assert(recv_sizes != NULL);
  assert(size >= 0);
  assert(get_num_node() == 1);
  assert(recv_sizes[0] == size);
  if (size > 0 and recvbuf != sendbuf) {
    std::memcpy(recvbuf, sendbuf, (size_t)size);
  }
  return 0;
}

Int allgatherv_byte_vec(void* recvbuf, const void* sendbuf, const Long size,
                        const Long* recv_sizes)
{
  return get_allgatherv_byte_vec_ptr()(recvbuf, sendbuf, size, recv_sizes);
}

// ----------------------------

Int bcast_byte_vec_local(void* ptr, const Long size, const Int root)
{
  assert(ptr != NULL);
  assert(size >= 0);
  assert(root == 0);
  assert(get_num_node() == 1);
  return 0;
}

Int bcast_byte_vec(void* ptr, const Long size, const Int root)
{
  return get_bcast_byte_vec_ptr()(ptr, size, root);
}

Int bcast_vec(Vector<Char> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<Long> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<Int> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<RealD> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<RealF> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<ComplexD> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

Int bcast_vec(Vector<ComplexF> vec, const Int root)
{
  return bcast_byte_vec(vec.data(), vec.data_size(), root);
}

// ----------------------------

Int bcast_val(Long& data, const Int root)
{
  return bcast_byte_vec(&data, sizeof(Long), root);
}

Int bcast_val(std::string& data, const Int root)
{
  TIMER("bcast_val(str)");
  if (get_num_node() == 1) {
    return 0;
  }
  Long size = data.size();
  Int ret = bcast_val(size, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    qassert((Long)data.size() == size);
  } else {
    data.resize(size);
  }
  if (size == 0) {
    return 0;
  }
  Vector<Char> vec((Char*)&data[0], data.size());
  return bcast_vec(vec, root);
}

Int bcast_val(std::vector<std::string>& data, const Int root)
{
  TIMER("bcast_val(vec<str>)");
  if (get_num_node() == 1) {
    return 0;
  }
  Long size = data.size();
  Int ret = bcast_val(size, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    qassert((Long)data.size() == size);
  } else {
    data.resize(size);
  }
  for (Long i = 0; i < size; ++i) {
    ret = bcast_val(data[i], root);
    if (ret != 0) {
      return ret;
    }
  }
  return 0;
}

template <typename T>
Int bcast_val_tt(std::vector<T>& data, const Int root)
{
  if (get_num_node() == 1) {
    return 0;
  }
  Long size = data.size();
  Int ret = bcast_val(size, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    qassert((Long)data.size() == size);
  } else {
    data.resize(size);
  }
  if (size == 0) {
    return 0;
  }
  Vector<Char> vec((Char*)&data[0], data.size() * sizeof(T));
  return bcast_vec(vec, root);
}

Int bcast_val(std::vector<Int>& data, const Int root)
{
  TIMER("bcast_val(vec<Int>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<Long>& data, const Int root)
{
  TIMER("bcast_val(vec<Long>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<RealD>& data, const Int root)
{
  TIMER("bcast_val(vec<RealD>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<RealF>& data, const Int root)
{
  TIMER("bcast_val(vec<RealF>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<ComplexD>& data, const Int root)
{
  TIMER("bcast_val(vec<ComplexD>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<ComplexF>& data, const Int root)
{
  TIMER("bcast_val(vec<ComplexF>)");
  return bcast_val_tt(data, root);
}

Int bcast_val(std::vector<std::vector<RealD>>& data, const Int root)
{
  TIMER("bcast_val(vec<vec<RealD>>)");
  if (get_num_node() == 1) {
    return 0;
  }
  Long size = data.size();
  Int ret = bcast_val(size, root);
  if (ret != 0) {
    return ret;
  }
  if (get_id_node() == root) {
    qassert((Long)data.size() == size);
  } else {
    data.resize(size);
  }
  for (Long i = 0; i < size; ++i) {
    ret = bcast_val(data[i], root);
    if (ret != 0) {
      return ret;
    }
  }
  return 0;
}

RngState& get_sync_node_rs_local()
{
  static RngState rs("sync_node_local");
  return rs;
}

RngStatePtr& get_sync_node_rs_ptr()
{
  static RngStatePtr ptr = &get_sync_node_rs_local();
  return ptr;
}

MpiSumFuncPtr& get_glb_sum_long_vec_ptr()
{
  static MpiSumFuncPtr ptr = glb_sum_long_vec_local;
  return ptr;
}

MpiSumFuncPtr& get_glb_sum_int_vec_ptr()
{
  static MpiSumFuncPtr ptr = glb_sum_int_vec_local;
  return ptr;
}

MpiSumFuncPtr& get_glb_sum_real_d_vec_ptr()
{
  static MpiSumFuncPtr ptr = glb_sum_real_d_vec_local;
  return ptr;
}

MpiSumFuncPtr& get_glb_sum_real_f_vec_ptr()
{
  static MpiSumFuncPtr ptr = glb_sum_real_f_vec_local;
  return ptr;
}

MpiSumFuncPtr& get_glb_sum_byte_vec_ptr()
{
  static MpiSumFuncPtr ptr = glb_sum_byte_vec_local;
  return ptr;
}

MpiAllgatherFuncPtr& get_allgather_byte_vec_ptr()
{
  static MpiAllgatherFuncPtr ptr = allgather_byte_vec_local;
  return ptr;
}

MpiAllgathervFuncPtr& get_allgatherv_byte_vec_ptr()
{
  static MpiAllgathervFuncPtr ptr = allgatherv_byte_vec_local;
  return ptr;
}

MpiBcastFuncPtr& get_bcast_byte_vec_ptr()
{
  static MpiBcastFuncPtr ptr = bcast_byte_vec_local;
  return ptr;
}

}  // namespace qlat
