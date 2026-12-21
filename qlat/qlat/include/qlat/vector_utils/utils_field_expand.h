// utils_field_expand.h
// Gen Wang
// Apr. 2024

#ifndef UTILS_FIELD_EXPAND_H
#define UTILS_FIELD_EXPAND_H
#pragma once

#include <mpi.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>

#include <iterator>
#include <type_traits>
#include <typeinfo>

#include "utils_float_type.h"
#include "utils_mpi.h"
#include "utils_read_txt.h"
#include "utils_vector_GPU.h"

#define MAX_EXPAND_BUF 64

namespace qlat
{

void setup_expand(const Geometry& geo, const Int multiplicity,
                  qlat::vector<Long>& pack_send, qlat::vector<Long>& pack_recv,
                  const SetMarksField& set_marks_field = set_marks_field_all,
                  const std::string& tag = std::string(""));
void set_marks_field_dir(CommMarks& marks, const Geometry& geo,
                         const Int multiplicity, const std::string& tag);

enum QEXPAND_DIR {
  dirFULL = -1000,  // Full expansion with corners.
  dirmt = -4,       // Negative t direction only.
  dirmz = -3,       // Negative z direction only.
  dirmy = -2,       // Negative y direction only.
  dirmx = -1,       // Negative x direction only.
  dirx = 0,         // Positive x direction only.
  diry = 1,         // Positive y direction only.
  dirz = 2,         // Positive z direction only.
  dirt = 3,         // Positive t direction only.
  dirL = 500,       // All negative directions: -x, -y, -z, -t.
  dirR = 501,       // All positive directions: +x, +y, +z, +t.
  dirXY = 600,      // Positive and negative x/y directions.
  dirYZ = 601,      // Positive and negative y/z directions.
  dirXZ = 602,      // Positive and negative x/z directions.
  dirXYZ = 603,     // Positive and negative x/y/z directions.
  dirX = 604,       // Positive and negative x directions.
  dirY = 605,       // Positive and negative y directions.
  dirZ = 606,       // Positive and negative z directions.
  dirT = 607,       // Positive and negative t directions.
  dirxy = 608,      // Positive x/y directions only.
  diryz = 609,      // Positive y/z directions only.
  dirxz = 610,      // Positive x/z directions only.
  dirxyz = 611,     // Positive x/y/z directions only.
  dirmxy = 612,     // Negative x/y directions only.
  dirmyz = 613,     // Negative y/z directions only.
  dirmxz = 614,     // Negative x/z directions only.
  dirmxyz = 615,    // Negative x/y/z directions only.
  dirXYZT = 616,    // Positive and negative x/y/z/t directions, no corners.
};

inline bool is_expand_plane_dir(const Int dir)
{
  return (dirmt <= dir and dir <= dirt) or dir == dirL or dir == dirR or
         dir == dirXY or dir == dirYZ or dir == dirXZ or dir == dirXYZ or
         dir == dirX or dir == dirY or dir == dirZ or dir == dirT or
         dir == dirxy or dir == diryz or dir == dirxz or dir == dirxyz or
         dir == dirmxy or dir == dirmyz or dir == dirmxz or dir == dirmxyz or
         dir == dirXYZT;
}

inline std::string expand_plane_dir_tag(const Int dir)
{
  if (dir == dirmt) {
    return std::string("dirmt");
  }
  if (dir == dirmz) {
    return std::string("dirmz");
  }
  if (dir == dirmy) {
    return std::string("dirmy");
  }
  if (dir == dirmx) {
    return std::string("dirmx");
  }
  if (dir == dirx) {
    return std::string("dirx");
  }
  if (dir == diry) {
    return std::string("diry");
  }
  if (dir == dirz) {
    return std::string("dirz");
  }
  if (dir == dirt) {
    return std::string("dirt");
  }
  if (dir == dirL) {
    return std::string("dirL");
  }
  if (dir == dirR) {
    return std::string("dirR");
  }
  if (dir == dirXY) {
    return std::string("dirXY");
  }
  if (dir == dirYZ) {
    return std::string("dirYZ");
  }
  if (dir == dirXZ) {
    return std::string("dirXZ");
  }
  if (dir == dirXYZ) {
    return std::string("dirXYZ");
  }
  if (dir == dirX) {
    return std::string("dirX");
  }
  if (dir == dirY) {
    return std::string("dirY");
  }
  if (dir == dirZ) {
    return std::string("dirZ");
  }
  if (dir == dirT) {
    return std::string("dirT");
  }
  if (dir == dirXYZT) {
    return std::string("dirXYZT");
  }
  if (dir == dirxy) {
    return std::string("dirxy");
  }
  if (dir == diryz) {
    return std::string("diryz");
  }
  if (dir == dirxz) {
    return std::string("dirxz");
  }
  if (dir == dirxyz) {
    return std::string("dirxyz");
  }
  if (dir == dirmxy) {
    return std::string("dirmxy");
  }
  if (dir == dirmyz) {
    return std::string("dirmyz");
  }
  if (dir == dirmxz) {
    return std::string("dirmxz");
  }
  if (dir == dirmxyz) {
    return std::string("dirmxyz");
  }
  Qassert(false);
  return std::string("");
}

inline std::vector<std::string>& expand_tags()
{
  static std::vector<std::string> tagL = {
      "dirmt",   "dirmz", "dirmy", "dirmx",  "dirx",   "diry",   "dirz",
      "dirt",    "dirL",  "dirR",  "dirT",   "dirZ",   "dirY",   "dirX",
      "dirxy",   "diryz", "dirxz", "dirxyz", "dirmxy", "dirmyz", "dirmxz",
      "dirmxyz", "dirXY", "dirYZ", "dirXZ",  "dirXYZ", "dirXYZT"};
  return tagL;
}

struct expand_index_buf {
  qlat::vector<Long> pack_send;
  qlat::vector<Long> pack_recv;
  Int Multiplicity;  // record numbers
  // const long Nindex;
  expand_index_buf()
  {
    pack_send.resize(0);
    pack_recv.resize(0);
  }
  //
  expand_index_buf(const Geometry& geo_, const Int multiplicity,
                   const std::string& tag)
  {
    // const Int multiplicity = 1;//always 1 for the buffers reuse
    Multiplicity = multiplicity;
    if (tag == std::string("")) {
      setup_expand(geo_, multiplicity, pack_send, pack_recv,
                   set_marks_field_all, tag);
    } else {
      setup_expand(geo_, multiplicity, pack_send, pack_recv,
                   set_marks_field_dir, tag);
    }
  }
  //
  ~expand_index_buf()
  {
    pack_send.resize(0);
    pack_recv.resize(0);
  }
};

// buffers for expand index
struct expand_index_Key {
  Geometry geo;
  Int multiplicity;
  std::string tag;
  expand_index_Key(const Geometry& geo_, const Int multiplicity_,
                   const std::string& tag_)
  {
    geo = geo_;
    multiplicity = multiplicity_;
    tag = tag_;
  }
};

bool operator<(const expand_index_Key& x, const expand_index_Key& y);

inline Cache<expand_index_Key, expand_index_buf>& get_expand_index_buf_cache()
{
  static Cache<expand_index_Key, expand_index_buf> cache("expand_index_Key",
                                                         MAX_EXPAND_BUF + 1);
  return cache;
}

inline expand_index_buf& get_expand_index_buf_plan(const expand_index_Key& ekey)
{
  if (!get_expand_index_buf_cache().has(ekey)) {
    get_expand_index_buf_cache()[ekey] =
        expand_index_buf(ekey.geo, ekey.multiplicity, ekey.tag);
  }
  expand_index_buf& buf = get_expand_index_buf_cache()[ekey];
  return buf;
}

inline expand_index_buf& get_expand_index_buf_plan(const Geometry& geo,
                                                   const Int multiplicity,
                                                   const std::string& tag)
{
  expand_index_Key ekey(geo, multiplicity, tag);
  return get_expand_index_buf_plan(ekey);
}

inline void clear_expand_plan_cache() { get_expand_index_buf_cache().clear(); }

// MPIs for expansion
inline std::vector<MPI_Request>& get_expand_buffer_reqs_send()
{
  static std::vector<MPI_Request> reqs_send;
  return reqs_send;
}

inline std::vector<MPI_Request>& get_expand_buffer_reqs_recv()
{
  static std::vector<MPI_Request> reqs_recv;
  return reqs_recv;
}

/*
  buffer for  field expansions
  index  : store the inx for send, recv copies, will be reused for other buffers
  bs, br : buffers for MPIs
  pres   : result memory locations
  dsize  : the length of each elements copied
*/
struct expand_field_buffer {
  Geometry geo;
  std::string tag;
  // expand_index_buf* index;
  qlat::vector<int8_t> bs;
  qlat::vector<int8_t> br;
  int8_t* pres;
  size_t dsize;  // in terms of size of char
  bool initialized;
  //
  expand_field_buffer()
  {
    init();
    bs.resize(0);
    br.resize(0);
  }
  //
  // clear the plan
  inline void init()
  {
    // index = NULL;
    pres = NULL;
    dsize = 0;
    tag = std::string("");
    initialized = false;
  }
  //
  inline Long get_flops()
  {
    if (!initialized) {
      return 0;
    }
    expand_index_buf& ebuf = get_expand_index_buf_plan(geo, 1, tag);
    // const expand_index_buf& ebuf = *index;
    const Long Nsend = ebuf.pack_send.size() / 2;
    const Long Nrecv = ebuf.pack_recv.size() / 2;
    return (Nsend + Nrecv) * dsize / 2;
  }
  //
  template <typename T>
  void init(const Geometry& geo_, const std::string& tag_, T* res,
            const Int MULTI, const Int GPU)
  {
    dsize = MULTI * sizeof(T);
    Qassert(dsize % sizeof(int8_t) == 0);
    //
    geo = geo_;
    tag = tag_;
    const expand_index_buf& ebuf = get_expand_index_buf_plan(geo, 1, tag);
    const Long Nsend = ebuf.pack_send.size() / 2;
    const Long Nrecv = ebuf.pack_recv.size() / 2;
    const Long Ns = Nsend * dsize / sizeof(int8_t);
    const Long Nr = Nrecv * dsize / sizeof(int8_t);
    //
    Qassert(GPU == 1 or GPU == 0);
    //
    if (GPU == 1) {
      if (bs.get_mem_type() != MemType::Acc or bs.size() < Ns or
          br.size() < Nr) {
        bs.set_mem_type(MemType::Acc);
        br.set_mem_type(MemType::Acc);
        bs.resize(Ns);
        br.resize(Nr);
      }
    }
    //
    if (GPU == 0) {
      if (bs.get_mem_type() != MemType::Cpu or bs.size() < Ns or
          br.size() < Nr) {
        bs.set_mem_type(MemType::Cpu);
        br.set_mem_type(MemType::Cpu);
        bs.resize(Ns);
        br.resize(Nr);
      }
    }
    //
    Qassert(bs.get_mem_type() == br.get_mem_type());
    //
    pres = (int8_t*)res;
    // index = &ebuf;
    initialized = true;
  }
  //
  inline Long buf_size() { return (bs.size() + br.size()) * sizeof(char); }
  //
  inline void buf_clean()
  {
    bs.resize(0);
    br.resize(0);
  }
  //
  // type 0 : first copy, 1 : second copy
  template <typename T>
  void excute_copyT(Int type, Int MULTI)
  {
    TIMER_FLOPS("expand_field_buffer excute_copy");
    Qassert(initialized);
    Qassert(bs.size() > 0 and br.size() > 0 and
            bs.get_mem_type() == br.get_mem_type());
    MemType mem_type = MemType::Acc;
    // Int GPU = 1;
    if (bs.get_mem_type() == MemType::Cpu or
        bs.get_mem_type() == MemType::Comm) {
      mem_type = MemType::Cpu;
    }
    //
    T* sP = (T*)get_vector_data_ptr(bs);
    const T* rP = (const T*)get_vector_data_ptr(br);
    T* res = (T*)pres;
    //
    const expand_index_buf& ebuf = get_expand_index_buf_plan(geo, 1, tag);
    // const expand_index_buf& ebuf = *index;
    const Long* pack_send = get_vector_data_ptr(ebuf.pack_send);
    const Long* pack_recv = get_vector_data_ptr(ebuf.pack_recv);
    //
    const Long Nsend = ebuf.pack_send.size() / 2;
    const Long Nrecv = ebuf.pack_recv.size() / 2;
    //
    if (type == 0) {
      qmem_for(isp, Nsend, mem_type, {
        const Long ri = pack_send[isp * 2 + 0] * MULTI;  // offset with MULTI
        const Long si = pack_send[isp * 2 + 1] * MULTI;
        for (Int n = 0; n < MULTI; n++) {
          sP[ri + n] = res[si + n];
        }
      });
      timer.flops += Nsend * MULTI * sizeof(T);
    }
    //
    if (type == 1) {
      qmem_for(isp, Nrecv, mem_type, {
        const Long ri = pack_recv[isp * 2 + 0] * MULTI;
        const Long si = pack_recv[isp * 2 + 1] * MULTI;
        for (Int n = 0; n < MULTI; n++) {
          res[ri + n] = rP[si + n];
        }
      });
      init();
      timer.flops += Nrecv * MULTI * sizeof(T);
    }
  }
  //
  inline void excute_copy(Int type)
  {
    if (!initialized) {
      return;
    }
    bool find = false;
    if (!find and dsize % sizeof(int64_t) == 0) {
      excute_copyT<int64_t>(type, dsize / sizeof(int64_t));
      find = true;
    }
    if (!find and dsize % sizeof(int32_t) == 0) {
      excute_copyT<int32_t>(type, dsize / sizeof(int32_t));
      find = true;
    }
    if (!find and dsize % sizeof(int16_t) == 0) {
      excute_copyT<int16_t>(type, dsize / sizeof(int16_t));
      find = true;
    }
    if (!find and dsize % sizeof(int8_t) == 0) {
      excute_copyT<int8_t>(type, dsize / sizeof(int8_t));
      find = true;
    }
    if (!find and dsize % sizeof(float) == 0) {
      excute_copyT<float>(type, dsize / sizeof(float));
      find = true;
    }
    if (!find and dsize % sizeof(char) == 0) {
      excute_copyT<char>(type, dsize / sizeof(char));
      find = true;
    }
    Qassert(find == true);
  }
};

inline std::vector<expand_field_buffer>& get_expand_buffer_full_list()
{
  static std::vector<expand_field_buffer> bufs;
  if (bufs.size() != MAX_EXPAND_BUF) {
    bufs.resize(MAX_EXPAND_BUF);
  };
  return bufs;
}

inline void clean_expand_buffer_vecs()
{
  //
  static const Long max_bytes = Long(
      get_env_double_default("q_expand_buffer_size", 0.5) * 1024 * 1024 * 1024);
  std::vector<expand_field_buffer>& bufs = get_expand_buffer_full_list();
  Long total_size = 0;
  bool clean = false;
  //
  for (unsigned int i = 0; i < bufs.size(); i++) {
    if (!bufs[i].initialized) {
      continue;
    }
    total_size += bufs[i].buf_size();
    if (total_size > max_bytes) {
      clean = true;
    }
    if (clean) {
      TIMER("clean_expand_buffer_vecs");
      bufs[i].buf_clean();
    }
  }
}

inline void expand_buffer_wait_mpi()
{
  TIMER_FLOPS("expand_buffer_wait_mpi");
  std::vector<expand_field_buffer>& bufs = get_expand_buffer_full_list();
  std::vector<MPI_Request>& reqs_recv = get_expand_buffer_reqs_recv();
  std::vector<MPI_Request>& reqs_send = get_expand_buffer_reqs_send();
  static Int do_comm_step = qlat::get_env_long_default(
      std::string("qlat_field_expand_buffer_AMD"), 0);
  Qassert(do_comm_step == 1 or do_comm_step == 0);
  if (do_comm_step == 0) {
    mpi_waitall(reqs_recv);  // receive done and write
    for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
      timer.flops += bufs[i].get_flops();
      bufs[i].excute_copy(1);
    }
    mpi_waitall(reqs_send);  // send    done and write
  }
  // copy after communications to avoid bad news on AMD GPUs...
  if (do_comm_step == 1) {
    mpi_waitall(reqs_recv);  // receive done and write
    mpi_waitall(reqs_send);  // send    done and write
    for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
      timer.flops += bufs[i].get_flops();
      bufs[i].excute_copy(1);
    }
  }
  reqs_send.resize(0);
  reqs_recv.resize(0);
  clean_expand_buffer_vecs();
}

template <typename T>
inline expand_field_buffer& expand_buffer(const Geometry& geo,
                                          const std::string& tag, T* res,
                                          const Int MULTI, const Int GPU,
                                          Int& idx)
{
  std::vector<expand_field_buffer>& bufs = get_expand_buffer_full_list();
  // check if res is already in buffer or not
  static Int do_comm_default = qlat::get_env_long_default(
      std::string("qlat_field_expand_buffer_asyn"), 1);
  Qassert(do_comm_default == 0 or do_comm_default == 1);
  Int do_comm = 1 - do_comm_default;
  for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
    if (bufs[i].initialized) {
      if (&bufs[i].pres[0] == (int8_t*)&res[0]) {
        do_comm = 1;
      }
    }
  }
  // if not found then do all mpi and return 0
  if (do_comm == 0) {
    for (Int i = 0; i < MAX_EXPAND_BUF; i++) {
      if (!bufs[i].initialized) {
        bufs[i].init(geo, tag, res, MULTI, GPU);
        idx = i;
        return bufs[i];
      }
    }
    do_comm = 1;
  }
  if (do_comm == 1) {
    expand_buffer_wait_mpi();
    idx = 0;
    bufs[idx].init(geo, tag, res, MULTI, GPU);
    return bufs[idx];
  }
  // qmessage("Compile with larger MAX_EXPAND_BUF!\n");
  // won't reach here to avoid warning
  Qassert(do_comm == 0);
  return bufs[0];
}

template <typename M>
void refresh_expanded_GPUT_v0(
    M* res, const Geometry& geo, const Int MULTI,
    const SetMarksField& set_marks_field = set_marks_field_all,
    const std::string& tag = std::string(""), Int GPU = 1,
    const QBOOL dummy = QTRUE)
{
  Qassert(sizeof(M) % sizeof(RealD) == 0);
  (void)dummy;
  // const Int MULTI = geo.multiplicity;
  const Long mpi_size = MULTI * sizeof(M) / sizeof(RealD);
  const Int multiplicity = 1;  // always 1 for the buffers reuse
  //
  const CommPlan& plan = get_comm_plan(set_marks_field, tag, geo, multiplicity);
  const Long total_bytes =
      (plan.total_recv_size + plan.total_send_size) * sizeof(M);
  if (0 == total_bytes) {
    return;
  }
  TIMER_FLOPS("refresh_expanded_GPU");
  timer.flops += total_bytes * MULTI / 2;
  //
  std::vector<MPI_Request> reqs_send;
  std::vector<MPI_Request> reqs_recv;
  //
  const MemType mem_type = GPU == 1 ? MemType::Acc : MemType::Cpu;
  qlat::vector_gpu<int8_t>& sbuf =
      qlat::get_vector_gpu_plan<int8_t>(0, std::string("general_buf0"), GPU);
  qlat::vector_gpu<int8_t>& rbuf =
      qlat::get_vector_gpu_plan<int8_t>(0, std::string("general_buf1"), GPU);
  expand_index_buf& ebuf = get_expand_index_buf_plan(geo, multiplicity, tag);
  Qassert(ebuf.pack_send.size() == 2 * plan.total_send_size and
          ebuf.pack_recv.size() == 2 * plan.total_recv_size);
  //
  const Long Nsend = plan.total_send_size;
  const Long Nrecv = plan.total_recv_size;
  //
  sbuf.resizeL(Nsend * MULTI * sizeof(M) / sizeof(int8_t));
  rbuf.resizeL(Nrecv * MULTI * sizeof(M) / sizeof(int8_t));
  //
  M* sP = (M*)&sbuf[0];
  M* rP = (M*)&rbuf[0];
  //
  ////setup reciev
  const Int mpi_tag = QLAT_VECTOR_UTILS_MPI_TAG;
  for (size_t i = 0; i < plan.recv_msg_infos.size(); ++i) {
    const CommMsgInfo& cmi = plan.recv_msg_infos[i];
    mpi_irecv(&rP[cmi.buffer_idx * MULTI], cmi.size * mpi_size, MPI_DOUBLE,
              cmi.id_node, mpi_tag, get_comm(), reqs_recv);
  }
  //
  // qlat::vector<long > pack_infos;
  Long* pack_send = get_vector_data_ptr(ebuf.pack_send);
  Long* pack_recv = get_vector_data_ptr(ebuf.pack_recv);
  //
  qmem_for(isp, Nsend, mem_type, {
    Long ri = pack_send[isp * 2 + 0] * MULTI;  // offset with multivec
    Long si = pack_send[isp * 2 + 1] * MULTI;
    for (Int n = 0; n < MULTI; n++) {
      sP[ri + n] = res[si + n];
    }
  });
  //
  {
    // TIMER("refresh_expanded-comm-init");
    for (size_t i = 0; i < plan.send_msg_infos.size(); ++i) {
      const CommMsgInfo& cmi = plan.send_msg_infos[i];
      mpi_isend(&sP[cmi.buffer_idx * MULTI], cmi.size * mpi_size, MPI_DOUBLE,
                cmi.id_node, mpi_tag, get_comm(), reqs_send);
    }
  }
  //
  mpi_waitall(reqs_recv);  ////receive done and write
  static Int do_comm_step = qlat::get_env_long_default(
      std::string("qlat_field_expand_buffer_AMD"), 0);
  Qassert(do_comm_step == 0 or do_comm_step == 1);
  if (do_comm_step == 1) {
    mpi_waitall(reqs_send);
  }
  qmem_for(isp, Nrecv, mem_type, {
    const Long ri = pack_recv[isp * 2 + 0] * MULTI;
    const Long si = pack_recv[isp * 2 + 1] * MULTI;
    for (Int n = 0; n < MULTI; n++) {
      res[ri + n] = rP[si + n];
    }
  });
  //
  if (do_comm_step == 0) {
    mpi_waitall(reqs_send);
  }
  // mpi_waitall(reqs_send);
}

template <typename M>
void refresh_expanded_GPUT(
    M* res, const Geometry& geo, const Int MULTI,
    const SetMarksField& set_marks_field = set_marks_field_all,
    const std::string& tag = std::string(""), Int GPU = 1,
    const QBOOL dummy = QTRUE)
{
  static Int do_test_expand =
      qlat::get_env_long_default(std::string("qlat_do_test_expand"), 0);
  if (do_test_expand == 1) {
    refresh_expanded_GPUT_v0(res, geo, MULTI, set_marks_field, tag, GPU, dummy);
    return;
  }
  Qassert(sizeof(M) % sizeof(RealD) == 0);
  // const Int MULTI = geo.multiplicity;
  const Long mpi_size = MULTI * sizeof(M) / sizeof(RealD);
  const Int multiplicity = 1;  // always 1 for the buffers reuse
  //
  const CommPlan& plan = get_comm_plan(set_marks_field, tag, geo, multiplicity);
  const Long total_bytes =
      (plan.total_recv_size + plan.total_send_size) * sizeof(M);
  if (0 == total_bytes) {
    if (dummy == QTRUE) {
      expand_buffer_wait_mpi();
    }
    return;
  }
  //
  TIMER_FLOPS("refresh_expanded_GPU");
  timer.flops += total_bytes * MULTI / 2;
  //
  expand_index_buf& ebuf = get_expand_index_buf_plan(geo, multiplicity, tag);
  Qassert(ebuf.pack_send.size() == 2 * plan.total_send_size and
          ebuf.pack_recv.size() == 2 * plan.total_recv_size);
  //
  std::vector<MPI_Request>& reqs_send = get_expand_buffer_reqs_send();
  std::vector<MPI_Request>& reqs_recv = get_expand_buffer_reqs_recv();
  //
  Int idx_buf = -1;
  expand_field_buffer& efb = expand_buffer(geo, tag, res, MULTI, GPU, idx_buf);
  Qassert(idx_buf >= 0);
  //
  M* sP = (M*)get_vector_data_ptr(efb.bs);
  M* rP = (M*)get_vector_data_ptr(efb.br);
  //
  ////setup reciev
  const Int mpi_tag = QLAT_VECTOR_UTILS_MPI_TAG + idx_buf;
  for (size_t i = 0; i < plan.recv_msg_infos.size(); ++i) {
    const CommMsgInfo& cmi = plan.recv_msg_infos[i];
    mpi_irecv(&rP[cmi.buffer_idx * MULTI], cmi.size * mpi_size, MPI_DOUBLE,
              cmi.id_node, mpi_tag, get_comm(), reqs_recv);
  }
  //
  efb.excute_copy(0);
  //
  {
    for (size_t i = 0; i < plan.send_msg_infos.size(); ++i) {
      const CommMsgInfo& cmi = plan.send_msg_infos[i];
      mpi_isend(&sP[cmi.buffer_idx * MULTI], cmi.size * mpi_size, MPI_DOUBLE,
                cmi.id_node, mpi_tag, get_comm(), reqs_send);
    }
  }
  //
  if (dummy == QTRUE) {
    expand_buffer_wait_mpi();
  }
}

template <typename M>
void refresh_expanded_GPU(M* res, const Geometry& geo, const Int MULTI,
                          const std::string& tag, const Int GPU = 1,
                          const QBOOL dummy = QTRUE)
{
  std::vector<std::string> tagL = stringtolist(tag);
  //
  if (tagL.size() == 0 or tagL[0] == std::string("")) {
    // will do corners
    refresh_expanded_GPUT(res, geo, MULTI, set_marks_field_all, std::string(""),
                          GPU, dummy);
  } else {
    for (unsigned int itag = 0; itag < tagL.size(); itag++) {
      const std::string& t = tagL[itag];
      refresh_expanded_GPUT(res, geo, MULTI, set_marks_field_dir, t, GPU,
                            dummy);
    }
  }
}

template <typename M>
void refresh_expanded_GPU(M* res, const Geometry& geo, const Int MULTI,
                          Int dir = dirFULL, const Int GPU = 1,
                          const QBOOL dummy = QTRUE)
{
  Qassert(dir == dirFULL or is_expand_plane_dir(dir));
  // full expansion with corners
  if (dir == dirFULL) {
    refresh_expanded_GPUT(res, geo, MULTI, set_marks_field_all, std::string(""),
                          GPU, dummy);
  }
  //
  if (is_expand_plane_dir(dir)) {
    refresh_expanded_GPUT(res, geo, MULTI, set_marks_field_dir,
                          expand_plane_dir_tag(dir), GPU, dummy);
  }
}

template <typename M>
void refresh_expanded_GPU(Field<M>& f, Int dir = dirFULL, const Int GPU = 1,
                          const QBOOL dummy = QTRUE)
{
  M* res = get_vector_data_ptr(f.field);
  refresh_expanded_GPU(res, f.geo(), f.multiplicity, dir, GPU, dummy);
}

/* Refresh halo/expanded regions for each FieldG using refresh tags. */
template <typename Ty>
void refresh_expanded_fieldG(std::vector<FieldG<Ty>>& fields,
                             const std::string& tag = "",
                             const QBOOL dummy = QTRUE)
{
  for (unsigned int si = 0; si < fields.size(); si++) {
    Qassert(fields[si].initialized);
    Ty* res = get_vector_data_ptr(fields[si].field);
    refresh_expanded_GPU(res, fields[si].geo(), fields[si].multiplicity, tag,
                         fields[si].field_gpu.GPU, QFALSE);
  }
  if (dummy == QTRUE) {
    expand_buffer_wait_mpi();
  }
}

/*
  Refresh halo/expanded regions for each FieldG using the explicit integer
  direction modes accepted by refresh_expanded_GPU.
*/
template <typename Ty>
void refresh_expanded_fieldG(std::vector<FieldG<Ty>>& fields, const Int dir,
                             const QBOOL dummy = QTRUE)
{
  for (unsigned int si = 0; si < fields.size(); si++) {
    Qassert(fields[si].initialized);
    Ty* res = get_vector_data_ptr(fields[si].field);
    refresh_expanded_GPU(res, fields[si].geo(), fields[si].multiplicity, dir,
                         fields[si].field_gpu.GPU, QFALSE);
  }
  if (dummy == QTRUE) {
    expand_buffer_wait_mpi();
  }
}

}  // namespace qlat

#endif
