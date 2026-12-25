// vim: set ts=2 sw=2 expandtab:

#pragma once

#include <qlat/field.h>
#include <qlat/selected-field.h>

namespace qlat
{  //

struct API ShufflePlanMsgInfo {
  Int id_node;  // index for the target send/recv node
  Long idx;     // idx of the starting location in send/recv buffer
  Long size;    // number of data site for this msg
};

struct API ShuffleCommPlan {
  Long global_comm_size;  // global comm data size for Timer flops
  Long total_send_size;   // total send buffer size
  std::vector<ShufflePlanMsgInfo>
      send_msg_infos;    // corresponds to every sent msg
  Long total_recv_size;  // total recv buffer size
  std::vector<ShufflePlanMsgInfo>
      recv_msg_infos;  // corresponds to every recv msg
  //
  ShuffleCommPlan()
  {
    global_comm_size = 0;
    total_send_size = 0;
    total_recv_size = 0;
  }
};

struct API ShufflePlanRecvPackInfo {
  Int local_geos_idx;  // idx of the field that the data beLong to
  Long field_idx;      // idx of the data in the field
  Long buffer_idx;     // idx of the data in the buffer
  Long size;           // number of data site for this pack of data
};

struct API ShufflePlanSendPackInfo {
  Long field_idx;   // idx of the data in the field
  Long buffer_idx;  // idx of the data in the buffer
  Long size;        // number of data site for this pack of data
};

struct API ShufflePlan {
  bool is_no_shuffle;
  Coordinate new_size_node;
  Geometry geo_send;                // geo of the send field
  std::vector<Geometry> geos_recv;  // geos of the recv fields
  Long n_elems_send;  // n_elems for only send field, useful in sparse field
  std::vector<Long>
      n_elems_recv;  // n_elems for recv fields, only useful in sparse field
  std::vector<ShufflePlanSendPackInfo>
      send_pack_infos;  // corresponds to how to create send buffer from local
                        // field
  std::vector<ShufflePlanRecvPackInfo>
      recv_pack_infos;  // corresponds to how to copy recv buffer to new local
                        // fields
  ShuffleCommPlan scp;  // plan for comm
  //
  ShufflePlan()
  {
    is_no_shuffle = false;
    n_elems_send = 0;
  }
};

inline bool is_no_shuffle(const ShufflePlan& sp) { return sp.is_no_shuffle; }

inline bool is_initialized(const ShufflePlan& sp)
{
  return is_initialized(sp.geo_send) or is_no_shuffle(sp);
}

template <typename M>
void shuffle_field_comm(Vector<M> recv_buffer, const Vector<M> send_buffer,
                        const ShuffleCommPlan& scp, const Int multiplicity)
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field_comm(recv,send,scp,multiplicity)");
  const Long total_bytes = scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  qassert(send_buffer.size() == scp.total_send_size * multiplicity);
  qassert(recv_buffer.size() == scp.total_recv_size * multiplicity);
  std::vector<MPI_Request> reqs;
  {
    TIMER("shuffle_field_comm-init");
    const Int mpi_tag = 4;
    for (size_t i = 0; i < scp.recv_msg_infos.size(); ++i) {
      const ShufflePlanMsgInfo& mi = scp.recv_msg_infos[i];
      mpi_irecv(&recv_buffer[mi.idx * multiplicity],
                mi.size * multiplicity * sizeof(M), MPI_BYTE, mi.id_node,
                mpi_tag, get_comm(), reqs);
    }
    for (size_t i = 0; i < scp.send_msg_infos.size(); ++i) {
      const ShufflePlanMsgInfo& mi = scp.send_msg_infos[i];
      mpi_isend(&send_buffer[mi.idx * multiplicity],
                mi.size * multiplicity * sizeof(M), MPI_BYTE, mi.id_node,
                mpi_tag, get_comm(), reqs);
    }
  }
  mpi_waitall(reqs);
  SYNC_NODE();
}

template <typename M>
void shuffle_field_comm_back(Vector<M> send_buffer, const Vector<M> recv_buffer,
                             const ShuffleCommPlan& scp, const Int multiplicity)
// name is reversed
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field_comm_back(send,recv,scp,multiplicity)");
  const Long total_bytes = scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  std::vector<MPI_Request> reqs;
  {
    TIMER("shuffle_field_comm_back-init");
    const Int mpi_tag = 5;
    for (size_t i = 0; i < scp.send_msg_infos.size(); ++i) {
      const ShufflePlanMsgInfo& mi = scp.send_msg_infos[i];
      mpi_irecv(&send_buffer[mi.idx * multiplicity],
                mi.size * multiplicity * sizeof(M), MPI_BYTE, mi.id_node,
                mpi_tag, get_comm(), reqs);
    }
    for (size_t i = 0; i < scp.recv_msg_infos.size(); ++i) {
      const ShufflePlanMsgInfo& mi = scp.recv_msg_infos[i];
      mpi_isend(&recv_buffer[mi.idx * multiplicity],
                mi.size * multiplicity * sizeof(M), MPI_BYTE, mi.id_node,
                mpi_tag, get_comm(), reqs);
    }
  }
  mpi_waitall(reqs);
  SYNC_NODE();
}

template <typename M>
void shuffle_field_pack_send(
    Vector<M> send_buffer, const Vector<M> fdata,
    const std::vector<ShufflePlanSendPackInfo>& send_pack_infos,
    const Int multiplicity)
{
  TIMER_FLOPS("shuffle_field_pack_send(send_buffer,fdata)");
#pragma omp parallel for
  for (size_t i = 0; i < send_pack_infos.size(); ++i) {
    const ShufflePlanSendPackInfo& pi = send_pack_infos[i];
    memcpy(&send_buffer[pi.buffer_idx * multiplicity],
           &fdata[pi.field_idx * multiplicity],
           pi.size * multiplicity * sizeof(M));
  }
}

template <typename M>
void shuffle_field_unpack_send(
    Vector<M> fdata, const Vector<M> send_buffer,
    const std::vector<ShufflePlanSendPackInfo>& send_pack_infos,
    const Int multiplicity)
{
  TIMER_FLOPS("shuffle_field_unpack_send(fdata,send_buffer)");
#pragma omp parallel for
  for (size_t i = 0; i < send_pack_infos.size(); ++i) {
    const ShufflePlanSendPackInfo& pi = send_pack_infos[i];
    memcpy(&fdata[pi.field_idx * multiplicity],
           &send_buffer[pi.buffer_idx * multiplicity],
           pi.size * multiplicity * sizeof(M));
  }
}

template <typename M>
void shuffle_field_unpack_recv(
    vectorGeneric<Vector<M>>& fsdata, const Vector<M> recv_buffer,
    const std::vector<ShufflePlanRecvPackInfo>& recv_pack_infos,
    const Int multiplicity)
{
  TIMER_FLOPS("shuffle_field_unpack_recv(fsdata,recv_buffer)");
#pragma omp parallel for
  for (size_t i = 0; i < recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = recv_pack_infos[i];
    qassert(0 <= pi.local_geos_idx && pi.local_geos_idx < (int)fsdata.size());
    std::memcpy(&fsdata[pi.local_geos_idx][pi.field_idx * multiplicity],
                &recv_buffer[pi.buffer_idx * multiplicity],
                pi.size * multiplicity * sizeof(M));
  }
}

template <typename M>
void shuffle_field_pack_recv(
    Vector<M> recv_buffer, const vectorGeneric<Vector<M>>& fsdata,
    const std::vector<ShufflePlanRecvPackInfo>& recv_pack_infos,
    const Int multiplicity)
{
  TIMER_FLOPS("shuffle_field_pack_recv(recv_buffer,fsdata)");
#pragma omp parallel for
  for (size_t i = 0; i < recv_pack_infos.size(); ++i) {
    const ShufflePlanRecvPackInfo& pi = recv_pack_infos[i];
    qassert(0 <= pi.local_geos_idx && pi.local_geos_idx < (int)fsdata.size());
    qassert(fsdata[pi.local_geos_idx].size() >=
            (pi.field_idx + pi.size) * multiplicity);
    qassert(recv_buffer.size() >= (pi.buffer_idx + pi.size) * multiplicity);
    std::memcpy(&recv_buffer[pi.buffer_idx * multiplicity],
                &fsdata[pi.local_geos_idx][pi.field_idx * multiplicity],
                pi.size * multiplicity * sizeof(M));
  }
}

namespace shuffle_host_detail
{  //

inline MemType shuffle_mem_type(const MemType mem_type)
// Memory type of a cheap shuffle output / in-place destination: an explicit
// Acc source/target stays Acc; everything else (Cpu, and legacy Uvm/Both/
// Comm labels) resolves to Cpu.  This keeps cheap shuffles host-side and
// never allocates new Uvm or Comm storage.
{
  return mem_type == MemType::Acc ? MemType::Acc : MemType::Cpu;
}

template <typename M>
Vector<M> make_read_vector(const vector<M>& field, vector<M>& staged)
// Host-visible read-only view of a field payload for the pack/unpack host
// helpers.  Cpu/Uvm/Comm (and Both after sync_to_cpu) are aliased; Acc is
// staged into an owned Cpu copy in `staged`; `field` is never changed.
{
  const MemType mem_type = field.get_mem_type();
  // On CPU-only builds an explicit Acc label still has a host payload, so use
  // the field.h predicate that treats it as host-accessible there.
  if (field_memory_detail::is_host_accessible_payload(mem_type)) {
    if (is_both_dual_mem_type(mem_type)) {
      field.sync_to_cpu();
    }
    return get_data(field);
  }
  staged = stage_cpu_copy(field);
  return get_data(staged);
}

}  // namespace shuffle_host_detail

template <typename M>
void shuffle_field(std::vector<FieldT<M>>& fs, const FieldT<M>& f,
                   const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    const MemType out_mem_type =
        shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
    clear(fs);
    fs.resize(1);
    fs[0] = f;
    // Cheap shuffle outputs adopt the source type, but a legacy Uvm/Both/
    // Comm label falls back to Cpu (never allocate legacy Uvm storage).
    if (fs[0].get_mem_type() != out_mem_type) {
      fs[0].set_mem_type(out_mem_type);
    }
    return;
  }
  SYNC_NODE();
  TIMER_VERBOSE_FLOPS("shuffle_field(fs,f,sp)");
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  if (sp.new_size_node != Coordinate()) {
    displayln_info(
        0, fname + ssprintf(": %s -> %s (total_site: %s ; site_size: %d ; "
                            "total_size: %.3lf GB)",
                            show(geo.geon.size_node).c_str(),
                            show(sp.new_size_node).c_str(),
                            show(geo.total_site()).c_str(),
                            multiplicity * (int)sizeof(M),
                            (RealD)(sp.scp.global_comm_size * multiplicity *
                                    sizeof(M) * std::pow(0.5, 30))));
  }
  qassert(sp.geo_send == geo_resize(geo));
  clear(fs);
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  // The pack/unpack helpers read/write host pointers: read-only Acc inputs
  // are staged into an owned Cpu copy (source untouched), Both is read on
  // its host side after sync_to_cpu.
  vector<M> f_cpu;
  const Vector<M> fdata = shuffle_host_detail::make_read_vector(f.field, f_cpu);
  vector<M> send_buffer(sp.scp.total_send_size * multiplicity, MemType::Comm);
  shuffle_field_pack_send(get_data(send_buffer), fdata, sp.send_pack_infos,
                          multiplicity);
  vector<M> recv_buffer(sp.scp.total_recv_size * multiplicity, MemType::Comm);
  shuffle_field_comm(get_data(recv_buffer), get_data(send_buffer), sp.scp,
                     multiplicity);
  clear(send_buffer);
  fs.resize(sp.geos_recv.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fs[i].init(sp.geos_recv[i], multiplicity);
  }
  vectorGeneric<Vector<M>> fsdata(fs.size(), MemType::Cpu);
  for (size_t i = 0; i < fs.size(); ++i) {
    fsdata[i] = get_data(fs[i]);
  }
  shuffle_field_unpack_recv(fsdata, get_data(recv_buffer), sp.recv_pack_infos,
                            multiplicity);
  const MemType out_mem_type =
      shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
  for (size_t i = 0; i < fs.size(); ++i) {
    if (fs[i].get_mem_type() != out_mem_type) {
      fs[i].set_mem_type(out_mem_type);
    }
  }
  SYNC_NODE();
}

template <typename M>
void shuffle_field_back(FieldT<M>& f, const std::vector<FieldT<M>>& fs,
                        const ShufflePlan& sp)
// f needs to have correct size
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    qassert(fs.size() == 1);
    qassert(is_initialized(fs[0]));
    // In-place target keeps its type (explicit Acc stays Acc; legacy
    // Uvm/Both/Comm targets normalize to Cpu).
    const MemType dst_mem_type =
        shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
    f.init();
    f = fs[0];
    if (f.get_mem_type() != dst_mem_type) {
      f.set_mem_type(dst_mem_type);
    }
    return;
  }
  SYNC_NODE();
  TIMER_VERBOSE_FLOPS("shuffle_field_back(f,fs,sp)");
  qassert(is_initialized(f));
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  if (sp.new_size_node != Coordinate()) {
    displayln_info(
        0, fname + ssprintf(": %s -> %s (total_site: %s ; site_size: %d ; "
                            "total_size: %.3lf GB)",
                            show(sp.new_size_node).c_str(),
                            show(geo.geon.size_node).c_str(),
                            show(geo.total_site()).c_str(),
                            multiplicity * (int)sizeof(M),
                            (RealD)(sp.scp.global_comm_size * multiplicity *
                                    sizeof(M) * std::pow(0.5, 30))));
  }
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  vectorGeneric<Vector<M>> fsdata(fs.size(), MemType::Cpu);
  std::vector<vector<M>> staged(fs.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fsdata[i] = shuffle_host_detail::make_read_vector(fs[i].field, staged[i]);
  }
  vector<M> recv_buffer(sp.scp.total_recv_size * multiplicity, MemType::Comm);
  shuffle_field_pack_recv(get_data(recv_buffer), fsdata, sp.recv_pack_infos,
                          multiplicity);
  vector<M> send_buffer(sp.scp.total_send_size * multiplicity, MemType::Comm);
  shuffle_field_comm_back(get_data(send_buffer), get_data(recv_buffer), sp.scp,
                          multiplicity);
  clear(recv_buffer);
  // Write through a host view while preserving f's memory type (Both is
  // synced back to Acc; Acc is staged through an owned Cpu copy).
  with_host_field(f, [&](FieldT<M>& fc) {
    shuffle_field_unpack_send(get_data(fc), get_data(send_buffer),
                              sp.send_pack_infos, multiplicity);
  });
  // A cheap shuffle destination normalizes to Acc (explicit) or Cpu.
  const MemType dst_mem_type =
      shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
  if (f.get_mem_type() != dst_mem_type) {
    f.set_mem_type(dst_mem_type);
  }
  SYNC_NODE();
}

template <typename M>
void shuffle_field(std::vector<SelectedFieldT<M>>& fs,
                   const SelectedFieldT<M>& f, const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    const MemType out_mem_type =
        shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
    clear(fs);
    fs.resize(1);
    fs[0] = f;
    if (fs[0].get_mem_type() != out_mem_type) {
      fs[0].set_mem_type(out_mem_type);
    }
    return;
  }
  SYNC_NODE();
  TIMER_VERBOSE_FLOPS("shuffle_field(sel_fs,sel_f,sp)");
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  displayln_info(
      0, fname + ssprintf(": %s -> %s (total_site: %s ; site_size: %d ; "
                          "total_size: %.3lf GB)",
                          show(geo.geon.size_node).c_str(),
                          show(sp.new_size_node).c_str(),
                          show(geo.total_site()).c_str(),
                          multiplicity * (int)sizeof(M),
                          (RealD)(sp.scp.global_comm_size * multiplicity *
                                  sizeof(M) * std::pow(0.5, 30))));
  qassert(sp.geo_send == geo_resize(geo));
  clear(fs);
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  qassert(sp.n_elems_send * multiplicity == (Long)f.field.size());
  vector<M> f_cpu;
  const Vector<M> fdata = shuffle_host_detail::make_read_vector(f.field, f_cpu);
  vector<M> send_buffer(sp.scp.total_send_size * multiplicity, MemType::Comm);
  shuffle_field_pack_send(get_data(send_buffer), fdata, sp.send_pack_infos,
                          multiplicity);
  vector<M> recv_buffer(sp.scp.total_recv_size * multiplicity, MemType::Comm);
  shuffle_field_comm(get_data(recv_buffer), get_data(send_buffer), sp.scp,
                     multiplicity);
  clear(send_buffer);
  fs.resize(sp.geos_recv.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fs[i].init(sp.geos_recv[i], sp.n_elems_recv[i], multiplicity);
  }
  vectorGeneric<Vector<M>> fsdata(fs.size(), MemType::Cpu);
  for (size_t i = 0; i < fs.size(); ++i) {
    fsdata[i] = get_data(fs[i]);
  }
  shuffle_field_unpack_recv(fsdata, get_data(recv_buffer), sp.recv_pack_infos,
                            multiplicity);
  const MemType out_mem_type =
      shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
  for (size_t i = 0; i < fs.size(); ++i) {
    if (fs[i].get_mem_type() != out_mem_type) {
      fs[i].set_mem_type(out_mem_type);
    }
  }
  SYNC_NODE();
}

template <typename M>
void shuffle_field_back(SelectedFieldT<M>& f,
                        const std::vector<SelectedFieldT<M>>& fs,
                        const ShufflePlan& sp)
// f needs to have correct size
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    qassert(fs.size() == 1);
    qassert(is_initialized(fs[0]));
    const MemType dst_mem_type =
        shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
    f.init();
    f = fs[0];
    if (f.get_mem_type() != dst_mem_type) {
      f.set_mem_type(dst_mem_type);
    }
    return;
  }
  SYNC_NODE();
  TIMER_VERBOSE_FLOPS("shuffle_field_back(sel_f,sel_fs,sp)");
  qassert(is_initialized(f));
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  displayln_info(
      0, fname + ssprintf(": %s -> %s (total_site: %s ; site_size: %d ; "
                          "total_size: %.3lf GB)",
                          show(sp.new_size_node).c_str(),
                          show(geo.geon.size_node).c_str(),
                          show(geo.total_site()).c_str(),
                          multiplicity * (int)sizeof(M),
                          (RealD)(sp.scp.global_comm_size * multiplicity *
                                  sizeof(M) * std::pow(0.5, 30))));
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
  vectorGeneric<Vector<M>> fsdata(fs.size(), MemType::Cpu);
  std::vector<vector<M>> staged(fs.size());
  for (size_t i = 0; i < fs.size(); ++i) {
    fsdata[i] = shuffle_host_detail::make_read_vector(fs[i].field, staged[i]);
  }
  vector<M> recv_buffer(sp.scp.total_recv_size * multiplicity, MemType::Comm);
  shuffle_field_pack_recv(get_data(recv_buffer), fsdata, sp.recv_pack_infos,
                          multiplicity);
  vector<M> send_buffer(sp.scp.total_send_size * multiplicity, MemType::Comm);
  shuffle_field_comm_back(get_data(send_buffer), get_data(recv_buffer), sp.scp,
                          multiplicity);
  clear(recv_buffer);
  with_host_field(f, [&](SelectedFieldT<M>& fc) {
    shuffle_field_unpack_send(get_data(fc), get_data(send_buffer),
                              sp.send_pack_infos, multiplicity);
  });
  // A cheap shuffle destination normalizes to Acc (explicit) or Cpu.
  const MemType dst_mem_type =
      shuffle_host_detail::shuffle_mem_type(f.get_mem_type());
  if (f.get_mem_type() != dst_mem_type) {
    f.set_mem_type(dst_mem_type);
  }
  SYNC_NODE();
}

template <typename M>
void shuffle_field(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                   const ShufflePlan& sp)
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    const MemType out_mem_type =
        shuffle_host_detail::shuffle_mem_type(sf0.get_mem_type());
    sf = sf0;
    if (sf.get_mem_type() != out_mem_type) {
      sf.set_mem_type(out_mem_type);
    }
    return;
  }
  TIMER_VERBOSE_FLOPS("shuffle_field(sf,sf0,sp)");
  qassert(sp.geos_recv.size() == 1);
  // const Geometry& geo = sf0.geo();
  const Int multiplicity = sf0.multiplicity;
  timer.flops += sp.scp.global_comm_size * multiplicity * sizeof(M);
  std::vector<SelectedFieldT<M>> sfs;
  shuffle_field(sfs, sf0, sp);
  qassert(sfs.size() == 1);
  qswap(sf, sfs[0]);
}

template <typename M>
void shuffle_field_back(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                        const ShufflePlan& sp)
// sf can be empty
{
  qassert(is_initialized(sp));
  if (is_no_shuffle(sp)) {
    const MemType dst_mem_type =
        shuffle_host_detail::shuffle_mem_type(sf.get_mem_type());
    sf = sf0;
    if (sf.get_mem_type() != dst_mem_type) {
      sf.set_mem_type(dst_mem_type);
    }
    return;
  }
  TIMER_VERBOSE_FLOPS("shuffle_field_back(sf,sf0,sp)");
  qassert(sp.geos_recv.size() == 1);
  const Geometry& geo = sf0.geo();
  const Int multiplicity = sf0.multiplicity;
  timer.flops += sp.scp.global_comm_size * multiplicity * sizeof(M);
  std::vector<SelectedFieldT<M>> sfs(1);
  sfs[0] = sf0;
  sf.init(geo, sp.n_elems_send, multiplicity);
  shuffle_field_back(sf, sfs, sp);
}

// making shuffle plan generic

API Long& get_shuffle_max_msg_size();
// qlat parameter

API Long& get_shuffle_max_pack_size();
// qlat parameter

std::vector<GeometryNode> make_dist_io_geons(const Coordinate& new_size_node);

std::vector<Geometry> make_dist_io_geos(const Coordinate& total_site,
                                        const Coordinate& new_size_node);

inline Int get_id_node_in_shuffle_from_new_id_node(const Int new_id_node,
                                                   const Int new_num_node,
                                                   const Int num_node)
{
  const Int min_size_chunk = new_num_node / num_node;
  const Int remain = new_num_node % num_node;
  const Int limit = remain * min_size_chunk + remain;
  Int id_node_in_shuffle;
  if (new_id_node <= limit) {
    id_node_in_shuffle = new_id_node / (min_size_chunk + 1);
  } else {
    id_node_in_shuffle = (new_id_node - limit) / min_size_chunk + remain;
  }
  return id_node_in_shuffle;
}

inline Int get_id_node_from_new_id_node(const Int new_id_node,
                                        const Int new_num_node,
                                        const Int num_node)
{
  return get_id_node_from_id_node_in_shuffle(
      get_id_node_in_shuffle_from_new_id_node(new_id_node, new_num_node,
                                              num_node),
      new_num_node, num_node);
}

template <typename Func>
ShufflePlan make_shuffle_plan_generic(std::vector<FieldSelection>& fsels,
                                      const FieldSelection& fsel,
                                      const Coordinate& new_size_node,
                                      const Func& func)
// gindex_s = func(gindex)
// return sp
// shuffle_field(fs, f0, sp)
// fs{gindex_s} == f0{gindex}
{
  TIMER_VERBOSE("make_shuffle_plan_generic");
  fsels.clear();
  ShufflePlan sp;
  sp.new_size_node = new_size_node;
  sp.is_no_shuffle = false;
  sp.geo_send = fsel.f_rank.geo();
  sp.geos_recv = make_dist_io_geos(sp.geo_send.total_site(), sp.new_size_node);
  fsels.resize(sp.geos_recv.size());
  sp.n_elems_send = fsel.n_elems;
  const Coordinate total_site = sp.geo_send.total_site();
  const Coordinate new_node_site = total_site / sp.new_size_node;
  qassert(sp.new_size_node * new_node_site == total_site);
  const Int new_num_node = volume(sp.new_size_node);
  const Int num_node = sp.geo_send.geon.num_node;
  // global index for each selected site
  SelectedFieldT<Long> sf_rank;
  sf_rank.init(fsel, 1);
  // shuffled global index for each selected site
  SelectedFieldT<Long> sf_gindex_s;
  sf_gindex_s.init(fsel, 1);
  // target node id_node (real id_node) for each selected site
  SelectedFieldT<Int> sf_id_node_send;
  sf_id_node_send.init(fsel, 1);
#pragma omp parallel for
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    const Long index = fsel.indices[idx];
    const Coordinate xl = sp.geo_send.coordinate_from_index(index);
    const Coordinate xg = sp.geo_send.coordinate_g_from_l(xl);
    const Long gindex = index_from_coordinate(xg, total_site);
    const Long gindex_s = func(gindex);
    const Coordinate xg_s = coordinate_from_index(gindex_s, total_site);
    const Coordinate new_coor_node = xg_s / new_node_site;
    const Int new_id_node =
        index_from_coordinate(new_coor_node, sp.new_size_node);
    const Int id_node =
        get_id_node_from_new_id_node(new_id_node, new_num_node, num_node);
    sf_rank.get_elem(idx) = fsel.f_rank.get_elem(xl);
    sf_gindex_s.get_elem(idx) = gindex_s;
    sf_id_node_send.get_elem(idx) = id_node;
  }
  std::map<int, Long> send_id_node_size, send_id_node_buffer_idx;
  for (Long idx = 0; idx < fsel.n_elems; ++idx) {
    send_id_node_size[sf_id_node_send.get_elem(idx)] += 1;
  }
  // send_msg_infos
  {
    Long count = 0;
    for (auto it = send_id_node_size.cbegin(); it != send_id_node_size.cend();
         ++it) {
      const Int id_node = it->first;
      const Long node_size = it->second;
      send_id_node_buffer_idx[id_node] = count;
      Long node_size_remain = node_size;
      while (node_size_remain > 0) {
        ShufflePlanMsgInfo mi;
        mi.id_node = id_node;
        mi.idx = count;
        mi.size = std::min(node_size_remain, get_shuffle_max_msg_size());
        sp.scp.send_msg_infos.push_back(mi);
        node_size_remain -= mi.size;
        count += mi.size;
      }
    }
    sp.scp.total_send_size = count;
    qassert(count == fsel.n_elems);
  }
  qassert(sp.scp.total_send_size == sp.n_elems_send);
  sp.scp.global_comm_size = sp.scp.total_send_size;
  glb_sum_in_place(sp.scp.global_comm_size);
  // send_pack_infos
  {
    Long last_buffer_idx = -1;
    for (Long idx = 0; idx < fsel.n_elems; ++idx) {
      const Int id_node = sf_id_node_send.get_elem(idx);
      const Long buffer_idx = send_id_node_buffer_idx[id_node];
      if (buffer_idx == last_buffer_idx and
          sp.send_pack_infos.back().size < get_shuffle_max_pack_size()) {
        sp.send_pack_infos.back().size += 1;
      } else {
        last_buffer_idx = buffer_idx;
        ShufflePlanSendPackInfo pi;
        pi.field_idx = idx;
        pi.buffer_idx = buffer_idx;
        pi.size = 1;
        sp.send_pack_infos.push_back(pi);
      }
      send_id_node_buffer_idx[id_node] += 1;
      last_buffer_idx += 1;
    }
  }
  // communicate to determine recv msg size from each node
  std::map<Int, Long> recv_id_node_size;
  {
    vector<Long> send_size(num_node, MemType::Cpu);
    vector<Long> recv_size(num_node, MemType::Cpu);
    for (Int i = 0; i < num_node; ++i) {
      send_size[i] = 0;
      recv_size[i] = -1;
    }
    for (auto it = send_id_node_size.cbegin(); it != send_id_node_size.cend();
         ++it) {
      const Int id_node = it->first;
      const Long node_size = it->second;
      qassert(0 <= id_node and id_node < num_node);
      qassert(0 <= node_size);
      send_size[id_node] = node_size;
    }
    Long neg_count = 0;
    do {
      std::vector<MPI_Request> reqs;
      const Int mpi_tag = 12;
      for (Int i = 0; i < num_node; ++i) {
        mpi_irecv(&recv_size[i], 1, MPI_LONG, i, mpi_tag, get_comm(), reqs);
      }
      for (Int i = 0; i < num_node; ++i) {
        mpi_isend(&send_size[i], 1, MPI_LONG, i, mpi_tag, get_comm(), reqs);
      }
      mpi_waitall(reqs);
      neg_count = 0;
      for (Int i = 0; i < num_node; ++i) {
        if (recv_size[i] < 0) {
          qwarn(fname +
                ssprintf(": id_node=%d i=%d recv_size[i]=%ld neg_count=%ld",
                         get_id_node(), i, recv_size[i], neg_count));
          neg_count += 1;
        } else if (recv_size[i] > 0) {
          recv_id_node_size[i] = recv_size[i];
        }
      }
      glb_sum_in_place(neg_count);
      if (neg_count > 0) {
        if (get_id_node() == 0) {
          qwarn(fname +
                ssprintf(
                    ": WARNING: total neg_count=%ld but should be 0. Retrying.",
                    neg_count));
        }
      }
    } while (neg_count > 0);
  }
  // recv_msg_infos
  {
    Long count = 0;
    for (auto it = recv_id_node_size.cbegin(); it != recv_id_node_size.cend();
         ++it) {
      const Int id_node = it->first;
      const Long node_size = it->second;
      Long node_size_remain = node_size;
      while (node_size_remain > 0) {
        ShufflePlanMsgInfo mi;
        mi.id_node = id_node;
        mi.idx = count;
        mi.size = std::min(node_size_remain, get_shuffle_max_msg_size());
        sp.scp.recv_msg_infos.push_back(mi);
        node_size_remain -= mi.size;
        count += mi.size;
      }
    }
    sp.scp.total_recv_size = count;
  }
  // exec shuffle for sf_gindex_s
  vector<Long> send_buffer(sp.scp.total_send_size, MemType::Comm);
  shuffle_field_pack_send(get_data(send_buffer), get_data(sf_gindex_s),
                          sp.send_pack_infos, 1);
  vector<Long> recv_buffer(sp.scp.total_recv_size, MemType::Comm);
  shuffle_field_comm(get_data(recv_buffer), get_data(send_buffer), sp.scp, 1);
  shuffle_field_pack_send(get_data(send_buffer), get_data(sf_rank),
                          sp.send_pack_infos, 1);
  vector<Long> recv_buffer_rank(sp.scp.total_recv_size, MemType::Comm);
  shuffle_field_comm(get_data(recv_buffer_rank), get_data(send_buffer), sp.scp,
                     1);
  clear(send_buffer);
  // recv_pack_infos
  {
    vector<Int> local_geos_idx_from_new_id_node(new_num_node, MemType::Cpu);
    for (Int i = 0; i < new_num_node; ++i) {
      local_geos_idx_from_new_id_node[i] = -1;
    }
    for (Int i = 0; i < (int)fsels.size(); ++i) {
      const Int local_geos_idx = i;
      const Geometry& geo_recv = sp.geos_recv[i];
      local_geos_idx_from_new_id_node[geo_recv.geon.id_node] = local_geos_idx;
    }
    std::vector<FieldRank> f_ranks(fsels.size());
    for (Int i = 0; i < (int)f_ranks.size(); ++i) {
      f_ranks[i].init(sp.geos_recv[i], 1);
#pragma omp parallel for
      for (Long index = 0; index < f_ranks[i].geo().local_volume(); ++index) {
        int64_t& rank = f_ranks[i].get_elem(index);
        rank = -1;
      }
    }
#pragma omp parallel for
    for (Long buffer_idx = 0; buffer_idx < (Long)recv_buffer.size();
         ++buffer_idx) {
      const Long gindex_s = recv_buffer[buffer_idx];
      const Coordinate xg_s = coordinate_from_index(gindex_s, total_site);
      const Coordinate new_coor_node = xg_s / new_node_site;
      const Int new_id_node =
          index_from_coordinate(new_coor_node, sp.new_size_node);
      const Int local_geos_idx = local_geos_idx_from_new_id_node[new_id_node];
      const Geometry& geo_recv = sp.geos_recv[local_geos_idx];
      const Coordinate xl_s = geo_recv.coordinate_l_from_g(xg_s);
      f_ranks[local_geos_idx].get_elem(xl_s) = recv_buffer_rank[buffer_idx];
    }
    for (Int i = 0; i < (int)fsels.size(); ++i) {
      set_field_selection(fsels[i], f_ranks[i]);
    }
    Long last_local_geos_idx = -1;
    vector<Long> last_field_idx(sp.geos_recv.size(), MemType::Cpu);
    set_zero(last_field_idx);
    for (Long buffer_idx = 0; buffer_idx < (Long)recv_buffer.size();
         ++buffer_idx) {
      const Long gindex_s = recv_buffer[buffer_idx];
      const Coordinate xg_s = coordinate_from_index(gindex_s, total_site);
      const Coordinate new_coor_node = xg_s / new_node_site;
      const Int new_id_node =
          index_from_coordinate(new_coor_node, sp.new_size_node);
      const Int local_geos_idx = local_geos_idx_from_new_id_node[new_id_node];
      qassert(local_geos_idx >= 0);
      qassert(
          get_id_node_from_new_id_node(new_id_node, new_num_node, num_node) ==
          sp.geo_send.geon.id_node);
      const Geometry& geo_recv = sp.geos_recv[local_geos_idx];
      qassert(geo_recv.geon.id_node == new_id_node);
      bool is_continue = local_geos_idx == last_local_geos_idx;
      Long field_idx;
      const Coordinate xl_s = geo_recv.coordinate_l_from_g(xg_s);
      field_idx = fsels[local_geos_idx].f_local_idx.get_elem(xl_s);
      is_continue = is_continue and field_idx == last_field_idx[local_geos_idx];
      last_field_idx[local_geos_idx] = field_idx;
      last_field_idx[local_geos_idx] += 1;
      if (is_continue and
          sp.recv_pack_infos.back().size < get_shuffle_max_pack_size()) {
        sp.recv_pack_infos.back().size += 1;
      } else {
        last_local_geos_idx = local_geos_idx;
        ShufflePlanRecvPackInfo pi;
        pi.local_geos_idx = local_geos_idx;
        pi.field_idx = field_idx;
        pi.buffer_idx = buffer_idx;
        pi.size = 1;
        sp.recv_pack_infos.push_back(pi);
      }
    }
    sp.n_elems_recv.resize(fsels.size());
    for (Int i = 0; i < (int)fsels.size(); ++i) {
      sp.n_elems_recv[i] = fsels[i].n_elems;
    }
  }
  Long num_send_packs = sp.send_pack_infos.size();
  Long num_recv_packs = sp.recv_pack_infos.size();
  Long num_send_msgs = sp.scp.send_msg_infos.size();
  Long num_recv_msgs = sp.scp.recv_msg_infos.size();
  displayln_info(0,
                 fname + ssprintf(": num_send_packs = %10ld", num_send_packs));
  displayln_info(0,
                 fname + ssprintf(": num_recv_packs = %10ld", num_recv_packs));
  displayln_info(0,
                 fname + ssprintf(": num_send_msgs  = %10ld", num_send_msgs));
  displayln_info(0,
                 fname + ssprintf(": num_recv_msgs  = %10ld", num_recv_msgs));
  glb_sum_in_place(num_send_packs);
  glb_sum_in_place(num_recv_packs);
  glb_sum_in_place(num_send_msgs);
  glb_sum_in_place(num_recv_msgs);
  displayln_info(
      0, fname + ssprintf(": total num_send_packs = %10ld", num_send_packs));
  displayln_info(
      0, fname + ssprintf(": total num_recv_packs = %10ld", num_recv_packs));
  displayln_info(
      0, fname + ssprintf(": total num_send_msgs  = %10ld", num_send_msgs));
  displayln_info(
      0, fname + ssprintf(": total num_recv_msgs  = %10ld", num_recv_msgs));
  displayln_info(0, fname + ssprintf(": global_comm_size = %10ld",
                                     sp.scp.global_comm_size));
  return sp;
}

ShufflePlan make_shuffle_plan(std::vector<FieldSelection>& fsels,
                              const FieldSelection& fsel,
                              const Coordinate& new_size_node);

// field dist write shuffle

struct API ShufflePlanKey {
  Coordinate total_site;
  Coordinate new_size_node;
};

inline bool operator<(const ShufflePlanKey& x, const ShufflePlanKey& y)
{
  if (x.new_size_node < y.new_size_node) {
    return true;
  } else if (y.new_size_node < x.new_size_node) {
    return false;
  } else {
    return x.total_site < y.total_site;
  }
}

ShufflePlan make_shuffle_plan(const ShufflePlanKey& spk);

API Cache<ShufflePlanKey, ShufflePlan>& get_shuffle_plan_cache();

inline const ShufflePlan& get_shuffle_plan(const ShufflePlanKey& spk)
{
  if (!get_shuffle_plan_cache().has(spk)) {
    get_shuffle_plan_cache()[spk] = make_shuffle_plan(spk);
  }
  return get_shuffle_plan_cache()[spk];
}

inline const ShufflePlan& get_shuffle_plan(const Coordinate& total_site,
                                           const Coordinate& new_size_node)
{
  ShufflePlanKey spk;
  spk.total_site = total_site;
  spk.new_size_node = new_size_node;
  return get_shuffle_plan(spk);
}

template <typename M>
void shuffle_field(std::vector<FieldT<M>>& fs, const FieldT<M>& f,
                   const Coordinate& new_size_node)
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field");
  const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  clear(fs);
  QLAT_PUSH_DIAGNOSTIC_DISABLE_DANGLING_REF;
  const ShufflePlan& sp = get_shuffle_plan(geo.total_site(), new_size_node);
  QLAT_DIAGNOSTIC_POP;
  shuffle_field(fs, f, sp);
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
}

template <typename M>
void shuffle_field_back(FieldT<M>& f, const std::vector<FieldT<M>>& fs,
                        const Coordinate& new_size_node)
// f needs to have correct size
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field_back");
  QLAT_PUSH_DIAGNOSTIC_DISABLE_DANGLING_REF;
  const ShufflePlan& sp = get_shuffle_plan(f.geo().total_site(), new_size_node);
  QLAT_DIAGNOSTIC_POP;
  shuffle_field_back(f, fs, sp);
  const Long total_bytes = sp.scp.global_comm_size * f.multiplicity * sizeof(M);
  timer.flops += total_bytes;
}

// sparse field dist write shuffle

template <typename M>
void shuffle_field(std::vector<SelectedFieldT<M>>& fs,
                   std::vector<FieldSelection>& fsels,
                   const SelectedFieldT<M>& f, const Coordinate& new_size_node,
                   const FieldSelection& fsel)
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field(fs,f,nsn,fsel)");
  // const Geometry& geo = f.geo();
  const Int multiplicity = f.multiplicity;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  shuffle_field(fs, f, sp);
  const Long total_bytes = sp.scp.global_comm_size * multiplicity * sizeof(M);
  timer.flops += total_bytes;
}

template <typename M>
void shuffle_field_back(SelectedFieldT<M>& f,
                        const std::vector<SelectedFieldT<M>>& fs,
                        const Coordinate& new_size_node,
                        const FieldSelection& fsel)
// f needs to have correct size
{
  SYNC_NODE();
  TIMER_FLOPS("shuffle_field_back");
  std::vector<FieldSelection> fsels;
  const ShufflePlan sp = make_shuffle_plan(fsels, fsel, new_size_node);
  shuffle_field_back(f, fs, sp);
  const Long total_bytes = sp.scp.global_comm_size * f.multiplicity * sizeof(M);
  timer.flops += total_bytes;
}

// fft shuffle (can not yet use generic code)

inline Long index_from_coordinate_perp_dir(const Coordinate& coor,
                                           const Coordinate& size,
                                           const Int dir)
{
  array<int, 3> dirs;
  Int cur_dir = 0;
  for (Int i = 0; i < 4; ++i) {
    if (i != dir) {
      dirs[cur_dir] = i;
      cur_dir += 1;
    }
  }
  return coor[dirs[0]] +
         size[dirs[0]] * (coor[dirs[1]] + size[dirs[1]] * coor[dirs[2]]);
}

inline Coordinate coordinate_from_index_perp_dir(Long index,
                                                 const Coordinate& size,
                                                 const Int dir,
                                                 const Int coor_dir)
{
  array<int, 3> dirs;
  Int cur_dir = 0;
  for (Int i = 0; i < 4; ++i) {
    if (i != dir) {
      dirs[cur_dir] = i;
      cur_dir += 1;
    }
  }
  Coordinate x;
  x[dirs[0]] = index % size[dirs[0]];
  index /= size[dirs[0]];
  x[dirs[1]] = index % size[dirs[1]];
  index /= size[dirs[1]];
  x[dirs[2]] = index % size[dirs[2]];
  x[dir] = coor_dir;
  return x;
}

inline Long get_id_node_fft(const Coordinate& xl, const Coordinate& node_site,
                            const Coordinate& coor_node,
                            const Coordinate& size_node, const Int dir)
{
  const Long vol_perp_dir = volume(node_site) / node_site[dir];
  const Long idx = index_from_coordinate_perp_dir(xl, node_site, dir);
  Coordinate new_coor_node = coor_node;
  new_coor_node[dir] = find_worker(idx, vol_perp_dir, size_node[dir]);
  qassert(new_coor_node[dir] < size_node[dir]);
  return index_from_coordinate(new_coor_node, size_node);
}

ShufflePlan make_shuffle_plan_fft(const Coordinate& total_site, const Int dir);

// reflection shuffle

struct API ShuffleReflectGIndexMap {
  Coordinate total_site;
  Long operator()(const Long gindex) const
  {
    const Coordinate xg = coordinate_from_index(gindex, total_site);
    const Coordinate xg_reflect = mod(-xg, total_site);
    return index_from_coordinate(xg_reflect, total_site);
  }
};

template <typename M>
void reflect_field(FieldT<M>& f)
{
  TIMER_VERBOSE_FLOPS("reflect_field");
  timer.flops += get_data_size(f) * f.geo().geon.num_node;
  const Geometry& geo = f.geo();
  const Coordinate total_site = geo.total_site();
  ShuffleReflectGIndexMap func;
  func.total_site = total_site;
  FieldSelection fsel;
  set_field_selection(fsel, total_site);
  std::vector<FieldSelection> fsels;
  ShufflePlan sp =
      make_shuffle_plan_generic(fsels, fsel, geo.geon.size_node, func);
  qassert(fsels.size() == 1);
  std::vector<FieldT<M>> fs;
  shuffle_field(fs, f, sp);
  qassert(fs.size() == 1);
  qswap(f, fs[0]);
}

// shift shuffle

struct API ShuffleShiftGIndexMap {
  Coordinate total_site;
  Coordinate shift;
  bool is_reflect;  // shift and then reflect
  Long operator()(const Long gindex) const
  {
    const Coordinate xg = coordinate_from_index(gindex, total_site);
    const Coordinate xg_shift = is_reflect ? mod(-(xg + shift), total_site)
                                           : mod(xg + shift, total_site);
    return index_from_coordinate(xg_shift, total_site);
  }
};

template <typename M>
void field_shift_shuffle(FieldT<M>& f, const FieldT<M>& f0,
                         const Coordinate& shift, const bool is_reflect = false)
{
  TIMER_VERBOSE_FLOPS("field_shift_shuffle");
  timer.flops += get_data_size(f0) * f0.geo().geon.num_node;
  const Geometry& geo = f0.geo();
  const Coordinate total_site = geo.total_site();
  ShuffleShiftGIndexMap func;
  func.total_site = total_site;
  func.shift = shift;
  func.is_reflect = is_reflect;
  FieldSelection fsel;
  set_field_selection(fsel, total_site);
  std::vector<FieldSelection> fsels;
  ShufflePlan sp =
      make_shuffle_plan_generic(fsels, fsel, geo.geon.size_node, func);
  qassert(fsels.size() == 1);
  std::vector<FieldT<M>> fs;
  shuffle_field(fs, f0, sp);
  qassert(fs.size() == 1);
  qswap(f, fs[0]);
}

struct API ShiftShufflePlan {
  Coordinate shift;
  bool is_reflect;      // shift and then reflect
  FieldSelection fsel;  // fsel after the shift
  ShufflePlan sp;
};

ShufflePlan make_shuffle_plan_shift(FieldSelection& fsel_shift,
                                    const FieldSelection& fsel,
                                    const Coordinate& shift,
                                    const bool is_reflect = false);

inline ShiftShufflePlan make_shift_shuffle_plan(const FieldSelection& fsel,
                                                const Coordinate& shift,
                                                const bool is_reflect = false)
{
  TIMER_VERBOSE("make_shift_shuffle_plan");
  ShiftShufflePlan ssp;
  ssp.shift = shift;
  ssp.is_reflect = is_reflect;
  ssp.sp = make_shuffle_plan_shift(ssp.fsel, fsel, shift, is_reflect);
  return ssp;
}

template <typename M>
void field_shift(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                 const ShiftShufflePlan& ssp)
// sf{gindex_s} = sf0{gindex}
// xg_s <=> gindex_s
// xg <=> gindex
// xg_s = mod(xg + shift, total_site)
{
  shuffle_field(sf, sf0, ssp.sp);
}

template <typename M>
void field_shift(SelectedFieldT<M>& sf, FieldSelection& fsel,
                 const SelectedFieldT<M>& sf0, const FieldSelection& fsel0,
                 const Coordinate& shift, const bool is_reflect = false)
// sf{gindex_s} = sf0{gindex}
// xg_s <=> gindex_s
// xg <=> gindex
// xg_s = mod(xg + shift, total_site)
{
  TIMER_VERBOSE_FLOPS("field_shift(sf,fsel,sf0,fsel0,shift)");
  const ShiftShufflePlan ssp =
      make_shift_shuffle_plan(fsel0, shift, is_reflect);
  const ShufflePlan& sp = ssp.sp;
  // const Geometry& geo = sf0.geo();
  const Int multiplicity = sf0.multiplicity;
  timer.flops += sp.scp.global_comm_size * multiplicity * sizeof(M);
  fsel = ssp.fsel;
  shuffle_field(sf, sf0, ssp.sp);
}

// --------------------

#ifdef QLAT_INSTANTIATE_FIELD_SHUFFLE
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                                         \
                                                                               \
  QLAT_EXTERN template void shuffle_field_comm<TYPENAME>(                      \
      Vector<TYPENAME> recv_buffer, const Vector<TYPENAME> send_buffer,        \
      const ShuffleCommPlan& scp, const Int multiplicity);                     \
                                                                               \
  QLAT_EXTERN template void shuffle_field_comm_back<TYPENAME>(                 \
      Vector<TYPENAME> send_buffer, const Vector<TYPENAME> recv_buffer,        \
      const ShuffleCommPlan& scp, const Int multiplicity);                     \
                                                                               \
  QLAT_EXTERN template void shuffle_field_pack_send<TYPENAME>(                 \
      Vector<TYPENAME> send_buffer, const Vector<TYPENAME> fdata,              \
      const std::vector<ShufflePlanSendPackInfo>& send_pack_infos,             \
      const Int multiplicity);                                                 \
                                                                               \
  QLAT_EXTERN template void shuffle_field_unpack_send<TYPENAME>(               \
      Vector<TYPENAME> fdata, const Vector<TYPENAME> send_buffer,              \
      const std::vector<ShufflePlanSendPackInfo>& send_pack_infos,             \
      const Int multiplicity);                                                 \
                                                                               \
  QLAT_EXTERN template void shuffle_field_unpack_recv<TYPENAME>(               \
      vectorGeneric<Vector<TYPENAME>> & fsdata,                                \
      const Vector<TYPENAME> recv_buffer,                                      \
      const std::vector<ShufflePlanRecvPackInfo>& recv_pack_infos,             \
      const Int multiplicity);                                                 \
                                                                               \
  QLAT_EXTERN template void shuffle_field_pack_recv<TYPENAME>(                 \
      Vector<TYPENAME> recv_buffer,                                            \
      const vectorGeneric<Vector<TYPENAME>>& fsdata,                           \
      const std::vector<ShufflePlanRecvPackInfo>& recv_pack_infos,             \
      const Int multiplicity);                                                 \
                                                                               \
  QLAT_EXTERN template void shuffle_field<TYPENAME>(                           \
      std::vector<FieldT<TYPENAME>> & fs, const FieldT<TYPENAME>& f,           \
      const ShufflePlan& sp);                                                  \
                                                                               \
  QLAT_EXTERN template void shuffle_field_back<TYPENAME>(                      \
      FieldT<TYPENAME> & f, const std::vector<FieldT<TYPENAME>>& fs,           \
      const ShufflePlan& sp);                                                  \
                                                                               \
  QLAT_EXTERN template void shuffle_field<TYPENAME>(                           \
      std::vector<SelectedFieldT<TYPENAME>> & fs,                              \
      const SelectedFieldT<TYPENAME>& f, const ShufflePlan& sp);               \
                                                                               \
  QLAT_EXTERN template void shuffle_field_back<TYPENAME>(                      \
      SelectedFieldT<TYPENAME> & f,                                            \
      const std::vector<SelectedFieldT<TYPENAME>>& fs, const ShufflePlan& sp); \
                                                                               \
  QLAT_EXTERN template void shuffle_field<TYPENAME>(                           \
      SelectedFieldT<TYPENAME> & sf, const SelectedFieldT<TYPENAME>& sf0,      \
      const ShufflePlan& sp);                                                  \
                                                                               \
  QLAT_EXTERN template void shuffle_field_back<TYPENAME>(                      \
      SelectedFieldT<TYPENAME> & sf, const SelectedFieldT<TYPENAME>& sf0,      \
      const ShufflePlan& sp);                                                  \
                                                                               \
  QLAT_EXTERN template void shuffle_field<TYPENAME>(                           \
      std::vector<FieldT<TYPENAME>> & fs, const FieldT<TYPENAME>& f,           \
      const Coordinate& new_size_node);                                        \
                                                                               \
  QLAT_EXTERN template void shuffle_field_back<TYPENAME>(                      \
      FieldT<TYPENAME> & f, const std::vector<FieldT<TYPENAME>>& fs,           \
      const Coordinate& new_size_node);                                        \
                                                                               \
  QLAT_EXTERN template void shuffle_field<TYPENAME>(                           \
      std::vector<SelectedFieldT<TYPENAME>> & fs,                              \
      std::vector<FieldSelection> & fsels, const SelectedFieldT<TYPENAME>& f,  \
      const Coordinate& new_size_node, const FieldSelection& fsel);            \
                                                                               \
  QLAT_EXTERN template void shuffle_field_back<TYPENAME>(                      \
      SelectedFieldT<TYPENAME> & f,                                            \
      const std::vector<SelectedFieldT<TYPENAME>>& fs,                         \
      const Coordinate& new_size_node, const FieldSelection& fsel);            \
                                                                               \
  QLAT_EXTERN template void reflect_field<TYPENAME>(FieldT<TYPENAME> & f);     \
                                                                               \
  QLAT_EXTERN template void field_shift_shuffle<TYPENAME>(                     \
      FieldT<TYPENAME> & f, const FieldT<TYPENAME>& f0,                        \
      const Coordinate& shift, const bool is_reflect);                         \
                                                                               \
  QLAT_EXTERN template void field_shift<TYPENAME>(                             \
      SelectedFieldT<TYPENAME> & sf, const SelectedFieldT<TYPENAME>& sf0,      \
      const ShiftShufflePlan& ssp);                                            \
                                                                               \
  QLAT_EXTERN template void field_shift<TYPENAME>(                             \
      SelectedFieldT<TYPENAME> & sf, FieldSelection & fsel,                    \
      const SelectedFieldT<TYPENAME>& sf0, const FieldSelection& fsel0,        \
      const Coordinate& shift, const bool is_reflect)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#undef QLAT_EXTERN

}  // namespace qlat
