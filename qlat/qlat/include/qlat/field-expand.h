// vim: set ts=2 sw=2 expandtab:

#pragma once

#include <qlat/comm-plan.h>
#include <qlat/field.h>

#include <map>
#include <set>
#include <vector>

namespace qlat
{  //

struct API CommMarks : FieldT<int8_t> {
};

typedef void (*SetMarksField)(CommMarks& marks, const Geometry& geo,
                              const Int multiplicity, const std::string& tag);

template <typename Vec>
qacc void set_marks_field_path(CommMarks& marks, const Coordinate xl,
                               const Vec& path)
{
  const Geometry& geo = marks.geo();
  Coordinate xl1 = xl;
  for (Int i = 0; i < (int)path.size(); ++i) {
    const Int dir = path[i];
    qassert(-DIMN <= dir && dir < DIMN);
    if (0 <= dir) {
      if (not geo.is_local(xl1)) {
        marks.get_elem(xl1, dir) = 1;
      }
      xl1[dir] += 1;
    } else {
      xl1[-dir - 1] -= 1;
      if (not geo.is_local(xl1)) {
        marks.get_elem(xl1, -dir - 1) = 1;
      }
    }
  }
}

void set_marks_field_all(CommMarks& marks, const Geometry& geo,
                         const Int multiplicity, const std::string& tag);

void set_marks_field_1(CommMarks& marks, const Geometry& geo,
                       const Int multiplicity, const std::string& tag);

void set_marks_field_gf_hamilton(CommMarks& marks, const Geometry& geo,
                                 const Int multiplicity,
                                 const std::string& tag);

void set_marks_field_gm_force(CommMarks& marks, const Geometry& geo,
                              const Int multiplicity, const std::string& tag);

struct API CommPlanKey {
  std::string key;
  SetMarksField set_marks_field;
  std::string tag;
  box<Geometry> geo;
  Int multiplicity;
};

const Int lattice_size_multiplier = 3;
// g_offset calculated assume lattice_size_multiplier*total_site
// (This is a hack, please fix me)

void g_offset_id_node_from_offset(Long& g_offset, Int& id_node,
                                  const Long offset, const Geometry& geo,
                                  const Int multiplicity);

Long offset_send_from_g_offset(const Long g_offset, const Geometry& geo,
                               const Int multiplicity);

Long offset_recv_from_g_offset(const Long g_offset, const Geometry& geo,
                               const Int multiplicity);

CommPlan make_comm_plan(const CommMarks& marks);

CommPlan make_comm_plan(const CommPlanKey& cpk);

API Cache<std::string, CommPlan>& get_comm_plan_cache();

const CommPlan& get_comm_plan(const CommPlanKey& cpk);

const CommPlan& get_comm_plan(const SetMarksField& set_marks_field,
                              const std::string& tag, const Geometry& geo,
                              const Int multiplicity);

template <typename M>
void refresh_expanded(FieldT<M>& f, const CommPlan& plan)
// Refresh the expanded boundary of `f` from the other nodes while preserving
// `f`'s memory type:
// - Cpu/Uvm/Comm (host-accessible payload): host memcpy as before.
// - Both: host memcpy on the Cpu side, then sync_to_acc().
// - Acc/Acc-side CommAcc: pack/unpack through copy_mem between the Acc
//   payload storage and the Cpu communication buffers.
{
  const Long total_bytes =
      (plan.total_recv_size + plan.total_send_size) * sizeof(M);
  if (0 == total_bytes) {
    return;
  }
  TIMER_FLOPS("refresh_expanded");
  timer.flops += total_bytes / 2;
  const MemType mem_type = f.field.get_mem_type();
  const bool host_accessible =
      field_memory_detail::is_host_accessible_payload(mem_type);
  const bool both_dual = is_both_dual_mem_type(mem_type);
  if (host_accessible and both_dual) {
    f.sync_to_cpu();
  }
  vector<M> send_buffer(plan.total_send_size, MemType::Comm);
  vector<M> recv_buffer(plan.total_recv_size, MemType::Comm);
  if (host_accessible) {
#pragma omp parallel for
    for (Long i = 0; i < (Long)plan.send_pack_infos.size(); ++i) {
      const CommPackInfo& cpi = plan.send_pack_infos[i];
      memcpy(&send_buffer[cpi.buffer_idx], &f.get_elem_offset(cpi.offset),
             cpi.size * sizeof(M));
    }
  } else {
#ifdef QLAT_USE_ACC
    char* const f_acc = (char*)f.field.data_acc();
    qassert(f_acc != NULL);
#pragma omp parallel for
    for (Long i = 0; i < (Long)plan.send_pack_infos.size(); ++i) {
      const CommPackInfo& cpi = plan.send_pack_infos[i];
      copy_mem(&send_buffer[cpi.buffer_idx], MemType::Comm,
               f_acc + (Long)cpi.offset * (Long)sizeof(M), MemType::Acc,
               (Long)cpi.size * (Long)sizeof(M));
    }
#endif
  }
  {
    SYNC_NODE();
    TIMER_FLOPS("refresh_expanded-comm");
    timer.flops +=
        (plan.total_recv_size + plan.total_send_size) * sizeof(M) / 2;
    std::vector<MPI_Request> reqs;
    {
      TIMER("refresh_expanded-comm-init");
      const Int mpi_tag = 10;
      for (size_t i = 0; i < plan.recv_msg_infos.size(); ++i) {
        const CommMsgInfo& cmi = plan.recv_msg_infos[i];
        mpi_irecv(&recv_buffer[cmi.buffer_idx], cmi.size * sizeof(M), MPI_BYTE,
                  cmi.id_node, mpi_tag, get_comm(), reqs);
      }
      for (size_t i = 0; i < plan.send_msg_infos.size(); ++i) {
        const CommMsgInfo& cmi = plan.send_msg_infos[i];
        mpi_isend(&send_buffer[cmi.buffer_idx], cmi.size * sizeof(M), MPI_BYTE,
                  cmi.id_node, mpi_tag, get_comm(), reqs);
      }
    }
    mpi_waitall(reqs);
    SYNC_NODE();
  }
  if (host_accessible) {
#pragma omp parallel for
    for (Long i = 0; i < (Long)plan.recv_pack_infos.size(); ++i) {
      const CommPackInfo& cpi = plan.recv_pack_infos[i];
      memcpy(&f.get_elem_offset(cpi.offset), &recv_buffer[cpi.buffer_idx],
             cpi.size * sizeof(M));
    }
    if (both_dual) {
      f.sync_to_acc();
    }
  } else {
#ifdef QLAT_USE_ACC
    char* const f_acc = (char*)f.field.data_acc();
    qassert(f_acc != NULL);
#pragma omp parallel for
    for (Long i = 0; i < (Long)plan.recv_pack_infos.size(); ++i) {
      const CommPackInfo& cpi = plan.recv_pack_infos[i];
      copy_mem(f_acc + (Long)cpi.offset * (Long)sizeof(M), MemType::Acc,
               &recv_buffer[cpi.buffer_idx], MemType::Comm,
               (Long)cpi.size * (Long)sizeof(M));
    }
#endif
  }
}

template <typename M>
void refresh_expanded(
    FieldT<M>& f, const SetMarksField& set_marks_field = set_marks_field_all,
    const std::string& tag = "")
{
  QLAT_PUSH_DIAGNOSTIC_DISABLE_DANGLING_REF;
  const CommPlan& plan =
      get_comm_plan(set_marks_field, tag, f.geo(), f.multiplicity);
  QLAT_DIAGNOSTIC_POP;
  refresh_expanded(f, plan);
}

template <typename M>
void refresh_expanded_1(FieldT<M>& f)
{
  QLAT_PUSH_DIAGNOSTIC_DISABLE_DANGLING_REF;
  const CommPlan& plan =
      get_comm_plan(set_marks_field_1, "", f.geo(), f.multiplicity);
  QLAT_DIAGNOSTIC_POP;
  refresh_expanded(f, plan);
}

// --------------------

#ifdef QLAT_INSTANTIATE_FIELD_EXPAND
#define QLAT_EXTERN
#else
#define QLAT_EXTERN extern
#endif

#define QLAT_EXTERN_TEMPLATE(TYPENAME)                              \
                                                                    \
  QLAT_EXTERN template void refresh_expanded(FieldT<TYPENAME>& f,   \
                                             const CommPlan& plan); \
                                                                    \
  QLAT_EXTERN template void refresh_expanded(                       \
      FieldT<TYPENAME>& f, const SetMarksField& set_marks_field,    \
      const std::string& tag);                                      \
                                                                    \
  QLAT_EXTERN template void refresh_expanded_1(FieldT<TYPENAME>& f)

QLAT_CALL_WITH_TYPES(QLAT_EXTERN_TEMPLATE);
#undef QLAT_EXTERN_TEMPLATE

#undef QLAT_EXTERN

}  // namespace qlat
