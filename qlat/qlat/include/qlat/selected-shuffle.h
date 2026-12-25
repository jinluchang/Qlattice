#pragma once

#include <qlat/field.h>
#include <qlat/selected-field.h>
#include <qlat/selected-points.h>

#include <optional>

namespace qlat
{  //

struct SelectedShufflePlan {
  PointsDistType points_dist_type_send;
  PointsDistType points_dist_type_recv;
  // When the coordinate is not relevant, it is set to be Coordinate().
  Coordinate total_site;
  // size_node_send and coor_node_send are relevant when points_dist_type_send
  // is one of `Full` or `Local`.
  vector<Coordinate> size_node_send;
  vector<Coordinate> coor_node_send;
  // size_node_recv and coor_node_recv are relevant when points_dist_type_recv
  // is one of `Full` or `Local`.
  vector<Coordinate> size_node_recv;
  vector<Coordinate> coor_node_recv;
  // num_selected_points_send and num_selected_points_recv do not need to be the
  // same across nodes.
  Long num_selected_points_send;
  Long num_selected_points_recv;
  // n_points_selected_points_send.size() == num_selected_points_send
  vector<Long> n_points_selected_points_send;
  // n_points_selected_points_recv.size() == num_selected_points_recv
  vector<Long> n_points_selected_points_recv;
  // Prepare send buffer from selected points according to this idx field.
  // (before sending) multiplicity = 3 (idx_selected_points_send,
  // idx_within_field_send, idx_buffer_send)
  SelectedPointsT<Long> shuffle_idx_points_send;
  // Shuffle recv buffer to fill selected points according to this idx field.
  // (after receiving) multiplicity = 3 (idx_selected_points_recv,
  // idx_within_field_recv, idx_buffer_recv)
  SelectedPointsT<Long> shuffle_idx_points_recv;
  // Local field according to this idx field.
  // multiplicity = 4 (idx_selected_points_send, idx_within_field_send,
  // idx_selected_points_recv, idx_within_field_recv,)
  SelectedPointsT<Long> shuffle_idx_points_local;
  // shuffle_idx_points_send.n_points == total_count_send
  Long total_count_send;
  // shuffle_idx_points_recv.n_points == total_count_recv
  Long total_count_recv;
  // shuffle_idx_points_local.n_points == total_count_local
  Long total_count_local;
  // Used in mpi_alltoallv
  vector<Long> sendcounts;
  vector<Long> recvcounts;
  vector<Long> sdispls;
  vector<Long> rdispls;
  // Reusable communication staging buffers owned by the plan.  The forward
  // shuffle uses (recv, send) and the reverse shuffle uses the swapped pair,
  // so a plan with fixed counts reuses both allocations across calls.
  mutable SelectedPointsT<Char> shuffle_buffer_send;
  mutable SelectedPointsT<Char> shuffle_buffer_recv;
  // Optional reusable destination buffers for the FFT pipeline.  Full-field
  // gather destinations are internal temporaries; reverse destinations are
  // reused only when the FFT output is copied by merge_fields.
  mutable std::vector<SelectedPointsT<Char>> shuffle_dest_send;
  mutable std::vector<SelectedPointsT<Char>> shuffle_dest_recv;
  // Fast block/range layout for complete-field FFT shuffles built by
  // set_selected_shuffle_plan_fft_fields.  A rank's local points in every
  // complete field form contiguous runs of `fft_run_len` points, starting at
  // fft_run_starts[rank * fft_run_count + run].  The generic pointwise index
  // arrays above stay populated as a fallback for other callers.
  bool fft_fields_block;
  Long fft_local_volume;
  Long fft_total_volume;
  Long fft_run_len;
  Long fft_run_count;
  std::vector<Int> fft_owner;
  std::vector<Int> fft_slot;
  std::vector<Int> fft_n_recv_slots;
  std::vector<Long> fft_recv_units;
  std::vector<Long> fft_run_starts;
  //
  void init();
};

// -------------------

Int get_multiplicity_from_selected_points(
    const std::vector<SelectedPointsT<Char>>& spc0_vec);

// Destination memory policy for the typed shuffle executors.
//
// The shuffles are cheap data movement and preserve the source payload
// memory type:
// - an explicit `MemType::Cpu` or `MemType::Acc` destination is honored;
// - the auto policy (std::nullopt, or any other value such as Both/Uvm/Comm)
//   resolves to Acc only when every non-empty source is explicitly labeled
//   Acc; a uniform explicit Cpu source or any mixed/legacy source resolves to
//   Cpu.  No Uvm destination is ever selected.
// Plan metadata is Cpu (CommAcc plan index tables are an internal
// communication staging detail, not a destination policy).
void shuffle_selected_points_char(
    std::vector<SelectedPointsT<Char>>& spc_vec,
    const std::vector<SelectedPointsT<Char>>& spc0_vec,
    const SelectedShufflePlan& ssp, const Int multiplicity = 0,
    const bool reuse_dest = false,
    const std::optional<MemType> dest_mem_type = std::nullopt);

void shuffle_selected_points_back_char(
    std::vector<SelectedPointsT<Char>>& spc_vec,
    const std::vector<SelectedPointsT<Char>>& spc0_vec,
    const SelectedShufflePlan& ssp, const Int multiplicity = 0,
    const bool reuse_dest = false,
    const std::optional<MemType> dest_mem_type = std::nullopt);

// -------------------

void shuffle_selected_points_char(SelectedPointsT<Char>& spc,
                                  const SelectedPointsT<Char>& spc0,
                                  const SelectedShufflePlan& ssp);

void shuffle_selected_points_back_char(SelectedPointsT<Char>& spc,
                                       const SelectedPointsT<Char>& spc0,
                                       const SelectedShufflePlan& ssp);

void shuffle_points_selection(std::vector<PointsSelection>& psel_vec,
                              const std::vector<PointsSelection>& psel0_vec,
                              const SelectedShufflePlan& ssp);

void shuffle_points_selection_back(
    std::vector<PointsSelection>& psel_vec,
    const std::vector<PointsSelection>& psel0_vec,
    const SelectedShufflePlan& ssp);

void shuffle_points_selection(PointsSelection& psel,
                              const PointsSelection& psel0,
                              const SelectedShufflePlan& ssp);

void shuffle_points_selection_back(PointsSelection& psel,
                                   const PointsSelection& psel0,
                                   const SelectedShufflePlan& ssp);

template <typename M>
void shuffle_selected_points(std::vector<SelectedPointsT<M>>& sp_vec,
                             const std::vector<SelectedPointsT<M>>& sp0_vec,
                             const SelectedShufflePlan& ssp)
// completely reset sp_vec
{
  TIMER("shuffle_selected_points(sp_vec,sp0_vec,ssp)");
  Qassert(ssp.num_selected_points_send == (Long)sp0_vec.size());
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(sp0_vec.size());
  for (Int i = 0; i < (Int)sp0_vec.size(); ++i) {
    Qassert(sp0_vec[i].n_points == ssp.n_points_selected_points_send[i] or
            0 == ssp.n_points_selected_points_send[i]);
    Qassert(sp0_vec[i].points_dist_type == ssp.points_dist_type_send);
    if (sp0_vec[i].n_points > 0) {
      spc0_vec[i] = sp0_vec[i].template as_type<Char>();
    }
  }
  shuffle_selected_points_char(spc_vec, spc0_vec, ssp);
  sp_vec.resize(spc_vec.size());
  for (Int i = 0; i < (Int)sp_vec.size(); ++i) {
    qswap_cast(sp_vec[i], spc_vec[i]);
  }
}

template <typename M>
void shuffle_selected_points_back(
    std::vector<SelectedPointsT<M>>& sp_vec,
    const std::vector<SelectedPointsT<M>>& sp0_vec,
    const SelectedShufflePlan& ssp)
// completely reset sp_vec
{
  TIMER("shuffle_selected_points_back(sp_vec,sp0_vec,ssp)");
  Qassert(ssp.num_selected_points_recv == (Long)sp0_vec.size());
  std::vector<SelectedPointsT<Char>> spc_vec;
  std::vector<SelectedPointsT<Char>> spc0_vec(sp0_vec.size());
  for (Int i = 0; i < (Int)sp0_vec.size(); ++i) {
    Qassert(sp0_vec[i].n_points == ssp.n_points_selected_points_recv[i]);
    Qassert(sp0_vec[i].points_dist_type == ssp.points_dist_type_recv);
    if (sp0_vec[i].n_points > 0) {
      spc0_vec[i] = sp0_vec[i].template as_type<Char>();
    }
  }
  shuffle_selected_points_back_char(spc_vec, spc0_vec, ssp);
  sp_vec.resize(spc_vec.size());
  for (Int i = 0; i < (Int)sp_vec.size(); ++i) {
    qswap_cast(sp_vec[i], spc_vec[i]);
  }
}

template <typename M>
void shuffle_selected_points(SelectedPointsT<M>& sp,
                             const SelectedPointsT<M>& sp0,
                             const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_selected_points(sp,sp0,ssp)");
  Qassert(ssp.num_selected_points_send == 1);
  Qassert(ssp.num_selected_points_recv == 1);
  SelectedPointsT<Char> spc;
  SelectedPointsT<Char> spc0;
  spc0 = sp0.template as_type<Char>();
  shuffle_selected_points_char(spc, spc0, ssp);
  qswap_cast(sp, spc);
}

template <typename M>
void shuffle_selected_points_back(SelectedPointsT<M>& sp,
                                  const SelectedPointsT<M>& sp0,
                                  const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_selected_points_back(sp,sp0,ssp)");
  Qassert(ssp.num_selected_points_send == 1);
  Qassert(ssp.num_selected_points_recv == 1);
  SelectedPointsT<Char> spc;
  SelectedPointsT<Char> spc0;
  spc0 = sp0.template as_type<Char>();
  shuffle_selected_points_back_char(spc, spc0, ssp);
  qswap_cast(sp, spc);
}

// -------------------

void set_selected_shuffle_plan(
    SelectedShufflePlan& ssp, const SelectedPointsT<Long>& sp_instruction,
    const vector<Long>& n_points_selected_points_send,
    const PointsDistType points_dist_type_send,
    const PointsDistType points_dist_type_recv,
    const Int num_selected_points_recv = 0);

// Internal C++ helper for complete-field FFT distribution.
//
// Each rank owns `n_send_units` distributed field units; unit u has
// `geo_src.local_volume()` local points.  The complete fields are assigned to
// owner ranks by `owner[u]` (replicated across ranks); n_recv_slots[r] is the
// number of complete fields owned by rank r and its sum is n_send_units.
// Destination slots on an owner are assigned in increasing unit order.
// The plan is built collectively; all ranks must call it.
// It reuses the existing SelectedShufflePlan fields, index maps and executors.
// No Python/Cython binding is exposed for this helper.
void set_selected_shuffle_plan_fft_fields(SelectedShufflePlan& ssp,
                                          const Geometry& geo_src,
                                          const Long n_send_units,
                                          const std::vector<Int>& owner,
                                          const std::vector<Int>& n_recv_slots);

// -------------------

void set_selected_shuffle_instruction_l_from_g(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec);

void set_selected_shuffle_plan_l_from_g(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec);

void set_selected_shuffle_plan_l_from_g(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Int root);

// -------------------

void set_selected_shuffle_instruction_g_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec);

void set_selected_shuffle_plan_g_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Int>& root_vec, const std::vector<Geometry>& geo_vec);

void set_selected_shuffle_plan_g_from_l(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Int root, const Geometry& geo);

// -------------------

void set_selected_shuffle_instruction_r_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec, const RngState& rs);

void set_selected_shuffle_plan_r_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Geometry>& geo_vec, const RngState& rs);

void set_selected_shuffle_plan_r_from_l(SelectedShufflePlan& ssp,
                                        const PointsSelection& psel,
                                        const Geometry& geo,
                                        const RngState& rs);

// -------------------

void set_selected_shuffle_instruction_dist_r_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send, const PointsSelection& psel,
    const RngState& rs,
    const std::vector<Int>& id_node_vec = std::vector<Int>());

void set_selected_shuffle_plan_dist_r_from_l(
    SelectedShufflePlan& ssp, const PointsSelection& psel, const Geometry& geo,
    const RngState& rs,
    const std::vector<Int>& id_node_vec = std::vector<Int>());

// -------------------

Long id_node_from_t_slice_id_field(const Int t_slice, const Int t_size,
                                   const Int id_field, const Int num_field,
                                   const Int num_node);

Long idx_sp_from_t_slice_id_field(const Int t_slice, const Int t_size,
                                  const Int id_field, const Int num_field,
                                  const Int num_node);

void set_selected_shuffle_instruction_t_slice_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send,
    const std::vector<PointsSelection>& psel_vec);

void set_selected_shuffle_plan_t_slice_from_l(
    SelectedShufflePlan& ssp, const std::vector<PointsSelection>& psel_vec,
    const std::vector<Geometry>& geo_vec);

// -------------------

void set_selected_shuffle_instruction_dist_t_slice_from_l(
    SelectedPointsT<Long>& sp_instruction,
    vector<Long>& n_points_selected_points_send,
    PointsDistType& points_dist_type_send, const PointsSelection& psel,
    const Int num_field);

void set_selected_shuffle_plan_dist_t_slice_from_l(SelectedShufflePlan& ssp,
                                                   const PointsSelection& psel,
                                                   const Geometry& geo,
                                                   const Int num_field);

// -------------------

void shuffle_field_selection(PointsSelection& psel, const FieldSelection& fsel0,
                             const SelectedShufflePlan& ssp);

template <typename M>
void shuffle_selected_field(SelectedPointsT<M>& sp,
                            const SelectedFieldT<M>& sf0,
                            const SelectedShufflePlan& ssp)
{
  TIMER("shuffle_selected_field(sp,sf0,ssp)");
  Qassert(ssp.num_selected_points_send == 1);
  Qassert(ssp.num_selected_points_recv == 1);
  SelectedPointsT<Char> spc;
  // Share sf0's payload slot so the auto destination policy sees the source
  // memory type instead of the Cpu copy produced by as_selected_points().
  SelectedPointsT<Char> spc0;
  spc0.initialized = sf0.initialized;
  spc0.points_dist_type = PointsDistType::Local;
  const Int total_size = sf0.multiplicity * sizeof(M);
  spc0.multiplicity = total_size / sizeof(Char);
  Qassert(spc0.multiplicity * (Int)sizeof(Char) == total_size);
  spc0.n_points = sf0.n_elems;
  vector_share_cast(spc0.points, sf0.field);
  shuffle_selected_points_char(spc, spc0, ssp);
  qswap_cast(sp, spc);
}

// Erased handle overloads.  Runtime dispatch over the canonical 23 field
// element types; the public API is handle-based.
#define QLAT_SHUFFLE_SELECTED_POINTS_CASE(NAME)                              \
  case DataType::NAME: {                                                     \
    shuffle_selected_points(sp.as_typed<NAME>(), sp0.as_typed<NAME>(), ssp); \
    break;                                                                   \
  }

inline void shuffle_selected_points(SelectedPoints& sp,
                                    const SelectedPoints& sp0,
                                    const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_SHUFFLE_SELECTED_POINTS_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
    default:
      qerr("shuffle_selected_points: unsupported Field element type");
      break;
  }
}

#undef QLAT_SHUFFLE_SELECTED_POINTS_CASE

#define QLAT_SHUFFLE_SELECTED_POINTS_BACK_CASE(NAME)                        \
  case DataType::NAME: {                                                    \
    shuffle_selected_points_back(sp.as_typed<NAME>(), sp0.as_typed<NAME>(), \
                                 ssp);                                      \
    break;                                                                  \
  }

inline void shuffle_selected_points_back(SelectedPoints& sp,
                                         const SelectedPoints& sp0,
                                         const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_SHUFFLE_SELECTED_POINTS_BACK_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
    default:
      qerr("shuffle_selected_points_back: unsupported Field element type");
      break;
  }
}

#undef QLAT_SHUFFLE_SELECTED_POINTS_BACK_CASE

#define QLAT_SHUFFLE_SELECTED_POINTS_VEC_CASE(NAME)         \
  case DataType::NAME: {                                    \
    std::vector<SelectedPointsT<NAME>> tv0(sp0_vec.size()); \
    for (std::size_t i = 0; i < sp0_vec.size(); ++i) {      \
      tv0[i] = sp0_vec[i].as_typed<NAME>();                 \
    }                                                       \
    std::vector<SelectedPointsT<NAME>> tv;                  \
    shuffle_selected_points(tv, tv0, ssp);                  \
    sp_vec.resize(tv.size());                               \
    for (std::size_t i = 0; i < sp_vec.size(); ++i) {       \
      sp_vec[i] = SelectedPoints::from_typed(tv[i]);        \
    }                                                       \
    break;                                                  \
  }

inline void shuffle_selected_points_vec(
    std::vector<SelectedPoints>& sp_vec,
    const std::vector<SelectedPoints>& sp0_vec, const SelectedShufflePlan& ssp)
{
  const FieldElemType elem_type =
      !sp0_vec.empty()
          ? sp0_vec[0].elem_type
          : (!sp_vec.empty() ? sp_vec[0].elem_type : DataType::Char);
  switch (elem_type) {
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_SHUFFLE_SELECTED_POINTS_VEC_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
    default:
      qerr("shuffle_selected_points_vec: unsupported element type");
  }
}

#undef QLAT_SHUFFLE_SELECTED_POINTS_VEC_CASE

#define QLAT_SHUFFLE_SELECTED_POINTS_BACK_VEC_CASE(NAME)    \
  case DataType::NAME: {                                    \
    std::vector<SelectedPointsT<NAME>> tv0(sp0_vec.size()); \
    for (std::size_t i = 0; i < sp0_vec.size(); ++i) {      \
      tv0[i] = sp0_vec[i].as_typed<NAME>();                 \
    }                                                       \
    std::vector<SelectedPointsT<NAME>> tv;                  \
    shuffle_selected_points_back(tv, tv0, ssp);             \
    sp_vec.resize(tv.size());                               \
    for (std::size_t i = 0; i < sp_vec.size(); ++i) {       \
      sp_vec[i] = SelectedPoints::from_typed(tv[i]);        \
    }                                                       \
    break;                                                  \
  }

inline void shuffle_selected_points_back_vec(
    std::vector<SelectedPoints>& sp_vec,
    const std::vector<SelectedPoints>& sp0_vec, const SelectedShufflePlan& ssp)
{
  const FieldElemType elem_type =
      !sp0_vec.empty()
          ? sp0_vec[0].elem_type
          : (!sp_vec.empty() ? sp_vec[0].elem_type : DataType::Char);
  switch (elem_type) {
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_SHUFFLE_SELECTED_POINTS_BACK_VEC_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
    default:
      qerr("shuffle_selected_points_back_vec: unsupported element type");
  }
}

#undef QLAT_SHUFFLE_SELECTED_POINTS_BACK_VEC_CASE

#define QLAT_SHUFFLE_SELECTED_FIELD_CASE(NAME)                             \
  case DataType::NAME: {                                                   \
    shuffle_selected_field(sp.as_typed<NAME>(), sf.as_typed<NAME>(), ssp); \
    break;                                                                 \
  }

inline void shuffle_selected_field(SelectedPoints& sp, const SelectedField& sf,
                                   const SelectedShufflePlan& ssp)
{
  switch (sp.elem_type) {
    QLAT_FIELD_ELEM_TYPE_TUPLE(QLAT_SHUFFLE_SELECTED_FIELD_CASE,
                               QLAT_FIELD_TUPLE_SEP_NONE)
    default:
      qerr("shuffle_selected_field: unsupported Field element type");
      break;
  }
}

#undef QLAT_SHUFFLE_SELECTED_FIELD_CASE

// -------------------

}  // namespace qlat
