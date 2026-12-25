// utils_field_gpu.h
// Gen Wang
// May. 2025

#ifndef UTILS_FIELD_GPU_H
#define UTILS_FIELD_GPU_H

#pragma once

#include <utility>

#include "utils_vector_GPU.h"

/*
  FieldT and SelectedFieldT generations
    1. memeory could be pure GPU/CPU/Mananged
    2. Constract from a memeory pointer
    3. Fix `civ` for contraction vectorizations
    4. Dynamical group of vectors Int boxes
    5. Different memeory order support
    6. Unified interface for FieldT and SelectedFieldT
*/

namespace qlat
{

inline MemType field_gpu_get_mem_type(const Int GPU)
{
  if (GPU == 1) {
    return MemType::Acc;
  }
  if (GPU == -1) {
    return MemType::Uvm;
  }
  Qassert(GPU == 0);
  return MemType::Cpu;
}

/*
  View the field to field_gpu
  field is always is_copy
*/
template <typename M>
struct API FieldG : FieldT<M> {
  // vector<M > field; need to be copy
  vector_gpu<M> field_gpu;
  QMEM_ORDER mem_order;

  //
  FieldG() { init(); }
  FieldG(const FieldG<M>&) = default;
  FieldG(FieldG<M>&&) noexcept = default;

  void set_ghost_field_zero()
  {
    // Release the base field's owned storage.
    FieldT<M>::field.init();
    FieldT<M>::initialized = false;
  }

  void set_ghost_field_pointer()
  {
    Qassert(field_gpu.n == 0 or field_gpu.p != NULL);
    const MemType target = field_gpu_get_mem_type(field_gpu.GPU);
    const Long n = (Long)field_gpu.n;
    const Long bytes = n * (Long)sizeof(M);
    if (field_gpu.is_copy and FieldT<M>::initialized and
        FieldT<M>::field.memory_view.is_slot_owned() and
        FieldT<M>::field.memory_view.get_storage_p() == (void*)field_gpu.p) {
      // Base storage is already the transferred owned field_gpu buffer.
    } else if (field_gpu.is_copy) {
      // Legacy raw-external-pointer path (FieldG::set_pointer): alias the
      // external buffer with an external MemoryView.
      M* const srcp = field_gpu.p;
      FieldT<M>::field.init();
      FieldT<M>::initialized = false;
      FieldT<M>::field.memory_view = MemoryView::adopt_external(
          (void*)srcp, NULL, bytes, target, alignof(M));
      FieldT<M>::field.n = n;
      field_gpu.p = srcp;
    } else {
      // Owned field_gpu buffer: allocate owned Memory storage for the base
      // FieldT, copy the data across, then release the legacy field_gpu buffer.
      void* const p = field_gpu.p;
      FieldT<M>::field.init();
      FieldT<M>::initialized = false;
      FieldT<M>::field.memory_view = MemoryView::adopt_owned(
          p == NULL ? 0 : bytes, target, p == NULL ? 1 : alignof(M));
      FieldT<M>::field.n = p == NULL ? 0 : n;
      if (p != NULL) {
        void* const dst_p = FieldT<M>::field.memory_view.get_storage_p();
        Qassert(dst_p != NULL);
        MemoryView::sync_bank();
        copy_mem(dst_p, target, p, target, bytes);
      }
      if (not field_gpu.is_copy) {
        field_gpu.clear();
      }
      field_gpu.p = (M*)FieldT<M>::field.memory_view.get_storage_p();
      field_gpu.n = FieldT<M>::field.n;
    }
    field_gpu.is_copy = true;
    FieldT<M>::initialized = true;
    const Long Ve = FieldT<M>::geo().local_volume_expanded();
    Qassert(Ve != 0 and field_gpu.n % Ve == 0);
    FieldT<M>::multiplicity = field_gpu.n / Ve;
  }

  // set the fields from qacc fields and qacc into is_copy
  void set_ghost_field(QMEM GPU, bool copy_data = false)
  {
    Qassert(FieldT<M>::field.get_mem_type() != MemType::Both);
    Qassert(FieldT<M>::field.size() != 0);
    const Long n = FieldT<M>::field.size();
    if (field_gpu.is_copy) {
      field_gpu.clear_copy();
    } else {
      field_gpu.clear();
    }
    field_gpu.resize(n, GPU);
    if (copy_data) {
      // Copy from the base field side selected by its memory type (the Cpu
      // default, Acc, or legacy Uvm), into the field_gpu target side.
      const MemType src_type = FieldT<M>::field.get_mem_type();
#ifdef QLAT_USE_ACC
      if (is_device_accessible(src_type)) {
        cpy_GPU(field_gpu.p, (M*)FieldT<M>::field.memory_view.data_acc(), n,
                GPU, 1);
      } else {
        cpy_GPU(field_gpu.p, (M*)FieldT<M>::field.memory_view.data(), n, GPU,
                0);
      }
#else
      (void)src_type;
      cpy_GPU(field_gpu.p, (M*)FieldT<M>::field.memory_view.data(), n, GPU, 0);
#endif
    }
    set_ghost_field_pointer();
  }

  Int get_memtype() { return field_gpu.GPU; }

  Long get_nsites() { return FieldT<M>::geo().local_volume_expanded(); }

  Long get_nelems()
  {
    return FieldT<M>::geo().local_volume_expanded() * FieldT<M>::multiplicity;
  }

  // resize all to zero
  // reset field to default not copy one
  void clear_copy()
  {
    if (FieldT<M>::initialized) {
      // Release the base FieldT's owned storage; field_gpu is only an alias.
      FieldT<M>::field.init();
      field_gpu.clear_copy();
      FieldT<M>::initialized = false;
    }
  }

  void set_mem_type(const MemType mem_type) const
  {
    Qassert(mem_type != MemType::Both);
    FieldT<M>::set_mem_type(mem_type);
    FieldG<M>* self = const_cast<FieldG<M>*>(this);
    if (self->FieldT<M>::initialized and self->field_gpu.p != NULL) {
      self->field_gpu.p =
          (M*)self->FieldT<M>::field.memory_view.get_storage_p();
      self->field_gpu.n = (size_t)self->FieldT<M>::field.size();
      const MemType eff = get_eff_mem_type(mem_type);
      self->field_gpu.GPU =
          eff == MemType::Acc ? 1 : (eff == MemType::Uvm ? -1 : 0);
      self->field_gpu.is_copy = true;
    }
  }

  void init()
  {
    clear_copy();
    FieldT<M>::init();
    set_ghost_field_zero();
    mem_order = QLAT_DEFAULT;
  }

  // QLAT_OUTTER
  void init(const Geometry& geo_, const Int multiplicity_, QMEM GPU = QMGPU,
            QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    clear_copy();
    FieldT<M>::init(geo_, multiplicity_);
    set_ghost_field(GPU);
    mem_order = mem_order_;
  }

  // initialize only not initilized
  void init_zero(const Geometry& geo_, const Int multiplicity_,
                 QMEM GPU = QMGPU, QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    bool need_init = false;
    if (FieldT<M>::initialized) {
      Qassert(field_gpu.GPU == GPU);
      if (FieldT<M>::geo() != geo_ or
          FieldT<M>::multiplicity != multiplicity_ or field_gpu.GPU != GPU or
          mem_order_ != mem_order) {
        need_init = true;
      } else {
        // check parameters
        FieldT<M>::init_zero(geo_, multiplicity_);
      }
    } else {
      need_init = true;
    }
    if (need_init) {
      init(geo_, multiplicity_, QMGPU, mem_order_);
    }
  }

  // only structures
  void init_size(const FieldG<M>& f)
  {
    if (!FieldT<M>::initialized or FieldT<M>::geo() != f.geo() or
        FieldT<M>::multiplicity != f.multiplicity or
        field_gpu.GPU != f.field_gpu.GPU or mem_order != f.mem_order) {
      QMEM Gtype = get_type_mem(f.field_gpu.GPU);
      init(f.geo(), f.multiplicity, Gtype, f.mem_order);
    }
  }

  // copy the content
  void init(const FieldT<M>& f, QMEM GPU = QMGPU,
            QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    Qassert(f.get_mem_type() != MemType::Both);
    clear_copy();
    FieldT<M>::init(f);
    // Keep the payload memory type (default Cpu is expected); set_ghost_field
    // copies from the side selected by it.
    set_ghost_field(GPU, true);
    mem_order = mem_order_;
  }

  // construct from vector_gpu
  void set_pointer(M* srcp, const Long Nd, const Geometry& geo_,
                   const QMEM GPU = QMGPU,
                   const QMEM_ORDER order_ = QLAT_DEFAULT)
  {
    TIMER("FieldG set_pointer");
    Qassert(FieldT<M>::field.get_mem_type() != MemType::Both);
    Qassert(Nd % geo_.local_volume_expanded() == 0);
    // clear current field
    clear_copy();
    FieldT<M>::geo = box<Geometry>(geo_, MemType::Both);
    ensure_geo_box_both(FieldT<M>::geo);
    field_gpu.p = srcp;
    field_gpu.n = Nd;
    field_gpu.GPU = GPU;
    field_gpu.is_copy = true;
    mem_order = order_;
    set_ghost_field_pointer();
  }

  void set_pointer(FieldG<M>& src, const Long size = 0, const Long offset = 0)
  {
    TIMER("FieldG set_pointer");
    Qassert(src.get_mem_type() != MemType::Both);
    Long Nd = src.field_gpu.n;
    if (size > 0) {
      Nd = size;
    }
    Qassert(offset + Nd <= Long(src.field_gpu.n));
    clear_copy();
    copy_geo_box_both(FieldT<M>::geo, src.geo);
    field_gpu.p = &src.field_gpu.p[offset];
    field_gpu.n = Nd;
    field_gpu.GPU = src.field_gpu.GPU;
    field_gpu.is_copy = true;
    mem_order = src.mem_order;
    set_ghost_field_pointer();
  }

  void set_pointer(FieldT<M>& src, QMEM_ORDER mem_order_, const Long size = 0,
                   const Long offset = 0)
  {
    TIMER("FieldG set_pointer");
    Qassert(src.get_mem_type() != MemType::Both);
    M* p = (M*)get_vector_data_ptr(src.field);
    Long Nd = src.field.size();
    if (size > 0) {
      Nd = size;
    }
    Qassert(offset + Nd <= src.field.size());
    // Derive the field_gpu side from the source payload type (default Cpu,
    // Acc, or legacy Uvm) instead of assuming an accelerator source.
    const MemType eff = get_eff_mem_type(src.get_mem_type());
    const QMEM src_gpu =
        eff == MemType::Acc ? QMGPU : (eff == MemType::Uvm ? QMSYNC : QMCPU);
    clear_copy();
    copy_geo_box_both(FieldT<M>::geo, src.geo);
    field_gpu.p = &p[offset];
    field_gpu.n = Nd;
    field_gpu.GPU = src_gpu;
    field_gpu.is_copy = true;
    mem_order = mem_order_;
    set_ghost_field_pointer();
  }

  // construct from vector_gpu
  void set_pointer(const vector_gpu<M>& src, const Geometry& geo_,
                   const QMEM_ORDER order_ = QLAT_DEFAULT)
  {
    set_pointer(src.p, src.n, geo_, get_type_mem(src.GPU), order_);
  }

  void set_zero() { field_gpu.set_zero(); }
  FieldG<M>& operator=(FieldG<M>&& f)
  // Move assignment through the view-safe base assignment.  The base
  // FieldT::operator= preflights live host views before replacing storage;
  // keeping noexcept here would turn a refused assignment into
  // std::terminate.  Move field_gpu as alias metadata (never as a deep copy).
  {
    if (this == &f) {
      return *this;
    }
    static_cast<FieldT<M>&>(*this) = std::move(static_cast<FieldT<M>&>(f));
    field_gpu.clear_copy();
    field_gpu.p = f.field_gpu.p;
    field_gpu.n = f.field_gpu.n;
    field_gpu.GPU = f.field_gpu.GPU;
    field_gpu.is_copy = true;
    f.field_gpu.p = NULL;
    f.field_gpu.n = 0;
    f.field_gpu.is_copy = true;
    mem_order = f.mem_order;
    return *this;
  }
  //
};

/*
  View the field to field_gpu
  field is always is_copy
*/
template <typename M>
struct API SelectedFieldG : SelectedFieldT<M> {
  // vector<M > field; need to be copy
  vector_gpu<M> field_gpu;
  QMEM_ORDER mem_order;

  //
  SelectedFieldG() { init(); }
  SelectedFieldG(const SelectedFieldG<M>&) = default;
  SelectedFieldG(SelectedFieldG<M>&&) noexcept = default;

  void set_ghost_field_zero()
  {
    SelectedFieldT<M>::field.init();
    SelectedFieldT<M>::initialized = false;
  }

  void set_ghost_field_pointer()
  {
    Qassert(field_gpu.n == 0 or field_gpu.p != NULL);
    const MemType target = field_gpu_get_mem_type(field_gpu.GPU);
    const Long n = (Long)field_gpu.n;
    const Long bytes = n * (Long)sizeof(M);
    if (field_gpu.is_copy and SelectedFieldT<M>::initialized and
        SelectedFieldT<M>::field.memory_view.is_slot_owned() and
        SelectedFieldT<M>::field.memory_view.get_storage_p() ==
            (void*)field_gpu.p) {
      // Base storage is already the transferred owned field_gpu buffer.
    } else if (field_gpu.is_copy) {
      // Legacy raw-external-pointer path (SelectedFieldG::set_pointer): alias
      // the external buffer with an external MemoryView.
      M* const srcp = field_gpu.p;
      SelectedFieldT<M>::field.init();
      SelectedFieldT<M>::initialized = false;
      SelectedFieldT<M>::field.memory_view = MemoryView::adopt_external(
          (void*)srcp, NULL, bytes, target, alignof(M));
      SelectedFieldT<M>::field.n = n;
      field_gpu.p = srcp;
    } else {
      // Owned field_gpu buffer: allocate owned Memory storage for the base
      // SelectedFieldT, copy the data across, then release the legacy buffer.
      void* const p = field_gpu.p;
      SelectedFieldT<M>::field.init();
      SelectedFieldT<M>::initialized = false;
      SelectedFieldT<M>::field.memory_view = MemoryView::adopt_owned(
          p == NULL ? 0 : bytes, target, p == NULL ? 1 : alignof(M));
      SelectedFieldT<M>::field.n = p == NULL ? 0 : n;
      if (p != NULL) {
        void* const dst_p =
            SelectedFieldT<M>::field.memory_view.get_storage_p();
        Qassert(dst_p != NULL);
        MemoryView::sync_bank();
        copy_mem(dst_p, target, p, target, bytes);
      }
      if (not field_gpu.is_copy) {
        field_gpu.clear();
      }
      field_gpu.p = (M*)SelectedFieldT<M>::field.memory_view.get_storage_p();
      field_gpu.n = SelectedFieldT<M>::field.n;
    }
    field_gpu.is_copy = true;
    SelectedFieldT<M>::initialized = true;
    const Long Ve = SelectedFieldT<M>::n_elems;
    Qassert(Ve != 0 and field_gpu.n % Ve == 0);
    SelectedFieldT<M>::multiplicity = field_gpu.n / Ve;
  }

  // set the fields from qacc fields and qacc into is_copy
  void set_ghost_field(QMEM GPU, bool copy_data = false)
  {
    Qassert(SelectedFieldT<M>::field.get_mem_type() != MemType::Both);
    Qassert(SelectedFieldT<M>::field.size() != 0);
    const Long n = SelectedFieldT<M>::field.size();
    if (field_gpu.is_copy) {
      field_gpu.clear_copy();
    } else {
      field_gpu.clear();
    }
    field_gpu.resize(n, GPU);
    if (copy_data) {
      const MemType src_type = SelectedFieldT<M>::field.get_mem_type();
#ifdef QLAT_USE_ACC
      if (is_device_accessible(src_type)) {
        cpy_GPU(field_gpu.p,
                (M*)SelectedFieldT<M>::field.memory_view.data_acc(), n, GPU, 1);
      } else {
        cpy_GPU(field_gpu.p, (M*)SelectedFieldT<M>::field.memory_view.data(), n,
                GPU, 0);
      }
#else
      (void)src_type;
      cpy_GPU(field_gpu.p, (M*)SelectedFieldT<M>::field.memory_view.data(), n,
              GPU, 0);
#endif
    }
    set_ghost_field_pointer();
  }

  Long get_nsites() { return SelectedFieldT<M>::n_elems; }

  Long get_nelems()
  {
    return SelectedFieldT<M>::n_elems * SelectedFieldT<M>::multiplicity;
  }

  // resize all to zero
  // reset field to default not copy one
  void clear_copy()
  {
    if (SelectedFieldT<M>::initialized) {
      // Release the base FieldT's owned storage; field_gpu is only an alias.
      SelectedFieldT<M>::field.init();
      field_gpu.clear_copy();
      SelectedFieldT<M>::initialized = false;
      SelectedFieldT<M>::n_elems = 0;
      SelectedFieldT<M>::multiplicity = 0;
    }
  }

  void init()
  {
    clear_copy();
    SelectedFieldT<M>::init();
    set_ghost_field_zero();
    mem_order = QLAT_DEFAULT;
  }

  void init(const Geometry& geo_, const Long n_elems_, const Int multiplicity_,
            QMEM GPU = QMGPU, QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    Qassert(SelectedFieldT<M>::field.get_mem_type() != MemType::Both);
    clear_copy();
    SelectedFieldT<M>::init(geo_, n_elems_, multiplicity_);
    set_ghost_field(GPU);
    mem_order = mem_order_;
  }

  void init(const FieldSelection& fsel, const Int multiplicity_,
            QMEM GPU = QMGPU, QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    Qassert(SelectedFieldT<M>::field.get_mem_type() != MemType::Both);
    clear_copy();
    SelectedFieldT<M>::init(fsel, multiplicity_);
    set_ghost_field(GPU);
    mem_order = mem_order_;
  }

  // initialize only not initilized, could change parameters compare to initial
  // ones
  void init_zero(const Geometry& geo_, const Long n_elems_,
                 const Int multiplicity_, QMEM GPU = QMGPU,
                 QMEM_ORDER mem_order_ = QLAT_DEFAULT)
  {
    bool need_init = false;
    if (SelectedFieldT<M>::initialized) {
      Qassert(field_gpu.GPU == GPU);
      if (SelectedFieldT<M>::geo() != geo_ or
          SelectedFieldT<M>::n_elems != n_elems_ or
          SelectedFieldT<M>::multiplicity != multiplicity_ or
          field_gpu.GPU != GPU or mem_order_ != mem_order) {
        need_init = true;
      } else {
        // check parameters
        SelectedFieldT<M>::init_zero(geo_, n_elems_, multiplicity_, mem_order_);
      }
    } else {
      need_init = true;
    }
    if (need_init) {
      init(geo_, n_elems_, multiplicity_, QMGPU, mem_order_);
    }
  }

  void init_zero(const FieldSelection& fsel, const Int multiplicity_,
                 QMEM GPU = QMGPU)
  {
    if (SelectedFieldT<M>::initialized) {
      SelectedFieldT<M>::init_zero(fsel, multiplicity_);
      Qassert(field_gpu.GPU == GPU);
    } else {
      init(fsel, multiplicity_, QMGPU);
    }
  }

  // construct from vector_gpu
  void set_pointer(M* srcp, const Long n_elems_, const Int multiplicity_,
                   const Geometry& geo_, const QMEM GPU = QMGPU,
                   const QMEM_ORDER order_ = QLAT_DEFAULT)
  {
    TIMER("SelectedFieldG set_pointer");
    Qassert(SelectedFieldT<M>::field.get_mem_type() != MemType::Both);
    // clear current field
    const Long Nd = n_elems_ * multiplicity_;
    clear_copy();
    set_geo_box(SelectedFieldT<M>::geo, geo_, MemType::Both);
    SelectedFieldT<M>::n_elems = n_elems_;
    field_gpu.p = srcp;
    field_gpu.n = Nd;
    field_gpu.GPU = GPU;
    field_gpu.is_copy = true;
    mem_order = order_;
    set_ghost_field_pointer();
  }

  // construct from vector_gpu
  void set_pointer(const vector_gpu<M>& src, const Long n_elems_,
                   const Geometry& geo_, const QMEM_ORDER order_ = QLAT_DEFAULT)
  {
    Qassert(src.n % n_elems_ == 0);
    const Long multiplicity_ = src.n / n_elems_;
    set_pointer(src.p, n_elems_, multiplicity_, geo_, get_type_mem(src.GPU),
                order_);
  }

  void set_zero() { field_gpu.set_zero(); }
  void set_mem_type(const MemType mem_type) const
  {
    Qassert(mem_type != MemType::Both);
    SelectedFieldT<M>::set_mem_type(mem_type);
    SelectedFieldG<M>* self = const_cast<SelectedFieldG<M>*>(this);
    if (self->SelectedFieldT<M>::initialized and self->field_gpu.p != NULL) {
      self->field_gpu.p =
          (M*)self->SelectedFieldT<M>::field.memory_view.get_storage_p();
      self->field_gpu.n = (size_t)self->SelectedFieldT<M>::field.size();
      const MemType eff = get_eff_mem_type(mem_type);
      self->field_gpu.GPU =
          eff == MemType::Acc ? 1 : (eff == MemType::Uvm ? -1 : 0);
      self->field_gpu.is_copy = true;
    }
  }
  SelectedFieldG<M>& operator=(SelectedFieldG<M>&& sf)
  // Same view-safe move contract as FieldG: SelectedFieldT::operator=
  // preflights the base payload, selection and geometry; field_gpu is moved
  // as alias metadata so no deep copy or termination occurs.
  {
    if (this == &sf) {
      return *this;
    }
    static_cast<SelectedFieldT<M>&>(*this) =
        std::move(static_cast<SelectedFieldT<M>&>(sf));
    field_gpu.clear_copy();
    field_gpu.p = sf.field_gpu.p;
    field_gpu.n = sf.field_gpu.n;
    field_gpu.GPU = sf.field_gpu.GPU;
    field_gpu.is_copy = true;
    sf.field_gpu.p = NULL;
    sf.field_gpu.n = 0;
    sf.field_gpu.is_copy = true;
    mem_order = sf.mem_order;
    return *this;
  }
  //
};

template <typename M>
qacc Vector<M> get_data(const FieldG<M>& f)
{
  Qassert(f.get_mem_type() != MemType::Both);
  return get_data(static_cast<const FieldT<M>&>(f));
}

template <typename M>
qacc ConstVector<M> get_data_const(const FieldG<M>& f)
{
  Qassert(f.get_mem_type() != MemType::Both);
  return get_data_const(static_cast<const FieldT<M>&>(f));
}

template <typename M>
qacc Vector<M> get_data(const SelectedFieldG<M>& f)
{
  Qassert(f.get_mem_type() != MemType::Both);
  return get_data(static_cast<const SelectedFieldT<M>&>(f));
}

template <typename M>
qacc ConstVector<M> get_data_const(const SelectedFieldG<M>& f)
{
  Qassert(f.get_mem_type() != MemType::Both);
  return get_data_const(static_cast<const SelectedFieldT<M>&>(f));
}

template <typename M>
inline void set_zero(FieldG<M>& f)
{
  f.set_zero();
}

template <typename M>
inline void set_zero(SelectedFieldG<M>& f)
{
  f.set_zero();
}

template <typename M>
inline QMEM_ORDER get_mem_order(FieldG<M>& f)
{
  return f.mem_order;
}

template <typename M>
inline QMEM_ORDER get_mem_order(SelectedFieldG<M>& f)
{
  return f.mem_order;
}

template <typename M>
inline QMEM_ORDER get_mem_order(FieldT<M>& f)
{
  Qassert(f.initialized);
  return QLAT_DEFAULT;
}

template <typename M>
inline void set_field(FieldT<M>& res, M* src, const Long n, const Geometry& geo,
                      const MemType& type = MemType::Acc,
                      const MemOrder& order = MemOrder::TZYXM)
{
  Qassert(type != MemType::Both);
  if (res.initialized) {
    res.init();
  }
  res.initialized = true;
  set_geo_box(res.geo, geo, MemType::Both);
  const Long Nd = geo.local_volume_expanded();
  Qassert(Nd != 0 and n % Nd == 0);
  const Long inner = n / Nd;
  //
  res.multiplicity = inner;
  res.mem_order = order;
  //
  // Alias the caller's external buffer through an external MemoryView.
  Qassert(src != NULL or n == 0);
  res.field.memory_view = MemoryView::adopt_external(
      (void*)src, NULL, n * (Long)sizeof(M), type, alignof(M));
  res.field.n = n;
}

}  // namespace qlat

#endif
