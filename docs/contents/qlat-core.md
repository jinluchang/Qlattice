:orphan:

# Qlat Core

[TOC]

## Structure

```c++
const int DIMN = 4;
struct Coordinate : public array<int, DIMN> {};
```

### GeometryNode

```c++
struct GeometryNode {
  bool initialized;
  int num_node;
  int id_node;
  Coordinate size_node;
  Coordinate coor_node;
};
```

### Geometry

```c++
struct Geometry {
  bool initialized;
  GeometryNode geon;
  int eo;  // 0:full; 1:odd; 2:even
  int multiplicity;
  Coordinate node_site;
  Coordinate expansion_left;
  Coordinate expansion_right;
  Coordinate node_site_expanded;
};
```

Geometry is registered in `qlat/qlat/include/qlat/core.h`, immediately after the
class and before the Field family, as `IsBasicDataType<Geometry>` (mirroring
`IsBasicDataType<RngState>` in qlat-utils `types.h`); there is no direct
`IsDataValueType<Geometry>` specialization, and `IsDataValueType<Geometry>`
derives `true` automatically.

```c++
template <>
struct IsBasicDataType<Geometry> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  using ElementaryType = Char;
  static const std::string get_type_name() { return "Geometry"; }
};
```

### Data containers

`Handle`, `ConstHandle`, `Vector`, `ConstVector`, `Array`, `ConstArray`, qlat
`vector` and `box` are public constrained derived classes over the unguarded
generic bases `HandleGeneric`, `ConstHandleGeneric`, `VectorGeneric`,
`ConstVectorGeneric`, `ArrayGeneric`, `ConstArrayGeneric`, `vectorGeneric`
and `boxGeneric`. Their class heads use
`QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a defaulted bool (third
parameter after `N` for `Array`/`ConstArray`), inherit constructors with
`using Base::Base`, default their special members, and provide one-way
non-const to const conversions. `ConstVector`/`ConstArray` are
forward-declared with `QLAT_ENABLE_IF` and defined with
`QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B`; `Vector::as_const()`
returns `ConstVector`, `Array::as_const()` returns the new `ConstArray`, and
`ConstVector`/`ConstArray` `as_const()` return themselves; `ConstHandle(const
Handle<M>&)`, `ConstVector(const Vector<M>&)` and `ConstArray(const
Array<M, N>&)` are one-way, with no reverse conversion. `Vector`/`ConstVector`
are 16-byte views; `Array` is also constructible from/assignable from
`Vector<M>` (requiring `N == vec.size()`). `Array`/`ConstArray` are
pointer-sized fixed-`N` views, and
`ArrayGeneric` is access-only (constructors, `operator[]`, `data`, `size`,
`data_size`, `as_const`, view assignment; no arithmetic, storage, resize,
variable-length behavior or `get_data`). `IsDataVectorType` has 10
specializations: 8 in `utils.h` (`Vector`, `std::vector`, `Array`,
`ConstVector`, `ConstArray`, `Handle`, `ConstHandle`, `std::string`) and 2 in
`vector.h` (`vector`, `box`); `IsGetDataType` derives true for `ConstVector`
and `ConstArray`, but no new `get_data`/`get_data_const` overloads were added.
Defaulted bool parameters change mangled names (`Vector<M, true>`,
`ConstArray<M, N, true>`, etc.), requiring a full qlat/Cython/dependent-example
rebuild; the `Handle`/`Vector`/`Array` view layouts are unchanged, while the
owning `vector`/`box` embed `vectorGeneric`/`boxGeneric` (task-260/task-262):
`vectorGeneric` contains `MemoryView memory_view` and `Long n` (CPU-only 24
bytes: `memory_view` 0, `n` 16; CUDA/HIP 32 bytes: `memory_view` 0, `n` 24)
and `boxGeneric` contains `MemoryView memory_view` (CPU-only 16 bytes,
CUDA/HIP 24 bytes; `memory_view` 0), with no inline `Memory`, an ABI change.
`handle.h` includes `type-traits.h` and needs
`IsDataValueType<M>` specializations visible before public wrappers are
instantiated: include `types.h` (or a header that includes it) first; generic
bases remain usable without data traits. All 33 `box<Geometry>` uses remain on
public `box`; the 16 concrete non-data boxes use `boxGeneric`.

### Memory header and include graph


The installed public memory header is
`qlat-utils/qlat_utils/include/qlat-utils/memory.h` (191 lines, listed in
`qlat-utils/qlat_utils/include/qlat-utils/meson.build`). It includes `config.h`, `env.h`, `qacc.h`, `qassert.h`, `timer.h`, `<cstddef>` and, at the end, `<qlat-utils/memory-device.h>` (the installed internal `memory-device.h`, 146 lines, is listed next to `memory.h` in `qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and holds the `qacc`/device inline definitions, so both include orders are self-contained and no non-installed header is included by an installed header); the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp` and is no longer in `memory.h`; it does **not** include `vector.h`, `handle.h`,
`utils.h`, `qacc-func.h`, `cache.h` or STL containers. It declares
`clear_mem_cache`/`clear_all_caches`, `get_alignment`, the MemType helpers
`get_mem_type_comm_use_acc`, `is_same_mem_type`, `is_both_dual_mem_type`,
`get_storage_mem_type`, `get_eff_mem_type`, `is_host_accessible`,
`is_device_accessible`, `get_comm_mem_type`, `is_same_comm_mem_type`,
both `alloc_mem` and both `free_mem` overloads,
`copy_mem`, `set_mem`, `MemoryView`, `get_copy_exec_mem_type(dst, src)`,
`sync_after_write(MemoryView&, exec)` and `displayln_malloc_stats`. The
non-installed `qlat-utils/qlat_utils/lib/memory-internal.h` owns `Memory`,
`MemoryStats`/`get_mem_stats`, `MemCache`/`mk_mem_cache_vec`/`get_mem_cache`,
`alloc_mem_alloc`/`free_mem_free`, the tuning/stat helpers
(`get_mem_chunk_size`, `get_chunked_mem_size`, `get_mem_cache_max_size`,
`get_alloc_mem_max_size`, `get_effective_alignment`, `get_mem_stats`), which
are declared `API` in `memory-internal.h` and defined out-of-line in
`lib/vector.cpp` (`get_mem_chunk_size`, `get_mem_cache_max_size` and
`get_mem_cache` reject dual Both via `qassert(not is_both_dual_mem_type)` and
map CPU-only Both through `get_storage_mem_type`; `get_effective_alignment`
rejects Both through `get_alignment`; `get_alloc_mem_max_size`/`get_mem_stats`
take no `MemType`), `MemoryViewMap`/`get_memory_view_map`,
the host memory bank and the internal `memory_view_*` lifecycle helpers. `lib/vector.cpp` and `lib/cache.cpp` include
`memory-internal.h`; `lib/vector.cpp` defines the out-of-line bank, map and
`MemoryView` host methods, and also includes `qacc-func.h` for
`qacc_ErrCheck` in CUDA builds. `vector.h` includes `memory.h` and retains
`vectorGeneric`/`vector`/`boxGeneric`/`box` using only public `MemoryView`
methods; the former `get_memory()` methods are removed, and installed headers
and qlat code no longer use `Memory`/bank/map directly. `qacc-func.h` and
`cache.h` include `memory.h`; `cache.h` no longer includes `vector.h`, so
include `vector.h` explicitly for `vector`/`box` after `cache.h`. Include
`memory.h` directly for the public memory API; existing `vector.h` includes
still see it transitively. Cython's `everything.pxd` no longer declares the
`Memory` cppclass and keeps only the `memory.h` extern block with
`displayln_malloc_stats`, `clear_mem_cache` and `clear_all_caches`; the
`vector.h` block keeps the minimal `vector`/`box` declarations and the
`cache.h` block keeps `get_all_caches_info`.

The installed `memory.h` and the installed internal `memory-device.h` (191 and
146 lines) split declarations from device definitions. `memory.h` keeps the
`MemoryView` layout fields and all public declarations and includes
`<qlat-utils/memory-device.h>` at the end; `memory-device.h` includes
`<qlat-utils/memory.h>`, holds the `qacc`/device definitions and the public
`memory_view_find_bank_slot` declaration, so both include orders are
self-contained and no non-installed header is included by an installed header.
The guarded `<malloc.h>` moved with `displayln_malloc_stats` to
`lib/cache.cpp`. The allowlisted `qacc` items are declared in `memory.h` and
defined inline in `memory-device.h`: `qacc bool is_both_dual_mem_type`,
`qacc MemType get_storage_mem_type`, and `MemoryView`'s `qacc` `data()`,
`data_acc()`, `get_p_acc()` and `null()`. Device-pass special members are
`qacc` declarations under `#ifdef QLAT_IN_ACC` in `memory.h` and raw/no-map
`qacc` definitions in `memory-device.h`; host special members and `clear()`
are `API` declarations in `memory.h` defined out-of-line in `lib/vector.cpp`
under `#ifndef QLAT_IN_ACC`. `is_host_accessible(MemType)` and
`is_device_accessible(MemType)` are out-of-line `API` helpers in
`lib/vector.cpp` (`is_host_accessible` is true for dual `Both` or any
effective type other than `Acc`, i.e. `Cpu`, `Uvm`, `Comm` and CPU-only
`Both`, plus `CommAcc` only when `q_mem_type_comm_use_acc` is `false`;
`is_device_accessible` is false in CPU-only builds and, on CUDA/HIP, true
for dual `Both` or effective `Acc`/`Uvm`, i.e. `Acc`, `Uvm` and `CommAcc`
by default). Neither installed memory
header has inline
function definitions or `API inline`; the public-surface guard enforces this,
requires the device definitions, and checks the allowlisted `qacc` markers and
the new external-memory tokens. Other non-template functions are out-of-line
`API` declarations: `get_alignment`, `get_mem_type_comm_use_acc`,
`is_same_mem_type`, `get_eff_mem_type`, `is_host_accessible`,
`is_device_accessible`, `get_comm_mem_type`, `is_same_comm_mem_type`,
`get_copy_exec_mem_type(MemType, MemType)` and
`sync_after_write(MemoryView&, MemType)` are defined in `lib/vector.cpp`;
`displayln_malloc_stats` in `lib/cache.cpp`; `clear_mem_cache`/
`clear_all_caches`, `alloc_mem`/`free_mem`/`copy_mem`/`set_mem` and the
`MemoryView` host/bank/adopt methods are also out-of-line.

`struct API MemoryView` remains installed in `memory.h` with exactly public
`Long memory_index = -1`, `void* p = NULL`, and `void* p_acc = NULL` only under
`#ifdef QLAT_USE_ACC` (16 bytes CPU-only, 24 bytes CUDA/HIP); it has no
`mem_type`, `size`, `n`, refcount or map node, is standard-layout and is not
trivially copyable. Its bank-facing public declarations are `get_slot_mem_type`,
`set_mem_type`, `set_slot_mem_type` (compatibility alias), `get_slot_size`,
`get_slot_ref_count`, `get_view_count`, `acquire_view`, `release_view`,
`assert_no_host_views(operation)`, `check_set_mem_type(mem_type)`,
`is_slot_owned`, `is_slot_external`, `is_slot_empty`,
`can_write_slot`, `get_storage_p`, `get_storage_p_acc`, `sync_to_acc`,
`sync_to_cpu`, `clear_owned_storage`, `check_consistency`, static `sync_bank`,
the host factory `adopt_owned(Long size, MemType, Long alignment=1)` (allocates
and owns a fresh slot through `Memory`'s owned constructor), the new
`adopt_external(p, p_acc, size, mem_type, alignment)`, and
`memory_view_find_bank_slot(p, size, mem_type, alignment)` (declared in
`memory-device.h`, defined in `lib/vector.cpp`). `MemoryView::set_mem_type` is
the sole public bank/type-change entry: it validates the live index,
registration and refcount-map size, waits for bank synchronization, calls the
private friend `Memory::set_mem_type` (storage-only, no index/map propagation),
refreshes `p`/`p_acc` for every registered `MemoryView` of the slot via
`memory_bank_refresh_views`, and revalidates the slot; `set_slot_mem_type`
forwards to it, and the old `memory_bank_set_mem_type` is removed.
`get_view_count()` returns the shared slot's host-view pin count (0 for a
slotless/unregistered handle); `acquire_view()` increments it (registering a
zero-size typed slot first for a slotless empty container); `release_view()`
decrements it (normal path non-throwing); `assert_no_host_views(operation)`
throws the tagged `BufferError`; `check_set_mem_type(target)` is the
non-mutating preflight that throws the same external-`RuntimeError`/
active-view `BufferError` that `set_mem_type` would.
`Memory::set_mem_type` rejects external memory with `qerr` including same-type
and zero-size calls, allows shared owned slots, preserves `ref_count`, relabels
zero-size or `is_same_mem_type` slots, and for a changed layout allocates/copies
a temporary `Memory` and swaps. A positive `Memory.view_count` blocks the
change with a tagged
`"BufferError: Memory::set_mem_type: cannot change memory type from ... to ...
while N host view(s) are active"` (external memory throws first; same-type is a
no-op). `adopt_external` validates size, positive
power-of-two alignment within `Int`, and non-NULL storage for nonempty data; it
creates an external `Memory` record with `ref_count=1`, marks
`is_external_memory=true`, maps the pointers and inserts the bank/index-map
slot; CPU-only builds assert `p_acc == NULL`. All remaining view-API names
(`adopt_borrowed`, `is_slot_borrowed`, `is_view`, `set_view*`) are removed.
`data()` uses `p` on the host and `get_p_acc()` on the device; `data_acc()`
calls `get_p_acc()` and asserts non-NULL (so errors in CPU-only builds);
`null()` checks `p == NULL and get_p_acc() == NULL`. Host out-of-line paths
read/write/swap `p_acc` directly under `#ifdef QLAT_USE_ACC`. The public
`memory_view_find_bank_slot(p, size, mem_type, alignment)` scans live bank
slots for the pointer, prefers a matching owned slot over external slots,
errors with a metadata-mismatch message when the pointer exists with different
size/mem_type/alignment, and errors when the pointer is absent; the old
`find_bank_slot` name is gone.

`struct API Memory` is internal to non-installed `lib/memory-internal.h`; its
public fields are, in order, `p`, conditional `p_acc`, `Long size`,
`mutable MemType mem_type`, `Int alignment = 1`, `bool is_external_memory =
false` and the public `Long view_count = 0`, then one private non-negative
`Long ref_count` at the end (the narrow private-member exception; friends
`MemoryView` and the four `memory_view_*` helpers). The added `view_count`
grows the record by 8 bytes: a recompiled probe against the final build-7
environments measures `Memory` 48 bytes CPU-only and 56 bytes CUDA/HIP with
`alignof(Memory) == 8` (and `MemoryView` 16/24, `vector<int>` 24/32, `box<int>`
16/24), see `tmp/integration/sizeof-probe/probe.cpp` run via `run-probe.sh`; it
is not part of the installed ABI. The default
constructor is an empty record (`ref_count=0`); the owned constructor
`Memory(Long size, MemType, Long alignment=1)` allocates and owns storage with
`ref_count=1` (dual Both allocates Cpu+Acc and frees the Cpu side if the Acc
allocation fails; zero size creates an owned zero-size typed slot without
allocating); the explicit-pointer constructor `Memory(void* p, void* p_acc,
Long size, MemType, Long alignment=1)` always wraps external storage
(`is_external_memory=true`, `ref_count=1`) and never allocates or frees. Copy
construction/assignment are deleted; move construction/assignment are
`noexcept`, transfer the record and reset the source; the destructor frees owned
storage; `swap`, `clear`, `reset` (alias of `clear`) and `clear_storage(target)`
are available (clear/reset release owned storage; `clear_storage` keeps a live
zero-size typed slot and preserves the refcount, never freeing external
storage). Public refcount mutators are `add_ref`/`increase_ref_count` and
`release_ref`/`decrease_ref_count`; public accessors are `get_ref_count()`,
`get_p()`, `get_p_acc()`, `get_size()`, `get_mem_type()`, `get_alignment()`,
`data_size()`, `is_owned()`, `is_external()`, `is_empty()`, `set_zero()`,
`copy_from()`, `sync_to_acc()`, `sync_to_cpu()` and `check_sync_range()`.
`is_owned()` is `ref_count > 0 and not is_external_memory`, `is_external()` is
`ref_count > 0 and is_external_memory`, and `is_empty()` is `ref_count == 0`.
On last release an owned slot frees raw storage (both sides for CUDA/HIP Both)
with `Memory::alignment`; an external slot clears the record without freeing;
`p`/`p_acc`/`size` clear and `alignment` resets to 1. Alignment remains owned
by each record. `alloc_mem`/`free_mem` are called only by `Memory` (and tests).
`Memory::set_mem_type` is a private storage-only friend of `MemoryView` (no
bank index/map propagation); external memory is rejected with `qerr` (including
same-type and zero-size calls), shared owned slots are allowed with the
refcount preserved, zero-size or `is_same_mem_type` slots just relabel, and a
changed layout allocates/copies a temporary `Memory` and swaps. `Memory` has no
`is_copy`, `size_of_dtype`, `n` or `memory_index`. `view_count` is shared by
every `MemoryView` handle of the slot, independent of `ref_count`,
moved/swapped with the record, reset on moved-from/unused slots, preserved by
`clear_storage` only when zero, and guarded on release/bank-slot reuse; a
positive `view_count` makes `Memory::set_mem_type` throw the tagged
`BufferError` above.

`vectorGeneric<M>` has `MemoryView memory_view; Long n = 0;`;
`boxGeneric<M>` has `MemoryView memory_view;` only; neither embeds `Memory`.
`get_memory_index()` returns `memory_view.memory_index`; host-only
`get_mem_type()` reads `MemoryView::get_slot_mem_type()`. Copy construction and
box-handle copies share/register the slot; moves transfer registration and
leave the source empty; default handles have no slot. Deep copy assignment and
assignment from `std::vector` require an empty or sole-owned destination,
allocate/copy a new slot and release the old one; `clear()`/`init()` and
`resize(0)` preserve the target type through a bank-backed zero-size typed
empty slot. `set_mem_type(target)` accepts shared owned slots in place and
rejects external slots; there is no detach path. For plain elements,
`vectorGeneric::set_mem_type` calls `MemoryView::set_mem_type`; for non-plain
elements it calls `relocate_non_plain_elements(target)`: copy-construct the old
elements into a temporary CPU-owned `MemoryView`, destroy the old elements,
change the shared slot through `MemoryView::set_mem_type` (the sole bank
entry), placement-copy-construct the target elements in the new storage, and
destroy the temporary; a copy/construction failure cleans up the temporary and
restores the old type/data in the same slot (refcount/index preserved), while a
failure during the restore path calls `std::terminate`. Non-plain
`vectorGeneric` storage is placement-constructed/destroyed; handle-bearing
containers are `Cpu`-only: only `Cpu`, `Comm` and legacy `Uvm` targets are
allowed; `Acc`/`CommAcc`/`Both` throw a tagged
`"ValueError: vector: non-plain element type is Cpu-only; MemType '<name>' is
not supported"` (the `box:` analogue for `boxGeneric`), and the old
`Acc`/`CommAcc` -> managed-`Uvm` fallback is removed (`is_plain_vector_element`
is trivially copyable + trivially destructible). `boxGeneric` has no
element-lifetime support for non-plain
`M`: it performs raw `copy_mem`/storage operations without construction or
destruction, so non-plain box use is unsupported and not lifetime-safe; use
`vectorGeneric` for non-plain elements. `resize`, `resize_zero` and deep copy
assignment assert through `can_write_memory()`. All `set_view*` methods are
removed (sharing is not a per-view flag); cheap byte-cast sharing is provided
by `qlat::vector_share_cast` in `qlat/qlat/include/qlat/core.h` for `as_type`
and selected-field projections, and `qswap`/`qswap_cast` swap `MemoryView`/`n`.
`swap_box_handles` preserves geometry copy-on-write. `Field::operator=` uses
`get_copy_exec_mem_type(dst, src)` and `sync_after_write(MemoryView&,
exec_mem_type)`. `set_field_from_pointer` has no `is_copy` parameter: it shares
an existing bank slot found by `memory_view_find_bank_slot` (prefers owned over
external; metadata-mismatch or not-present errors), rejects Both, and installs
fresh owned geometry. For owned `field_gpu` storage, `FieldG`/`SelectedFieldG`
allocate a new owned `MemoryView` with `adopt_owned(size, target, alignof(M))`,
copy the legacy `field_gpu` data into it (after `MemoryView::sync_bank()` and
`copy_mem`), release the legacy `vector_gpu` buffer through its original path,
and make `field_gpu` a non-owning alias (`is_copy=true`) of the base storage;
raw-pointer/`vector_gpu` overload paths alias external storage with
`adopt_external` (preserving in-place writeback). External aliases never keep
the source allocation alive; `clear_copy` releases the base record and clears
the external handle without freeing the external buffer.

The internal host memory bank `get_memory_bank()` returns
`std::vector<Memory>&` and is defined out-of-line in
`qlat-utils/qlat_utils/lib/vector.cpp`; allocation alignment is owned by each
internal `Memory` record, not by a side list. The internal
`get_memory_bank_empty_slot_index_list()` is a LIFO reusable-index list;
`get_memory(index)`/`get_memory_const(index)` assert the range;
`memory_bank_acquire_slot()` pops the LIFO list or appends one bank entry,
resetting it to empty/default memtype/alignment 1;
`memory_bank_push_empty_slot()` clears the record, resets alignment 1 and
pushes the index without freeing raw memory;
`MemoryView::set_mem_type` (not the removed `memory_bank_set_mem_type`) waits,
updates a live slot's label through the private `Memory::set_mem_type`,
refreshes all registered views and revalidates the slot; `memory_bank_sync()`
is wait-only
(`qacc_DeviceSynchronize`, ignores `qacc_ErrorUnloading`; CPU no-op);
`memory_bank_refresh_views(index)` recomputes access-side `p`/`p_acc` from the
bank record and propagates them to every registered view;
`memory_bank_clear_owned_storage(index, mem_type)` (sole-owned only; asserts
refcount 1) calls `Memory::clear_storage(mem_type)`: owned storage is released,
external storage is never freed, and the zero-size typed slot, refcount and map
entry are retained. The bank
never compacts or shrinks, slots are reused LIFO, and the bank/empty/map statics
are process-lived and not thread-safe (single host thread). Clients must not
mutate live slots or copy live `Memory` records.

The internal index map is `using MemoryViewMap =
std::map<Long, std::set<MemoryView*>>`; `get_memory_view_map()` returns the
DSO-local map read-only (host C++ only; no Cython/PXD). Entries exist iff a
live slot has at least one registered host view; for a live owned or external
slot with count N = internal `Memory::get_ref_count()` (equivalently
`MemoryView::get_slot_ref_count()`), the set contains exactly the N live host
views; empty slots and `memory_index == -1` views are not registered; device
copies are not host views. `MemoryView` copy registers and increments, move
transfers the node (source empty), assignment/swap update membership, and
`clear()`/the destructor unregister; on last release the map entry is removed,
owned storage is freed (or the external record cleared), the count becomes 0
and the index goes to the LIFO empty list. `MemoryView::data()` uses `p` on the
host and `get_p_acc()`/`p_acc` on the device; `data_acc()` calls `get_p_acc()`
and asserts it is non-NULL (so it errors in CPU-only builds); `null()` checks
`p == NULL and get_p_acc() == NULL`.
Access is strict: host `data()`/`operator[]`/box `get()`/`operator()` use `p`;
device/Acc use `p_acc`; a missing required pointer gives a tagged host assertion
error and device assert/abort, with no fallback to the other side and no
`MemType`/Both probe. Cpu/Comm have host `p` only; Acc/CommAcc have `p_acc` only
in CUDA/HIP builds (in CPU-only builds there is no `p_acc` member and
`get_p_acc()` is NULL); Uvm has both in CUDA builds and host `p` only in
CPU-only builds; Both has host `p` and Acc `p_acc` in CUDA builds, while
CPU-only Both is host-only so Acc access errors. Typed empty/default handles
have `size()==0` and `null() true`, and direct
`data()`/`data_acc()`/`operator[]`/box `get()`/`operator()` error; zero-element
`get_data*` returns an empty `Vector` without requiring a pointer, and box
`get_data*` returns empty when `null()`. `vector::data_size()` is local
`n*sizeof(M)`; box has no size accessor. `qacc_forNB`/`qacc_for` `[=]` closure
construction copies handle references on the host as ordinary registered views
(incrementing refcount) and destroys the host closure after launch/barrier;
device copies copy raw fields with no map/refcount work and a no-op destructor.
Device code reads only `MemoryView` fields, `p_acc` (CUDA/HIP) and local `n`,
never the bank/map or `mem_type`; there is no device mirror, no per-TU symbol
and no RDC. `qacc_forNB` launches directly; `qacc_for` keeps its
`qacc_barrier`. `qacc_forNB` is asynchronous: callers must not resize, clear,
reassign, move/release or change type of a slot whose `p` or `p_acc` a running
kernel captured until synchronized; last release and `set_mem_type` wait before
free/pointer change, while other mutations require caller sync. The default
qacc stream is assumed. User `MemType::Uvm` normal allocation still uses
managed storage (`qacc_MallocManaged`) and is unrelated to the removed bank
mirror. The `MemoryAcc`/mirror machinery is removed: `MemoryAcc`, the
`memory_bank_acc` mirror/shadow/dirty state, `get_memory_bank_acc`,
`get_memory_bank_acc_host`, `get_memory_bank_acc_capacity`,
`get_memory_bank_acc_size`, `memory_bank_acc_sync`, the per-TU
`memory_bank_acc`/host last-pointer cache, `sync_memory_bank_acc_for_qacc`,
`get_memory_acc` and `qacc_memory_*` no longer exist; the two-TU mirror test
files are removed.

### API markers and static-state out-of-line policy

`API` is the export marker for out-of-line declarations/definitions and
exported records. Installed headers must not define `API inline` functions or
`API static` function bodies with static state; the qlat-utils
`test_api_functions_with_static_state_are_out_of_line` guard and the qlat
`test_memtype_both_contract.py` guard both enforce this.

All 85 `API inline` declarations were removed: 77 in built headers became
`API` declarations with out-of-line definitions, while inline members without
static state lost `API` (non-state `Timer`/`ColorMatrixConstants` wrappers,
template `SpinMatrixConstantsT<T>`, `check_mem_type`/`display_mem_type`), and
the 8 CPS-only legacy ones (`cps-pio.h`/`cps-utils.h`: `dataWriteParNumber`,
`dataReadParNumber`, `getGeometryNode`, `getDataDirMu`, `defaultDirMode`,
`jobLock`, `gamma`, `sigma`) became plain inline. Non-API header functions with
static state became `API` declarations plus out-of-line definitions:
`gxxCalc`/`hxCalc`/`f1xxCalc`/`g0xxCalc` (compute-f) and `psiFromV`
(compute-int-seq) in `qlat/qlat/lib/compute.cpp`; `get_va_matrices` in
`lib/contract-field.cpp`; `get_log_idx`/`is_partially_quench_for_48I_and_64I`
in `lib/qlat-setup.cpp`; `get_result_path`/`get_project_root_rng_state` in
`lib/qlat-analysis.cpp`; and the vector_utils state/cache getters (expand
tags/buffers/plans, IO-vec, FFT plan/desc, shift-vec, smear gauge/plan, mcg
debug/signature) in `lib/vector_utils_state.cpp`. All five new files are in
`qlat/qlat/lib/meson.build`. `API` was added to the declarations of the existing out-of-line
stateful functions `mpi_alltoallv`/`mpi_bcast`/`mpi_allreduce`/
`allgatherv_byte_vec_mpi`, `prop_spatial_smear_no_comm` and
`QFileObjCFile::content`; internal static helpers became file-local or
out-of-line.

Blockers deliberately left unchanged: QUDA-only `utils_quda_inverter.h`,
`utils_clover_inverter.h`, `utils_staggered_multishift_mcg.h`,
`utils_staggered_simple.h`; CPS-only legacy `cps-pio.h`/`cps-utils.h`;
broken legacy `utils_mcg_reduction.h` (missing includes); templates/qacc/device
statics in `array.h` (`qacc` `operator[]` static fallback), `matrix.h`
(`SpinMatrixConstantsT<T>::get_instance_box`), `utils_vector_GPU.h`,
`utils_multi_shift_cg.h` and three `utils_field_expand.h` templates;
macro-expanded per-call-site statics in `TIMER*`, `SYNC_NODE` and `Qcheck`;
the legacy/unbuilt `qlat-analysis.h` itself; `old/` (not installed/built);
`qlat-grid`/`qlat-cps` (no API markers or static locals); and Cython/PXD (no
`API inline`).

## Memory types and MemType::Both

`MemType` is declared in `qlat-utils/qlat_utils/include/qlat-utils/qacc.h` with
the order `Cpu, Acc, Uvm, Both, Comm, CommAcc, SIZE` (the `enum struct` has
`Both` before `Comm`). `Both` is a container-only label whose storage and
execution policy depend on `QLAT_USE_ACC`. The internal `Memory` record stores
the copies, while the public `MemoryView` exposes them as `p` and conditional
`p_acc`. In CUDA/HIP builds (`QLAT_USE_ACC` defined) Both is dual Cpu+Acc
storage on owning `qlat::vector`/`box`: the internal `p` holds the Cpu copy and
`p_acc` the Acc copy, never `Uvm`; `get_eff_mem_type(Both)` is `Acc`;
`is_same_mem_type` treats Both as the same type only with Both; the internal
alignment/chunk-size/cache-size/`get_mem_cache`/`MemCache` queries reject Both;
`data_acc()`, `get_data_acc`/`get_data_acc_const` and `get_data_char_acc`
return the Acc copy; `sync_to_acc`/`sync_to_cpu` perform real copies; `set_zero`
zeroes both copies (and `set_zero(vector<M>&)` delegates directly to
`set_zero(vectorGeneric<M>&)`, without the old device-only char path). In CPU-only builds (`QLAT_USE_ACC` undefined), Both behaves
as Cpu: owning containers allocate one Cpu block in the internal `Memory`
record's `p` field (CPU-only has no `p_acc` field at all), never `Uvm`;
`get_eff_mem_type(Both)` is `Cpu`; `get_storage_mem_type(Both)` maps Both to
`Cpu` and `is_both_dual_mem_type` is false; `is_same_mem_type` treats Both like
Cpu, so Both matches Cpu/Acc/Uvm but not Comm/CommAcc; `get_alignment` rejects Both in all builds (`qassert(mem_type != MemType::Both)`), with no Both forwarding; the out-of-line helpers `get_mem_chunk_size`, `get_mem_cache_max_size`, `get_mem_cache` and `MemCache::init` (the tuning/mem-cache getters are declared `API` in `memory-internal.h`) reject dual Both (`qassert(not is_both_dual_mem_type)`) while CPU-only Both maps to Cpu through `get_storage_mem_type`, and allocation/cache
accounting uses the Cpu slot; the explicit Acc accessors
(`data_acc()`, `get_data_acc`/`get_data_acc_const` and `get_data_char_acc`)
require `p_acc`, which is absent in CPU-only builds (`get_p_acc()` is NULL), and
therefore assert/error instead of aliasing the host view; whole/range
`sync_to_acc`/`sync_to_cpu` validate their ranges and are no-ops; `set_zero`,
assignment, `resize`/`resize_zero`, clear/copy, `qswap`/`qswap_cast`, box paths
and Both<->Cpu/Acc conversions treat Both as Cpu. Both reuses the Cpu/Acc
alignment, chunk-size, cache-size and cache paths (for example
`q_alignment_cpu`/`q_alignment_acc` and `q_mem_cache_max_size_acc`). In both
modes, low-level qacc allocation/free/copy/set/memset and the internal `MemCache`
add/del/gc reject Both (container-only); `clear_mem_cache`/`mk_mem_cache_vec`
keep the Both slot inert. Ownership is the plain non-negative bank `ref_count`
together with `is_external_memory` (owned, external, or empty); an empty Both
container has `size() == 0`, `n == 0`, `p == NULL`, `p_acc == NULL`
in CUDA/HIP and a typed empty slot when its type is remembered; CPU-only has no
`p_acc` field. Raw `Vector`/`ConstVector`/`Handle`/`Array`/`M&` views reject
Both; cheap copies/`MemoryView` shares preserve the label; non-data
`M` Both is rejected.

### Layouts, ABI and Cython/PXD

Public layouts are unchanged: CPU-only `MemoryView` 16 bytes (`memory_index`
0, `p` 8; no `p_acc`), `vector` 24 bytes (`memory_view` 0, `n` 16), `box` 16
bytes (`memory_view` 0), and measured `FieldT<Char>` 56,
`SelectedFieldT<Char>` 64 and `FieldSelection` 168; CUDA/HIP `MemoryView` 24
bytes (`memory_index` 0, `p` 8, `p_acc` 16), `vector` 32 bytes (`memory_view`
0, `n` 24), `box` 24 bytes (`memory_view` 0), and measured `FieldT<Char>` 72,
`SelectedFieldT<Char>` 80 and `FieldSelection` 216. The internal `Memory`
record grew from 40/48 bytes to 48 bytes CPU-only and 56 bytes CUDA/HIP
(measured in build 7 with the public `Long view_count` added after
`bool is_external_memory`, followed by the private `ref_count`) with
`alignof(Memory) == 8`; it is not part of the installed ABI surface. The
task-260 ABI break from inline-`Memory` handles, task-253 `MemoryAcc`/handle
layouts and the task-260 unconditional-`p_acc` layouts (CPU-only `MemoryView`
24, `vector` 32, `box` 24 and Field/SelectedField/FieldSelection 72/80/216)
remains documented; the public-surface simplification itself does not change
the `MemoryView`/vector/box/Field layouts. Because move transfers and mutation
requires a sole owner, examples must release shared views before mutating
their source (e.g. `smear.cpp` clears views before `set_mem_type`).
`everything.pxd` no longer declares `Memory`; `vector[T]` exposes `Long n` plus
its methods (no `memory_index`), and `box[T]` exposes no fields (no
`memory_index`, `n` or size accessor). No bank, map or `MemoryView` internals
are declared to Cython; Cython code uses `data()`/`size()`/`get_memory_index()`
and never `.memory`. A source-wide audit of 83 `.pyx`/`.pxd` files (no `.pyx.in`/`.pxd.in` templates) finds zero `p_acc`, `memory_bank_alignment`, `memory_bank_`,
`memory_index`, `MemoryView` or `cppclass Memory`; the qlat-utils guard checks
all six tokens in its package, and the qlat guard checks `p_acc` in qlat.
`test_memtype_both.cpp` includes `memory.h` before `vector.h` and asserts the
public conditional layouts: CPU-only `MemoryView` 16, `vector` 24, `box` 16;
CUDA/HIP `MemoryView` 24, `vector` 32, `box` 24; it no longer asserts a
`Memory` layout. `MemoryView` offsets are `memory_index` 0, `p` 8 and (CUDA/HIP
only) `p_acc` 16; vector `memory_view` 0/`n` 16 or 24; box `memory_view` 0. It
asserts `has_p_acc<MemoryView>` false CPU-only/true CUDA/HIP, `MemoryView` has
no `mem_type`/`size`/`alignment`, is standard-layout and not trivially
copyable, and checks public `MemoryView`/vector/box lifecycle, external
adoption/bank-slot sharing, typed empty/clear, `p`/`p_acc` strict access,
`get_data` contracts, MemType conversions/Both, sync/mutations, qacc closures,
alloc alignment and the low-level public API (`get_alignment(MemType::Both)`
throws and non-Both alignments are positive). Its C++ sections are
`test_basic_lifecycle`, `test_external_memory`, `test_typed_empty_and_clear`,
`test_strict_access_and_null`, `test_get_data_contracts`,
`test_memtype_conversions_and_both`, `test_sync_and_mutations`,
`test_qacc_closures`, `test_alloc_alignment_and_low_level_api`,
`test_memory_type_change_ownership_rules` and
`test_non_plain_vector_shared_type_change`; the memory-policy migration adds
`test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views`.
`test_memtype_both.py` now has eight tests:
`test_api_functions_with_static_state_are_out_of_line`,
`test_cython_and_pxd_do_not_reference_p_acc`,
`test_memory_header_public_surface`, `test_memory_header_self_contained`,
`test_memory_device_header_self_contained` and
`test_memtype_both_cpp_contract`, plus
`test_constant_boxes_use_both_not_uvm` and
`test_cython_memtype_and_latdata_surface`; the public-surface test reads installed
`memory.h` and installed internal `memory-device.h`, requires `memory.h`'s
include of `memory-device.h` and declarations only, requires the device
definitions and `#ifdef QLAT_IN_ACC` special-member definitions in
`memory-device.h`, rejects internal tokens/forbidden includes and inline
definitions/`API inline` in both, and checks the allowlisted `qacc` markers;
the new API/static test scans installed qlat-utils headers, forbids `API
inline` and `API static` function bodies, requires `API` on `get_all_caches`,
and maps the moved static-state getters to out-of-line definitions; the
`memory.h` probe compiles a standalone translation unit and exercises the
moved accessors, while `test_memory_device_header_self_contained` compiles
`memory-device.h` alone and both include orders and calls the predicates/
accessors. With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). The old mirror/two-TU test files are gone. qlat's
`test_memtype_both_contract.py` has 6 tests (adding the API/static guard for
installed qlat headers and asserting `expand_tags`/`get_io_vec_cache` have no
inline `.cpp` definitions); `test_geometry_cow.py` has 11 tests (adding the
copy-without-data fresh-metadata check) and `test_lat_data.py` has 68 (adding
`TestCoordinateContainers`, `TestGenericFieldCythonGuards`,
`test_pselprop_default_multiplicity_advanced_setitem` and the
`TestGlbSumLatData.test_glb_sum_method_preserves_source` source-preservation
test). Final counts are qlat-utils **709** tests in 25 modules (Nix **709
passed, 3357 subtests**, cached derivation; direct **709/3368**) and qlat **278**
tests / 1071 subtests in 16 modules (Nix **278 passed, 1071 subtests**, 0
skipped; direct 278/1071); the counts in the historical paragraphs below remain
previous-build evidence.

### FieldT

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct FieldT {
  // Avoid copy constructor when possible
  // (it is likely not be what you think it is)
  bool initialized;
  box<Geometry> geo;
  vector<M> field;
  //
  FieldT() { init(); }
  FieldT(const FieldT&) = default;
  FieldT(FieldT&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_);
  // only initialize if uninitilized
  // if initialized already, then check for matching geo (including
  // multiplicity)
  // can have different geo expansion
  void init(const Geometry& geo_, const int multiplicity_);
  // only initialize if uninitilized
  // if initialized already, then check for matching geo (including
  // multiplicity)
  // can have different geo expansion
  void init(const FieldT& f);
  // initialize to be identical to f if uninitilized
  // otherwise use assignment operator
  //
  FieldT& operator=(const FieldT& f);
  FieldT& operator=(FieldT&&) noexcept = default;
  // skip if same object
  // otherwise:
  // 1. assert f is initialized
  // 2. init with geo_resize(f.geo())
  // 3. copy content
  //
  void set_geo(const Geometry& geo_new);
  // Replace the geometry metadata with a fresh owning Geometry; field data is
  // not resized and the new geometry must match the expanded/only-local
  // layout (see Geometry copy-on-write below).
  void set_geo_eo(const Int eo_new);
  //
  qacc M& get_elem(const long offset);
  qacc const M& get_elem(const long offset) const;
  //
  qacc M& get_elem(const Coordinate& x, const int m);
  qacc const M& get_elem(const Coordinate& x, const int m) const;
  //
  qacc M& get_elem(const Coordinate& x);
  qacc const M& get_elem(const Coordinate& x) const;
  //
  qacc Vector<M> get_elems(const Coordinate& x);
  qacc ConstVector<M> get_elems_const(const Coordinate& x) const;
  // Be cautious about the const property
  // 改不改靠自觉
  //
  qacc Vector<M> get_elems(const long index);
  // qassert(geo().is_only_local())
  qacc ConstVector<M> get_elems_const(const long index) const;
  // Be cautious about the const property
  // 改不改靠自觉
  // qassert(geo().is_only_local())
};
```

### FieldM

```c++
template <typename M, int multiplicity>
struct FieldM : FieldT<M> {
  using FieldT<M>::init;
  //
  FieldM<M, multiplicity>() { init(); }
  //
  void init(const Geometry& geo_)
  {
    FieldT<M>::init(geo_, multiplicity);
  }
  void init(const Geometry& geo_, const int multiplicity_)
  {
    qassert(multiplicity == multiplicity_);
    FieldT<M>::init(geo_, multiplicity);
  }
  void init(const FieldT<M>& f)
  {
    qassert(multiplicity == f.geo().multiplicity);
    FieldT<M>::init(f);
  }
};
```

### FieldSelection

```c++
struct FieldSelection {
  FieldM<int64_t, 1>
      f_rank;  // rank when the points being selected (-1 if not selected)
  //
  long n_per_tslice;  // num points per time slice (not enforced and should work
                      // properly if not true)
  double prob;        // (double)n_per_tslice / (double)spatial_vol
  //
  FieldM<long, 1>
      f_local_idx;  // idx of points on this node (-1 if not selected)
  long n_elems;     // num points of this node
  //
  vector<int64_t> ranks;  // rank of the selected points
  vector<long> indices;   // local indices of selected points
  //
  FieldSelection() { init(); }
  //
  void init();
};
```

### SelectedFieldT

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct SelectedFieldT {
  // Avoid copy constructor when possible
  // (it is likely not be what you think it is)
  //
  bool initialized;
  long n_elems;
  box<Geometry> geo;
  vector<M> field;  // field.size() == n_elems * multiplicity
  //
  SelectedFieldT() { init(); }
  SelectedFieldT(const SelectedFieldT&) = default;
  SelectedFieldT(SelectedFieldT&&) noexcept = default;
  SelectedFieldT& operator=(const SelectedFieldT&);  // fresh geometry box; copy data
  SelectedFieldT& operator=(SelectedFieldT&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_, const long n_elems_, const int multiplicity);
  void init(const FieldSelection& fsel, const int multiplicity);
  //
  void set_geo(const Geometry& geo_new);
  void set_geo_eo(const Int eo_new);
  //
  qacc M& get_elem(const long& idx);
  qacc const M& get_elem(const long& idx) const;
  //
  Vector<M> get_elems(const long idx);
  ConstVector<M> get_elems_const(const long idx) const;
  // Be cautious about the const property
  // 改不改靠自觉
};
```

`FieldT`, `SelectedFieldT`, and `SelectedPointsT` use the
`IsBasicFieldType<M>` class-head guards (23 public field elements: fourteen
matrices/vectors, `ComplexD`/`ComplexF`, `RealD`/`RealF`, `Long`, `Int`, `Char`,
`Coordinate`, `CoordinateD`). The `FieldT` and `SelectedFieldT` heads above and
the `SelectedPointsT` forward declaration use
`QLAT_ENABLE_IF(IsBasicFieldType<M>::value)`; the `SelectedPointsT` definition
uses `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)`. Exactly 15 out-of-line
member definitions (5 each for the three classes) use
`QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value) B` and `Class<M, B>` types;
in-class self references use the injected class names. No derived-template
guards are added: `FieldM` and the other derived templates keep their heads
and inherit the base guard, while Cython/pxd one-argument declarations are
unchanged. The defaulted second bool changes `FieldT`/`SelectedFieldT`/
`SelectedPointsT` arity (default uses mangle as `FieldT<M, true>`,
`SelectedFieldT<M, true>`, and `SelectedPointsT<M, true>`); their own data
members are unchanged, but their embedded owning `vector`/`box` contain
`MemoryView memory_view`, `Long n` (vector) and no inline `Memory`
(task-260/task-262: `vectorGeneric` 24 bytes CPU-only, 32 bytes CUDA/HIP;
`boxGeneric` 16 bytes CPU-only, 24 bytes CUDA/HIP), so
`FieldT`/`SelectedFieldT`/`SelectedPointsT`/`FieldSelection`/`PointsSelection`
layouts changed and a full qlat/Cython rebuild plus dependent C++ example
rebuild are required.

The bare C++ names `Field`, `SelectedField` and `SelectedPoints` are now
non-template **type-erased handles** (`FieldElemType = DataType` plus
`std::variant` over the 23 canonical typed classes). They provide default and
`(elem_type)`/`(geo, multiplicity, elem_type)` constructors (and the
`fsel`/`psel`/`n_points` forms for selections), `from_typed<M>` (shares the
typed payload), `as_typed<M>()` (throws `qerr` on wrong active type),
`is_initialized`/`get_multiplicity`/`get_geo`/`view()` (plus
`get_n_elems`/`get_fsel`, `get_n_points`/`get_points_dist_type`/`get_psel`
for selections), and the selection metadata share/clear helpers.
`DataType::None`/unsupported element tags throw the tagged
`std::invalid_argument` (`"ValueError: Field: ..."`). Copy construction is
cheap (shared data/selection metadata), copy assignment (`Field::operator=`)
is deep for data/selection storage, and move is cheap; `SelectedField`/
`SelectedPoints` selection metadata is embedded in the typed objects and
shared cheaply by C++ copy construction. Typed `FieldT`/`SelectedFieldT`/
`SelectedPointsT` keep cheap shared copies and deep copy assignment as
described above; Python `.copy(is_copying_data=False)` instead gives fresh
zeroed data and independent `fsel`/`psel` metadata, while `.copy(True)` deep
copies data.

### Geometry copy-on-write

`Field` and `SelectedField` store geometry in `box<Geometry> geo`. They do not
mutate a boxed `Geometry` through a shared, cached or viewing handle. `core.h`
provides:

```c++
inline void set_geo_box(box<Geometry>& geo_box, const Geometry& geo_new,
                        const MemType mem_type);
inline void ensure_geo_box_both(box<Geometry>& dst);
inline void copy_geo_box_both(box<Geometry>& dst, const box<Geometry>& src);
inline void swap_geo_boxes(box<Geometry>& geo_box1, box<Geometry>& geo_box2);
Geometry make_geo_from_psel(const PointsSelection& psel);
void set_geo_from_psel(box<Geometry>& geo_box, const PointsSelection& psel);
```

`set_geo_box` allocates a fresh owning `Geometry` and installs it with move
assignment; the old boxed Geometry is never written through. It keeps its
`MemType` parameter for API compatibility but ignores it and always installs
`MemType::Both`. `ensure_geo_box_both` converts a shared owned slot in place so
all handles observe `Both` and copies an external slot into a fresh `Both` box;
`copy_geo_box_both` shares a box handle then enforces `Both`; `swap_geo_boxes`
uses the view-safe `swap_box_handles` in qlat-utils `vector.h` and enforces
`Both` on both boxes (the swapped boxes keep their own storage and a moved-from
box is empty). `FieldT`/`SelectedFieldT` default construction, `init`/`init_zero`,
copy/move construction, copy/move assignment, generic `Field`/`SelectedField`
handles (forwarding to the typed containers), `FieldT::set_geo`/`set_geo_eo` and
`SelectedFieldT::set_geo`/`set_geo_eo` enforce matching geometry, expansion,
`only_local` and size invariants and install a fresh `Both` box (`set_geo_eo`
copies the Geometry, sets `eo`, and reinstalls it). Fresh-box paths also cover
`FieldT::init(const FieldT&)` (adopting a source payload label only for an
uninitialized target payload at `get_default_mem_type()`; geometry stays
`Both`), `FieldT::init(geo)`/`init_zero(geo)`, `SelectedFieldT::init(geo,...)`/
`init_zero`, `SelectedFieldT` copy assignment (copy metadata, install a fresh
`Both` geometry box or clear it for an uninitialized source, copy field data),
`SelectedFieldT::as_type`, `set_field_from_pointer`,
`SelectedFieldG::set_pointer`, `set_field`, inverter/`CommPlanKey` sites and the
geometry cache box helpers. `as_type` requires an initialized source and views
the source field data with a fresh `Both` geometry box. `FieldSelection`
rebuilds such as `set_field_selection` allocate independent `f_rank`/
`f_local_idx` geometry and data.

Geometry cache getters `get_geo_cache`, `get_geo_cache_resize`,
`get_geo_cache_local`, `get_geo_local` and their overloads return
`const Geometry&` owned by the cache. The box helpers
`get_geo_cache_resize`/`get_geo_cache_local` (renamed from the declared
`get_geo_resize`/`get_geo_local`) and `get_geo_cache(tot, box&)` install a
fresh `Both` Geometry into the supplied box without touching the cache; the
internal `Gbox_key` cache boxes are also `Both`. `make_geo_from_psel` is pure
and uses a CPU copy of the source `xgs`; `set_geo_from_psel(box<Geometry>&,
psel)` installs a fresh `Both` Geometry. `SelectedPoints` has no Geometry
member; its geometry interop is value-returning via these helpers and
`qswap_cast`.

`qswap_cast` between `Field`/`SelectedField` and `SelectedPoints` no longer
takes a `Geometry&` output argument. The box overload still swaps geometry
handles (`swap_geo_boxes`), and 2-arg and 3-arg (`const Geometry&` input)
overloads return the resulting Geometry without modifying the input. Cython's
`swap_sp_cast(self, SelectedPoints f1, Geometry geo=None)` returns the
resulting `Geometry`; the caller must rebind
(`geo = f.swap_sp_cast(sp, geo)`). The 10 `eo` writes in `dslash.cpp` use
`set_geo_eo`, so a shared input geometry is not mutated. Static guards in
`test_geometry_cow.py` reject active `.geo().<field> =` writes and direct
`.geo.set`/`.set_mem_type` calls and require const cache returns and the new
Cython signatures. `test_geometry_cow.cpp` exercises helper/cache/view
detachment, Field/SelectedField/FieldSelection, make/set_geo_from_psel,
value-returning qswap_cast, dslash shared-Geometry protection, owned/external
FieldG alias and in-place writeback, `set_field_from_pointer` external-bank
sharing, forced `Both` from `set_geo_box`, `Both` default boxes, the
geometry-box `Both` lifecycle across `FieldT`/`SelectedFieldT`/`FieldBoxT`/
generic handles/`FieldSelection`/caches/helpers, and payload/geometry
`set_mem_type` isolation. The module currently has 11 tests (adding
`test_no_field_selected_view_apis` and
`test_copy_without_data_allocates_fresh_metadata_preserving_objects`); the 2
static guards that inspect sibling qlat-utils/examples-py trees skip in the
qlat-only Nix source build, and direct full-tree runs have all 11 (the earlier
task-262 two-rank run reported 184 passed, 566 subtests per rank; the previous
task-262 memory-ownership Nix check was 184 passed, 2 skipped, 564 subtests;
final build 7 Nix check: 278 passed, 1071 subtests, 0 skipped).

Task-262 geometry handle reuse in `FieldBoxT` copy/move/assign/init and swap
and `FieldG::set_pointer` uses cheap `box<Geometry>` copies and
`swap_box_handles`; updates install fresh `Both` geometry boxes and the
copy/move/assign/init paths enforce `Both` on their geometry boxes. In
`field_shift_directT`'s local in-place branch (`shift_corrected == Coordinate()`
with the same field pointer), the temporary `buf` pre-sets its field data label
to `mem_comm` (`buf.field.set_mem_type(mem_comm)`) and installs a fresh `Both`
geometry with `set_geo_box(buf.geo, geo, MemType::Both)` (the helper always
installs `Both`) before deep-copying `fs[iv]`; this keeps the temporary
geometry host+device accessible for Acc/CommAcc (which has no host pointer) and
avoids the host `MemoryView::data()` qassert. `field_shift_local`'s read-only `FieldT<M> f0(fs)`
remains a shared copy, and the single-field `field_shift_direct` wrapper uses
shared `FieldT<M>(fr)`/`FieldT<M>(fs)` copies instead of the removed `set_view`
APIs. `vector_field_cast` shares owned bank storage via `vector_share_cast` for
element vectors and has a `std::vector<FieldT<M>>` overload using `as_type`;
`vector_to_acc` copies elements and then restores the source `mem_type` instead
of viewing. The C++ view API retains `as_selected_points()` and `as_type<N>()`
(with `vector_share_cast`), and no Python API name or signature changed.
`set_field_from_pointer` has no `is_copy`; `FieldG`/`SelectedFieldG`
raw-pointer/`vector_gpu` overload paths alias external memory via
`adopt_external`; for owned `field_gpu` storage they allocate fresh owned
`MemoryView` storage with `adopt_owned(size, target, alignof(M))`, set the base
`Field::n`, copy the legacy `field_gpu` data in, release the legacy `vector_gpu`
buffer through its original path, and leave `field_gpu` a non-owning alias with
`is_copy=true`; Python `copy(is_copying_data=...)` is unchanged.

### Memory policy: default Cpu, Uvm removal, Both and the Python memory API

- **Default `Cpu` in all builds.** `read_default_mem_type()` in
  `qlat-utils/qlat_utils/lib/qacc.cpp` reads `q_default_mem_type` with default
  `cpu` (previously `uvm`), accepts `cpu`, `acc`, `uvm`, `comm` and
  `comm_acc`, and rejects `both`
  (`q_default_mem_type=both is not supported; Both is explicit-only`).
  `vector`/`vectorGeneric`, `FieldT`/`SelectedFieldT`/`SelectedPointsT`
  payloads and `LatData` default to `Cpu` (`set_mem_type` on the handles
  changes only the payload); `box`/`boxGeneric` empty/value constructors keep
  `Both`; selection metadata (`PointsSelection::xgs` and the four
  `FieldSelection` members) defaults to `selection_metadata_mem_type()`
  (`Both` on CUDA/HIP, explicit `Cpu` on CPU-only builds).
- **`Uvm` selection removed outside `qlat/qlat/include/qlat/vector_utils`.**
  No production code outside that directory selects, allocates or returns
  `MemType::Uvm`; the remaining non-`vector_utils` mentions are legacy
  compatibility (`field-fft.cpp`'s `get_eff_mem_type(...) == Uvm` checks,
  `get_eff_mem_type`/`is_same_mem_type`/`read_mem_type`/`show` support and
  read-only legacy `Uvm` inputs). `Uvm` stays in the `MemType` enum and remains
  supported as a legacy/compatibility type (explicit env or API use, legacy
  inputs, and explicit `vector_utils` use).
- **`Both` is explicit-only and used carefully (2x memory on CUDA/HIP).** It is
  reserved for small host+device containers read on both sides: the constant
  matrix boxes (`SpinMatrixConstantsT`/`ColorMatrixConstants`), selection
  metadata (`selection_metadata_mem_type()`: `PointsSelection::xgs` and the
  four `FieldSelection` members are `Both` on CUDA/HIP and explicit `Cpu`
  on CPU-only builds), geometry tables (`geo_to_nv`'s `Nv`/`nv`/`mv`, host
  filled then `sync_to_acc` on CUDA, `Cpu` on CPU-only) and geometry boxes
  (always `Both`). Ordinary payloads default to `Cpu`; Python
  `Field`/`SelectedField`/`SelectedPoints` payload handles default to `Cpu`,
  while Python `PointsSelection`/`FieldSelection` metadata defaults to `Both`
  on CUDA/HIP (explicit `Cpu` on CPU-only builds).
- **Operation policy.** Cheap data movement (copy, assign, split/merge,
  shuffle, astype, reinterpret, IO/MPI, selection gather/scatter) preserves or
  adopts the operand/source `mem_type` (in-place destinations keep theirs;
  read-only inputs are unchanged); GPU-kernel compute (smear, flow, gauge
  fixing, FFT, HMC force/action, including the `ScalarAction` action,
  mass-estimate, force, field-evolution, prediction and polar-field kernels,
  contractions, propagators, field arithmetic) converts its operands in place
  to `Acc` and produces `Acc` outputs on CUDA/HIP (CPU-only builds stay `Cpu`);
  host-only compute (for example `unitarize`, host
  `dslash`/`free_mom_invert`, `QMAction` action/force loops, host contraction
  loops) preserves the container type and stages `Cpu` around the host math.
  `LatData` is host-only `Cpu` (construction, copy assignment, `cast`,
  save/load, MPI collectives and encoding stage legacy non-`Cpu` payloads to a
  `Cpu` copy). Concretely, cheap copy/astype/zero-like outputs preserve
  `Both`, explicit `Acc` (GPU builds only) and `Cpu`, while legacy
  `Uvm`/`Comm`/`CommAcc` sources fall back to `Cpu`
  (`normalize_cheap_output_mem_type` in `field-ops.cpp`); split output is
  `Acc` only for an explicit `Acc` source on GPU builds else `Cpu`, merge
  output is `Acc` only when all inputs are explicit `Acc` on GPU builds else
  `Cpu` (`field_detail::resolve_split_merge_output_mem_type`/
  `resolve_merge_output_mem_type`), and an explicit destination request wins
  except CPU-only builds normalize `Acc` to `Cpu`. The selected-shuffle auto
  destination (`resolve_shuffle_dest_mem_type` in `selected-shuffle.cpp`)
  honors an explicit `Cpu`/`Acc` request; otherwise it selects `Acc` only for
  uniform explicit-`Acc` non-empty sources and `Cpu` for uniform `Cpu`, mixed,
  empty or legacy (`Both`/`Uvm`/`Comm`) sources, never creating `Uvm`.
  `Both` eligibility is gated by `is_plain_vector_element` (trivially
  copyable and trivially destructible): non-plain
  `vectorGeneric`/`boxGeneric` accept only `Cpu`, `Comm` and legacy `Uvm` and
  reject `Acc`/`CommAcc`/`Both` with a tagged `ValueError`.
- **Helpers.** `memory.h` declares out-of-line
  `is_host_accessible(MemType)`/`is_device_accessible(MemType)`;
  `vector.h` adds the vector/box predicates and the host-side templates
  `ensure_acc`, `ensure_cpu`, `stage_acc_copy`, `stage_cpu_copy`,
  `HostReadView`, `with_host_write` and `get_device_ptr` (CPU-only builds treat
  `ensure_acc`/`ensure_cpu` as no-ops and never select an `Acc` label; a
  `Both` source is synced for host reads). qlat `field.h` adds the
  field-level `ensure_acc`, `ensure_cpu`, `init_for_compute` (fresh compute
  outputs allocate as `Acc` from the typed-empty slot), `HostFieldRead`
  (read-only host view: alias host-accessible or sync `Both`, else an owned
  `Cpu` copy) and `with_host_field` (host read-modify-write preserving the
  container type).
- **Host-view pins (`Memory.view_count`).** The internal `Memory` record gains
  a public `Long view_count = 0` (shared by every `MemoryView` handle of the
  slot, independent of `ref_count`; after `is_external_memory`, before the
  private `ref_count`). `memory.h` declares the out-of-line `MemoryView`
  methods `get_view_count()`, `acquire_view()`, `release_view()`,
  `assert_no_host_views(operation)` and `check_set_mem_type(mem_type)`; the
  count is moved/swapped with the record and blocks any relocating
  `Memory::set_mem_type` with the tagged `BufferError` message above (a
  same-type request is a no-op; external memory throws first). A slotless
  empty container registers a zero-size typed slot on first `acquire_view`.
  Replacement guards: C++ `FieldT`/`SelectedFieldT`/`SelectedField`/
  `SelectedPoints` assignment/move/init and selection share/replacement
  preflights (`assert_slot_releases_no_host_views` and its wrappers in
  `core.h`) throw only when the operation would release the **last** reference
  to a viewed slot (`get_slot_ref_count() <= n_releases`), so dropping a
  shared reference while another handle keeps the slot alive succeeds
  (`test_shared_viewed_selection_metadata_replacement_succeeds`); many Cython
  structural helpers (`_init_from_geo`, `_adopt_core`, `_load_*`,
  `_share_fsel_core`, `_share_psel_core`) check `get_view_count() > 0`
  unconditionally on the destination handle, and `LatData` mutators raise
  unconditionally while `view_count > 0` (no shared-reference relaxation).
  In-place writes under a view are allowed (same-size `PointsSelection`/field
  copies and writable `np.asarray` buffers).
- **Python memory-type API and host boundary.** `FieldCore`,
  `SelectedFieldCore`, `SelectedPointsCore`, `PointsSelectionCore` and
  `FieldSelectionCore` (inherited by all public field/selection handle
  classes) expose `set_mem_type(str)` (returns `None`), `get_mem_type()`
  (lowercase `show()` name) and the read-only `view_count` property;
  `LatData` keeps only `view_count`, and `Geometry`, `CommPlan`, the matrix
  classes and plan/metadata objects expose no memory-type API. The Cython
  parser `parse_mem_type_name` accepts `Cpu`/`Acc`/`Uvm`/`Both`/`Comm`/
  `CommAcc` and lowercase/underscore variants case-insensitively; non-`str`
  raises `TypeError` (`set_mem_type: mem_type must be a str, got ...`) and
  invalid names raise `ValueError` (`set_mem_type: invalid mem_type '...';
  expected one of Cpu, Acc, Uvm, Both, Comm, CommAcc`); `mem_type_to_name`
  maps back to `cpu`/`acc`/`uvm`/`both`/`comm`/`comm_acc`. A Python
  buffer/NumPy view first converts `Acc`/`Comm`/`CommAcc` to `Cpu`, keeps and
  syncs `Both`, then pins the C++ `Memory` slot for the buffer lifetime;
  relocating `set_mem_type` while `view_count > 0` raises `BufferError`.
  Pure-Python operations convert only the objects whose host memory they
  actually read/write (`qlat/qlat/field.py`/`field_selection.py` document the
  rule); direct C++-backed Cython calls follow the C++ policy. The parser
  helpers (`parse_mem_type_name`/`mem_type_to_name`) and the `MemType` enum
  are declared in `qlat-utils/qlat_utils/everything.pxd`.
- **Known residual limitations and caveats.** The legacy host-oriented
  `qlat/qlat/include/qlat/vector_utils/` helpers are excluded from the
  `Uvm`-selection removal, keep explicit internal `Uvm` staging, are not
  migrated to `Both`, and representative helpers reject `Both`; raw host-pointer
  extraction in `vector_utils`, MPI and QUDAs paths remains follow-up, and no
  HIP toolchain was available. External non-owned payloads
  (`MemoryView::adopt_external`, `set_field_from_pointer`, `FieldG`
  raw-pointer aliases, `set_ghost_field_pointer`) are non-owning aliases that
  do not keep the source allocation alive; `Memory::set_mem_type` refuses
  external memory (`RuntimeError: ... external memory cannot change memory
  type`, including same-type calls), so compute/helpers needing another memory
  type raise rather than stage a copy. Pre-existing latent bug in
  `qlat/qlat/include/qlat/qed.h` line 149: `set_stochastic_qed_field_mass`
  calls `set_mom_stochastic_qed_field_mass(f, geo, mass, rs)` without the
  required `multiplicity` argument (definition at lines 109-112 takes `f, geo,
  multiplicity, mass, rs`); the template is uninstantiated and untouched by
  the migration. The pre-existing `qlat/qlat_gpt.py` copy-plan cache
  (`mk_qlat_gpt_copy_plan`, lines 79-129) creates a temporary `Field f_qlat`
  and `buf = memoryview(f_qlat)` and stores the plan in the process-wide
  `cache_qlat_gpt_copy_plan` (line 120); the cached plan keeps that temporary
  field/buffer host-view pin alive for the cache lifetime (untouched by the
  migration). The full `--group tests` gate was run default-only for build 7;
  cudasupport was verified by its build, direct suites and 20 example runs, and
  five pre-existing lint items remain (listed under current evidence).

### Both propagation in Field and selections

`Field`, `SelectedField`, `SelectedPoints`, `FieldSelection` and
`PointsSelection` accept and preserve `MemType::Both` through their owning
`vector`/`box` members. Wrappers do not probe `MemType::Both` or branch on
dual storage: they call syncs unconditionally after modifications, and the
syncs are safe for every MemType (copies only for CUDA/HIP dual Both).
`FieldT`/`SelectedFieldT`/`SelectedPointsT` `set_mem_type` changes only their
payload (`field`/`points`); the generic handles forward to that payload, and
the embedded `box<Geometry>` is always `Both`. Field payloads follow
`get_default_mem_type()`, which now defaults to `Cpu` in all builds
(`q_default_mem_type` overridable with `cpu`/`acc`/`uvm`/`comm`/`comm_acc`,
rejecting `both`; an explicit `Uvm`/`Both` label is preserved).
`PointsSelection::set_mem_type` forwards to `xgs`; `FieldSelection::set_mem_type`
forwards to all four members (`f_rank`, `f_local_idx`, `ranks`, `indices`).
`box`/`boxGeneric` default to `MemType::Both` (empty and value constructors),
while `vector`/`vectorGeneric` keep `get_default_mem_type()`. The whole/range sync
rules below are safe for every MemType; copies happen only for CUDA/HIP dual
Both, and in CPU-only builds all of these syncs validate their ranges and are
no-ops:

In CUDA/HIP builds a default-`Both` box is dual Cpu+Acc; host writes through
its host view after construction update only the CPU copy until an explicit
sync, so initialize the host array before boxing (or use an explicit Acc box)
when a qacc kernel reads it. `prop_smear` fills `mom_factors_v` before
constructing its default-`Both` `mom_factors` box; the audit found no other
mutable host-written generic box (other `mom_factors` boxes use explicit Acc;
constant matrix boxes are explicit `Both`; geometry boxes use Both helpers).
`TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` guards
the standard-mode qacc path in CUDA/cudasupport.

- `Field`/`SelectedField`: `sync_to_acc(offset = 0, count = -1)` and
  `sync_to_cpu(...)` sync the field range and include the whole `geo` (the geo
  is not ranged) unconditionally through the owning containers' Memory syncs.
- `FieldSelection`: whole-object `sync_to_acc()`/`sync_to_cpu()` with no
  offset/count; it syncs each of its four members unconditionally through the
  Memory syncs (the members that are not dual Both are no-ops).
- `PointsSelection`: whole/range `sync_to_acc`/`sync_to_cpu` on `xgs`, plus
  `data_acc()`, `get_data_acc`/`get_data_acc_const`.
- `SelectedPoints`: whole/range sync on `points`, plus
  `get_data_acc`/`get_data_acc_const` and `get_elems_acc`/
  `get_elems_acc_const`.

The explicit Acc accessors are `get_data_acc`/`get_data_acc_const` and
`get_elems_acc`/`get_elems_acc_const` (`Field`, `SelectedField`,
`SelectedPoints` and the free helpers; `PointsSelection` has
`get_data_acc`/`get_data_acc_const` and `data_acc`), while
`get_data`/`get_elems` remain context-selected. `Field::init(const Field&)`
deep-copies into an uninitialized default target, adopting the source payload
label (including Both) only when the target payload is at
`get_default_mem_type()`; a target with an explicitly pre-set non-default
payload label keeps it, and the geometry box is always `Both`. `Field::operator=` computes
the execution side with `get_copy_exec_mem_type(f0.field, f.field)`, writes with `qmem_for`, and calls
`sync_after_write(f0.field, exec_mem_type)`. `set_field_from_pointer`
rejects Both; `set_geo_from_psel(box<Geometry>&, psel)` installs a fresh `Both`
geometry box and `make_geo_from_psel` reads through a host Cpu copy of `xgs`. Selection builders/updaters use `qmem_for` + `sync_after_write`:
`mk_grid_field_selection` builds a host Cpu `FieldRank` then assigns it into
the target and syncs; host loops sync before reads and after writes; query
functions call `sync_to_cpu` before host reads; `set_field_m` and
`push_back_slow` sync after writes; selection converters sync host/acc. A
static guard in `test_memtype_both_contract.py` asserts that `core.h`,
`selected-field.cpp` and `core.cpp` contain no `Both` probes or
`.field.mem_type`/`.geo.mem_type` accesses and use
`get_copy_exec_mem_type`/`sync_after_write`/`qmem_for`. In CPU-only builds the
labels, `set_mem_type` forwarding and Field init/operator= rules
above are unchanged, but explicit acc accessors
(`get_data_acc`/`get_data_acc_const`, `get_elems_acc`/`get_elems_acc_const` and
`PointsSelection::data_acc`) require `p_acc` (absent; `get_p_acc()` NULL) and
therefore error, while
every whole/range sync validates its ranges and is a no-op (including
`FieldSelection` whole-object sync and the Field/Selected geo sync); in CUDA/HIP
builds the acc accessors select the Acc copy and the
syncs perform copies.

`FieldG`/`SelectedFieldG` remain legacy single-sided wrappers. They inherit
`Field`/`SelectedField` and own a `vector_gpu<M> field_gpu`; for owned
`field_gpu` storage, `set_ghost_field_pointer` allocates fresh owned `MemoryView`
storage with `adopt_owned(size, target, alignof(M))`, sets the base `Field::n`,
copies the legacy `field_gpu` data in (after `MemoryView::sync_bank()` and
`copy_mem`), releases the legacy `vector_gpu` buffer through its original path,
and leaves `field_gpu` as a non-owning alias (`is_copy=true`); raw-pointer/
`vector_gpu` overload paths alias external storage with `adopt_external` and
preserve in-place writeback. There is no
second host copy or dual host+Acc state, and external aliases do not keep the
source allocation alive; `clear_copy` releases the base record and clears the
external handle without freeing the external buffer. They reject Both
sources/targets, `set_mem_type(Both)`, Base Both pointers/init and Both in
`get_data`/`get_data_const` in both CPU-only and CUDA/HIP builds; `vector_gpu`
rejects Both in `set_mem_type` and in `copy_from`/`copy_to` for `qlat::vector`;
`set_field` rejects Both; representative `vector_utils` helpers reject Both.
Full FieldG dual support would require the legacy ownership change.
`FieldG::set_ghost_field`/`SelectedFieldG::set_ghost_field` copy path
(`copy_data`) uses `data_acc()` under `QLAT_USE_ACC` and `data()` in CPU-only
builds (where `data_acc()` would error because there is no `p_acc` member).
`vector_utils`, MPI and QUDAs are not migrated to Both (MPI/QUDAs paths
extracting raw host pointers still need follow-up guards/migration),
`vector_to_acc` keeps its signature but now copies elements (then restores the
source `mem_type`) instead of using the removed view API, and no HIP toolchain was available; the default, CUDA and cudasupport variants were
built and tested for task-236, after the task-239 `memory.h` header split
(`vector.cpp` includes `qacc-func.h` for `qacc_ErrCheck` in CUDA builds), after
the task-242 `Memory` refactor, for task-245 Geometry copy-on-write, for
task-250 `Memory.size`/`vector.n`, for task-253 memory bank/refcount/CUDA
`memory_bank_acc`, for task-257 Acc-memory `memory_bank_acc` (no UVM mirror),
for task-260 `MemoryView`/index map (removing `MemoryAcc` and the mirror),
for task-262 conditional `MemoryView::p_acc`/CPU-only layouts and the FieldG
fallback, for the task-262 public-surface simplification, the task-262 memory.h inline-policy follow-up and the task-262 memory-device header split. Clang was not
run; cudasupport was built and its selected checks passed.
Current evidence is the final memory-policy build 7 (2026-12-24, run dir `tmp/integration/runs/20261224-190906`, HEAD `d29cc57434d2f1adc9d77ed660b806efbe89ba95`, source fingerprint `9d3f28cffcee6c0ef9798e978a7f472e1f144141df1fd8928da202cdb825b445`): the default and cudasupport Nix builds pass (exit 0, 351.5 s / 697.7 s), producing `/nix/store/7szx2b6n2kp6jrmlm7ygvhlbyaclzd3n-qlat-jhub-env` and `/nix/store/vcwawx12wh83c1lwgx1k108j0g5n5g24-qlat-jhub-env-cudasupport`; the qlat-utils Nix install check is a cached derivation reporting **709 passed, 3357 subtests** (`tmp/integration/runs/20261224-160643/build-*.log`, unchanged since that build), the qlat Nix install check reports **278 passed, 1071 subtests** in both environments (21.26 s default, 38.49 s cudasupport, 0 skipped), and the direct suites report qlat-utils **709 passed, 3368 subtests** (11.49 s / 38.24 s), qlat **278 passed, 1071 subtests** (24.69 s / 46.81 s), qlat-ref **444 passed, 423 subtests** (40.76 s / 41.15 s) and repo-tests **7 passed, 2 subtests** (9.87 s / 10.85 s), all with 0 skipped/0 xfailed. All 40 example runs pass (20 per environment: 18 examples-py including `cqlat-vec-props`, plus `smear-tests` and `fft-shuffle-tests` in C++; cudasupport `cqlat-vec-props` PASS 3.907 s), and no reference `.log`/`.log.json` was regenerated. The full `--group tests` gate was run for the default environment only (exit 0, 19:30:53 -> 19:35:06, 252.2 s, 11 builds covering examples-py, examples-py-gpt, examples-cpp, examples-cpp-grid, examples-py-cps, repo-tests and qlat-tests; evidence `tmp/integration/gate-tests-build7.log`); cudasupport was verified by its build, direct suites and 20 example runs rather than a full gate. `lint.py --check` flags only five pre-existing lint items (`examples-py-gpt/gpt-qlat-data-gen-demo.py` full-file diff; `qlat/qlat/include/qlat/selected-field.h`, `qlat/qlat/include/qlat/selected-points.h`, `qlat/qlat/lib/qed.cpp`, `qlat/qlat/lib/selected-points.cpp`); all other changed files are clean and `git diff --check` is clean. The tree has 146 changed non-tmp paths (including `AGENTS.md`, 16 `docs/` paths, 15 test files and 16 example paths; 5 untracked non-tmp test files).

Previous evidence for the CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both, `IsBasicFieldType<uint8_t>` removal and template-Cython removal pass was the template-Cython removal build: the final default build (`tmp/task-cython-template-default2.log`, exit 0, 11 builds, result `/nix/store/ckc8jci4j42yjmkg63i20qnmfa0nry96-qlat-jhub-env`) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.57 s; qlat-utils **693 passed, 3078 subtests** in 9.52 s from `tmp/task-cython-template-default1.log` (source/tests unchanged since; default2 reuses the qlat-utils store result). The template-Cython machinery is removed: `qlat/qlat/tempita.py` and `qlat-utils/qlat_utils/tempita.py` are deleted; the former `c.py` template is removed and `qlat/qlat/c.py` is now a plain checked-in loader installed directly by `qlat/qlat/meson.build` in `py_files` (no `custom_target`); there are no `.pyx.in`/`.pxd.in` templates or Tempita references left, and all Cython sources are plain `.pyx`/`.pxd`. The plain `c.py` keeps a load-bearing import order (`.mpi` before `.field_base`; `field_base -> mpi_utils -> mpi -> mpi_utils`) with `# ruff: noqa: I001`: Ruff sorting broke `pythonImportsCheck` in the intermediate build (`tmp/task-cython-template-default1.log`: `ImportError: cannot import name glb_sum`), while the final build's `pythonImportsCheck = ["qlat"]` verifies the import. Tests/guards are updated for plain `.pyx`/`.pxd` suffixes and the `lib/libqlat.so`/`lib/libqlat.dylib` built-tree marker (`_path_guard.py`, `test_path_guard.py`, `__init__.py`, `test_lat_data.py`, `test_memtype_both_contract.py`, qlat-utils `test_memtype_both.py`); `test_lat_data_compat.py` drops the `.pyx.in`/`.pxd.in` absence loop, `test_packaging.py` drops the tempita `BUILD_ONLY_MODULES` exclusion/test, and `examples-py/cqlat-fields.py` points at `c.py`. qlat-utils test count drops from 694 tests/3083 subtests to **693 tests/3078 subtests** (one tempita-only packaging test and template-only subtests removed); qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new tests/examples). Source-state final lint and diff checks are clean (`tmp/task-cython-template-lint-final.log`: `No changes needed.`; `tmp/task-cython-template-diffcheck-final.log`); no CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. The final default build's docs derivation ran before this docs-only template-reference update; the updated pages are docs-only changes. Test details: qlat-utils remains **22 modules, 693 tests / 3078 subtests** (existing `TestExtendedDataTypeClass` 2 tests, the DataView/DataType/LatData static guards, and the uint8_t raw-byte field-trait guard remain) and qlat remains **197 tests** (8 modules: `test_ref_parity.py` 46 including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`, `TestCoordinateContainers` 4, `TestGenericFieldCythonGuards` 2, `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py` 11, and `TestGlbSumLatData.test_glb_sum_method_preserves_source`); the C++ `examples-cpp/lat-data` probe still verifies shared copy construction and independent deep assignment. Previous evidence is historical: the `IsBasicFieldType<uint8_t>` removal / compressed-eigen Char build (`tmp/task-uint8-default5.log`, exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.58 s; qlat-utils cached from `tmp/task-uint8-default3.log` 694 passed/3083 subtests in 9.41 s; direct final-env `tmp/task-uint8-qlat-utils-final.log` 694 passed in 8.86 s; `CompressedEigenSystemData : FieldT<Char>`; probe `tmp/task-uint8-compressed-probe-run-final.log` CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`; the uint8_t trait/test-guard updates); the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `-cuda1.log`, `-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes, 2-rank `prop-smear`/`smear-api` passes and `TestSmearParity` pre/post-fix runs; the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with 2-rank `glb_sum`/`test_lat_data.py`/docs-lat_data passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14/38.02 s, qlat 193+2 skipped/584 in 7.75/22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (`tmp/build-current10.log`: qlat-utils 694/3083 in 9.81 s; qlat 192 passed, 2 skipped, 584 subtests in 7.72 s) and build20 evidence (`tmp/field-generic-build20.log`: qlat-utils 694 passed, 3083 subtests in 9.14 s; qlat 188 passed, 2 skipped, 572 subtests in 6.97 s; docs derivation failed on stale concrete-class autosummary) are historical.

The previous task-262 Memory ownership refactor and non-plain vector fix
default, CUDA and cudasupport Nix builds/install checks exit 0 (12/12/8
derivations in 4m18s/10m2s/10m4s; logs `tmp/memown-*-build*.log`). The
qlat-utils Nix install checks report **692 passed, 3061 subtests** (8.87 s
default, 38.85 s CUDA, 38.99 s cudasupport) and the qlat Nix install checks
report **184 passed, 2 skipped, 564 subtests** (7.07 s default, 21.62 s CUDA,
21.55 s cudasupport), the two skips being the sibling-tree static guards absent
from a qlat-only source build. The direct one-rank suites report qlat-utils
**692 passed** (11.92 s default, 33.85 s CUDA, 33.79 s cudasupport; no subtest
count in that direct environment) and qlat **186 passed** (9.41 s default,
20.36 s CUDA, 20.91 s cudasupport). The C++ `dist-io` and `selected-field`
examples pass in default, CUDA and cudasupport (exit 0;
`tmp/memown-examples-*`). The full two-rank suite was not rerun; the last
default two-rank check ran `tests/test_mpi.py` only and reported **32 passed per
rank** (0.35/0.34 s). The full `--group tests` gate was
not rerun for this refactor (**gate held**); `lint.py --check` and
`git diff --check` were not rerun for this docs-only pass. The previous
task-262 external-memory and remaining view-API cleanup default, CUDA and
cudasupport installs exit 0; its qlat-utils Nix checks reported **692 passed,
3061 subtests** (8.92/36.62/36.53 s), its qlat Nix checks **184 passed, 2
skipped, 564 subtests** (7.16/21.99/21.94 s), its direct qlat-utils suite
**692 passed, 3073 subtests** (8.71/8.57/8.57 s), its direct qlat suite **186
passed, 564 subtests** (7.84/7.87/7.88 s), and its gate **400.9 s** (all 14
builds).

The previous task-262 API/static-audit and MemoryView/view/geometry cleanup
default, CUDA and cudasupport installs exited 0 with qlat-utils **692 passed,
3061 subtests** (8.86 s default, 37.35 s CUDA, 37.38 s cudasupport), qlat **183
passed, 2 skipped, 564 subtests** (7.13 s default, 21.90 s CUDA, 22.00 s
cudasupport), direct one-rank qlat-utils **692 passed** (9.60/34.38/34.19 s)
and qlat **185 passed** (7.88/20.19/20.75 s; no subtest count in that direct
environment), and a **404.3 s** `--group tests` gate (all 14 builds).

The previous task-262 memory-device default, CUDA and cudasupport installs
reported qlat-utils **691 passed, 3061 subtests** (8.89 s default, 38.34 s CUDA,
37.13 s cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.07 s
default, 21.76 s CUDA, 21.80 s cudasupport); its direct one-rank suites reported
qlat-utils 691 passed, 3073 subtests (9.29 s default, 34.58 s CUDA, 35.65 s
cudasupport) and qlat 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA,
22.70 s cudasupport), the `result-py-local` jhub environment lacking
`pytest-subtests` only for earlier historical runs. Its selected example checks
were `selected-shuffle` with `--cudasupport` and C++ `vector-utils` with
`--cudasupport`; its full `--group tests` gate finished in 399.5 s (all 14
builds).

The historical task-262 memory.h inline-policy default, CUDA and cudasupport
installs reported qlat-utils 690 passed, 3050 subtests (7.78 s default, 31.33 s
CUDA, 31.43 s cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.12 s
default, 22.67 s CUDA, 22.77 s cudasupport); its direct one-rank suite was not
rerun (the earlier task-262 public-surface direct default run reported
qlat-utils 690 passed in 7.36 s and qlat 184 passed in 7.74 s; the
`result-py-local` jhub environment lacks `pytest-subtests`, so direct runs
report no subtest count), its selected checks were `selected-shuffle` with
`--cuda` and C++ `selected-field` with `--cudasupport`, and its `--group tests`
gate finished in 254.3 s (all 10 builds).
Earlier task-262 public-surface default/CUDA/cudasupport installs reported
qlat-utils 690 passed, 3050 subtests (7.71 s default, 31.51 s CUDA, 31.43 s
cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.14 s default,
22.33 s CUDA, 22.39 s cudasupport); its direct default run reported qlat-utils
690 passed (7.36 s) and qlat 184 passed (7.74 s), its selected checks included
`gpt-qlat-auto-simple` with `--cudasupport`, and its `--group tests` gate
finished in 250.8 s. Earlier task-262 follow-up default/CUDA installs reported
qlat-utils 688 passed, 3039 subtests (7.79 s default, 35.15 s CUDA) and qlat
182+2 skipped/564 subtests (7.69 s default, 22.88 s CUDA); its direct
default/CUDA suites reported qlat-utils 688/3051 (10.09/29.62 s) and qlat
184/564 (8.07/23.12 s), and its full `--group tests` gate finished in 409.1 s.
Task-253 Nix checks were qlat-utils 687/3039 (7.96 s default, 31.19 s CUDA) and
qlat 181+2 skipped/564 (7.59 s default, 25.62 s CUDA); task-250 Nix checks were
qlat-utils 687/3039 (11.18 s default, 37.50 s CUDA) and qlat 181+2 skipped/564
(8.63 s default, 23.05 s CUDA); task-245 direct evidence was qlat-utils 687/3051
(7.24/26.26 s) and qlat 183/564 (8.00/22.02 s), with qlat Nix 181+2 skipped/564
(7.12/24.59 s) and CUDA qlat-utils Nix 687/3039; task-242 direct was qlat-utils
687/3051 and qlat 174/564 with Nix checks 687/3039 and 174/564. Gate history is
400.9 s for the external-memory and remaining view-API cleanup, 404.3 s for the
previous API/static audit and MemoryView/view/geometry cleanup, 399.5 s for the previous memory-device update, 254.3 s for the inline-policy update,
409.1 s for the earlier task-262 follow-up, 436.4 s for task-260 (14/14 builds;
its snapshot predates only the CUDA-only test fix and helper `noexcept`
cleanup), 350.3 s for task-257, 282.3 s for task-253, 305.0 s for task-242,
422.0 s for task-245 (13 derivations), 255.2 s for task-250 and 250.8 s for the
task-262 public-surface update. The qlat-utils `test_memtype_both.py` had six tests in that pre-migration build (now eight: the six below plus
`test_constant_boxes_use_both_not_uvm` and
`test_cython_memtype_and_latdata_surface`; the memory-policy migration also
adds the `test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views` C++ sections, the
`test_memtype_parser.py` module (4 tests) and
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`): the
C++ public-API contract (`test_memtype_both.cpp`: `MemoryView`/vector/box
layouts and lifecycle, external adoption and bank-slot sharing, typed-empty,
strict access, get_data, Both, sync/mutations, qacc closures, alloc alignment
and low-level API;
`get_alignment(MemType::Both)` throws and non-Both alignments are positive; no
`Memory` layout), the public-surface token/inline-policy guard over installed
`memory.h` and installed internal `memory-device.h` (no inline function
definitions or `API inline`; `API` declarations for every moved function;
`memory.h`'s include of `memory-device.h`; declarations in `memory.h` versus
out-of-class `qacc` definitions and `#ifdef QLAT_IN_ACC` special members in
`memory-device.h`; the allowlisted `qacc` markers declared in `memory.h` and
defined in `memory-device.h`), the standalone `memory.h` compile probe,
`test_memory_device_header_self_contained` (compiles `memory-device.h` alone
and both include orders and calls the predicates and accessors), the expanded
Cython/PXD guard, and the new `test_api_functions_with_static_state_are_out_of_line`
guard (installed qlat-utils headers forbid `API inline` and `API static`
function bodies, require `API` on `get_all_caches`, and map the moved
static-state getters to out-of-line definitions with no inline definitions).
qlat `test_memtype_both_contract.py` now has six tests: the no-Both-probe/
sync-helper guard, the wrapper/FieldG/`vector_gpu` rejection guards and
Cython/PXD `p_acc` guard, plus the new
`test_api_functions_with_static_state_are_out_of_line` guard (installed qlat
headers forbid `API inline` and `API static` function bodies, require `API`
declarations for the moved state/cache getters, and assert `expand_tags`/
`get_io_vec_cache` have no inline definitions in a `.cpp`). The final build
reports qlat **16 test modules, 278 tests / 1071 subtests** (Nix install check
**278 passed, 1071 subtests** in both default and cudasupport environments, 0
skipped; direct 278/1071), adding `test_mem_type_api.py` (18 tests),
`test_no_uvm_selection.py` (12 tests) and `test_memory_policy.py` (6 tests),
with `test_lat_data.py` at 68 tests; the historical per-module counts quoted
earlier omit `test_alias_removal.py`, `test_fft_cpp_contract.py`,
`test_fft_selected_shuffle.py`, `test_field_io_format.py` and
`test_field_public_api.py`. The counts in historical paragraphs remain
previous-build evidence.
`test_geometry_cow.cpp` reads
`h.memory_view.p` and adds the FieldG owned/external alias, in-place writeback
and `set_field_from_pointer` external-sharing checks. The public layouts are CPU `MemoryView` 16, `vector<int>`
24, `box<int>` 16, `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and
`FieldSelection` 168; CUDA `MemoryView` 24, `vector<int>` 32, `box<int>` 24,
`FieldT<Char>` 72, `SelectedFieldT<Char>` 80 and `FieldSelection` 216. The
internal `Memory` record grew from 40/48 bytes to 48 bytes CPU-only and 56
bytes CUDA/HIP (measured in build 7 with the public `view_count` added after
`bool is_external_memory`, private `ref_count` at the end) with
`alignof(Memory) == 8`; it is not part of the installed surface.
The task-236
CPU-only/CUDA wrapper smokes remain recorded and were not rerun through
task-262; there is no committed qlat runtime wrapper test for CPU-only Both. The
memory bank/index-map statics are process-lived (single host thread), the bank
never shrinks, and raw custom kernels/streams outside
`qacc_for`/`qacc_forNB` must respect the host-closure/device-raw model and
synchronize before mutating or freeing captured slots.
`test_memtype_both_contract.py` has 6 tests, including the no-Both-probe/
sync-helper static guard, the task-262 Cython/PXD `p_acc` guard, and the new
API/static-state out-of-line guard. `test_geometry_cow.py` has 11 tests for the
COW contract (8 static/Cython/example guards including
`test_no_field_selected_view_apis`, the C++ contract compile/run, the Python
`swap_sp_cast` return check, and `test_copy_without_data_allocates_fresh_metadata_preserving_objects`);
the two sibling-tree static guards skip in the qlat-only Nix source build, and
direct full-tree runs have all 11.

### Performance and memory observations (2026-12-24, build 7)

Measured AFTER (build 7: HEAD `d29cc57434d2f1adc9d77ed660b806efbe89ba95`,
source fingerprint `9d3f28cffcee6c0ef9798e978a7f472e1f144141df1fd8928da202cdb825b445`;
default `/nix/store/7szx2b6n2kp6jrmlm7ygvhlbyaclzd3n-qlat-jhub-env`,
cudasupport `/nix/store/vcwawx12wh83c1lwgx1k108j0g5n5g24-qlat-jhub-env-cudasupport`)
against the pre-migration baseline (BEFORE).  Full artifacts are
`tmp/prof/AFTER-REPORT.md`, `tmp/prof/compare.md` and
`tmp/prof/memory/summary.md` (3 repeats for suites/benchmarks, 2 for
hmc-pions; all timed runs passed their guards and `hmc-pions` ended with
`CHECK: finished successfully.`).

- **Uvm elimination.** In the last `clear_mem_cache` block of `hmc-pions`,
  `uvm=0` in both environments (BEFORE 379,904 B default / 389,120 B
  cudasupport).  The per-operation probe leaves Uvm after only one of 18
  operations (BEFORE: 12 of 18): default-mode legacy `vector_utils`
  `prop_smear` (5,120 B CPU / 636,416 B GPU); `mode='standard'` and all
  other probed operations are `uvm=0`.  Internal Uvm remains only in
  intentional compatibility paths (`vector_utils` plus qlat-utils low-level
  compatibility and comparison-only FFT branches).  The default `mem_type` is
  `Cpu` in all builds; `Both` remains intentional for geometry boxes, CUDA
  selection metadata, geo caches, etc.
- **Test suites.** `repo-tests` and `qlat-ref` are unchanged within noise
  (≤0.8%; `qlat-ref` is a qlat-free control).  `qlat-utils` adds 7 tests / 55
  subtests (702→709, 3313→3368; wall +11.1% default, +5.9% cudasupport) in
  `test_memtype_parser.py`, `test_memtype_both.py` and `test_lat_data.py`;
  `qlat` adds 36 tests / 90 subtests (242→278, 981→1071; wall 14.80→24.66 s
  default, 31.78→47.03 s cudasupport), all in the new memory-policy modules
  (`test_memory_policy.py`, `test_mem_type_api.py`,
  `test_no_uvm_selection.py`).  Existing heavy probe tests moved by ~1–8%
  (e.g. `test_fft_cpp_contract`, `test_geometry_cow_cpp_contract`); the
  expanded `test_memtype_both_cpp_contract` (1.17→1.82 s default,
  6.27→7.47 s cudasupport) and the new heavy tests dominate the per-test
  wall rise (`test_env_override_matrix` ~10.4 s default;
  `test_memory_policy_cpp_contract` ~6.0 s default / ~20.4 s cudasupport).
- **hmc-pions (2 repeats, all passed).** Default wall 32.69→34.70 s (+6.2%);
  cudasupport 87.36→82.45 s (-5.6%).  In that benchmark, host-only routines
  (`ScalarAction`, `free_mom_invert`, merge/split host branches) staged `Cpu`
  fields under the new policy; since then the `ScalarAction` action/HMC loops
  moved to `qacc_for` kernels (operation policy above), so those timings do
  not measure the migrated kernels.  On GPU, the Acc↔Cpu staging cost there
  was offset by faster measurement/`glb_sum` in the full trajectory
  (`run_traj` 64.85→70.75 s while `py:main` 83.65→78.65 s).
- **Benchmark trade-offs (GPU unless noted).** Per-call gains:
  `batch_get_xg_512` -87.7%, FFT -24 to -28%, `free_scalar_invert` -38.6%,
  `force` -20.8%, `split_merge_fields` -24.0%.  Costs: `scalar_evolve` +253%,
  `prop_free_invert` +144%, `prop_smear` +42%, `glb_sum` ×2.6–3.0 (per-call
  `Both` selection-metadata allocation, which also explains
  `single_get_xg_512` +124%).  CPU small ops are mostly +5–25% (absolute
  costs small; `field_assign` +65–71%, `polar_field` +33% and
  `gaussian_field_smear` +30% are the outliers).  These are trade-offs of
  the approved Cpu-default/Acc-compute/Both-metadata policy, not correctness
  issues; candidate follow-ups include deferring `Both` for empty selection
  metadata and avoiding host-loop staging.
- **Memory.** `hmc-pions` host peak RSS 691.98→692.30 MiB on default
  (essentially unchanged) and 1555.35→1487.85 MiB on cudasupport (-4.3%),
  with GPU active mean 450→322 MiB per GPU and peak 452→324 MiB (-28%).
  The focused benchmark's transient GPU peak 452→764 MiB is noisy (7
  one-second samples over a 6.7 s run; active-sample mean 428→378 MiB).
  Focused-bench retained Uvm bytes fall 5.58 MB→~5 KB (default) and
  5.61 MB→0.64 MB (cudasupport, residual default-mode `prop_smear`);
  retained cache bytes shift to `Cpu`/`Acc` (and uncounted `Both`), so
  reported totals are not a live-memory accounting and are not a leak
  (`clear_mem_cache` frees them).
- **Caveats.** AFTER load was slightly higher (recorded load1 median 2.10 vs
  1.78), though every run passed its load/guard checks; treat ±few % as
  noise.  Benchmarks and `hmc-pions` use default-typed fields (now `Cpu`), so
  they exercise the default path, not explicit `Acc`/`Both`.

## Functions

### Get data and read-only views

The mutable accessors keep their `Vector` return:

```c++
template <typename M>
qacc Vector<M> get_data(const FieldT<M>& f);

template <typename M>
Vector<M> get_data(const SelectedFieldT<M>& sf);
```

The read-only family returns `ConstVector` (C++-only, no Cython/pxd exposure):

```c++
template <typename M>
qacc ConstVector<M> get_data_const(const FieldT<M>& f);

template <typename M>
ConstVector<M> get_data_const(const SelectedFieldT<M>& sf);
```

`Vector<M>` and `ConstVector<M>` are public constrained derived classes over
`VectorGeneric<M>`/`ConstVectorGeneric<M>` and are both 16-byte views;
`Array<M, N>` and `ConstArray<M, N>` are pointer-sized fixed-`N` views over
the access-only `ArrayGeneric`/`ConstArrayGeneric` (see "Data containers").
`Vector::as_const()` returns `ConstVector` and `Array::as_const()` returns
the new `ConstArray`; `ConstArray(const Array<M, N>&)` and
`ConstVector(const Vector<M>&)` are one-way, with no reverse conversion.
`ConstVector`/`ConstArray` are `IsDataVectorType` specializations (10 total,
including them), so `IsGetDataType` derives true, but no new
`get_data`/`get_data_const` overloads were added. Read-only accessors
`get_elems_const` (all four Field /
FieldM / SelectedField / SelectedPoints definitions), `LatDataT<T>`'s
`lat_data_get_const`, and the 19 `get_data_const` overloads return
`ConstVector`. The 19 overloads cover: scalar, qlat and `std::array` arrays,
`std::vector`, `Vector`, `Array`, `Handle`, `ConstHandle`, the `Vector` +
`Long size` form, `std::string` -> `ConstVector<char>`, `DataView` -> raw-byte
`ConstVector<Char>`, a `LatDataT<T>` element-typed view, `qlat::vector`, `box`,
`SelectedPoints`, `Field`, `SelectedField`, `DistData` and `vector_gpu`. The 19 mutable
`get_data` overloads are unchanged; mutable `get_elems` returns `Vector` and
read-only `get_elems_const` returns `ConstVector`; `Field` signatures are
unchanged, and all write paths keep using `get_data`;
`get_data_size` uses `get_data_const`. `qnorm_double(ConstVector,ConstVector)`
and the `crc32`/`crc32_par` ConstVector overloads support read-only callers.
For Both, `get_data`/`get_elems` remain context-selected (host -> `p`/Cpu,
`QLAT_IN_ACC` -> `p_acc`/Acc in CUDA/HIP); in CPU-only builds explicit acc
accessors require `p_acc` (absent; `get_p_acc()` NULL) and error, while in
CUDA/HIP builds they select the Acc copy. The
explicit accessors are `get_data_acc`/`get_data_acc_const` and
`get_elems_acc`/`get_elems_acc_const` (`PointsSelection` also has
`data_acc`); they require `p_acc` and error rather than falling back to the host
pointer when it is NULL (no allocation or copy); no new `get_data` overloads
were added.
Write callers that still obtain `get_data` through a helper boundary or that
keep a pre-existing const leak are limited to the two read-only helper locals
and the existing `get_data_char`/`get_data_as`/`get_data_one_elem`/GPU-pointer
sites documented in `tmp/get-data-const-impl-state.md`.

For a ``qlat_utils`` `DataView`, include `<qlat-utils/utils.h>` and use the
raw-byte overloads (also on `DataView`):

```c++
Vector<Char> get_data(const DataView& view);
ConstVector<Char> get_data_const(const DataView& view);
```

`utils.h` includes `data-view.h` and declares the overloads; their out-of-line
definitions are in `qlat-utils/qlat_utils/lib/utils.cpp` next to the
`std::string` overloads. `data-view.h` itself remains standalone with no
`get_data`/`get_data_const`. These are non-template raw-byte overloads with no
element-type parameter. They read `view.data` and validate the
dtype/itemsize/non-null pointer/byte-count limits; an empty view returns an
empty `Vector<Char>`/`ConstVector<Char>`, and invalid metadata throws untagged
`std::invalid_argument` with a `get_data(DataView)`/`get_data_const(DataView)`
message.

### Set zero

```c++
template <typename M>
void set_zero(SelectedFieldT<M>& sf);
```

For a Both container, `set_zero` zeroes both the Cpu and Acc copies in
CUDA/HIP builds and the single Cpu buffer in CPU-only builds (the existing
per-side behavior is used for single-sided containers).

### Qnorm

Usually should return the sum of element-wise square as a single double precision number.

If two arguments are given, will view the two arguments as vector of real numbers and return the inner product of two arguments as a single double precision number.

```c++
template <typename M>
double qnorm(const FieldT<M>& f);

template <typename M>
double qnorm(const SelectedFieldT<M>& sf);
```

`qnorm_double` should type cast to interpret the data as double precision numbers.

```c++
template <typename M>
double qnorm_double(const FieldT<M>& f1, const FieldT<M>& f2);

template <typename M>
RealD qnorm_double(const ConstVector<M>& v1, const ConstVector<M>& v2);
```

LatData's public `qnorm` is approximate-only: `qlat::qnorm(const
LatData&)` returns `RealD` using a double accumulator for all seven dtypes, and
Python `LatData.qnorm()` always returns float. The old LatData
`qnorm_double`/`qnorm_int_limbs`/`qnorm_int_decimal` helpers (including the
former exact integer qnorm) are removed; the `Vector`/`Field`/`ConstVector`
`qnorm_double` helpers above remain separate.

`qnorm_field(f, f1)` should set the field `f` to be the qnorm of each site of the field `f1`.

```c++
template <typename M>
void qnorm_field(FieldM<double, 1>& f, const FieldT<M>& f1)
```

### Qswap

```c++
template <typename M>
void qswap(FieldT<M>& f1, FieldT<M>& f2);

template <typename M>
void qswap(SelectedFieldT<M>& f1, SelectedFieldT<M>& f2);
```

Owning container `qswap`/`qswap_cast` also handle Both<->Both and
Both<->single; `qswap_cast` swaps the buffers and the label together so the
stored sides stay coherent. In CPU-only builds Both maps to a single Cpu
buffer and no `p_acc` field exists, so the swap behaves as Cpu; in CUDA/HIP
both buffers (`p`/`p_acc`) are swapped.
For `Field`/`SelectedField` vs `SelectedPoints`, the geometry swap overloads
return the resulting `Geometry` value (and the box overload exchanges handles)
instead of accepting a `Geometry&` output; see "Geometry copy-on-write" above.

### Field Selection

```c++
inline void add_field_selection(FieldM<int64_t, 1>& f_rank,
                                const PointSelection& psel,
                                const long rank_psel = 1024L * 1024L * 1024L *
                                                       1024L * 1024L);
// add psel points to f_rank. (only lower rank if already selected)

inline void mk_field_selection(FieldM<int64_t, 1>& f_rank,
                               const Coordinate& total_site,
                               const int64_t val = 0);
// select everything with val
// default val = 0 ; means selection everything
// val = -1 deselection everything

inline void mk_field_selection(FieldM<int64_t, 1>& f_rank,
                               const Coordinate& total_site,
                               const std::vector<Coordinate>& xgs,
                               const long rank_xgs = 1024L * 1024L * 1024L *
                                                     1024L * 1024L);

inline void select_rank_range(FieldM<int64_t, 1>& f_rank,
                              const long rank_start = 0,
                              const long rank_stop = -1);
// keep rank info if rank_start <= rank and (rank < rank_stop or rank_stop == -1)
// otherwise rank = -1
// default parameter does not change selection
// but will erase the rank information for points not selected (rank = -1)

inline void select_t_range(FieldM<int64_t, 1>& f_rank, const long t_start = 0,
                           const long t_stop = -1);
// keep rank info if t_start <= t and (t < t_stop or t_stop == -1)
// otherwise rank = -1
// default parameter does not change selection
// but will erase the rank information for points not selected (rank = -1)

inline void set_n_per_tslice(FieldM<int64_t, 1>& f_rank,
                             const long n_per_tslice);
// will erase the rank information for points not selected (rank = -1)
//
// if n_per_tslice == -1 then all points are selected regardless of rank
// (if a point was not selected before (rank < 0), then rank will be set to be
// rank = spatial_vol).
//
// otherwise: n_per_tslice is not enforced but only serve as an limit for f_rank
//
// 0 <= rank < n_per_tslice
//
// if point is not selected, rank = -1

inline void update_field_selection(FieldSelection& fsel);
// update fsel based only on f_rank
// do not touch n_per_tslice and prob at all

inline void update_field_selection(FieldSelection& fsel,
                                   const long n_per_tslice_);
// only adjust parameter, do not change contents

inline void set_field_selection(FieldSelection& fsel,
                                const FieldM<int64_t, 1>& f_rank,
                                const long n_per_tslice_ = 0,
                                const bool is_limit_on_rank = false);
// call set_n_per_tslice if is_limit_on_rank = true
// otherwise will strictly follow f_rank without constraint of n_per_tslice

inline void set_field_selection(FieldSelection& fsel,
                                const Coordinate& total_site);
// select everything with rank = 0

inline bool is_matching_fsel(const FieldSelection& fsel1,
                             const FieldSelection& fsel2);
// only check selection, does not check rank or parameter

inline PointSelection psel_from_fsel(const FieldSelection& fsel);
```

### Selected Field

```c++
template <typename M>
bool is_consistent(const SelectedFieldT<M>& sf, const FieldSelection& fsel);

inline void set_selected_gindex(SelectedFieldT<long>& sfgi,
                                const FieldSelection& fsel);

template <typename M>
void only_keep_selected_points(FieldT<M>& f, const FieldSelection& fsel);

template <typename M>
void set_selected_field(SelectedFieldT<M>& sf, const FieldT<M>& f,
                        const FieldSelection& fsel);

template <typename M>
void set_selected_field(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                        const FieldSelection& fsel, const FieldSelection& fsel0);
// Does not clear sf's original value if not assigned

template <typename M>
void set_selected_points(SelectedPointsT<M>& sp, const SelectedFieldT<M>& sf,
                         const PointSelection& psel, const FieldSelection& fsel);

template <typename M>
void set_field_selected(FieldT<M>& f, const SelectedFieldT<M>& sf,
                        const FieldSelection& fsel,
                        const bool is_keeping_data = false);

template <typename M>
void acc_field(FieldT<M>& f, const ComplexD& coef, const SelectedFieldT<M>& sf,
               const FieldSelection& fsel);
// f can be empty

template <typename M>
void acc_field(FieldT<M>& f, const SelectedFieldT<M>& sf,
               const FieldSelection& fsel)
// f can be empty

template <typename M>
std::vector<M> field_sum_tslice(const SelectedFieldT<M>& sf,
                                const FieldSelection& fsel);
// length = t_size * multiplicity

template <typename M>
void field_glb_sum_tslice_double(SelectedPointsT<M>& sp,
                                 const SelectedFieldT<M>& sf,
                                 const FieldSelection& fsel);

template <typename M>
void field_glb_sum_tslice_long(SelectedPointsT<M>& sp,
                               const SelectedFieldT<M>& sf,
                               const FieldSelection& fsel);
```

### SelectedPoints

`SelectedPoints` has a defaulted forward declaration and a no-default
definition guard:

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct SelectedPointsT;

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)>
struct SelectedPointsT {
  // ...
};
```

The selected-points functions keep their existing unguarded free-function
templates:

```c++
template <typename M>
void acc_field(FieldT<M>& f, const SelectedPointsT<M>& sp, const Geometry& geo_,
               const PointSelection& psel)
```

### Fields IO

```c++
inline ShuffledBitSet mk_shuffled_bitset(const FieldSelection& fsel,
                                         const Coordinate& new_size_node);
```

```c++
struct ShuffledFieldsWriter {
  ShuffledFieldsWriter() { init(); }
  ShuffledFieldsWriter(const std::string& path_,
                       const Coordinate& new_size_node_,
                       const bool is_append = false);
  ~ShuffledFieldsWriter() { close(); }
  void init();
  void init(const std::string& path_, const Coordinate& new_size_node_,
            const bool is_append = false);
  void close();
};

struct ShuffledFieldsReader {
  ShuffledFieldsReader();
  ShuffledFieldsReader(const std::string& path_,
                       const Coordinate& new_size_node_ = Coordinate());
  void init();
  void init(const std::string& path_,
            const Coordinate& new_size_node_ = Coordinate());
};
```

```c++
template <typename M>
long write(ShuffledFieldsWriter& sfw, const std::string& fn,
           const FieldT<M>& field);

template <typename M>
long write(ShuffledFieldsWriter& sfw, const std::string& fn,
           const SelectedFieldT<M>& sf, const ShuffledBitSet& sbs);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn, FieldT<M>& field);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn,
          SelectedFieldT<M>& sf, FieldSelection& fsel);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn,
          const ShuffledBitSet& sbs, SelectedFieldT<M>& sf);
// interface function
// sbs must match the actual data
// (code will verify & will fail if not match)

template <typename M>
long read_field(FieldT<M>& field, const std::string& path, const std::string& fn);

template <typename M>
long read_field(SelectedFieldT<M>& sf, const std::string& path, const std::string& fn, const ShuffledBitSet& sbs);

template <typename M>
long write_float_from_double(ShuffledFieldsWriter& sfw, const std::string& fn,
                             const FieldT<M>& field);

template <typename M>
long write_float_from_double(ShuffledFieldsWriter& sfw, const std::string& fn,
                             const SelectedFieldT<M>& sf, const ShuffledBitSet& sbs);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            FieldT<M>& field);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            SelectedFieldT<M>& sf, FieldSelection& fsel);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            const ShuffledBitSet& sbs, SelectedFieldT<M>& sf);

template <typename M>
long read_field_double_from_float(FieldT<M>& field, const std::string& path,
                                  const std::string& fn);

template <typename M>
long read_field_double_from_float(SelectedFieldT<M>& sf,
                                  const std::string& path,
                                  const std::string& fn,
                                  const ShuffledBitSet& sbs);
```

```c++
inline long flush(ShuffledFieldsWriter& sfw);

inline bool does_file_exist_sync_node(ShuffledFieldsReader& sfr,
                                      const std::string& fn);

inline bool check_file_sync_node(ShuffledFieldsReader& sfr,
                                 const std::string& fn,
                                 std::vector<long>& final_offsets);
// set final_offsets to be the files position after loading the data ``fn'' (zero if failed for that file)
// return if data is loaded successfully

inline std::vector<std::string> list_fields(ShuffledFieldsReader& sfr);

inline std::vector<std::string> properly_truncate_fields_sync_node(
    const std::string& path, const bool is_check_all = false,
    const bool is_only_check = false,
    const Coordinate& new_size_node = Coordinate());
// return available fns
```

### Field shuffle

```c++
template <typename M>
void shuffle_field(std::vector<FieldT<M> >& fs, const FieldT<M>& f,
                   const Coordinate& new_size_node);

template <typename M>
void shuffle_field_back(FieldT<M>& f, const std::vector<FieldT<M> >& fs,
                        const Coordinate& new_size_node);
```

```c++
inline ShufflePlan make_shuffle_plan(std::vector<FieldSelection>& fsels,
                                     const FieldSelection& fsel,
                                     const Coordinate& new_size_node);
```

```c++
template <typename M>
void shuffle_field(std::vector<FieldT<M> >& fs, const FieldT<M>& f,
                   const ShufflePlan& sp);

template <typename M>
void shuffle_field_back(FieldT<M>& f, const std::vector<FieldT<M> >& fs,
                        const ShufflePlan& sp);
// f needs to have correct size

template <typename M>
void shuffle_field(std::vector<SelectedFieldT<M> >& fs,
                   const SelectedFieldT<M>& f, const ShufflePlan& sp);

template <typename M>
void shuffle_field_back(SelectedFieldT<M>& f,
                        const std::vector<SelectedFieldT<M> >& fs,
                        const ShufflePlan& sp);
// f needs to have correct size

template <typename M>
void shuffle_field(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                   const ShufflePlan& sp)

template <typename M>
void shuffle_field_back(SelectedFieldT<M>& sf, const SelectedFieldT<M>& sf0,
                        const ShufflePlan& sp)
// sf can be empty
```

```c++
template <typename M>
void reflect_field(FieldT<M>& f)

template <typename M>
void field_shift(FieldT<M>& f, const FieldT<M>& f1, const Coordinate& shift)

template <typename M>
void field_shift(SelectedFieldT<M>& sf, FieldSelection& fsel,
                 const SelectedFieldT<M>& sf0, const FieldSelection& fsel0,
                 const Coordinate& shift, const bool is_reflect = false)
// sf{gindex_s} = sf0{gindex}
// xg_s <=> gindex_s
// xg <=> gindex
// xg_s = mod(xg + shift, total_site)
```

## PyConvert

```c++
template <typename T>
T py_convert_data(PyObject* in)
// interface
// examples:
// py_convert_data<int>(in)
// py_convert_data<long>(in)
// py_convert_data<double>(in)
// py_convert_data<ComplexD>(in)
// py_convert_data<bool>(in)
// py_convert_data<std::string>(in)
// py_convert_data<Coordinate>(in)
// py_convert_data<CoordinateD>(in)
// py_convert_data<std::vector<M> >(in)

template <typename T>
T py_convert_data(PyObject* in, const std::string& attr)
// interface
// py_convert_data<std::string>(in, "ctype")

inline std::string py_get_ctype(PyObject* in)
// interface
```
