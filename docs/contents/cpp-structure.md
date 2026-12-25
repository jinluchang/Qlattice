# Structure of C++ code

All qlat C++ record types are plain `struct`s with public members and no
redundant `public:` labels. Members are ordered with data first, then the
remaining support declarations, constructors, methods and friends (required
dependency exceptions are documented in the C++ style section of `AGENTS.md`).

```c++
const int DIMN = 4;
struct Coordinate : public array<int, DIMN> {};
```

## GeometryNode

```c++
struct GeometryNode {
  bool initialized;
  int num_node;
  int id_node;
  Coordinate size_node;
  Coordinate coor_node;
};
```

## Geometry

```c++
struct Geometry {
  bool initialized;
  GeometryNode geon;
  int eo;  // 0:full; 1:odd; 2:even
  Coordinate node_site;
  Coordinate expansion_left;
  Coordinate expansion_right;
  Coordinate node_site_expanded;
};
```

Geometry is also registered in `qlat/qlat/include/qlat/core.h`, immediately
after the class, as `IsBasicDataType<Geometry>` (mirroring
`IsBasicDataType<RngState>` in qlat-utils `types.h`); `IsDataValueType<Geometry>`
derives `true` with no direct specialization.

## Memory header and include graph

The installed public memory header is
`qlat-utils/qlat_utils/include/qlat-utils/memory.h` (191 lines, listed in
`qlat-utils/qlat_utils/include/qlat-utils/meson.build`). It includes `config.h`, `env.h`, `qacc.h`, `qassert.h`, `timer.h`, `<cstddef>` and, at the end, `<qlat-utils/memory-device.h>` (the installed internal `memory-device.h`, 146 lines, is listed next to `memory.h` in `qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and holds the `qacc`/device inline definitions, so both include orders are self-contained and no non-installed header is included by an installed header); the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp` and is no longer in `memory.h`; it does **not** include `vector.h`, `handle.h`,
`utils.h`, `qacc-func.h`, `cache.h` or STL containers. It declares
`clear_mem_cache`/`clear_all_caches`, `get_alignment`, the MemType helpers
`get_mem_type_comm_use_acc`, `is_same_mem_type`, `is_both_dual_mem_type`,
`get_storage_mem_type`, `get_eff_mem_type`, `get_comm_mem_type`,
`is_same_comm_mem_type`, both `alloc_mem` and both `free_mem` overloads,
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
under `#ifndef QLAT_IN_ACC`. Neither installed memory header has inline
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
`is_copy`, `size_of_dtype`, `n` or `memory_index`.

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

## API markers and static-state out-of-line policy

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

Memory policy (default `Cpu`, `Uvm` removal, `Both`, Python memory API):
- **Default `Cpu` in all builds.** `read_default_mem_type()` in
  `qlat-utils/qlat_utils/lib/qacc.cpp` reads `q_default_mem_type` with default
  `cpu` (previously `uvm`), accepts `cpu`, `acc`, `uvm`, `comm` and
  `comm_acc`, and rejects `both`
  (`q_default_mem_type=both is not supported; Both is explicit-only`).
  `vector`/`vectorGeneric`, `FieldT`/`SelectedFieldT`/`SelectedPointsT`
  payloads and `LatData` default to `Cpu` (`set_mem_type` on the handles
  changes only the payload); `box`/`boxGeneric` keep default `Both`; selection
  metadata (`PointsSelection::xgs` and the four `FieldSelection` members)
  defaults to `selection_metadata_mem_type()` (`Both` on CUDA/HIP, explicit
  `Cpu` on CPU-only builds).
- **`Uvm` selection removed outside `qlat/qlat/include/qlat/vector_utils`.**
  No production code outside that directory selects, allocates or returns
  `MemType::Uvm`; `Uvm` remains in the enum and is supported as a
  legacy/compatibility type (explicit env/API use, legacy read-only inputs
  such as `field-fft.cpp`'s `get_eff_mem_type(...) == Uvm` checks, and
  explicit `vector_utils` use).
- **`Both` is explicit-only and used carefully (2x memory on CUDA/HIP).** It is
  reserved for small host+device containers: the constant matrix boxes
  (`SpinMatrixConstantsT`/`ColorMatrixConstants`), selection metadata
  (`selection_metadata_mem_type()`: `Both` on CUDA/HIP, explicit `Cpu` on
  CPU-only), geometry tables (`geo_to_nv`'s `Nv`/`nv`/`mv`, host filled then
  `sync_to_acc` on CUDA, `Cpu` on CPU-only) and geometry boxes (always `Both`).
- **Operation policy and helpers.** Cheap data movement (copy, assign,
  split/merge, shuffle, astype, reinterpret, IO/MPI, selection gather/scatter)
  preserves/adopts the operand/source `mem_type`; GPU-kernel compute converts
  operands in place to `Acc` and produces `Acc` outputs on CUDA/HIP; host-only
  compute (for example `unitarize`) preserves the container type and stages
  `Cpu`. `LatData` is host-only `Cpu` (construction, copy assignment, `cast`,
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
  reject `Acc`/`CommAcc`/`Both` with a tagged `ValueError`. `memory.h` adds out-of-line `is_host_accessible(MemType)`/
  `is_device_accessible(MemType)`; `vector.h` adds `ensure_acc`, `ensure_cpu`,
  `stage_acc_copy`, `stage_cpu_copy`, `HostReadView`, `with_host_write` and
  `get_device_ptr`; qlat `field.h` adds `ensure_acc`, `ensure_cpu`,
  `init_for_compute`, `HostFieldRead` and `with_host_field`.
- **Host-view pins and Python API.** The internal `Memory` record gains a
  public `Long view_count = 0`; `MemoryView` adds out-of-line
  `get_view_count()`, `acquire_view()`, `release_view()`,
  `assert_no_host_views(operation)` and `check_set_mem_type(mem_type)`, and a
  positive count blocks a relocating `Memory::set_mem_type` with the tagged
  `BufferError` (`... while N host view(s) are active`; same-type is a no-op;
  external memory throws first). C++ `FieldT`/`SelectedFieldT`/`SelectedField`/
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
  copies and writable `np.asarray` buffers). Python `FieldCore`/`SelectedFieldCore`/
  `SelectedPointsCore`/`PointsSelectionCore`/`FieldSelectionCore` (and the
  public handle classes) expose `set_mem_type(str)`/`get_mem_type()` and the
  read-only `view_count`; `LatData` keeps only `view_count`. The Cython parser
  `parse_mem_type_name` accepts the six C++ names and lowercase/underscore
  variants case-insensitively (`TypeError` for non-`str`, `ValueError` for
  invalid names), `mem_type_to_name` maps back to lowercase; a Python
  buffer/NumPy view converts `Acc`/`Comm`/`CommAcc` to `Cpu`, keeps/syncs
  `Both`, then pins the C++ slot (relocating `set_mem_type` while
  `view_count > 0` raises `BufferError`); pure-Python operations convert only
  objects whose host memory they need.
- **Known residual limitations and caveats.** The legacy host-oriented
  `qlat/qlat/include/qlat/vector_utils/` helpers are excluded from the
  `Uvm`-selection removal, keep explicit internal `Uvm` staging, are not
  migrated to `Both`, and representative helpers reject `Both`; raw
  host-pointer extraction in `vector_utils`, MPI and QUDAs paths remains
  follow-up, and no HIP toolchain was available. External non-owned payloads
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
together with `is_external_memory` (owned, external, or empty);
an empty Both container has `size() == 0`, `n == 0`, `p == NULL`, `p_acc == NULL`
in CUDA/HIP and a typed empty slot when its type is remembered; CPU-only has no
`p_acc` field. Raw `Vector`/`ConstVector`/`Handle`/`Array`/`M&` views reject
Both; cheap copies/`MemoryView` shares (copy construction, `_cast` helpers,
`set_field_from_pointer`) preserve the label; non-data `M` Both is rejected.

## Layouts, ABI and Cython/PXD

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
definitions/`API inline` in both, requires `adopt_external`/`is_slot_external`/
`memory_view_find_bank_slot` (with no old `find_bank_slot`), rejects
`is_view`/`set_view`/`adopt_borrowed`/`is_slot_borrowed`, checks the ownership/
constructor/special-member shape (default/owned/explicit-pointer constructors,
deleted copy, noexcept move, destructor, `swap`/`clear`/`reset`/`clear_storage`,
public refcount mutators/storage helpers, private `Memory::set_mem_type` with
`qerr` and no `ref_count == 1`, `Long ref_count = 0;` and
`bool is_external_memory = false;`, plus the `new_memory(...)` constructor
tokens), requires `memory_bank_set_mem_type` absent and vector relocation via
`relocate_non_plain_elements`, and checks the allowlisted `qacc` markers;
the new API/static test scans installed qlat-utils headers, forbids `API
inline` and `API static` function bodies, requires `API` on `get_all_caches`,
and maps the moved static-state getters to out-of-line definitions; the
`memory.h` probe compiles a standalone translation unit and exercises the
moved accessors, while `test_memory_device_header_self_contained` compiles
`memory-device.h` alone and both include orders and calls the predicates/
accessors. The old mirror/two-TU test files are gone. qlat's
`test_memtype_both_contract.py` has 6 tests (the no-Both-probe/sync-helper,
FieldG/`vector_gpu` rejection, API/static guard, `expand_tags`/
`get_io_vec_cache` out-of-line and Cython/PXD guards); `test_geometry_cow.py`
has 11 tests (adding the copy-without-data fresh-metadata check) and
`test_lat_data.py` has 68 tests (adding the Coordinate container, generic Cython
guard, `test_pselprop_default_multiplicity_advanced_setitem`, and the
`TestGlbSumLatData.test_glb_sum_method_preserves_source` source-preservation
test). Final counts are qlat-utils **709** tests in 25 modules (Nix **709
passed, 3357 subtests**, cached derivation; direct **709/3368**) and qlat **278**
tests / 1071 subtests in 16 modules (Nix **278 passed, 1071 subtests**, 0
skipped; direct 278/1071).

## Generic storage bases: vector and box

```c++
template <typename M>
struct vectorGeneric {
  MemoryView memory_view;  // bank slot + host/Acc sides; memory_index -1 = none/empty
  Long n = 0;              // element count; local byte size == n * sizeof(M)
  // constructors, resize/clear, access helpers ...
};
template <typename M>
struct boxGeneric {
  MemoryView memory_view;  // bank slot + host/Acc sides; memory_index -1 = none/empty
};
```

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct vector : vectorGeneric<M> {
  using Base = vectorGeneric<M>;
  using Base::Base;
  vector() = default;
  vector& operator=(const std::vector<M>& vp);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct box : boxGeneric<M> {
  using Base = boxGeneric<M>;
  using Base::Base;
  box() = default;
};
```

Neither handle embeds `Memory`: the live bank slot is selected by
`memory_view.memory_index` (`-1` empty); `n` is local and there is no local
`mem_type` (`get_mem_type()` reads `MemoryView::get_slot_mem_type()` from the
bank record). Copy construction and
box-handle copies register/increment, move construction/assignment transfers
registration and empties the source; deep copy assignment needs an empty or
sole-owned destination; `clear()`/`init()`/`resize(0)` preserve the target type
through a zero-size typed empty bank slot (default type may remain slotless);
`resize`/`resize_zero`/`set_mem_type`/deep assignment assert
`can_write_memory()`. All `set_view*` methods are removed; `vector_share_cast`
provides cheap byte-cast sharing for `as_type`/selected-field projections, and
`qswap`/`qswap_cast` swap `MemoryView`/`n`; `swap_box_handles` preserves
geometry copy-on-write. Non-plain element types are
placement-constructed/destroyed rather than treated as zero-valid bytes.
Ownership is the plain non-negative `Memory::ref_count` plus
`is_external_memory`, not `is_copy`; the owned last release frees the slot's
raw storage (both sides for CUDA/HIP Both), an external last release clears
only the bank record, and empty indices are reused LIFO.
`vectorGeneric`'s `n` is the element count (public `vector` inherits it;
`size()` returns `n`; `data_size()` is local `n * sizeof(M)`); a live box slot's
bank record has size `sizeof(M)`, and box `get_data*`/accessors derive their
count from that record. The handle sizes and layouts are 24 bytes
(`vectorGeneric`) and 16 bytes (`boxGeneric`) in CPU-only builds, and 32/24
bytes in CUDA/HIP builds (see the layout paragraph above); fields, public
`vector`/`box` guards and mangled names otherwise follow the existing
constrained-derived pattern.

For `MemType::Both`, the slot still owns dual Cpu+Acc storage in CUDA/HIP
(`p`/`p_acc` in the internal bank `Memory`) or one Cpu block in CPU-only
(`p`; no `p_acc`
field); `get_eff_mem_type(Both)` is `Acc` in CUDA/HIP and `Cpu` CPU-only, and
`data()`/`operator[]`/`get_data` stay context-selected (host -> `p`/Cpu,
`QLAT_IN_ACC` -> `p_acc`/Acc). The explicit side API is `data_acc()`,
`get_data_acc`/`get_data_acc_const` and `get_data_char_acc`; it requires
`p_acc` strictly, with no fallback to the host pointer for non-Both or CPU-only
Both (missing `p_acc` errors/asserts). `sync_to_acc`/`sync_to_cpu` are the only
sync names (no `copy_to_acc`/`copy_to_host`), with offset/count forms on
`vector` and whole-value forms on `box` (empty box sync is a no-op), and are
safe for every MemType (range-validated no-ops when not a CUDA/HIP dual Both).
In CPU-only builds Both behaves as Cpu for conversion/allocation/cache paths,
explicit acc accessors error (`p_acc` absent; `get_p_acc()` NULL), and syncs
validate then no-op. In CUDA/HIP builds a default-`Both` box is dual Cpu+Acc;
host writes through its host view after construction update only the CPU copy
until an explicit sync, so initialize the host array before boxing (or use an
explicit Acc box) when a qacc kernel reads it. `prop_smear` fills
`mom_factors_v` before constructing its default-`Both` `mom_factors` box; the
box-`Both` audit found no other mutable host-written generic box (other
`mom_factors` boxes use explicit Acc; constant matrix boxes are explicit
`Both`; geometry boxes use Both helpers).
`TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` guards
this path in CUDA/cudasupport;
low-level qacc alloc/free/copy/set/memset and internal `MemCache` add/del/gc
still reject Both, and only the owning containers manage its block(s). Raw
`Vector`/`ConstVector`/`Handle`/`Array`/`M&` views reject Both, while cheap
copies/`MemoryView` shares preserve the label; non-data `M` Both is rejected.
`vector[T]`/`box[T]` expose `Long n` (vector) and no `memory_index` or direct
`mem_type` in Cython/PXD, never `Memory memory`; Cython uses
`data()`/`size()`/`get_memory_index()` (as `qm_action.pyx` does), and callers
needing a public `Vector<M>` construct it explicitly.

## Data container views and handles

Bases (unguarded):

```c++
template <typename M>
struct HandleGeneric { mutable M* p; /* ... */ };
template <typename M>
struct ConstHandleGeneric { mutable const M* p; /* ... */ };

template <typename M>
struct VectorGeneric {
  mutable M* p;
  Long n;
  ConstVectorGeneric<M> as_const() const;
  // ...
};
template <typename M>
struct ConstVectorGeneric {
  const M* p;
  Long n;
  ConstVectorGeneric<M> as_const() const;
  // ...
};

template <typename M, std::size_t N>
struct ArrayGeneric { mutable M* p; /* access-only view */ };
template <typename M, std::size_t N>
struct ConstArrayGeneric { const M* p; /* access-only view */ };
```

Public constrained derived classes:

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Handle : HandleGeneric<M> {
  using Base = HandleGeneric<M>;
  using Base::Base;
  explicit Handle(const Base& h);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstHandle : ConstHandleGeneric<M> {
  using Base = ConstHandleGeneric<M>;
  using Base::Base;
  ConstHandle(const Handle<M>& h);
  explicit ConstHandle(const Base& h);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstVector;
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Vector : VectorGeneric<M> {
  using Base = VectorGeneric<M>;
  using Base::Base;
  explicit Vector(const Base& vec);
  ConstVector<M> as_const() const;
};
template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstVector : ConstVectorGeneric<M> {
  using Base = ConstVectorGeneric<M>;
  using Base::Base;
  ConstVector(const Vector<M>& vec);
  explicit ConstVector(const Base& vec);
  ConstVector& operator=(const Vector<M>& vec);
};
template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstArray;
template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Array : ArrayGeneric<M, N> {
  using Base = ArrayGeneric<M, N>;
  using Base::Base;
  explicit Array(const Base& arr);
  Array(const Vector<M>& vec);
  Array& operator=(const Vector<M>& vec);
  ConstArray<M, N> as_const() const;
};
template <typename M, std::size_t N,
          QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstArray : ConstArrayGeneric<M, N> {
  using Base = ConstArrayGeneric<M, N>;
  using Base::Base;
  explicit ConstArray(const Base& arr);
  ConstArray(const Array<M, N>& arr);
  ConstArray& operator=(const Array<M, N>& arr);
};
```

The public classes inherit constructors with `using Base::Base`, default their
special members, and provide one-way non-const to const conversions:
`ConstHandle(const Handle<M>&)`, `ConstVector(const Vector<M>&)`/assignment
and `ConstArray(const Array<M, N>&)`/assignment. `Vector::as_const()` returns
`ConstVector`, `Array::as_const()` returns the new `ConstArray`, and the const
classes' `as_const()` return themselves; no reverse conversion exists. The
const-class definitions and the out-of-line `Vector::as_const()`/
`Array::as_const()` definitions use `QLAT_ENABLE_IF_ND(...) B`. Defaulted bool
parameters change mangled names (`Handle<M, true>`, `Vector<M, true>`,
`Array<M, N, true>`, etc.) but preserve these view layouts:
`Vector`/`ConstVector` are 16-byte views; `Array`/`ConstArray` are
pointer-sized standard-layout views
with `offsetof(..., p)==0`; `ArrayGeneric` is an access-only fixed-`N`
non-owning view with no arithmetic, storage, resize, variable-length behavior
or `get_data`. (The owning `vector`/`box` layout changed as described above.)
`handle.h` includes `type-traits.h`; public wrapper
instantiation needs the `IsDataValueType<M>` specializations visible (include
`types.h` or a header that includes it first), while the generic bases remain
usable without data traits. `IsDataVectorType` has 10 specializations (8 in
`utils.h`, including `ConstVector`/`ConstArray`; 2 in `vector.h`),
`IsGetDataType` derives true for the read-only wrappers, and no new
`get_data`/`get_data_const` overloads were added. All 33 `box<Geometry>` uses
remain on public `box`; the 16 concrete non-data boxes use `boxGeneric`.

## FieldT, SelectedFieldT and SelectedPointsT (typed containers)

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct FieldT {
  bool initialized;
  int multiplicity;
  box<Geometry> geo;
  vector<M> field;
};
```

```c++
template <typename M, int multiplicity>
struct FieldM : FieldT<M> {};
```

```c++
enum struct PointsDistType {
  Global,
  Local,
  Random, // shuffle based on coordinate
};
```

```c++
struct API PointsSelection {
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node has the same data)
  Coordinate total_site;
  vector<Coordinate> xgs;
};
```

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct SelectedPointsT;

template <typename M, QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)>
struct SelectedPointsT {
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node has the same data)
  int multiplicity;
  long n_points;
  vector<M> points;
  // points.size() == n_points * multiplicity if initialized = true
};
```

```c++
template <typename M, QLAT_ENABLE_IF(IsBasicFieldType<M>::value)>
struct SelectedFieldT {
  bool initialized;
  long n_elems;
  int multiplicity;
  box<Geometry> geo;
  vector<M> field;
};
```

`M` is one of the 23 public `IsBasicFieldType` elements (`ColorMatrix`,
`ColorMatrixF`, `AdjointColorMatrix`, `AdjointColorMatrixF`, `WilsonMatrix`,
`WilsonMatrixF`, `NonRelWilsonMatrix`, `NonRelWilsonMatrixF`,
`IsospinMatrix`, `IsospinMatrixF`, `SpinMatrix`, `SpinMatrixF`, `WilsonVector`,
`WilsonVectorF`, `ComplexD`, `ComplexF`, `RealD`, `RealF`, `Long`, `Int`,
`Char`, `Coordinate`, `CoordinateD`). `FieldT`/`SelectedFieldT` use
`QLAT_ENABLE_IF(IsBasicFieldType<M>::value)` at their class heads;
`SelectedPointsT` is defaulted at its forward declaration and uses
`QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)` at its definition. Default
uses mangle with a second `true` bool parameter, so a full rebuild is required;
`FieldM` and other derived templates keep their heads and inherit the base
guard. `Coordinate`/`CoordinateD` are legal container elements (init, buffers,
copy/assignment/swap and `set_zero`); arithmetic/random/I/O and
`to_lat_data`/`from_lat_data` are guarded out for them.

## Generic type-erased Field, SelectedField and SelectedPoints handles

The bare C++ names `Field`, `SelectedField` and `SelectedPoints` are now
non-template runtime handles, not the typed container classes. Each carries a
`FieldElemType` tag (alias of `DataType`) and a `std::variant` payload
(`FieldPayload`/`SelectedFieldPayload`/`SelectedPointsPayload`) over the 23
canonical `FieldT<M>`/`SelectedFieldT<M>`/`SelectedPointsT<M>` types (fourteen
matrices/vectors including the `*F` variants, `ComplexD`/`ComplexF`,
`RealD`/`RealF`, `Long`, `Int`, `Char`, `Coordinate`, `CoordinateD`; `RngState`
has a qlat-local compatibility-only `IsBasicFieldType<RngState>` specialization
in `field-rng.h`, not one of the 23 canonical tags and not exposed through the
Python type-erased Field classes). `FieldElemType` helpers are
`is_valid_field_elem_type`, `field_elem_type_name`,
`field_elem_type_from_name` and `field_elem_type_data_type` (matrices map to
their scalar complex dtype; `Char`, `Coordinate` and `CoordinateD` map to
`DataType::None`).

- Constructors: `Field()`, `Field(elem_type)`,
  `Field(geo, multiplicity, elem_type)`; `SelectedField(fsel, multiplicity,
  elem_type)`; `SelectedPoints(psel, multiplicity, elem_type)` and
  `SelectedPoints(n_points, multiplicity, points_dist_type, elem_type)`.
  `DataType::None` or an unsupported tag throws the tagged
  `std::invalid_argument` (`"ValueError: Field: ..."`).
- Conversion: `from_typed<M>` shares the typed payload;
  `as_typed<M>()` (const and non-const) returns the variant member or `qerr`
  on a wrong active type. `make_field_handle`,
  `make_selected_field_handle` and `make_selected_points_handle` are the
  corresponding wrappers.
- Minimal handle API: `is_initialized()`, `get_multiplicity()`, `get_geo()`,
  `view()`/`view() const`; `SelectedField` adds `get_n_elems()`/`get_fsel()`;
  `SelectedPoints` adds `get_n_points()`/`get_points_dist_type()`/`get_psel()`.
  Free helpers `share_selected_field_selection`/
  `clear_selected_field_selection` and
  `share_selected_points_selection`/`clear_selected_points_selection` manage
  embedded selection metadata.
- Copy semantics: a `FieldT`/`SelectedFieldT`/`SelectedPointsT` copy
  construction is the default cheap shared-data copy (the embedded
  `vector`/`box` share storage), copy assignment is deep for data, and move is
  cheap/noexcept. Generic handles copy-construct cheaply (variant payload and
  selection metadata shared) and deep-copy on `operator=` via
  `Field::operator=`/`SelectedField::operator=`/`SelectedPoints::operator=`
  in `lib/field-handle.cpp`; moves are cheap. Selection metadata (`fsel`/`psel`)
  lives inside the typed objects and is shared cheaply on copy construction;
  copy assignment shares the metadata objects while deep-copying data (or
  installs fresh storage via the handle). Python `.copy(is_copying_data=False)`
  creates independent metadata (`fsel.copy()`/`psel.copy()`) and fresh zeroed
  data; `.copy(is_copying_data=True)` deep-copies data.

## LatDataT, LatData and DataView

`LatDataT<T>` is the only LatData storage template; its payload is
`vector<T> res`, and only the seven scalar tags (`ComplexD`, `RealD`, `ComplexF`,
`RealF`, `Long`, `Int`, `Char`) satisfy `IsBasicLatDataType<T>`. The type-erased
`LatData` handle holds a `LatDataPayload` variant over those seven typed
containers; its default is a `ComplexD` shape-()` scalar in host-only `Cpu`
memory (legacy explicit non-`Cpu`/`Both` payloads are staged to `Cpu` copies
on use; `LatData` has `view_count` only and no `set_mem_type`/`get_mem_type`).
C++ `LatData` copy
construction is cheap/shared, copy assignment is deep, and move is cheap;
`collective_glb_sum_core` deep-assigns its working copy (`LatData work; work =
ld;`), so `glb_sum(const LatData&)` leaves the source and shared aliases
unchanged, and the shared-copy audit fixed `contract_two_point_wall_snk_function`
(`contract-pion.h`) plus the `compute-wall-src-prop-norm-ratio.h` helpers. The
`.lat` codec and its seven scalar dtypes are unchanged.

`DataView` is the non-owning C++ view with eight public fields: `dtype`,
`data`, `data_mut`, `element_count`, `itemsize`, `shape`, `strides` and
`format` (byte strides, leaf `format` and full shape = logical shape plus the
dtype component shape, e.g. `Coordinate` shape `(4,)` and Char leaf `b`). It
accepts all 23 valid `DataType` values. `check_dataview_mem_type`
accepts host-accessible `Cpu`, `Both` (via the CPU side), and `Uvm`; other
memory types throw a tagged `std::invalid_argument` with
`"ValueError: DataView: memory type must be Cpu, Both or Uvm; got ..."`. Python
buffer exports use `DataView`; their read-only `view_count` is the C++ `Memory`
slot pin and rejects structural mutation or re-init while a view is live (a
Python buffer view first converts `Acc`/`Comm`/`CommAcc` to `Cpu`, keeps/syncs
`Both`, and blocks a relocating `set_mem_type` with `BufferError`).
`get_data(const DataView&)`/
`get_data_const(const DataView&)` are raw-byte overloads returning
`Vector<Char>`/`ConstVector<Char>`; include `utils.h` for them, while
`data-view.h` stays standalone.

## Geometry copy-on-write

`FieldT` and `SelectedFieldT` keep `box<Geometry> geo` in their layouts, but
geometry boxes are always `MemType::Both` and are never mutated through a
shared, cached or viewing handle (task-245; the geometry/copy-on-write change
leaves the `FieldT`/`SelectedFieldT` layouts unchanged). `core.h` provides
`set_geo_box(box<Geometry>&, const Geometry&, MemType)`, which ignores its
`MemType` argument for API compatibility and installs a fresh owning `Both`
Geometry by move; `ensure_geo_box_both(box<Geometry>&)` converts a shared
owned slot in place so all handles observe `Both`, and copies an external slot
into a fresh `Both` box; `copy_geo_box_both(box<Geometry>&, const
box<Geometry>&)` shares the box handle then enforces `Both`; and
`swap_geo_boxes(box<Geometry>&, box<Geometry>&)` uses the view-safe
`swap_box_handles` in qlat-utils `vector.h` and enforces `Both` on both boxes
(the swapped boxes keep their own storage and a moved-from box is empty).
`FieldT`/`SelectedFieldT` default construction, `init`/`init_zero`, copy/move
construction, copy/move assignment, `as_type`, `set_geo`/`set_geo_eo`,
invocations through the generic `Field`/`SelectedField` handles (which forward
to the typed payload), and `FieldSelection`'s `f_rank`/`f_local_idx` all
install or retain `Both` geometry. `FieldT::init(const FieldT&)` adopts a
source payload label only when the uninitialized target payload is at
`get_default_mem_type()`; geometry remains `Both`. `set_geo`/`set_geo_eo`
validate matching geometry, expansion, only-local and field-size invariants and
install a fresh box (`set_geo_eo` copies the current Geometry, sets `eo`, and
calls `set_geo`). Fresh-box paths also cover `FieldT::init(geo)`/`init_zero(geo)`,
`SelectedFieldT::init(geo,...)`/`init_zero`, `SelectedFieldT` copy assignment
(copy metadata, install a fresh `Both` geometry box or clear it for an
uninitialized source, copy field data), `SelectedFieldT::as_type`,
`set_field_from_pointer`, `SelectedFieldG::set_pointer`, `set_field`, the
inverter/`CommPlanKey` geometry installation, and the geometry cache box
helpers. `FieldSelection` rebuilds such as `set_field_selection` allocate
independent `f_rank`/`f_local_idx` geometry and data.

The geometry cache getters (`get_geo_cache`, `get_geo_cache_resize`,
`get_geo_cache_local`, `get_geo_local` and overloads) return
`const Geometry&`; `get_geo_cache_resize`/`get_geo_cache_local` (renamed from
the declared `get_geo_resize`/`get_geo_local`) and `get_geo_cache(tot, box&)`
install a detached `Both` copy into the caller box, and the internal
`Gbox_key` geometry cache boxes are also `Both`. `make_geo_from_psel(const
PointsSelection&)` is pure (CPU copy of `xgs`, source unchanged);
`set_geo_from_psel(box<Geometry>&, psel)` installs a fresh `Both` Geometry.
`SelectedPoints` has no Geometry member; it interacts through these
pure/value APIs.

`qswap_cast` for `Field`/`SelectedField` vs `SelectedPoints` removed the
`Geometry&` output overloads, retains the box overload (`swap_geo_boxes`), and
adds 2-arg and 3-arg (`const Geometry&` input) value-returning overloads; the
input Geometry is not modified. `everything.pxd` exposes `make_geo_from_psel`
and the value-returning overloads; Cython's
`swap_sp_cast(self, SelectedPoints f1, Geometry geo=None)` returns the
resulting Geometry. `field_selection.pyx` and
`examples-py/selected-shuffle.py` rebind the return value. All 10 dslash `eo`
writes use `set_geo_eo`. `test_geometry_cow.py` has 11 tests: static guards for
active `.geo().<field> =`/`.geo.set` mutation, helper presence, const cache
returns, no old `set_view`/`is_view`/`is_copy` view APIs, Cython
signature/example rebinding, a C++ contract compile/run harness, and a Python
`Field`/`SelectedField` return-immutability check; its two
sibling-tree guards skip in the qlat-only Nix source build.
`test_geometry_cow.cpp` covers helpers, cache/view detachment,
Field/SelectedField/FieldSelection, make/set_geo_from_psel, value-returning
qswap_cast, dslash shared-Geometry protection, owned/external FieldG alias and
in-place writeback, `set_field_from_pointer` external-bank sharing, forced
`Both` from `set_geo_box`, `Both` default boxes, the geometry-box `Both`
lifecycle across `FieldT`/`SelectedFieldT`/`FieldBoxT`/generic handles/
`FieldSelection`/caches/helpers, and payload/geometry `set_mem_type`
isolation.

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
(with `vector_share_cast`), and no Python API name or signature changed. `set_field_from_pointer` has no `is_copy`;
`FieldG`/`SelectedFieldG` raw-pointer/`vector_gpu` overload paths alias external
memory via `adopt_external`; for owned `field_gpu` storage they allocate fresh
owned `MemoryView` storage with `adopt_owned(size, target, alignof(M))`, set
the base `Field::n`, copy the legacy `field_gpu` data in, release the legacy
`vector_gpu` buffer through its original path, and leave `field_gpu` a
non-owning alias with `is_copy=true`; Python `copy(is_copying_data=...)` is
unchanged.

## Field and selection wrappers with Both

`Field`, `SelectedField`, `SelectedPoints`, `FieldSelection` and
`PointsSelection` accept and preserve `MemType::Both` through their owning
`vector`/`box` members. Wrappers do not probe `MemType::Both` or branch on
dual storage; syncs are called unconditionally after modifications and are
safe no-ops for every MemType (copies happen only for CUDA/HIP dual Both).
`FieldT`/`SelectedFieldT`/`SelectedPointsT` `set_mem_type` changes only the
payload (`field`/`points`) and the generic handles forward to that payload; the
embedded `box<Geometry>` is always `Both` (see above). Field/Selected*/SelectedPoints
payloads follow `get_default_mem_type()`, which now defaults to `Cpu` in all
builds (`q_default_mem_type` overridable with `cpu`/`acc`/`uvm`/`comm`/
`comm_acc`, rejecting `both`; an explicit `Uvm`/`Both` label is preserved).
`box`/`boxGeneric` default to `MemType::Both` (empty and value
constructors) while `vector`/`vectorGeneric` keep `get_default_mem_type()`. In CUDA/HIP builds
their whole/range
`sync_to_acc`/`sync_to_cpu` sync the field range and include the whole `geo`
when it is Both (in CPU-only builds the syncs are range-validated no-ops).
`FieldSelection`
`set_mem_type` forwards to `f_rank`, `f_local_idx`, `ranks` and `indices`,
and its whole-object `sync_to_acc()`/`sync_to_cpu()` sync only its Both
members. `PointsSelection` whole/range syncs `xgs` and has `data_acc()`;
`SelectedPoints` whole/range syncs `points`. The explicit Acc accessors are
`get_data_acc`/`get_data_acc_const` and `get_elems_acc`/`get_elems_acc_const`
(`get_data`/`get_elems` stay context-selected). `Field::init(const Field&)`
adopts source labels (including Both) when the uninitialized target payload is
at `get_default_mem_type()` and keeps a pre-set non-default target label;
`Field::operator=` computes the
execution side with `get_copy_exec_mem_type(f0.field, f.field)`,
writes with `qmem_for`, and calls `sync_after_write(f0.field, exec_mem_type)`.
`set_field_from_pointer` has no `is_copy`; it shares an existing owned or
external bank slot found by `memory_view_find_bank_slot` (prefers owned,
errors on metadata mismatch or absent pointer), installs fresh geometry, and
rejects Both, and `set_geo_from_psel(box<Geometry>&, psel)` installs a fresh
`Both` geometry box, while `make_geo_from_psel` reads through a host Cpu copy
of `xgs`.
Selection builders/updaters use `qmem_for` + `sync_after_write`;
`mk_grid_field_selection` builds a host Cpu `FieldRank` then assigns it into
the target and syncs, host loops sync before reads and after writes, and query
functions call `sync_to_cpu` before host reads. `set_field_m` and
`push_back_slow` sync after writes, and selection converters sync host/acc.
A static guard in `test_memtype_both_contract.py` asserts that `core.h`,
`selected-field.cpp` and `core.cpp` contain no `Both` probes or
`.field.mem_type`/`.geo.mem_type` accesses and use
`get_copy_exec_mem_type`/`sync_after_write`/`qmem_for`. In CPU-only builds the
labels, `set_mem_type` forwarding and Field init/operator= rules above are
unchanged, but explicit acc accessors
(`get_data_acc`/`get_elems_acc` and `data_acc`) require `p_acc` (absent;
`get_p_acc()` NULL) and therefore error, while all whole/range syncs validate
their ranges then no-op
(including `FieldSelection` whole-object sync and the Field/Selected geo sync).
In CUDA/HIP builds the acc accessors select the Acc copy and syncs perform the
copies.

## FieldG and SelectedFieldG (legacy single-sided)

```c++
template <typename M>
struct API FieldG : FieldT<M> {
  vector_gpu<M> field_gpu;  // owns GPU/CPU allocation
  QMEM_ORDER mem_order;
  // ...
};
template <typename M>
struct API SelectedFieldG : SelectedFieldT<M> {
  vector_gpu<M> field_gpu;
  QMEM_ORDER mem_order;
  // ...
};
```

`vector_gpu<Ty>` owns a single allocation (`Ty* p`, `size_t n`, `Int GPU`:
1 GPU, 0 CPU, -1 unified, and non-refcounted `is_copy`). `FieldG`/
`SelectedFieldG` inherit `Field`/`SelectedField`; for owned `field_gpu` storage,
`set_ghost_field_pointer` allocates fresh owned `MemoryView` storage with
`adopt_owned(size, target, alignof(M))`, sets the base `Field::n`, copies the
legacy `field_gpu` data in (after `MemoryView::sync_bank()` and `copy_mem`),
releases the legacy `vector_gpu` buffer through its original path, and leaves
`field_gpu` as a non-owning alias (`is_copy=true`); raw-pointer/`vector_gpu`
overload paths alias external storage with `adopt_external` and preserve
in-place writeback. There is no second host copy
or dual host+Acc state, and external aliases do not keep the source allocation
alive; `clear_copy` releases the base record and clears the external handle
without freeing the external buffer.
They reject Both sources/targets, `set_mem_type(Both)`, Base Both pointers/init
and Both in `get_data`/`get_data_const` in both CPU-only and CUDA/HIP builds;
`vector_gpu` rejects Both in `set_mem_type` and `copy_from`/`copy_to` for
`qlat::vector`, `set_field` rejects Both, and representative `vector_utils`
helpers reject Both. Full FieldG dual support would require the legacy ownership
change. `vector_utils`/MPI/QUDAs are not migrated to Both (QUDAs/MPI paths that
extract raw host pointers still need follow-up guards/migration), and
`vector_to_acc` keeps its signature but now copies elements (then restores the
source `mem_type`) instead of using the removed view API. `FieldG::set_ghost_field`/
`SelectedFieldG::set_ghost_field` copy path (`copy_data`) uses `data_acc()` under
`QLAT_USE_ACC` and `data()` in CPU-only builds (where `data_acc()` would error
because there is no `p_acc` member). No HIP toolchain was available; the default, CUDA and cudasupport variants were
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
rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for this
refactor (**gate held**); `lint.py --check` and `git diff --check` were not
rerun for this docs-only pass. The previous task-262 external-memory and
remaining view-API cleanup default, CUDA and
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
task-262 public-surface update. The qlat-utils `test_memtype_both.py` now has
eight tests (the six below plus `test_constant_boxes_use_both_not_uvm` and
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
and low-level API; `get_alignment(MemType::Both)` throws and non-Both
alignments are positive; no `Memory` layout), the public-surface token/inline-policy guard over installed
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
`test_field_public_api.py`. The counts in the paragraphs above are
previous-build evidence, not current. `test_geometry_cow.cpp` reads
`h.memory_view.p` and adds the FieldG owned/external alias, in-place writeback
and `set_field_from_pointer` external-sharing checks. The public layouts are CPU `MemoryView` 16, `vector<int>`
24, `box<int>` 16, `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and
`FieldSelection` 168; CUDA `MemoryView` 24, `vector<int>` 32, `box<int>` 24,
`FieldT<Char>` 72, `SelectedFieldT<Char>` 80 and `FieldSelection` 216. The
internal `Memory` record previously measured 40 bytes CPU-only and 48 bytes
CUDA/HIP with `alignof(Memory) == 8` (`bool is_external_memory` follows `Int
alignment`, private `ref_count` at the end); the memory-policy migration adds
the public `Long view_count` after `is_external_memory`, so the record grew by
8 bytes to 48 bytes CPU-only and 56 bytes CUDA/HIP (measured in build 7), and
it is not part of the installed surface.
The task-236
CPU-only/CUDA wrapper smokes remain recorded and were not rerun through
task-262; there is no committed qlat runtime wrapper test for CPU-only Both. The
memory bank/index-map statics are process-lived (single host thread), the bank
never shrinks, and raw custom kernels/streams outside
`qacc_for`/`qacc_forNB` must respect the host-closure/device-raw model and
synchronize before mutating or freeing captured slots.
`test_geometry_cow.py` has 11 tests (8 static/Cython/example guards including
`test_no_field_selected_view_apis`, the C++ contract compile/run harness and
the Python `swap_sp_cast` return check); the two sibling-tree guards skip in
the qlat-only Nix source build and direct full-tree runs have all 10.
