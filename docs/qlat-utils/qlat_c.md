# `qlat_utils.c` — Central C Extension Loader and API Aggregator

Source: `qlat-utils/qlat_utils/c.py`

> **Note:** Update this document when updating the source file.

## Outline

- Native shared-library loading (`libqlat-utils.so` / `.dylib`)
- Re-export of all public symbols from submodules
- Coordinate operations (integer and floating-point)
- RNG state management
- Matrix types: `WilsonMatrix`, `SpinMatrix`, `ColorMatrix`
- Element types and dtype selection (`DataType`, 23 canonical members)
- MPI / node utilities
- Timer and profiling system
- File-system helpers with caching and sync variants
- QAR archive I/O
- Lattice data container (`LatData` single class + `DataType` selector)

## Overview

`qlat_utils.c` is the single entry point that **loads the compiled C++ shared
library** into the Python process and then **re-exports every public symbol**
from the internal submodules (`timer`, `cutils`, `types`, `coordinate`,
`lat_data`, `rng_state`, `qar`, `mat`).  Importing this module is equivalent
to importing the entire low-level C-backed API of `qlat-utils`.

Before loading the library the module temporarily enables `RTLD_GLOBAL` so
that dependent Cython extensions can resolve symbols from the same shared
object.

## Detailed Sections

### Shared-Library Loading

```python
# Automatically locates and loads libqlat-utils.so (or .dylib on macOS)
# Uses RTLD_GLOBAL so that Cython extensions link against the same object.
```

The path is resolved relative to the package directory under `lib/`.

### Cython/PXD Header Bindings

`everything.pxd` follows the C++ public header split: only
`clear_mem_cache`, `clear_all_caches` and `displayln_malloc_stats` are declared
in the `cdef extern from "qlat-utils/memory.h"` block, while the `vector.h`
block keeps `vector`/`box` and the `cache.h` block keeps `get_all_caches_info`.
The installed `memory.h` is the minimal public memory header (191 lines; includes
`config.h`, `env.h`, `qacc.h`, `qassert.h`, `timer.h`, `<cstddef>` and, at the
end, `<qlat-utils/memory-device.h>` — the installed internal
`memory-device.h`, 146 lines, listed next to `memory.h` in
`qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and
holds the `qacc`/device inline definitions, so both include orders are
self-contained and no non-installed header is included by an installed header;
the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp`);
it exposes `MemoryView`, `get_alignment`, the MemType helpers,
`alloc_mem`/`free_mem`/`copy_mem`/`set_mem`, `get_copy_exec_mem_type`,
`sync_after_write`, the cache-clear functions and the malloc-stat helper.

The installed `memory.h` (191 lines) and `memory-device.h` (146 lines) split
declarations from device definitions. `memory.h` keeps the `MemoryView` layout
fields and all public declarations and includes `<qlat-utils/memory-device.h>`
at the end; `memory-device.h` includes `<qlat-utils/memory.h>`, holds the
`qacc`/device definitions and declares the public
`memory_view_find_bank_slot`. The allowlisted `qacc` items are declared in
`memory.h` and defined inline in `memory-device.h`: `qacc bool
is_both_dual_mem_type`, `qacc MemType get_storage_mem_type`, and `MemoryView`'s
`qacc` `data()`, `data_acc()`, `get_p_acc()` and `null()`. Device-pass special
members are `qacc` declarations under `#ifdef QLAT_IN_ACC` in `memory.h` and
raw/no-map `qacc` definitions in `memory-device.h`; host special members and
`clear()` are `API` declarations in `memory.h` defined out-of-line in
`lib/vector.cpp` under `#ifndef QLAT_IN_ACC`. Neither installed memory header
has inline function definitions or `API inline`; the public-surface guard
enforces this and checks the allowlisted `qacc` markers and external-memory
tokens. All other non-template functions are out-of-line `API` declarations:
`get_alignment`, `get_mem_type_comm_use_acc`, `is_same_mem_type`,
`get_eff_mem_type`, `is_host_accessible`, `is_device_accessible`,
`get_comm_mem_type`, `is_same_comm_mem_type`,
`get_copy_exec_mem_type(MemType, MemType)` and `sync_after_write(MemoryView&,
MemType)` are defined in `lib/vector.cpp`; `displayln_malloc_stats` in
`lib/cache.cpp`; `clear_mem_cache`/`clear_all_caches`,
`alloc_mem`/`free_mem`/`copy_mem`/`set_mem` and the `MemoryView`
clear/bank/adopt methods are out-of-line. `get_alignment` unconditionally
`qassert(mem_type != MemType::Both)`; non-Both env behavior is unchanged,
low-level `alloc_mem`/`free_mem`/`copy_mem`/`set_mem` already assert Both, and
container storage maps through `get_storage_mem_type()` with `(Both and not
is_both_dual_mem_type) ? Cpu : mem_type`.

`Memory` (with `p`, conditional `p_acc`, `Long size`, `mutable MemType
mem_type`, `Int alignment = 1`, `bool is_external_memory = false`, then the
public `Long view_count = 0` after alignment, and the private non-negative
`Long ref_count` at the end) plus
`MemoryStats`/`MemCache`, `alloc_mem_alloc`/`free_mem_free`, the tuning/stat
helpers (`get_mem_chunk_size`, `get_chunked_mem_size`, `get_mem_cache_max_size`,
`get_alloc_mem_max_size`, `get_effective_alignment`, `get_mem_stats`,
`get_mem_cache`; declared `API` there and defined out-of-line in
`lib/vector.cpp`; `get_mem_chunk_size`, `get_mem_cache_max_size` and
`get_mem_cache` reject dual Both and map CPU-only Both through
`get_storage_mem_type`, while `get_effective_alignment` rejects Both through
`get_alignment`), `MemoryViewMap`/`get_memory_view_map`, the host memory bank
and the `memory_view_*` lifecycle helpers live in non-installed
`qlat-utils/qlat_utils/lib/memory-internal.h`; `lib/vector.cpp` and
`lib/cache.cpp` include it. The default `Memory` constructor is an empty record
(`ref_count=0`); the owned constructor `Memory(Long size, MemType, Long
alignment=1)` allocates/owns storage with `ref_count=1` (dual Both allocates
Cpu+Acc and frees the Cpu side on partial failure; zero size is an owned
zero-size typed slot); the explicit-pointer constructor `Memory(void* p, void*
p_acc, Long size, MemType, Long alignment=1)` always wraps external storage
(`is_external_memory=true`, `ref_count=1`) and never allocates/frees. Copy
construction/assignment are deleted; move construction/assignment are
`noexcept`; the destructor frees owned storage; `swap`, `clear`, `reset` and
`clear_storage(target)` are available (`clear_storage` keeps a live zero-size
typed slot, preserves the refcount and never frees external storage). Public
refcount mutators are `add_ref`/`increase_ref_count` and
`release_ref`/`decrease_ref_count`; public accessors include `get_ref_count()`,
`get_p()`, `get_p_acc()`, `get_size()`, `get_mem_type()`, `get_alignment()`,
`data_size()`, `set_zero()`, `copy_from()`, `sync_to_acc()`, `sync_to_cpu()`
and `check_sync_range()`; `get_ref_count()` is the plain non-negative live
count, `is_owned()` is `ref_count > 0 and not is_external_memory`,
`is_external()` is `ref_count > 0 and is_external_memory`, and `is_empty()` is
`ref_count == 0`. An owned last release frees with `Memory::alignment` (both
sides for CUDA/HIP Both) and resets alignment to 1; an external last release
clears the record without freeing. Its internal layout was previously 40 bytes
CPU-only and 48 bytes CUDA/HIP with `alignof(Memory) == 8`; the memory-policy
migration adds the public `Long view_count = 0` after `bool is_external_memory`,
so it grew by 8 bytes to 48 bytes CPU-only and 56 bytes CUDA/HIP (measured in
build 7 by the recompiled sizeof probe; `alignof(Memory) == 8`); it is not part
of the installed
surface, and `alloc_mem`/`free_mem` are called only by `Memory` (and tests).
`Memory::set_mem_type` is a private storage-only friend of `MemoryView`: it
rejects external memory with `qerr` (including same-type/zero-size calls),
allows shared owned slots with the refcount preserved, relabels zero-size or
`is_same_mem_type` slots, and reallocates/copies/swaps for a changed layout.
The `Memory` cppclass is removed from `everything.pxd`; `vector[T]` exposes
`Long n` plus its methods (no `memory_index`), and `box[T]` exposes no fields
(no ``MemoryView` keeps public `memory_index`/`p` and conditional `p_acc`
(`#ifdef QLAT_USE_ACC`; CPU-only 16 bytes, CUDA/HIP 24 bytes), is
standard-layout and not trivially copyable, and is not declared to Cython. Its
bank-facing public declarations are `get_slot_mem_type`, `set_mem_type`,
`set_slot_mem_type` (compatibility alias), `get_slot_size`,
`get_slot_ref_count`, `get_view_count`, `acquire_view`, `release_view`,
`assert_no_host_views(operation)`, `check_set_mem_type(mem_type)`,
`is_slot_owned`, `is_slot_external`, `is_slot_empty`,
`can_write_slot`, `get_storage_p`, `get_storage_p_acc`, `sync_to_acc`,
`sync_to_cpu`, `clear_owned_storage`, `check_consistency`, static `sync_bank`,
the host factory `adopt_owned(Long size, MemType, Long alignment=1)` and
`adopt_external(p, p_acc, size, mem_type, alignment)`, and
`memory_view_find_bank_slot(p, size, mem_type, alignment)` (declared in
`memory-device.h`, defined in `lib/vector.cpp`). `MemoryView::set_mem_type` is
the sole public bank/type-change entry: it validates the live index,
registration and refcount-map size, waits for bank synchronization, calls the
private friend `Memory::set_mem_type`, refreshes `p`/`p_acc` for every
registered `MemoryView` of the slot via `memory_bank_refresh_views`, and
revalidates the slot; `set_slot_mem_type` forwards to it and
`memory_bank_set_mem_type` is removed. `vectorGeneric::set_mem_type` allows
shared owned slots in place and rejects external slots (no detach path); for
non-plain elements it calls `relocate_non_plain_elements` (temporary CPU
copies, destroy old, `MemoryView::set_mem_type`, placement-construct target,
failure cleanup/restore, and `std::terminate` on a restore failure), while
non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`).
`get_view_count()` returns the shared slot's host-view pin count (0 for a
slotless/unregistered handle); `acquire_view()`/`release_view()` increment/
decrement it (normal release is non-throwing); `assert_no_host_views(operation)`
throws the tagged `BufferError`; `check_set_mem_type(target)` is the
non-mutating preflight for the external-`RuntimeError`/active-view
`BufferError` checks. A positive `Memory.view_count` blocks a relocating
`set_mem_type` with the tagged
`BufferError: Memory::set_mem_type: cannot change memory type from ... to ...
while N host view(s) are active` (external memory throws first; same-type is a
no-op).
`adopt_external` validates size,
positive power-of-two alignment within `Int`, and non-NULL storage for nonempty
data; it creates an external `Memory` record with `ref_count=1`, marks
`is_external_memory=true`, maps the pointers and inserts the bank/index-map
slot; CPU-only builds assert `p_acc == NULL`. The old `adopt_borrowed`,
`is_slot_borrowed`, `is_view`, `is_borrowed` and `set_view*` names are removed.
`memory_view_find_bank_slot` matches pointer, size, mem_type and valid
alignment, prefers a matching owned slot over external slots, errors with a
metadata-mismatch message when the pointer exists with different metadata, and
errors when the pointer is absent; the old `find_bank_slot` name is gone.
Host out-of-line paths read/write/swap `p_acc` directly under `#ifdef
QLAT_USE_ACC`; `data()` uses `p` on the host and `get_p_acc()` on the device,
`data_acc()` calls `get_p_acc()` and asserts it is non-NULL (so it errors in
CPU-only builds), and `null()` checks `p == NULL and get_p_acc() == NULL`. Host
`qacc_for`/`qacc_forNB` `[=]` closure copies register/increment in the index
map; device copies copy raw fields with no map/refcount work. All `MemoryAcc`,
`get_memory_bank_acc*`, `memory_bank_acc*`, per-TU symbol, `get_memory_acc` and
`qacc_memory_*` mirror APIs are removed.

A source-wide audit of 83 `.pyx`/`.pxd` files (no `.pyx.in`/`.pxd.in` templates) finds zero
`p_acc`, `memory_bank_alignment`, `memory_bank_`, `memory_index`, `MemoryView`
or `cppclass Memory`; the qlat-utils guard checks all six tokens in its package,
and the qlat guard checks `p_acc`. The qlat-utils `test_memtype_both.py` now
has eight tests (the six below plus `test_constant_boxes_are_both` and
`test_cython_memtype_and_latdata_surface`; the memory-policy migration adds
the `test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views` C++ sections, the
`test_memtype_parser.py` module (4 tests) and
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`): the C++
public-API contract, the public-surface token/inline-policy guard
reading installed `memory.h` + `memory-device.h`, the API/static-state
out-of-line guard, the standalone `memory.h` compile probe, the
`test_memory_device_header_self_contained` `memory-device.h` self-contained
probe compiling it alone and both include orders, and the expanded Cython/PXD
guard); the public-surface guard requires
`adopt_external`/`is_slot_external`/`memory_view_find_bank_slot` and the removal
of the old view/bank names. With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). `get_alignment(MemType::Both)` throws and non-Both
alignments are positive. The public layouts measured in the previous Memory
ownership pass remain `MemoryView` 16/24, `vector` 24/32, `box` 16/24 and typed
`FieldT`/`SelectedFieldT`/`FieldSelection` 56/64/168 CPU-only and 72/80/216
CUDA/HIP (the current generic `Field`/`SelectedField`/`SelectedPoints` handles
are separate type-erased classes); the internal `Memory`
record grew from 40/48 bytes to 48 bytes CPU-only and 56 bytes CUDA/HIP with the
public `Long view_count` (measured in build 7 by the recompiled sizeof probe;
`alignof(Memory) == 8`) and is not part of the installed surface. Under the
task-262 API/static policy,
installed headers declare stateful getters as `API` declarations with
out-of-line definitions and must not define `API inline` or `API static`
function bodies; the `test_api_functions_with_static_state_are_out_of_line`
guard enforces this for installed qlat-utils headers (all 85 `API inline`
removed; 8 CPS-only legacy stripped). Deliberate blockers left inline are the
QUDA-only headers, CPS-only `cps-pio.h`/`cps-utils.h`, the broken
`utils_mcg_reduction.h`, qacc/device/template statics, macro-expanded
`TIMER*`/`SYNC_NODE`/`Qcheck`, the legacy/unbuilt `qlat-analysis.h`, `old/`,
`qlat-grid`/`qlat-cps`, and Cython/PXD.

The memory-policy migration adds Python `set_mem_type(str)`/`get_mem_type()`/
`view_count` on the field/selection handles (`LatData` keeps `view_count` only)
and defines the five `MemType` values (`Cpu=0, Acc=1, Both=2, Comm=3,
CommAcc=4, SIZE=5`); this enum layout is an ABI break for prebuilt code.
The process default `q_default_mem_type` is now `cpu` (accepted:
`cpu`/`acc`/`comm`/`comm_acc`; `both` and invalid names such as `bogus_mem_type`
rejected). External managed pointers are not a qlat `MemType`: `check_mem_type`
reports only `Cpu`/`Acc` and rejects them; the raw `qacc_MallocManaged`/
`qacc_MemcpyDefault`/`qacc_MemoryTypeManaged` pass-through macros remain for
self-managed allocations, and qlat does not call `qacc_MallocManaged`. C++ field/selection
assignment/move/init and selection share/replacement preflights throw tagged
`BufferError` only when the operation would release the **last** reference to
a viewed slot (dropping a shared reference is allowed; test
`test_shared_viewed_selection_metadata_replacement_succeeds`); many Cython
structural helpers check `get_view_count() > 0` unconditionally and `LatData`
mutators raise unconditionally while `view_count > 0`; in-place writes under a
view remain allowed. Current evidence is the task-67 default verification: the default `--group tests` gate exits 0 (all builds), and the Nix install checks report qlat-utils **709 passed, 3356 subtests**, qlat **274 passed, 1133 subtests**, qlat-ref **444 passed, 423 subtests** and repo-tests **7 passed, 2 subtests** (0 skipped). Direct suites report the same test counts (the runtime environment lacks `pytest-subtests`, so direct runs have no subtest counts). The task-67 reduction change was additionally checked in a local `--variant cuda` build: the Nix install check reported qlat **274 passed, 1133 subtests** with the accelerator path on the host GPU, the focused direct run of `test_field_reduce.py` in that environment reported **10 passed, 80 subtests**, and the affected `--cuda` examples (`gf-flow-topo`, `gf-utils`, `field-utils`, `hmc-pions`, `cqlat-fthmc`, `cqlat-selected-field`, `gauge-fixing`, `flow-and-smear`, `smear-api`) plus C++ `field-rng-tests` all passed with zero reference `.log`/`.log.json` changes; cudasupport was not rerun. `lint.py --check` on changed files reports no changes needed and `git diff --check` is clean. Known residual
limitations: the legacy `qlat/qlat/include/qlat/vector_utils/` helpers use
explicit `Cpu`/`Acc` storage and have no managed staging, and are not migrated
to `Both` for payloads; raw host-pointer extraction in
`vector_utils`, MPI and QUDAs paths remains follow-up; external non-owned
payloads (`adopt_external`, `set_field_from_pointer`, `FieldG` raw-pointer
aliases) are non-owning and `Memory::set_mem_type` refuses external memory
(including same-type calls); no HIP toolchain was available. See
[the C++ structure guide](../contents/cpp-structure.md) for the header
ownership and include graph.

### Coordinate Operations

Functions for mapping between lattice coordinates and linear indices, and for
modular / signed-modular arithmetic used in momentum-space and periodic
boundary conditions:

| Function | Description |
|----------|-------------|
| `Coordinate`, `CoordinateD` | Integer and double coordinate types |
| `mod_coordinate(c, L)` | `c mod L` (standard modular) |
| `smod_coordinate(c, L)` | Signed modular: result in `[-L/2, L/2)` |
| `smod_sym_coordinate(c, L)` | Symmetric signed modular |
| `middle_mod_coordinate(c, L)` | Midpoint modular |
| `coordinate_from_index(index, size)` | Map linear index to coordinate tuple |
| `index_from_coordinate(coordinate, size)` | Map coordinate tuple to linear index |

The `_d` variants operate on double-precision coordinates.

### RNG State

`RngState` is a reproducible pseudo-random number generator with a seed
hierarchy.  `get_data_sig` computes a deterministic signature of a data
buffer, and `random_permute` produces a random permutation.

### Matrix Types and Operations

Three fixed-size matrix types used in lattice QCD spin-color algebra:

- **`WilsonMatrix`** — 12×12 complex matrix (spin ⊗ color)
- **`SpinMatrix`** — 4×4 complex matrix (spin space only)
- **`ColorMatrix`** — 3×3 complex matrix (color space only)

Key operations follow a naming convention `mat_<op>_<type1>_<type2>`:

| Prefix | Operation |
|--------|-----------|
| `mat_tr_` | Trace |
| `mat_mul_` | Multiplication |
| `mat_add_` | Addition |

Scalar multiplication uses `mat_mul_a_*`.  Gamma matrices are accessed via
`get_gamma_matrix`.  `wilson_matrix_g5_herm` computes the g5-hermitian
conjugate, and `mat_epsilon_contraction_wm_wm_wm` performs the epsilon
contraction over three Wilson matrices.

### Element Types

`qlat_utils.c` re-exports the canonical `DataType` singleton selector, which is
the only element-type descriptor for public fields and `LatData`. `DataType`
has 23 canonical members: `RealD`, `RealF`, `ComplexD`, `ComplexF`, `Long`,
`Int`, `Char`, `CoordinateD`, `Coordinate`, `ColorMatrix`, `ColorMatrixF`,
`AdjointColorMatrix`, `AdjointColorMatrixF`, `WilsonMatrix`, `WilsonMatrixF`,
`NonRelWilsonMatrix`, `NonRelWilsonMatrixF`, `IsospinMatrix`,
`IsospinMatrixF`, `SpinMatrix`, `SpinMatrixF`, `WilsonVector`, and
`WilsonVectorF`; `Int64t`, `Int32t`, and `Int8t` are input aliases for
`Long`, `Int`, and `Char`. Values are name/identity singletons (not numeric
enums), and `DataType` is exported as `qlat_utils.DataType`,
`qlat_utils.types.DataType`, and `qlat_utils.c.DataType` (and as
`qlat.DataType`).

`Field`, `SelectedField`, and `SelectedPoints` accept any canonical
`DataType`; `LatData` accepts only the 7 base storage dtypes in
`SUPPORTED_DTYPES` (`RealD`, `RealF`, `ComplexD`, `ComplexF`, `Long`, `Int`,
`Char`). Use `f.dtype` / `ld.dtype` to inspect the selected type. The generic
field I/O codec is template-free and works for all `DataType` values; `Char`
uses the additive `.latc` recommendation in the `.lat` family on standalone
files. The C++ enum lives in `data-type.h` with a C++-only `None` sentinel
before the 23 valid members; the legacy element-descriptor classes are not
part of the public API. See [`qlat_types.md`](qlat_types.md),
[`qlat_lat_data.md`](qlat_lat_data.md), and
[`../qlat/qlat_field_types.md`](../qlat/qlat_field_types.md) for the public
APIs.

### MPI / Node Utilities

| Function | Description |
|----------|-------------|
| `get_id_node()` | MPI rank of the current process |
| `get_num_node()` | Total number of MPI processes |
| `sync_node()` | Global MPI barrier |
| `mpi_auto_error(local_error="", priority=0)` | Consensus error selection across ranks (all ranks call; empty ignored; highest priority wins, ties lowest rank; selected message returned byte-exact; single rank returns locally; transport failures throw) |

### Timer and Profiling

A hierarchical, scope-based timer system:

| Function / Class | Description |
|------------------|-------------|
| `Timer` | Start/stop timer (enabled by default) |
| `TimerNone` | No-op timer for disabled timers |
| `timer(name)` | Decorator / context manager |
| `timer_verbose(name)` | Timer that prints on destruction |
| `timer_flops(name, flops)` | Timer with FLOP count for MFLOP/s reporting |
| `get_time()` | Current wall-clock time |
| `get_total_time()` | Elapsed time since start |
| `get_remaining_time()` | Time left before the configured limit |
| `timer_display()` | Print accumulated timer statistics |
| `timer_reset()` | Reset all timer counters |

`displayln` and `displayln_info` are the standard output functions; the latter
prepends MPI rank information.

### File-System Helpers

Wrapper functions that add logging (`_info` suffix), MPI-synchronous variants
(`_sync_node` suffix), and an `is_directory` cache layer:

- `qls`, `qls_all` — directory listing
- `qmkdir`, `qmkdir_p`, `qrename`, `qremove`, `qremove_all`
- `does_file_exist`, `is_directory`, `is_regular_file`
- Cache-aware: `is_directory_cache`, `clear_is_directory_cache`

### QAR Archive I/O

QAR is a simple tar-like archive format used by Qlattice:

- `qar_create`, `qar_extract`, `qar_build_index`
- `QarFile`, `QFile` — file-handle wrappers
- `qcat`, `qcat_bytes`, `qtouch`, `qappend` — convenience I/O
- `compute_crc32` — CRC-32 checksum

### Lattice Data (`LatData`)

`LatData` is a single class for ranked arrays with named dimensions, commonly
used for per-site or per-momentum data.  Its full storage dtype is one of
`DataType.ComplexD` (default), `DataType.RealD`, `DataType.ComplexF`,
`DataType.RealF`, `DataType.Long` or `DataType.Int`
(`DEFAULT_DTYPE`/`SUPPORTED_DTYPES` are exported here; `DataType` itself is
also exported here and from `qlat_utils.types`). `dtype=` arguments accept
`DataType` values only, or `None` where optional;
`DataType.from_str`/`DataType.from_numpy` convert external strings/NumPy dtypes.
`mk_lat_data(info_list, *, dtype=None)` creates a shaped-zero instance;
`load_lat_data(path, *, dtype=None)` reads a `.lat` file on node 0 and
broadcasts it (the dtype is inferred unless an explicit target is given).
`LatData()` is the shape-`()` scalar of `DataType.ComplexD`; there is no
unshaped state.

The old typed Python names (`LatDataRealF`, `LatDataInt`, `LatDataLong`,
`mk_lat_data_real_f`, `mk_lat_data_int`, `mk_lat_data_long`,
`load_lat_data_real_f`, `load_lat_data_int`, `load_lat_data_long`) and dtype
alias strings are removed; the C++ concrete container structs are replaced by
element-tagged `LatDataT<Element>`. See
[`qlat_utils.lat_data`](qlat_lat_data.md) and
[the migration guide](../contents/latdata-migration.md) for details, `.lat`
compatibility, the v1 4-tuple pickle state and the old-pickle rejection
policy.

## Examples

### Load the library and inspect available symbols

```python
import qlat_utils as q

# The module is loaded; all sub-symbols are available
print("Number of MPI nodes:", q.get_num_node())
print("Node ID:", q.get_id_node())
```

### Use coordinate helpers

```python
import qlat_utils as q

size = q.Coordinate([4, 4, 4, 8])
coord = q.coordinate_from_index(13, size)
print("Index 13 ->", coord)           # [1, 3, 0, 0]
idx = q.index_from_coordinate(coord, size)
print("Back to index:", idx)          # 13

disp = q.smod_coordinate(q.Coordinate([3, 0, 0, 0]), q.Coordinate([4, 4, 4, 4]))
print("smod(3, 4) =", disp[0])       # -1
```

### Matrix operations

```python
import qlat_utils as q

gamma = q.get_gamma_matrix(0)        # gamma_0 SpinMatrix
wm = q.WilsonMatrix()                # zero 12x12 matrix
tr = q.mat_tr_wm(wm)                # trace
wm2 = q.mat_mul_wm_wm(wm, wm)       # matrix multiply
wm_herm = q.wilson_matrix_g5_herm(wm)  # g5-hermitian conjugate
```

### Timer usage

```python
import qlat_utils as q

t = q.Timer("my-section")
t.start()
# timed block
t.stop()

@q.timer_verbose_fname("important-function")
def expensive():
    pass
```

### QAR archive

```python
import qlat_utils as q

# Create an archive from a directory
q.qar_create("output.qar", "data_dir")

# Extract it
q.qar_extract("output.qar", "extracted_dir")
```
