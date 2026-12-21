# `qlat_utils.types` — Element Type Descriptors and Buffer Protocol Support

Source: `qlat-utils/qlat_utils/types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [`DataType` Class](#datatype-class)
3. [Buffer Class](#buffer-class)
4. [ElemType Hierarchy](#elemtype-hierarchy)
5. [Matrix Types](#matrix-types)
6. [Scalar Types](#scalar-types)
7. [Type Properties Reference](#type-properties-reference)
8. [Examples](#examples)

---

## Overview

`types` defines the Python-level type descriptors for the fundamental data types used in lattice QCD calculations. It provides:

- **`DataType`** — the six-member singleton selector for LatData storage dtypes (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`), mirroring the C++ `qlat::DataType` enum and bridging to canonical NumPy dtypes via `from_numpy`/`to_numpy`.
- **`Buffer`** — a Cython-level implementation of the Python buffer protocol (`__getbuffer__` / `__releasebuffer__`) that allows C++ memory to be exposed as NumPy-compatible buffers without copying.
- **`ElemType` class hierarchy** — a family of descriptor classes, each encoding the shape, itemsize, format string, and byte-size of a specific C++ lattice type (e.g., `ColorMatrix`, `WilsonMatrix`, `ComplexD`, `RealD`, etc.).

These types serve as metadata bridges between C++ field storage and Python's buffer/NumPy ecosystem.

> **Scope note (`ElemType*` vs. `DataType`):** `ElemType*` remain the
> Field/Selected element-type descriptors with their existing class API,
> registry and C++ Field dispatch, all unchanged in this release. The `LatData`
> dtype system uses the six `DataType` singletons (`ComplexD`, `RealD`,
> `ComplexF`, `RealF`, `Long`, `Int`), which mirror the six-value C++ enum
> `qlat::DataType` in its self-contained installed header
> `qlat-utils/qlat_utils/include/qlat-utils/data-type.h` (independent of
> LatData; includes `complex.h`, `type-traits.h` and `types.h` and is included directly
> by `lat-data.h` and
> `data-view.h`). `DataType` is not `ElemType*`: `ElemType*` are not accepted by
> `LatData(dtype=...)` and raise `TypeError`. The only current bridge is the
> selected-points `to_lat_data`/`from_lat_data` mapping; full migration of
> `ElemType*` to a shared type vocabulary is future work. On the C++ side the
> in-memory container is the element-tagged `LatDataT<T>` (element tags
> `ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`; the old concrete
> `LatData*` structs are removed), the type-erased handle is `LatData`, and
> `DataView` is the non-owning runtime-typed public-field struct (seven public
> fields, no accessors or mutators/kernels; its raw-byte
> `get_data(const DataView&)` overload is declared in `utils.h` (which
> includes `data-view.h`) and defined out-of-line in `lib/utils.cpp` next to
> `get_data(const std::string&)`, not in `data-view.h` itself). The generic
> `DataType` name
> is intentionally a seed for a future qlat-wide type system (a later step),
> not a claim that the full qlat-wide type system exists in this release. See
> [the migration guide](../contents/latdata-migration.md).

Python access:

```python
import qlat_utils as q
```

---

## `DataType` Class

`DataType` is the singleton dtype selector for the six LatData storage dtypes.
It is defined in `qlat_utils.types` and exported from `qlat_utils.types`,
`qlat_utils.c` and the `qlat_utils` top level; `qlat` re-exports it as
`q.DataType` / `q.c.DataType`. Direct `DataType(...)` construction raises
`TypeError`; the six class attributes are the only instances and are not ints.
C++ defines the enum as `enum class DataType : std::uint32_t` in its
installed, self-contained, LatData-independent header `data-type.h` with
`None = 0` (the invalid/absent sentinel, C++-only) and the six valid members
`ComplexD = 1`, `RealD = 2`, `ComplexF = 3`, `RealF = 4`, `Long = 5`,
`Int = 6`; `Long` maps to `int64` and `Int` maps to `int32`. The header
includes `<qlat-utils/complex.h>` (for the six element-tag aliases),
`<qlat-utils/type-traits.h>`, `<qlat-utils/types.h>` and
`<cstdint>`/`<string>`/`<type_traits>`, and is included
directly by `lat-data.h` and `data-view.h`. Include `data-type.h` directly
when only the enum, the `IsBasicLatDataType` specializations or the dtype helpers are
needed. It statically asserts the `std::uint32_t` underlying type, the six
valid values and `None = 0`; the Cython extern enum (`everything.pxd`, six
valid members only) and C++ `LatDataPayload` variant use the same
Long-before-Int order. The Cython `extern enum` is only a binding declaration.
The generic name is intentionally the seed for a future qlat-wide type system.

Element classification and mapping is the header-only `IsBasicLatDataType<M>`
trait. Its primary is in `type-traits.h`: `template <typename M>`, an opaque
`enum class DataType : std::uint32_t;` forward declaration (no `data-type.h`,
`complex.h` or `types.h` include), `value=false`, `is_complex=false`,
`dtype=DataType{}` (value-initialized 0, equal to `DataType::None` once the
enum is defined), `ElementaryType = typename IsBasicDataType<M>::ElementaryType`
and `get_type_name()=="unknown_type"`. Its six full specializations are in
`data-type.h`: `value=true`, the matching `dtype`, `ElementaryType` derived
from the concrete `IsBasicDataType<...>::ElementaryType` (`ComplexD`/`RealD`
-> `RealD`, `ComplexF`/`RealF` -> `RealF`, `Long`/`Int` themselves),
`get_type_name()` equal to `ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`,
and `is_complex` true only for `ComplexD`/`ComplexF`. `data-type.h` includes
`types.h` so those `IsBasicDataType` mappings are visible. Unsupported types
keep `value=false`, `dtype=DataType::None` and `get_type_name()=="unknown_type"`;
their `ElementaryType` follows `IsBasicDataType<M>::ElementaryType` (thus
`char` maps to `Char`, not literal `char`). Because `DataType::None` is an enum
value, not a type, `IsBasicLatDataType<DataType::None>` is invalid template
syntax. The former `is_supported_element_by_lat_data<T>()` and
`data_type_from_element<T>()` helpers are removed (no aliases). The header
also declares the dtype helpers `is_valid_dtype`, `dtype_is_complex`,
`dtype_is_integer`, `dtype_name`, `dtype_from_name` and `can_cast` in
namespace `qlat` (definitions in `lib/lat-data-metadata.cpp`);
`dtype_from_name` returns `DataType` (`None` for unknown names, including
`"None"`), `is_valid_dtype(None)` is false, `dtype_name(None)` rejects with a
tagged `ValueError`, and `can_cast` rejects/false for `None`. `from_typed`/
`as_typed` and the unguarded free element helpers use
`IsBasicLatDataType<T>::value`; `from_typed` uses
`IsBasicLatDataType<T>::dtype`. The former public
`LatDataElementTraits` struct and its six specializations are removed; the
public replacement is `IsBasicLatDataType`. See
[`qlat_lat_data`](qlat_lat_data.md#c-containers-and-dataview) for the element
API and removed-helper notes.

The installed self-contained `type-traits.h` (`qacc.h`, `<cstdint>`, `<string>`
+ `<type_traits>`) owns the defaulted `QLAT_ENABLE_IF` macro, its no-default
`QLAT_ENABLE_IF_ND` companion, and the six generic primary structs
`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`,
`IsDataContainerType` and `IsBasicLatDataType` in `namespace qlat`
(primary-only; all 71 specializations remain in their original headers: 37
`IsBasicDataType` and 2 `IsDataValueType` in qlat-utils `types.h` (net
composition: generic `WilsonVectorT<T>` partial added and dormant
`ColorMatrixT<RealDD>` full specialization removed; includes `RngState`),
1 `IsBasicDataType<Geometry>` in qlat `core.h`, 10 `IsDataVectorType` (8 in
`utils.h`: `Vector`, `std::vector`, `Array`, `ConstVector`, `ConstArray`,
`Handle`, `ConstHandle`, `std::string`; 2 in `vector.h`: `vector`, `box`), 0
`IsGetDataType`, 10
`IsDataContainerType` in the qlat vector-utils headers, 6
`IsBasicLatDataType` in `data-type.h`, and 5 `IsMpiDataType` in `mpi.h`).
`IsDataContainerType` has primary `value=false`, `ElementaryType` and
`get_type_name()` mapping members; its ten wrapper specializations have
conditional `value = IsBasicDataType<inner>::value` (the
`Field`/`SelectedField`/`vector` families use the inner type,
`GaugeFieldT<D>` uses `ColorMatrixT<D>`, and `Propagator4dT<D>` uses
`WilsonMatrixT<D>`), so unsupported-inner wrappers are false. The former
`GetBasicDataType` name is removed (no alias). The new
installed qlat-level `qlat/qlat/include/qlat/type-traits.h` includes only
`<mpi.h>` and `<string>` and defines the `IsMpiDataType` primary; `qlat/mpi.h`
includes it and retains all five specializations (`int8_t`, `int32_t`,
`int64_t`, `RealF`, `RealD`) plus the `is_mpi_datatype`/`get_mpi_datatype`
helpers. `qacc.h` is retained for installed-header compatibility/transitive
include contract; the `is_real`/`is_complex` domain traits stay in
`complex.h`. `qlat::is_same` and `qlat::is_same_v` are
removed: use `std::is_same_v` directly with a direct `<type_traits>` include
(152 direct uses). On NVCC use is value-only (`if constexpr`, static asserts,
macro conditions); ODR-use, address, reference or function-pointer use in
device code is unsupported. In source code (excluding test guards) there are
100 `QLAT_ENABLE_IF` uses, 28 `QLAT_ENABLE_IF_ND` uses and 0 direct
`std::enable_if_t` function guards: 8 LatDataT-related ND uses are in the
private LatData impl, 16 qlat-level ND uses are in `core.h` (the
`SelectedPoints` definition plus 15 out-of-line member definitions), and 4
are in `handle.h` (the `ConstVector`/`ConstArray` definitions plus the
out-of-line `Vector::as_const`/`Array::as_const` definitions). The new
container/matrix guard sites add 6 IF uses in `handle.h`, 2 in `vector.h`, 2
in `mat-vec.h` (`MatrixT`/`MvectorT`) and 2 data-helper guards in `utils.h`.

`IsDataVectorType` has 10 specializations: 8 in `utils.h` (`Vector`,
`std::vector`, `Array`, `ConstVector`, `ConstArray`, `Handle`,
`ConstHandle`, `std::string`) and 2 in `vector.h` (`vector`, `box`).
`IsGetDataType<ConstVector<M>>` and `IsGetDataType<ConstArray<M, N>>` derive
`true` through the generic chain. No new `get_data`/`get_data_const`
overloads were added; the existing 19 mutable and 19 read-only overloads
keep their signatures.

`IsDataValueType` derives its `value`/`is_complex`/`ElementaryType` from
`IsBasicDataType` and retains its two direct specializations in qlat-utils
`types.h`. `Geometry` is registered in `qlat/qlat/include/qlat/core.h`
immediately after the `Geometry` class (and before the Field family) as
`IsBasicDataType<Geometry>` (`value=true`, `is_complex=false`,
`ElementaryType=Char`, `get_type_name()=="Geometry"`), mirroring
`IsBasicDataType<RngState>` in qlat-utils `types.h`; there is no direct
`IsDataValueType<Geometry>` specialization and `IsDataValueType<Geometry>`
derives `true`; `IsDataVectorType<Geometry>` and `IsGetDataType<Geometry>`
also derive `true`. Because Geometry is defined only in qlat `core.h`, the
registration is qlat-level and not part of qlat-utils `types.h`.
`Field` and `SelectedField` class heads and the
`SelectedPoints` forward declaration use
`QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a second defaulted bool;
the `SelectedPoints` definition and 15 out-of-line member definitions (5 for
each class) use `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)`/`... B` with
`Class<M, B>` types. No derived-template guards are added: `FieldM`,
`GaugeFieldT`, and the other derived templates keep their heads and inherit
the base guard, while Cython/pxd one-argument declarations are unchanged.
Default uses mangle as `Field<M, true>`, `SelectedField<M, true>`, and
`SelectedPoints<M, true>`; their own data members are unchanged, but their
embedded owning containers carry the task-260 `MemoryView` layouts
(`vectorGeneric`: `MemoryView memory_view`, `Long n`, CPU-only 24 bytes and
CUDA/HIP 32 bytes; `boxGeneric`: `MemoryView memory_view`, CPU-only 16 bytes and
CUDA/HIP 24 bytes; no inline `Memory`), so the
`Field`/`SelectedField`/`SelectedPoints`/`FieldSelection`/`PointsSelection`
layouts changed (see the layout paragraph below) and a full qlat/Cython rebuild
plus dependent C++ example rebuild is required. Invalid `M` is
SFINAE-rejected for the guarded classes; invalid `M` through unguarded
derived `FieldM<M, ...>` remains a hard base-class error.

Public data containers follow the same constrained-derived pattern.
`handle.h` provides the unguarded generic bases `HandleGeneric`,
`ConstHandleGeneric`, `VectorGeneric`, `ConstVectorGeneric`, `ArrayGeneric`
and `ConstArrayGeneric`; `vector.h` provides `vectorGeneric`/`boxGeneric`.
The memory helpers (`get_eff_mem_type` among them), both `alloc_mem`/both
`free_mem` overloads, `copy_mem`, `set_mem`, `get_copy_exec_mem_type`,
`sync_after_write`, `clear_mem_cache`/`clear_all_caches`,
`displayln_malloc_stats` and `MemoryView` live in the installed minimal
`memory.h` (162 lines; includes `config.h`, `env.h`, `qacc.h`, `qassert.h`,
`timer.h`, `<cstddef>` and, at the end, `<qlat-utils/memory-device.h>` — the
installed internal `memory-device.h`, 146 lines, listed next to `memory.h` in
`qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and
holds the `qacc`/device inline definitions, so both include orders are
self-contained and no non-installed header is included by an installed header;
the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp`;
it does not include `vector.h`, `handle.h`, `utils.h`, `qacc-func.h`, `cache.h`
or STL containers). `MemoryStats`/`MemCache`, `alloc_mem_alloc`/`free_mem_free`,
the tuning helpers (`get_mem_chunk_size`, `get_chunked_mem_size`,
`get_mem_cache_max_size`, `get_alloc_mem_max_size`,
`get_effective_alignment`, `get_mem_stats`, `get_mem_cache`) are declared `API`
in non-installed `qlat-utils/qlat_utils/lib/memory-internal.h` and defined
out-of-line in `lib/vector.cpp` (`get_mem_chunk_size`, `get_mem_cache_max_size`
and `get_mem_cache` reject dual Both via `qassert(not is_both_dual_mem_type)`
and map CPU-only Both through `get_storage_mem_type`; `get_effective_alignment`
rejects Both through `get_alignment`; `get_alloc_mem_max_size`/`get_mem_stats`
take no MemType). `MemoryViewMap`/`get_memory_view_map` and the memory bank are
also in `memory-internal.h`; `lib/vector.cpp` and `lib/cache.cpp` include it.
`vector.h` includes `memory.h` and retains `vector`/`box` using public
`MemoryView` methods; `qacc-func.h` and `cache.h` include `memory.h` (`cache.h`
no longer includes `vector.h`); the old `get_memory()` methods are removed.
`everything.pxd` no longer declares the `Memory` cppclass and keeps only the
`memory.h` extern block with `displayln_malloc_stats`, `clear_mem_cache` and
`clear_all_caches`.

The installed `memory.h` (162 lines) and `memory-device.h` (146 lines) split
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
tokens. Other non-template functions are out-of-line `API` declarations:
`get_alignment`, `get_mem_type_comm_use_acc`, `is_same_mem_type`,
`get_eff_mem_type`, `get_comm_mem_type`, `is_same_comm_mem_type`,
`get_copy_exec_mem_type(MemType, MemType)` and `sync_after_write(MemoryView&,
MemType)` are defined in `lib/vector.cpp`; `displayln_malloc_stats` in
`lib/cache.cpp`; `clear_mem_cache`/`clear_all_caches`,
`alloc_mem`/`free_mem`/`copy_mem`/`set_mem` and the `MemoryView` host/bank/adopt
methods are out-of-line. `get_alignment` unconditionally `qassert(mem_type !=
MemType::Both)`; non-Both env behavior is unchanged, low-level
`alloc_mem`/`free_mem`/`copy_mem`/`set_mem` already assert Both, and container
storage maps through `get_storage_mem_type()` with `(Both and not
is_both_dual_mem_type) ? Cpu : mem_type`; `is_same_mem_type`/
`get_eff_mem_type` use `is_both_dual_mem_type`, `MemoryView::data_acc()`
delegates to `get_p_acc()`, the `p_acc` swap is collapsed into one final swap,
and `MemCache::init` asserts not dual Both and labels storage via
`get_storage_mem_type`; the tuning/stat/mem-cache helpers are declared `API` in
`memory-internal.h` with out-of-line definitions in `lib/vector.cpp`.

`MemoryView` has exactly public `Long memory_index = -1`, `void* p = NULL`,
and `void* p_acc = NULL` only under `#ifdef QLAT_USE_ACC` (16 bytes CPU-only,
24 bytes CUDA/HIP); it has no `mem_type`, `size`, `n`, refcount or map node,
is standard-layout and is not trivially copyable. Its bank-facing public
declarations are `get_slot_mem_type`, `set_mem_type`, `set_slot_mem_type`
(compatibility alias), `get_slot_size`, `get_slot_ref_count`, `is_slot_owned`,
`is_slot_external`, `is_slot_empty`, `can_write_slot`, `get_storage_p`,
`get_storage_p_acc`, `sync_to_acc`, `sync_to_cpu`, `clear_owned_storage`,
`check_consistency`, static `sync_bank`, the host factory
`adopt_owned(Long size, MemType, Long alignment=1)` (allocates and owns a fresh
slot through `Memory`'s owned constructor) and
`adopt_external(p, p_acc, size, mem_type, alignment)`, and
`memory_view_find_bank_slot(p, size, mem_type, alignment)` (declared in
`memory-device.h`, defined in `lib/vector.cpp`). `MemoryView::set_mem_type` is
the sole public bank/type-change entry: it validates the live index,
registration and refcount-map size, waits for bank synchronization, calls the
private friend `Memory::set_mem_type` (storage-only, no index/map propagation),
refreshes `p`/`p_acc` for every registered `MemoryView` of the slot via
`memory_bank_refresh_views`, and revalidates the slot; `set_slot_mem_type`
forwards to it, and the old `memory_bank_set_mem_type` is removed.
`Memory::set_mem_type` rejects external memory with `qerr` including same-type
and zero-size calls, allows shared owned slots, preserves `ref_count`, relabels
zero-size or `is_same_mem_type` slots, and for a changed layout allocates/copies
a temporary `Memory` and swaps. `adopt_external` validates size, positive
power-of-two alignment within `Int`, and non-NULL storage for nonempty data; it
creates an external `Memory` record with `ref_count=1`, marks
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
CPU-only builds), and `null()` checks `p == NULL and get_p_acc() == NULL`.

`struct API Memory` is internal to `lib/memory-internal.h`; its public fields
are, in order, `p`, conditional `p_acc`, `Long size`, `mutable MemType
mem_type`, `Int alignment = 1`, `bool is_external_memory = false`, then one
private non-negative `Long ref_count` at the end (friends `MemoryView` and the
four `memory_view_*` helpers). Its layout remains 40 bytes CPU-only and 48 bytes
CUDA/HIP with `alignof(Memory) == 8`; it is not part of the installed ABI. The
default constructor is an empty record (`ref_count=0`); the owned constructor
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
changed layout allocates/copies a temporary `Memory` and swaps.

`vectorGeneric<M>` has `MemoryView memory_view; Long n = 0;` and
`boxGeneric<M>` has `MemoryView memory_view;` only (CPU-only 24/16 bytes,
CUDA/HIP 32/24 bytes); neither embeds `Memory` or has direct
`memory_index`/`mem_type` fields. `get_memory_index()` returns
`memory_view.memory_index`; host-only `get_mem_type()` reads the slot through
the public `MemoryView`. Copy construction and box-handle copies
share/register; moves transfer and leave the source empty; deep copy
assignment and `std::vector` assignment require an empty or sole-owned
destination. `clear()`/`init()`/`resize(0)` and `set_mem_type()` preserve
types through bank-backed zero-size typed-empty slots. `set_mem_type` accepts
shared owned slots in place and rejects external slots; there is no detach
path. For plain elements, `vectorGeneric::set_mem_type` calls
`MemoryView::set_mem_type`; for non-plain elements it calls
`relocate_non_plain_elements(target)`: copy-construct the old elements into a
temporary CPU-owned `MemoryView`, destroy the old elements, change the shared
slot through `MemoryView::set_mem_type` (the sole bank entry),
placement-copy-construct the target elements in the new storage, and destroy
the temporary; a copy/construction failure cleans up the temporary and restores
the old type/data in the same slot (refcount/index preserved), while a failure
during the restore path calls `std::terminate`. Non-plain `vectorGeneric`
storage is placement-constructed/destroyed; handle-bearing metadata requested
as `Acc`/`CommAcc` uses managed `Uvm` while Cpu/Comm/Uvm targets are kept.
`boxGeneric` has no element-lifetime support for non-plain `M`: it performs raw
`copy_mem`/storage operations without construction or destruction, so non-plain
box use is unsupported and not lifetime-safe; use `vectorGeneric` for non-plain
elements. All `set_view*` methods are removed; cheap byte-cast sharing is
`qlat::vector_share_cast` (used by `as_type` and selected-field projections),
and `qswap`/`qswap_cast` swap `MemoryView`/`n`.

The host bank is the single out-of-line `std::vector<Memory>&`; empty indices
are reused LIFO; `memory_bank_sync()` is wait-only,
`memory_bank_refresh_views(index)` recomputes and propagates `p`/`p_acc`, and
`memory_bank_clear_owned_storage(index, target)` (sole-owned only) calls
`Memory::clear_storage(target)`: owned storage is released, external storage is
never freed, and the zero-size typed slot/refcount/map entry are retained.

The
DSO-local index map is `MemoryViewMap = std::map<Long,
std::set<MemoryView*>>`, exposed read-only by `get_memory_view_map()`
(host-only); a live owned or external slot with count N has exactly N
registered live host views; empty slots and index -1 are absent; device copies
are not registered.

Strict access: host uses `p`, device uses `get_p_acc()`/`p_acc`; a missing
required pointer gives a tagged host error or device assert with no fallback
and no `MemType`/Both probe; Cpu/Comm have host only, Acc/CommAcc have Acc only
in CUDA/HIP (CPU-only `get_p_acc()` is NULL), Uvm has both in CUDA (host only in
CPU-only), Both has host+Acc in CUDA (host only in CPU-only); typed empty/default
direct data access errors, while zero-element `get_data*` returns an empty
`Vector`. All `MemoryAcc`, `get_memory_bank_acc*`, `memory_bank_acc*`, per-TU
symbol/helper, `get_memory_acc` and `qacc_memory_*` mirror APIs are removed; the
old mirror/two-TU test files are removed; `qacc_forNB` launches directly,
`qacc_for` keeps `qacc_barrier`, and no RDC is required. `qacc_forNB` is
asynchronous: callers must not mutate/free captured slots until synchronized;
last release/`set_mem_type` wait, other mutations need caller sync. User
`MemType::Uvm` storage and `qacc_MallocManaged` are unchanged and unrelated to
the removed bank mirror. `Field` assignment uses
`get_copy_exec_mem_type`/`sync_after_write`; `set_field_from_pointer` has no
`is_copy` and shares an existing bank slot found by
`memory_view_find_bank_slot` (prefers owned; metadata mismatch or absent
pointer errors), rejects Both and installs fresh geometry. `FieldG`/`SelectedFieldG` Base `field` uses `adopt_owned` for the owned
`field_gpu` path: it allocates fresh owned `MemoryView` storage with
`adopt_owned(size, target, alignof(M))`, sets the base `field.n`, copies the
legacy `field_gpu` data into it (after `MemoryView::sync_bank()` and
`copy_mem`) and releases the legacy `vector_gpu` buffer through its original
path; `field_gpu` then aliases the base storage (`is_copy=true`). Raw-pointer/
`vector_gpu` overloads and `set_field(Field<M>&, M*, ...)` alias external
storage with `adopt_external` and preserve in-place writeback; external aliases
do not keep the source allocation alive, and `clear_copy` releases the base
record and clears the external handle without freeing the external buffer.
`FieldG::set_ghost_field`/`SelectedFieldG::set_ghost_field` copy path
(`copy_data`) uses `data_acc()` under `QLAT_USE_ACC` and `data()` in CPU-only
builds (where `data_acc()` would error because there is no `p_acc` member).

No bank, map or `MemoryView` internals are exposed to Cython; Cython code uses
`data()`/`size()`/`get_memory_index()` and never `.memory`. A source-wide audit
of 83 `.pyx`/`.pxd`/`.pyx.in`/`.pxd.in` files finds zero `p_acc`,
`memory_bank_alignment`, `memory_bank_`, `memory_index`, `MemoryView` or
`cppclass Memory`; the qlat-utils guard checks all six tokens in its package,
and the qlat guard checks `p_acc`. The public layouts remain `MemoryView`
16/24, `vector` 24/32, `box` 16/24 and measured Field/SelectedField/
FieldSelection 56/64/168 CPU-only and 72/80/216 CUDA/HIP. `test_memtype_both.cpp`
includes `memory.h` before `vector.h` and asserts the public layouts,
external-adoption/bank-sharing lifecycle and
strict-access/Both/qacc/alloc-alignment/low-level API contract (including
`get_alignment(MemType::Both)` throws and non-Both alignments are positive), not
a `Memory` layout; `test_memtype_both.py` has six tests (C++ contract,
public-surface token/inline-policy guard over installed `memory.h` +
`memory-device.h`, the API/static-state out-of-line guard, standalone
`memory.h` compile probe, `test_memory_device_header_self_contained`,
expanded Cython/PXD guard), and the public-surface guard requires
`adopt_external`/`is_slot_external`/`memory_view_find_bank_slot` and the removal
of the old view/bank names. With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). The task-260 ABI break from inline-`Memory` handles
and earlier `MemoryAcc`/unconditional-`p_acc` layouts remains historical. Under
the task-262 API/static policy, installed headers declare stateful getters as
`API` declarations with out-of-line definitions and must not define `API
inline` or `API static` function bodies; the
`test_api_functions_with_static_state_are_out_of_line` guard enforces this for
installed qlat-utils headers (all 85 `API inline` removed; 8 CPS-only legacy
stripped). Deliberate blockers left inline are the QUDA-only headers, CPS-only
`cps-pio.h`/`cps-utils.h`, the broken `utils_mcg_reduction.h`,
qacc/device/template statics, macro-expanded `TIMER*`/`SYNC_NODE`/`Qcheck`, the
legacy/unbuilt `qlat-analysis.h`, `old/`, `qlat-grid`/`qlat-cps`, and
Cython/PXD.

`MemType::Both` is a container-only label: in CUDA/HIP builds it owns dual
Cpu + Acc storage in the internal `Memory` record (`p`/`p_acc`;
`get_eff_mem_type(Both)` is `Acc`), while in CPU-only builds it behaves as Cpu
(one Cpu allocation in the internal `Memory` record's `p`, no `p_acc` field,
`get_eff_mem_type(Both)` is `Cpu`, explicit acc accessors require `p_acc`
(absent; `get_p_acc()` NULL) and error, sync is a range-validated no-op); never
Uvm. It has `show`/`read` `"both"`, `q_default_mem_type=both` rejected, no
`_both` knobs/caches (reuse Cpu/Acc), strict explicit-only
`sync_to_acc`/`sync_to_cpu` that are safe for every MemType (copy only for
CUDA/HIP dual Both, no Both-requiring assert) and explicit
`data_acc`/`get_data_acc*` requiring `p_acc` (absent in CPU-only builds); raw
views reject Both, and Field/selection wrappers call sync unconditionally
without probing Both. See `docs/contents/cpp-structure.md` and
`docs/contents/qlat-core.md` for the full API and Field/Selected propagation.
Under the task-262 API/static policy, installed headers declare stateful
getters as `API` declarations with out-of-line definitions and must not define
`API inline` or `API static` function bodies; the
`test_api_functions_with_static_state_are_out_of_line` guard enforces this for
installed qlat-utils headers (all 85 `API inline` removed; 8 CPS-only legacy
stripped). Deliberate blockers left inline are the QUDA-only headers, CPS-only
`cps-pio.h`/`cps-utils.h`, the broken `utils_mcg_reduction.h`, qacc/device/template
statics, macro-expanded `TIMER*`/`SYNC_NODE`/`Qcheck`, the legacy/unbuilt
`qlat-analysis.h`, `old/`, `qlat-grid`/`qlat-cps`, and Cython/PXD.

`handle.h` includes `type-traits.h` and needs the `IsDataValueType<M>`
specializations visible before public wrappers are instantiated: include
`types.h` (or a header that includes it) first; the generic bases remain usable
without data traits.

`IsMatrixVectorElementType<T>` in `mat-vec.h` is true exactly for `RealD`,
`RealF`, `ComplexD` and `ComplexF`; `MatrixT` and `MvectorT` class heads use
it with a second defaulted bool, while their `IsBasicDataType`
specializations still derive `value`/`ElementaryType` from
`IsBasicDataType<T>` (which agrees for the allowed four).
`IsBasicDataType<WilsonVectorT<T>>` is a generic partial specialization
constrained by `IsMatrixVectorElementType<ComplexT<T>>::value`:
`WilsonVectorT<RealD>`/`<RealF>` are data-valued and their public
`ConstHandle` is valid, while `WilsonVectorT<RealDD>` is excluded. `RealDD`
remains a scalar double-double type for vector-utils/tests/ldouble; the
dormant `IsBasicDataType<ColorMatrixT<RealDD>>` full specialization is
removed.

The minimal `lat-data.h` includes `complex.h`, `data-type.h` and
`type-traits.h` directly. `LatDataT` has the direct class-head
`QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` guard (second
defaulted bool class parameter; in-class `static_assert` retained; layout
unchanged); the 29 element helpers and 14 split definitions are unguarded
plain templates. The closed helper definitions (including `get_data_const`),
the 5 `LatDataT` member definitions and the 3
`LatData::as_typed`/`from_typed` definitions live in the private
`lib/lat-data-templates-impl.h` with explicit instantiations in
`lib/lat-data-templates.cpp`; the 5 out-of-line member definitions and 3
complex-factor operator definitions use `QLAT_ENABLE_IF_ND` (8 uses, all in
the impl, 0 in the header); the 5 non-template `LatDim` helpers
(`lat_info_size`, `lat_dim_idx(Long)`, `idx_name`, `operator==`, `operator!=`)
are `API` definitions in `lib/lat-data.cpp`. `lat-data-func.h` holds the 5
open-`VecS`/3 complex-factor header templates and declarations, with no public
constants, status/error enums or exception structs (the four
header/glimpse constants are private; 0 `inline ` definitions, 0 member
definitions, 0 `QLAT_ENABLE_IF_ND`); `lat_info_size` and `lat_data_size` keep
their defaults only in the header declarations. Read-only accessors return
`ConstVector` (`get_elems_const`, `lat_data_get_const`, the 19 `get_data_const`
overloads); mutable `get_elems` and `get_data` and write paths remain `Vector`,
`Field` signatures are unchanged, and `Vector::as_const()` is one-way.

| Member | C++ enum value | Canonical `np.dtype` | C++ element tag | Complex |
|---|---|---|---|---|
| `DataType.ComplexD` | `qlat::DataType::ComplexD = 1` | `complex128` | `ComplexD` | yes |
| `DataType.RealD` | `qlat::DataType::RealD = 2` | `float64` | `RealD` | no |
| `DataType.ComplexF` | `qlat::DataType::ComplexF = 3` | `complex64` | `ComplexF` | yes |
| `DataType.RealF` | `qlat::DataType::RealF = 4` | `float32` | `RealF` | no |
| `DataType.Long` | `qlat::DataType::Long = 5` | `int64` | `Long` | no |
| `DataType.Int` | `qlat::DataType::Int = 6` | `int32` | `Int` | no |

| Operation | Behaviour |
|---|---|
| `DataType.ComplexD`, `.RealD`, `.ComplexF`, `.RealF`, `.Long`, `.Int` | the six singletons; identity, equality (`==`) and hash are by member |
| `DataType(...)` | raises `TypeError`; instances are not `int` |
| `DataType.from_str(value)` | member names only; non-`str` raises `TypeError`; any other string raises `ValueError` |
| `DataType.from_numpy(value)` | converts via canonical `np.dtype(value).name`; accepts `np.dtype`, canonical/NumPy strings (including byte-order forms), NumPy scalar classes and other dtype-like values for the six supported dtypes; `None` or invalid dtype raises `TypeError`; a valid but unsupported dtype raises `ValueError` (listing the supported `DataType` member names); a `DataType` value raises `TypeError` |
| `dt.to_str()`, `str(dt)` | member name (`"ComplexD"`, `"RealD"`, ...) |
| `repr(dt)` | `DataType.<member>` |
| `dt.to_numpy()` | canonical native `np.dtype` |
| `copy.copy(dt)`, `copy.deepcopy(dt)`, pickle | preserve the singleton (`__reduce__` uses `DataType.from_str`) |
| `DataType.from_enum(enum)`, `dt.to_enum()` | Cython bridges to/from the C++ enum (`data_type_from_enum` / `data_type_to_enum` helpers) |

`DataType.from_str("ComplexD")` returns `DataType.ComplexD`;
`DataType.from_str("complex128")` raises `ValueError`. The NumPy bridge is
`DataType.from_numpy("complex128")`, `DataType.from_numpy(np.dtype("complex128"))`
or `DataType.from_numpy(np.complex128)`, each returning `DataType.ComplexD`.
`dt.to_numpy()` is the only place where a `DataType` produces a `np.dtype`
directly; `LatData.dtype` itself is always a `DataType`, while
`LatData.to_numpy().dtype` and `np.asarray(ld).dtype` remain `np.dtype`.
Canonical NumPy dtype strings are confined to this NumPy bridge
(`from_numpy`/`to_numpy` and NumPy-facing displays); the pickle v1 state, CLI
diagnostics, C++ `dtype_name`/`dtype_from_name`, and LatData error messages
use `DataType` member names.

`DEFAULT_DTYPE` (`DataType.ComplexD`) and `SUPPORTED_DTYPES` (the six-member
tuple in table order) are exported from `qlat_utils.lat_data` and re-exported
at the package top level; they are `DataType` values, not `np.dtype` objects.
Every `dtype=` argument in `LatData` accepts `DataType` only (or `None` where
the argument is optional); strings, `np.dtype` objects, NumPy scalar classes
and `ElemType*` values raise `TypeError`.

On the C++ side, `DataType` helpers in namespace `qlat` are
`is_valid_dtype(DataType)`, `dtype_is_complex(DataType)`,
`dtype_is_integer(DataType)`, `dtype_name(DataType)`, `dtype_from_name(name)`
(returns `DataType`; unknown names, including `"None"`, return `None`) and
`can_cast`; the old enum names
`Complex128`/`Float64`/`Complex64`/`Float32`/`Int32`/`Int64` are removed.
`dtype_name` returns the member name, `dtype_from_name` accepts member names
only, `is_valid_dtype(None)` is false and `dtype_name(None)` rejects with a
tagged `ValueError`.
See [`qlat_lat_data`](qlat_lat_data.md#datatype-class) for the `LatData` API and
[the migration guide](../contents/latdata-migration.md) for the mapping.

---

## Buffer Class

```cython
cdef class Buffer:
    def __cinit__(self, object obj=None, int ndim=1, int itemsize=1,
                  char* fmt=NULL, char* buf=NULL)
```

A Cython extension type that implements the Python buffer protocol. Instances are not typically created directly by users; they are used internally by field types to expose their data as buffer-compatible objects.

### Constructor Parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `obj` | `object` | `None` | Parent object that owns the memory. Its `release_buffer()` method is called when the buffer is released. |
| `ndim` | `int` | `1` | Number of dimensions |
| `itemsize` | `int` | `1` | Size in bytes of a single element |
| `fmt` | `char*` | `NULL` | Format string for the buffer protocol (e.g. `'Zd'` for complex double) |
| `buf` | `char*` | `NULL` | Pointer to the raw memory |

### Internal Methods

| Method | Description |
|---|---|
| `set_buffer(buffer, flags)` | Populate a `Py_buffer` struct for the buffer protocol |
| `set_dim_size(dim, size)` | Set the size of dimension `dim` |
| `update_strides_from_shape()` | Compute C-contiguous strides from the current shape |
| `get_len()` | Return total byte length (`itemsize * product of shape`) |

### Buffer Protocol

`Buffer` implements `__getbuffer__` and `__releasebuffer__`, making it compatible with `memoryview`, `np.asarray()`, and any Python API that accepts the buffer protocol. When the buffer is released, the parent object's `release_buffer()` method is called.

The stride and length computations are overflow-safe for accepted shapes:
`update_strides_from_shape()` saturates a stride at `PY_SSIZE_T_MAX` when the
product would overflow (all strides stay non-negative) and `get_len()` returns
`0` for any zero-size shape before a huge product can overflow.  Normal shapes
keep their original row-major strides and byte length (for example float64
shape `(0, 2)` has strides `(16, 8)`).  This is the BUG-1 fix; for a legal
huge-empty shape such as `(0, 2147483647, 2147483647)`, `memoryview` works with
the saturated strides while `np.asarray` raises NumPy's "array is too big"
limit.  See
[`qlat_lat_data.md`](qlat_lat_data.md#huge-empty-metadata-limitation).

---

## ElemType Hierarchy

`ElemType` is the base class for all element type descriptors. Each subclass encodes the metadata for a specific C++ lattice data type.

```python
class ElemType:
    name = ""
```

All subclasses provide the following class-level attributes:

| Attribute | Type | Description |
|---|---|---|
| `name` | `str` | Human-readable type name |
| `sizeof_m` | `int` | Total byte size of the C++ type |

All subclasses also provide the following Python-accessible static methods (wrappers around the internal `cdef` methods):

| Method | Return Type | Description |
|---|---|---|
| `py_format()` | `str` | Buffer protocol format string (e.g., `'Zd'` for complex double) |
| `py_itemsize()` | `int` | Byte size of one scalar element |
| `py_ndim()` | `int` | Number of dimensions |
| `py_shape()` | `tuple` | Dimension sizes |
| `py_size()` | `int` | Total byte size of the type |

---

## Matrix Types

These types represent 2D matrix structures used in lattice QCD calculations. All use `ComplexD` (complex double, `'Zd'`) as their scalar element type, so an item occupies 16 bytes.

### `ElemTypeColorMatrix`

3×3 complex color matrix. Used for SU(3) gauge links.

| Property | Value |
|---|---|
| `name` | `"ColorMatrix"` |
| `ndim` | `2` |
| `shape` | `(3, 3)` |
| `itemsize` | 16 bytes |
| `size` | 144 bytes |

### `ElemTypeWilsonMatrix`

12×12 complex Wilson (Dirac-spinor × color) matrix.

| Property | Value |
|---|---|
| `name` | `"WilsonMatrix"` |
| `ndim` | `2` |
| `shape` | `(12, 12)` |
| `itemsize` | 16 bytes |
| `size` | 2304 bytes |

### `ElemTypeNonRelWilsonMatrix`

6×6 complex non-relativistic Wilson matrix.

| Property | Value |
|---|---|
| `name` | `"NonRelWilsonMatrix"` |
| `ndim` | `2` |
| `shape` | `(6, 6)` |
| `itemsize` | 16 bytes |
| `size` | 576 bytes |

### `ElemTypeIsospinMatrix`

2×2 complex isospin matrix.

| Property | Value |
|---|---|
| `name` | `"IsospinMatrix"` |
| `ndim` | `2` |
| `shape` | `(2, 2)` |
| `itemsize` | 16 bytes |
| `size` | 64 bytes |

### `ElemTypeSpinMatrix`

4×4 complex Dirac spin matrix.

| Property | Value |
|---|---|
| `name` | `"SpinMatrix"` |
| `ndim` | `2` |
| `shape` | `(4, 4)` |
| `itemsize` | 16 bytes |
| `size` | 256 bytes |

### `ElemTypeWilsonVector`

12-component complex Wilson vector (Dirac spin × color).

| Property | Value |
|---|---|
| `name` | `"WilsonVector"` |
| `ndim` | `1` |
| `shape` | `(12,)` |
| `itemsize` | 16 bytes |
| `size` | 192 bytes |

---

## Scalar Types

These types represent scalar (0-dimensional) primitive types.

### `ElemTypeComplexD`

Complex double precision (`std::complex<double>`).

| Property | Value |
|---|---|
| `name` | `"ComplexD"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'Zd'` |
| `itemsize` | 16 bytes |

### `ElemTypeComplexF`

Complex single precision (`std::complex<float>`).

| Property | Value |
|---|---|
| `name` | `"ComplexF"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'Zf'` |
| `itemsize` | 8 bytes |

### `ElemTypeRealD`

Double precision real (`double`).

| Property | Value |
|---|---|
| `name` | `"RealD"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'d'` |
| `itemsize` | 8 bytes |

### `ElemTypeRealF`

Single precision real (`float`).

| Property | Value |
|---|---|
| `name` | `"RealF"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'f'` |
| `itemsize` | 4 bytes |

### `ElemTypeLong`

64-bit signed integer (`Long`).

| Property | Value |
|---|---|
| `name` | `"Long"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'q'` |
| `itemsize` | 8 bytes |

### `ElemTypeInt`

32-bit signed integer (`int`).

| Property | Value |
|---|---|
| `name` | `"Int"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'i'` |
| `itemsize` | 4 bytes |

### `ElemTypeChar`

Signed character (`char`).

| Property | Value |
|---|---|
| `name` | `"Char"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'b'` |
| `itemsize` | 1 byte |

### `ElemTypeInt64t`

64-bit signed integer (`int64_t`).

| Property | Value |
|---|---|
| `name` | `"Int64t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'q'` |
| `itemsize` | 8 bytes |

### `ElemTypeInt32t`

32-bit signed integer (`int32_t`).

| Property | Value |
|---|---|
| `name` | `"Int32t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'i'` |
| `itemsize` | 4 bytes |

### `ElemTypeInt8t`

8-bit signed integer (`int8_t`).

| Property | Value |
|---|---|
| `name` | `"Int8t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'b'` |
| `itemsize` | 1 byte |

---

## Type Properties Reference

> **Note:** The tables below document the full type metadata. `name` and `sizeof_m` are class attributes. `py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, and `py_size()` are Python-accessible static methods (wrappers around internal `cdef` methods).

### Matrix Types Summary

| Type | Name | Shape | Item Format | Element Size | Total Size |
|---|---|---|---|---|---|
| `ElemTypeColorMatrix` | `ColorMatrix` | `(3, 3)` | `Zd` | 16 B | 144 B |
| `ElemTypeWilsonMatrix` | `WilsonMatrix` | `(12, 12)` | `Zd` | 16 B | 2304 B |
| `ElemTypeNonRelWilsonMatrix` | `NonRelWilsonMatrix` | `(6, 6)` | `Zd` | 16 B | 576 B |
| `ElemTypeIsospinMatrix` | `IsospinMatrix` | `(2, 2)` | `Zd` | 16 B | 64 B |
| `ElemTypeSpinMatrix` | `SpinMatrix` | `(4, 4)` | `Zd` | 16 B | 256 B |
| `ElemTypeWilsonVector` | `WilsonVector` | `(12,)` | `Zd` | 16 B | 192 B |

### Scalar Types Summary

| Type | Name | Format | Size |
|---|---|---|---|
| `ElemTypeComplexD` | `ComplexD` | `Zd` | 16 B |
| `ElemTypeComplexF` | `ComplexF` | `Zf` | 8 B |
| `ElemTypeRealD` | `RealD` | `d` | 8 B |
| `ElemTypeRealF` | `RealF` | `f` | 4 B |
| `ElemTypeLong` | `Long` | `q` | 8 B |
| `ElemTypeInt` | `Int` | `i` | 4 B |
| `ElemTypeChar` | `Char` | `b` | 1 B |
| `ElemTypeInt64t` | `Int64t` | `q` | 8 B |
| `ElemTypeInt32t` | `Int32t` | `i` | 4 B |
| `ElemTypeInt8t` | `Int8t` | `b` | 1 B |

---

## Examples

### Querying Type Metadata

```python
import qlat_utils as q
from qlat_utils.types import ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeRealD

# ColorMatrix: 3x3 complex double, total size 144 bytes
print(ElemTypeColorMatrix.name)       # "ColorMatrix"
print(ElemTypeColorMatrix.sizeof_m)   # 144

# WilsonMatrix: 12x12 complex double
print(ElemTypeWilsonMatrix.name)      # "WilsonMatrix"
print(ElemTypeWilsonMatrix.sizeof_m)  # 2304

# Scalar type
print(ElemTypeRealD.name)            # "RealD"
print(ElemTypeRealD.sizeof_m)        # 8
```

### Buffer Protocol Usage

The `Buffer` class is used internally by field types. A typical pattern:

```python
import numpy as np
import qlat_utils as q
from qlat_utils.types import Buffer, ElemTypeComplexD

# Buffer is typically created internally by field objects.
# When a field exposes its data via the buffer protocol,
# NumPy can access it without copying:
#   arr = np.asarray(field_buffer)
# The parent object controls memory lifetime via release_buffer().
```

### Using ElemType for Array Construction

```python
import numpy as np
from qlat_utils.types import ElemTypeColorMatrix

# Construct a zero-filled array matching the ColorMatrix layout
# ColorMatrix is 3x3 complex double (sizeof_m = 144 bytes)
shape = (3, 3)
dtype = np.complex128                 # matches 'Zd' format
mat = np.zeros(shape, dtype=dtype)
print(mat.nbytes)                     # 144, matches ElemTypeColorMatrix.sizeof_m
```

### Querying Type Properties via Python-Accessible Methods

All ElemType subclasses expose `py_format()`, `py_itemsize()`, `py_ndim()`,
`py_shape()`, and `py_size()` as static methods callable from Python:

```python
from qlat_utils.types import ElemTypeColorMatrix, ElemTypeWilsonMatrix
from qlat_utils.types import ElemTypeComplexD, ElemTypeRealD, ElemTypeLong

# ColorMatrix: 3x3 complex double
assert ElemTypeColorMatrix.py_ndim() == 2
assert ElemTypeColorMatrix.py_shape() == (3, 3)
assert ElemTypeColorMatrix.py_itemsize() == 16
assert ElemTypeColorMatrix.py_size() == 144
assert ElemTypeColorMatrix.py_format() == 'Zd'

# WilsonMatrix: 12x12 complex double
assert ElemTypeWilsonMatrix.py_ndim() == 2
assert ElemTypeWilsonMatrix.py_shape() == (12, 12)
assert ElemTypeWilsonMatrix.py_itemsize() == 16
assert ElemTypeWilsonMatrix.py_size() == 2304

# Scalar types have ndim == 0 and empty shape
assert ElemTypeComplexD.py_ndim() == 0
assert ElemTypeComplexD.py_shape() == ()
assert ElemTypeComplexD.py_itemsize() == 16
assert ElemTypeComplexD.py_size() == 16

assert ElemTypeRealD.py_ndim() == 0
assert ElemTypeRealD.py_format() == 'd'
assert ElemTypeRealD.py_itemsize() == 8

assert ElemTypeLong.py_ndim() == 0
assert ElemTypeLong.py_format() == 'q'
assert ElemTypeLong.py_itemsize() == 8
```

### Building a NumPy Array from Type Metadata

Use the Python-accessible methods to programmatically construct arrays whose
layout matches a given ElemType, without hardcoding shape or dtype:

```python
import numpy as np
from qlat_utils.types import ElemTypeSpinMatrix, ElemTypeWilsonVector

fmt_to_dtype = {
    'Zd': np.complex128,
    'Zf': np.complex64,
    'd': np.float64,
    'f': np.float32,
    'q': np.int64,
    'i': np.int32,
    'b': np.int8,
}

def make_array(elem_type, count):
    dtype = fmt_to_dtype[elem_type.py_format()]
    shape = (count,) + elem_type.py_shape()
    return np.zeros(shape, dtype=dtype)

# 10 SpinMatrix elements: shape (10, 4, 4), dtype complex128
arr = make_array(ElemTypeSpinMatrix, 10)
assert arr.shape == (10, 4, 4)
assert arr.dtype == np.complex128
assert arr.nbytes == 10 * ElemTypeSpinMatrix.py_size()

# 5 WilsonVector elements: shape (5, 12), dtype complex128
vec = make_array(ElemTypeWilsonVector, 5)
assert vec.shape == (5, 12)
assert vec.nbytes == 5 * ElemTypeWilsonVector.py_size()
```

### Iterating Over All ElemType Subclasses

```python
import numpy as np
from qlat_utils.types import (
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
)

all_types = [
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
]

for t in all_types:
    assert t.py_size() == t.sizeof_m, f"{t.name}: py_size()={t.py_size()} != sizeof_m={t.sizeof_m}"
    if t.py_ndim() > 0:
        expected = t.py_itemsize() * int(np.prod(t.py_shape()))
    else:
        expected = t.py_itemsize()
    assert t.py_size() == expected, f"{t.name}: py_size()={t.py_size()} != expected={expected}"
```

### Verifying Consistency Between Properties

```python
import numpy as np
from qlat_utils.types import (
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
)

all_types = [
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
]

for t in all_types:
    assert t.py_size() == t.sizeof_m, f"{t.name}: py_size()={t.py_size()} != sizeof_m={t.sizeof_m}"
    if t.py_ndim() > 0:
        expected = t.py_itemsize() * int(np.prod(t.py_shape()))
    else:
        expected = t.py_itemsize()
    assert t.py_size() == expected, f"{t.name}: py_size()={t.py_size()} != expected={expected}"
    assert isinstance(t.name, str) and len(t.name) > 0
    assert isinstance(t.py_ndim(), int) and t.py_ndim() >= 0
    assert isinstance(t.py_shape(), tuple)
    assert isinstance(t.py_itemsize(), int) and t.py_itemsize() > 0
    assert isinstance(t.py_size(), int) and t.py_size() > 0
    assert isinstance(t.py_format(), str) and len(t.py_format()) > 0
```
