# `qlat.mpi` — Low-Level MPI Utilities

Source: `qlat/qlat/mpi.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [MPI Communicator Lifecycle](#mpi-communicator-lifecycle)
   - [`begin`](#begin)
   - [`end`](#end)
3. [Node Layout Queries](#node-layout-queries)
   - [`get_size_node`](#get_size_node)
   - [`get_coor_node`](#get_coor_node)
4. [Global Sum Reductions](#global-sum-reductions)
   - [`glb_sum`](#glb_sum)
   - [Type-Specific Global Sums](#type-specific-global-sums)
5. [Broadcast Operations](#broadcast-operations)
   - [`bcast_long`, `bcast_double`, `bcast_complex`](#bcast_long-bcast_double-bcast_complex)
   - [`bcast_lat_data`, `bcast_lat_data_in_place`](#bcast_lat_data)
   - [`mpi_auto_error`](#mpi_auto_error)
6. [IO Shuffle Utilities](#io-shuffle-utilities)
   - [`get_id_node_list_for_shuffle`](#get_id_node_list_for_shuffle)
7. [Examples](#examples)

---

## Overview

`mpi` provides the low-level MPI communication primitives used throughout qlat:
begin/end of MPI communicators, node layout queries, global sum reductions, and
broadcasts. These are the building blocks that higher-level functions
(`begin_with_mpi`, `end_with_mpi`, `bcast_py`, etc.) rely on.

Most users should use the high-level wrappers `q.begin_with_mpi(size_node_list)`
and `q.end_with_mpi()` from `mpi_utils.py` rather than calling `begin`/`end`
directly. The `glb_sum` generic dispatcher is the recommended interface for
global sums.

On the C++ side, the installed `qlat/qlat/include/qlat/type-traits.h` header
(includes only `<mpi.h>` and `<string>`) owns the `IsMpiDataType` primary
trait; `qlat/mpi.h` includes it and retains the five specializations
(`int8_t`, `int32_t`, `int64_t`, `RealF`, `RealD`) plus the
`is_mpi_datatype`/`get_mpi_datatype` helpers. The seven generic primary traits
(`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`,
`IsDataContainerType`, `IsBasicLatDataType`, `IsBasicFieldType`) live in the qlat-utils
`type-traits.h`; `IsBasicLatDataType`'s seven specializations are in
`data-type.h`.

---

## MPI Communicator Lifecycle

### `begin`

```python
begin(id_node, size_node, color=0)
```

Initialize an MPI communicator for this node. Low-level; prefer
`begin_with_mpi(size_node_list)` for user code.

| Parameter | Type | Description |
|---|---|---|
| `id_node` | `int` | Node index within the MPI grid |
| `size_node` | `Coordinate` | Dimensions of the MPI grid |
| `color` | `int` | MPI communicator color (default 0) |

### `end`

```python
end(is_preserving_cache=False)
```

Finalize the currently active MPI communicator. Low-level; prefer `end_with_mpi()`
for user code. Clears cached data unless `is_preserving_cache` is `True`.

---

## Node Layout Queries

### `get_size_node`

```python
get_size_node() -> Coordinate
```

Return the dimensions of the MPI grid as a `Coordinate`. For example, with 2
processes along the last dimension, `get_size_node()` returns
`Coordinate([1, 1, 1, 2])`.

### `get_coor_node`

```python
get_coor_node() -> Coordinate
```

Return this MPI process's position within the grid as a `Coordinate`. For
example, process 0 returns `Coordinate([0, 0, 0, 0])` and process 1 returns
`Coordinate([0, 0, 0, 1])` in a `1×1×1×2` grid.

---

## Global Sum Reductions

### `glb_sum`

```python
glb_sum(x) -> same_type_as_x
```

Compute the global MPI sum of `x` across all processes. The input is **not**
modified; the result is returned as a new value.

Dispatches by type:

| `type(x)` | Behavior |
|---|---|
| `float` | Calls `glb_sum_double` |
| `complex` | Calls `glb_sum_complex` |
| `int` / any `np.integer` scalar | Calls `glb_sum_long` (returns Python `int`) |
| `np.ndarray` | Calls `glb_sum_np` |
| `list` | Recursively sums each element |
| `tuple` | Recursively sums each element |
| `LatData` | Calls `ld.glb_sum()` |

### Type-Specific Global Sums

#### `glb_sum_long(x) -> int`

Global sum of a long integer. Modifies `x` in place (for C++ interop).
Recommend using `glb_sum(x)` instead for a non-mutating interface.

#### `glb_sum_double(x) -> float`

Global sum of a double. Same caveat about in-place modification.

#### `glb_sum_complex(x) -> complex`

Global sum of a complex number. Same caveat about in-place modification.

#### `glb_sum_np(x) -> np.ndarray`

Global sum of a NumPy array of any shape for the seven canonical LatData dtypes:
`complex128`, `float64`, `complex64`, `float32`, `int64`, `int32` and `int8`.
The result preserves the **exact input dtype and shape** (including 0-d
scalars, empty arrays and non-contiguous inputs; non-native byte order is
restored); `int64` values are summed as exact integers (never routed through
`float`), and `int8`/`Char` keeps the historical bitwise-XOR reduction.
Returns a new array; `x` is **not** modified.  A non-`ndarray` argument raises
`TypeError` and an unsupported NumPy dtype raises `ValueError`.

#### `glb_sum_lat_data(ld) -> LatData`

Global sum of a `LatData` (all seven dtypes). Returns a copy with the sum
applied; `ld` is not modified.  Dtype, shape and metadata are preserved;
`Long`/`Int` use the generic signed-integer allreduce (ordinary C++/MPI
arithmetic; overflow is not guaranteed to wrap), while `Char` keeps the
historical bitwise-XOR reduction.  The input must have the same dtype and
matching logical
dimension names/sizes on all ranks (labels are ignored); a disagreement is
detected collectively and raises `RuntimeError` on all ranks without hang or
partial modification.  The returned copy carries rank 0's labels.  The
in-place form keeps the calling rank's labels (names and sizes still must
agree).

#### `glb_sum_lat_data_in_place(ld) -> LatData`

In-place form: calls `ld.glb_sum_in_place()` and returns the same object.
Views are allowed on the operand.  The dtype/shape/metadata rules are the same
as for `glb_sum_lat_data`.

In C++ the collectives operate directly on the seven element-tagged
`LatDataT<Element>` containers (`ComplexD`, `RealD`, `ComplexF`, `RealF`,
`Long`, `Int`, `Char`) and on the type-erased C++ `LatData` handle through the
free functions `bcast(LatData&, Int)` and `glb_sum_in_place(LatData&)` (both
return `Int`, 0 on success; failures throw tagged exceptions) and
`glb_sum(const LatData&)` (returns a new `LatData`), declared in
`lat-data-func.h`; the
Python methods wrap them and return self/copy (ignoring the C++ `Int`).
`bcast(LatDataT<T>&, Int)` remains `void`; in-place `glb_sum_in_place` on
`LatDataT<T>`, scalar `T&` and `Vector<M>` returns `Int`; out-of-place
`glb_sum` remains. The Python methods expose the single `LatData` class. The
copying C++ `glb_sum(const LatData&)` reduces a deep-assigned working copy
(`LatData work; work = ld;` in `collective_glb_sum_core`), so its source and
any shared aliases are untouched; the in-place form writes the target's payload
at the final stage. `TestGlbSumLatData.test_glb_sum_method_preserves_source`
guards all seven dtypes at 1 and 2 ranks, and the 2-rank `docs-lat_data.py` and
`lat-data-mpi-collectives.py` examples pass in default and CUDA with unchanged
references. The MPI protocol versions and golden bytes are unchanged, and
payloads are canonical element-byte images (complex data is stored directly as
`ComplexD`/`ComplexF` elements; the hidden trailing `re-im` dimension and the
metadata/`re-im`-split logic exist only in the `.lat` codec). MPI carries the
dtype as a `std::uint8_t` wire code that is frozen and independent of the
current `DataType` enum values: `ComplexD=1`, `RealD=2`, `ComplexF=3`,
`RealF=4`, `Long=5`, `Int=6` and `Char=13` (`0` is the no-dtype sentinel; the
descriptor version stays 1; same-build ranks agree).

The Python `LatData.bcast` and collective `load`/`load_lat_data` are preceded
by a Cython preflight that builds a local error record and calls
`mpi_auto_error` once: local path/dtype/root errors have priority 4 and a
receiver live-view `BufferError` priority 3, so local argument validation wins
over a receiver view; highest priority wins, ties use the lowest rank, and all
ranks raise the selected mapped exception/message. Only on empty consensus is
the public C++ `bcast`/`load` entered. The old local-status helpers
(`bcast_with_local_status`/`load_with_local_status`) and their plumbing are
removed. See [`qlat_lat_data.md`](../qlat-utils/qlat_lat_data.md#mpi-operations).

---

## Broadcast Operations

### `bcast_long`, `bcast_double`, `bcast_complex`

```python
bcast_long(x, root=0) -> int
bcast_double(x, root=0) -> float
bcast_complex(x, root=0) -> complex
```

Broadcast a scalar value from the `root` process to all processes. The input
`x` is modified in place on non-root processes and returned.

### `bcast_lat_data`

```python
bcast_lat_data(ld, root=0) -> LatData
bcast_lat_data_in_place(ld, root=0) -> LatData
```

Broadcast a `LatData` object from the `root` process.  Both functions delegate
to `LatData.bcast(root)` and work for all seven dtypes.  `bcast_lat_data` copies
`ld` first, gets the broadcast applied to the copy, and returns it (the original
`ld` is not modified); `bcast_lat_data_in_place` broadcasts `ld` in place and
returns the same object.

Root and receivers may have any scalar/empty/regular shape, dtype and metadata;
after a successful broadcast every rank adopts the root's dtype, shape,
metadata and values.  `root` stays untyped so `LatData.bcast` owns all root
validation:

- a `bool`, non-integer, array or non-indexable `root` raises `TypeError`;
- an integer `root` outside `int32` or the node range raises `ValueError`;
- both are collected by the Cython preflight (`mpi_auto_error`, priority 4),
  so every rank raises the selected mapped exception instead of hanging;
- a live buffer view on the root is allowed; a live view on a receiving
  target raises `BufferError` collectively (preflight priority 3, so local
  root/dtype errors win).

### `mpi_auto_error`

```python
mpi_auto_error(local_error="", priority=0) -> str
```

C++: `API std::string mpi_auto_error(const std::string& local_error, const Int
priority = 0)` in `qlat-utils/qlat_utils/include/qlat-utils/mpi-auto.h` (defined
in `lib/mpi-auto.cpp`); Python in `qlat-utils/qlat_utils/timer.pyx` and exported top-level
from `qlat_utils`/`qlat`.

All ranks must call it together. An empty `local_error` is ignored; the
highest `priority` wins (ties choose the lowest rank), and the selected message
is returned byte-exact with no tag parsing. Single-rank calls return the local
message (or `""`); the allgather wire record carries length and priority, and
the selected message is broadcast only on error. Transport failures and
oversize messages throw `RuntimeError` (`std::runtime_error`). It is the
consensus helper behind the Cython preflight described above.

---

## IO Shuffle Utilities

### `get_id_node_list_for_shuffle`

```python
get_id_node_list_for_shuffle() -> list[int]
```

Return the list of node indices used for distributed IO shuffling. The returned
list maps `id_node_in_shuffle → id_node`, i.e.,
`list[id_node_in_shuffle] = id_node`.

---

## Examples

### Global Sum of Scalars and Arrays

```python
import qlat as q
import numpy as np

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
]

q.begin_with_mpi(size_node_list)

id_node = q.get_id_node()

# Scalar global sums
a = 12 + id_node
total = q.glb_sum(a)         # e.g., 25 with 2 nodes

b = 12.4 + id_node
total_b = q.glb_sum(b)       # e.g., 25.4 with 2 nodes

# NumPy array global sum
arr = np.arange(3.0) + 1.0 + id_node
total_arr = q.glb_sum(arr)   # element-wise sum across nodes

# Nested list global sum
lst = [1.0 + id_node, 2.0 + 1.0j * id_node]
total_lst = q.glb_sum(lst)   # recursive element-wise sum

q.end_with_mpi()
```

### Broadcast from Root

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
]

q.begin_with_mpi(size_node_list)

id_node = q.get_id_node()

# Root prepares the value; all nodes receive it
if id_node == 0:
    val = 42
else:
    val = 0
val = q.bcast_long(val)
# val == 42 on all nodes

q.end_with_mpi()
```

### Node Layout Inspection

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
]

q.begin_with_mpi(size_node_list)

print(q.get_id_node())       # 0 or 1
print(q.get_num_node())      # 2
print(q.get_coor_node())     # Coordinate([0, 0, 0, 0]) or Coordinate([0, 0, 0, 1])
print(q.get_size_node())     # Coordinate([1, 1, 1, 2])

q.end_with_mpi()
```

### LatData Broadcast and Global Sum (all dtypes)

```python
import numpy as np
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1], [1, 1, 1, 2]])

# Broadcast a shaped table from root 0; every rank adopts its dtype/shape.
ld = q.mk_lat_data([["t", 4]], dtype=q.DataType.ComplexF)
ld[0] = 1.0 + 2.0j
ld = q.bcast_lat_data(ld, root=0)

# Global sum preserves dtype/shape; default C++/MPI integer arithmetic (no wrap guarantee).
hist = q.mk_lat_data([["i", 4]], dtype=q.DataType.Long)
hist.glb_sum_in_place()

arr = q.glb_sum(np.array([1, 2], dtype=np.int64))  # exact int64 preserved

q.end_with_mpi()
```
