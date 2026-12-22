# `qlat.selected_points_types` — Generic Selected-Points Handles

Source: `qlat/qlat/selected_points_types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Supported Element Types](#supported-element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Assignment and Copying](#assignment-and-copying)
6. [Mutation Operations](#mutation-operations)
7. [Arithmetic Operations](#arithmetic-operations)
8. [I/O and Serialization](#io-and-serialization)
9. [LatData Conversion](#latdata-conversion)
10. [Broadcasting](#broadcasting)
11. [NumPy Buffer Protocol](#numpy-buffer-protocol)
12. [Selected-Points Type Dictionary](#selected-points-type-dictionary)
13. [Examples](#examples)

---

## Overview

`selected_points_types` declares the single generic
`SelectedPoints(SelectedPointsBase)` class. Each instance stores data at a
discrete set of lattice points identified by a `PointsSelection`, backed by
the non-template C++ `SelectedPoints` type-erased handle. There are no generated
`SelectedPoints{Type}` classes and no `.pyx.in`/`.pxd.in` or Tempita template; the domain alias
`PselProp` (in the propagator module) fixes `WilsonMatrix` and multiplicity 1.

Unlike `SelectedField` (which stores data at sites in a contiguous block
according to a `FieldSelection`), `SelectedPoints` stores data at arbitrary
lattice coordinates. This makes them suitable for correlator measurements,
point-source operators, and data exchange via shuffle plans.

## Supported Element Types

The dtype accepts the same canonical ElemType/DataType values as `Field`: the
five complex matrices (`ColorMatrix`, `WilsonMatrix`, `NonRelWilsonMatrix`,
`IsospinMatrix`, `SpinMatrix`), `WilsonVector`, `ComplexD`/`ComplexF`,
`RealD`/`RealF`, the integer values (`Long`, `Int`, `Int64t`, `Int32t`,
`Int8t`, `Char`), and `Coordinate`/`CoordinateD`. `_canonicalize_ctype` accepts
an ElemType class/alias, a `DataType` singleton, a name string (`"RealD"`,
`"float64"`, `"CD"`, ...), or a NumPy dtype; `None` raises `TypeError`.
`Int8t`/`Char` and the coordinate groups remain buffer-capable but have no
`to_lat_data`/`from_lat_data` conversion.

## Construction

The generic constructor is:

```python
SelectedPoints(dtype=None, *args, ctype=None, psel=_UNSET,
               multiplicity=_UNSET, n_points=_UNSET,
               points_dist_type=_UNSET, is_reverse=False)
```

`ctype` is a legacy synonym for `dtype`. Common forms include:

```python
sp = q.SelectedPoints(dtype=q.ElemTypeRealD)                        # empty
sp = q.SelectedPoints(q.ElemTypeRealD)                              # dtype positional
sp = q.SelectedPoints(dtype=q.ElemTypeRealD, psel=psel, multiplicity=1)
sp = q.SelectedPoints(q.ElemTypeRealD, psel, multiplicity)
sp = q.SelectedPoints(q.ElemTypeRealD, n_points, multiplicity, "g") # from sizes
sp = q.SelectedPoints(q.ElemTypeRealD, None)                        # empty
sp = q.SelectedPoints(q.ElemTypeRealD, sp_src, ssp)                 # shuffle plan
sp = q.SelectedPoints(q.ElemTypeRealD, sp_src, ssp, is_reverse=True)
sp = q.SelectedPoints(q.ElemTypeRealD, sf, ssp)                     # from SelectedField
```

The constructor also accepts a `PointsSelection` directly as the positional
`psel` argument. The public initializer forms used by the shuffle constructor
branches are:

```python
sp.init_from_sp_ssp(sp_src, ssp=None, is_reverse=False)
sp.init_from_sf_ssp(sf, ssp)
```

Parameters:

- `psel` — a `PointsSelection` specifying which points to store.
- `points_dist_type` — distribution type: `"g"` (global), `"l"` (local), `"r"` (round-robin), `"f"`, `"o"`.
- `ssp` — a `SelectedShufflePlan` for data redistribution.

## Properties

| Property | Type | Description |
|---|---|---|
| `psel` | `PointsSelection` | Selection of stored lattice points |
| `n_points` | `int` | Number of selected points |
| `multiplicity` | `int` | Number of elements per point |
| `sizeof_m` | `int` | Size of one element in bytes |
| `points_dist_type` | `str` | Distribution type: `"g"`, `"l"`, or `"r"` |
| `geo` | `Geometry` | Detached `Geometry` copy from `psel`; editing it does not alter `psel` |

The `points_dist_type` property is read/write.
`SelectedPoints` stores no `Geometry` member of its own; `.geo` and the
`Field`/`SelectedField` `swap_sp_cast` geometry interop are value-returning
and never mutate a shared or cached `Geometry`. `swap_sp_cast` requires a
generic `SelectedPoints` with `ElemTypeChar` dtype.

## Assignment and Copying

The `@=` operator assigns data. It does **not** change `self.psel`.

```python
sp1 @= sp2          # SelectedPoints ← SelectedPoints (psel may differ)
sp  @= sf           # SelectedPoints ← SelectedField (gather available points)
sp  @= f            # SelectedPoints ← Field (gather at selected points)
```

| Method | Description |
|---|---|
| `copy(is_copying_data=True)` | `True`: deep data copy; `False`: fresh independent zeroed buffer and an independent `psel` copy (same n_points/multiplicity/points_dist_type), never sharing source metadata or data |
| `to_numpy()` / `from_numpy(arr)` | Direct NumPy buffer conversion/copy helpers on the base class |
| `set_zero()` | Set all elements to zero |
| `swap(f1)` | Swap contents with another `SelectedPoints` of the same type |
| `swap_cast(f1)` | Swap raw bytes with a `SelectedPoints` |

## Mutation Operations

```python
sp.set_zero()
sp.set_rand(rng, upper=1.0, lower=0.0)        # uniform random
sp.set_rand_g(rng, center=0.0, sigma=1.0)     # Gaussian random
```

| Method | Description |
|---|---|
| `qnorm()` | Global squared norm (scalar float) |
| `qnorm_field()` | Per-point squared norm → `SelectedPoints` |

## Arithmetic Operations

In-place arithmetic is supported:

```python
sp1 += sp2          # element-wise addition
sp1 -= sp2          # element-wise subtraction
sp  *= 2.0          # scalar multiplication
sp  *= (1.0+0.5j)   # complex scalar multiplication
```

## I/O and Serialization

```python
sp.save(path, is_sync_node=True)
sp.load(path, is_sync_node=True)
sp.save_str(is_sync_node=True)       # serialize to bytes (node root only)
sp.load_str(content, is_sync_node=True)  # deserialize from bytes (node 0 only)
```

## LatData Conversion

The scalar/matrix/vector groups supported by the LatData adapter can convert to
and from the single base `LatData` class (coordinate, `Char`, `Int8t` groups do
not generate this conversion):

```python
ld = sp.to_lat_data()                # → base LatData with this group's dtype
sp.from_lat_data(ld)                 # ← base LatData with this group's dtype
```

`SelectedPoints*.ctype` remains the `ElemType*` value; C++ template dispatch now
uses `SelectedPointsT<M>` with `IsBasicFieldType<M>`, and the Python/Cython
generic `SelectedPoints` handle stores a `FieldElemType` tag plus a
`std::variant` payload. The LatData adapter chooses the scalar LatData dtype
and the visible `v` component dimension from the group (Field/Selected C++
containers remain templated as `FieldT`/`SelectedFieldT`):

| Selected-points `ElemType` group | New `LatData.dtype` (`DataType`) | `v` size (logical) |
|---|---|---|
| `ColorMatrix` | `DataType.ComplexD` | 9 |
| `WilsonMatrix` | `DataType.ComplexD` | 144 |
| `NonRelWilsonMatrix` | `DataType.ComplexD` | 36 |
| `IsospinMatrix` | `DataType.ComplexD` | 4 |
| `SpinMatrix` | `DataType.ComplexD` | 16 |
| `WilsonVector` | `DataType.ComplexD` | 12 |
| `ComplexD` | `DataType.ComplexD` | 1 |
| `ComplexF` | `DataType.ComplexF` | 1 |
| `RealD` | `DataType.RealD` | 1 |
| `RealF` | `DataType.RealF` | 1 |
| `Long`, `Int64t` | `DataType.Long` | 1 |
| `Int`, `Int32t` | `DataType.Int` | 1 |
| `Int8t`, `Char` | unsupported — no `to_lat_data`/`from_lat_data` | — |
| `Coordinate`, `CoordinateD` | unsupported — no `to_lat_data`/`from_lat_data` | — |

The returned base `LatData` has the logical layout `idx` x `m` x `v` (no hidden
axis is visible in `shape`/`info()`).  `v` is a visible logical dimension, with
size 1 for scalar groups.  In C++ the adapter writes and reads the matching
**element-tagged** containers: `LatDataT<Int>` for `PointsSelection` and, for
the selected-points groups, the `LatDataT<ComplexD>`/`LatDataT<ComplexF>`/
`LatDataT<RealD>`/`LatDataT<RealF>`/`LatDataT<Long>`/`LatDataT<Int>` container
matching the `DataType` value in the table above. The type-erased C++ `LatData`
handle is not a storage container; there is no hidden `re-im` dimension, and
complex storage uses `ComplexD`/`ComplexF` elements directly. Python always
exposes the single base `LatData` class.
`from_lat_data(ld)` accepts a base `LatData` and validates, before calling any
C++ conversion helper:

- a non-`LatData` input raises `TypeError`;
- a wrong dtype, wrong logical dimension names/order (must be exactly
  `idx`/`m`/`v`) or a `v` size that differs from the table above raises
  `ValueError`.

Old selected-points `.lat` files remain readable through `load`/`load_str`
(their `DataType.Long`/`DataType.Int`/`DataType.RealF`/etc. content uses the
same layout; complexness in the file is encoded by the `.lat` codec's
trailing `re-im` dimension, not by in-memory storage); `save`/`save_str` and
`bcast` keep their existing semantics. `Int8t`/`Char` keep no conversion
methods. For the full migration
mapping, see
[the migration guide](../contents/latdata-migration.md#qlat-pythoncython-and-mpi-changes).

## Broadcasting

```python
sp.bcast(root=0)
```

Broadcast data from `root` to all nodes. Also broadcasts `self.psel`.
Sets `self.psel` to `None` if `psel.n_points == 0`.

## NumPy Buffer Protocol

All supported selected-points dtypes support zero-copy NumPy access through the
Python buffer protocol via `DataView`:

```python
arr = np.asarray(sp)    # shape: (n_points, multiplicity, *element_shape)

arr = sp.to_numpy()     # restored direct conversion helper
sp.from_numpy(arr)      # restored direct copy helper
```

`DataView` is extended-dtype aware and accepts host-accessible memory:
`Cpu`/`Both`/`Uvm` are allowed, while `Acc`/`CommAcc`/`Comm` and other memory
raise a tagged C++ `ValueError: DataView: memory type must be Cpu, Both or
Uvm; got ...` (and Python `ValueError`). `view_count` guards live buffer exports; selection
metadata is stored in the typed/generic handle and copied independently by
`copy(is_copying_data=False)`. `Coordinate`/`CoordinateD` selected points
support init, buffers, copy/assignment/swap and `set_zero`, but not
arithmetic/random/I/O or LatData conversion.

## Selected-Points Type Dictionary

`selected_points_type_dict` is an empty legacy compatibility dictionary, not a
factory map. Construct the generic class with `dtype=...` instead:

```python
import qlat as q
assert q.selected_points_type_dict == {}
sp = q.SelectedPoints(dtype=q.ElemTypeRealD, psel=psel, multiplicity=1)
```

## Examples

```python
import qlat as q
import numpy as np

q.begin_with_mpi([[1, 1, 1, 4]])

geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

# Create a PointsSelection with a few global coordinates
total_site = q.Coordinate([4, 4, 4, 8])
psel = q.PointsSelection(total_site, [[0, 0, 0, 0], [1, 1, 1, 1]])

# Construct SelectedPoints with multiplicity 1
sp = q.SelectedPoints(dtype=q.ElemTypeRealD, psel=psel, multiplicity=1)
sp.set_zero()
print(f"n_points: {sp.n_points}")

# Set uniform random values
rng = q.RngState("seed-1")
sp.set_rand(rng)

# Access as NumPy array
arr = np.asarray(sp)
print(f"Shape: {arr.shape}")

# Direct NumPy conversion (restored API)
sp_copy = q.SelectedPoints(dtype=q.ElemTypeRealD, psel=psel, multiplicity=1)
sp_copy.from_numpy(sp.to_numpy())

# Arithmetic
sp += sp
sp *= 0.5

# Norm
norm = sp.qnorm()
print(f"qnorm: {norm}")

# LatData round-trip
ld = sp.to_lat_data()
sp2 = q.SelectedPoints(dtype=q.ElemTypeRealD, psel=psel, multiplicity=1)
sp2.from_lat_data(ld)

# Save/load
sp.save("sp_data")
sp3 = q.SelectedPoints(dtype=q.ElemTypeRealD)
sp3.load("sp_data")

q.end_with_mpi()
```
