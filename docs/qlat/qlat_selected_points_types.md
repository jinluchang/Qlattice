# `qlat.field` — Selected-Points Handles

Source: `qlat/qlat/field.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Element Types](#element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Mutation and Copying](#mutation-and-copying)
6. [LatData Conversion, Serialization, and I/O](#latdata-conversion-serialization-and-io)
7. [NumPy Buffers and Indexing](#numpy-buffers-and-indexing)
8. [Examples](#examples)

---

## Overview

`SelectedPoints` is the public type-erased field on the points selected by a
`PointsSelection`. It is a subclass of the private Cython handle
`SelectedPointsCore` and is exported as `qlat.SelectedPoints`. It stores
`multiplicity` elements at every selected point and, like `Field` and
`SelectedField`, accepts only canonical `DataType` singletons.

The companion classes are `Field` (all sites), `SelectedField` (selected
sites), and `PointsSelection` (the point-selection container). Domain aliases
such as `PselProp` subclass `SelectedPoints` and fix a `DataType` and/or
multiplicity.

There is no public base class for selected points: construct and use
`SelectedPoints` directly. Its dtype is exposed through `sp.dtype` and its
selection through `sp.psel`.

---

## Element Types

`SelectedPoints(dtype, ...)` accepts any of the 23 canonical `DataType`
members, for example `q.DataType.RealD`, `q.DataType.ComplexD`, or
`q.DataType.WilsonMatrix`. See
[`../qlat-utils/qlat_types.md`](../qlat-utils/qlat_types.md) for the full
`DataType` vocabulary and metadata. `q.SUPPORTED_DTYPES` is the 7-member tuple
of base storage dtypes accepted by `LatData`.

---

## Construction

```python
q.SelectedPoints(dtype, psel=None, multiplicity=0)
```

| Parameter | Type | Meaning |
|---|---|---|
| `dtype` | `DataType` | Required canonical element type |
| `psel` | `PointsSelection` or `None` | Selected points |
| `multiplicity` | non-negative `int` | Number of elements per point |

A positive multiplicity allocates storage at the selected points;
multiplicity zero attaches the selection but leaves the payload
uninitialized. Passing a non-`DataType` dtype, non-`PointsSelection`
selection, or negative multiplicity raises `TypeError`/`ValueError`.

`PointsSelection` can be created from a `Geometry` (all local points), from a
`Coordinate` total site plus optional coordinates/count, from a
`FieldSelection`, or by copying another selection; see
[`qlat_field_selection.md`](qlat_field_selection.md).

```python
psel = q.PointsSelection(geo)
sp = q.SelectedPoints(q.DataType.ComplexD, psel, 1)
```

---

## Properties

| Property | Meaning |
|---|---|
| `dtype` | Canonical `DataType` |
| `geo` | Geometry of the field |
| `total_site` | `Coordinate` total lattice size |
| `multiplicity` | Elements per selected point |
| `n_points` | Number of selected points |
| `n_sites` | Number of local selected sites |
| `sizeof_m` | Byte size of one element |
| `initialized` | Whether storage is allocated |
| `psel` | Attached `PointsSelection` |
| `points_dist_type` | Point-distribution type string |
| `view_count` | Live NumPy/buffer host-view pins (read-only C++ `Memory` slot count) |
| `set_mem_type(name)` / `get_mem_type()` | Set/query the payload memory type (default `cpu`) |

`set_mem_type`/`get_mem_type` follow the same rule as `Field`: names are
accepted case-insensitively (`Cpu`/`Acc`/`Uvm`/`Both`/`Comm`/`CommAcc` and
lowercase spellings), non-`str` raises `TypeError`, invalid names raise
`ValueError`, and changing the type while a NumPy/buffer view pins
`view_count` raises `BufferError`. A buffer/NumPy view converts
`Acc`/`Comm`/`CommAcc` to `Cpu` (keeping/syncing `Both`) before pinning.
Destinations that share a viewed selection slot drop only a shared reference at
the C++ level (tagged `BufferError` only when the last reference to a viewed
slot would be released; `test_shared_viewed_selection_metadata_replacement_succeeds`);
many Cython structural helpers check `get_view_count() > 0` unconditionally,
and in-place writes under a view remain allowed. `LatData` is host-only `Cpu`
with no memory-type methods.

---

## Mutation and Copying

`SelectedPoints` supports the common field operations:

- `set_zero()`, `set_rand(rng, upper=1.0, lower=0.0)`,
  `set_rand_g(rng, center=0.0, sigma=1.0)`;
- `assign(other)` and in-place `@=` for compatible fields;
- `copy()`, `zeros_like()`, `astype(dtype)`, `reinterpret(dtype)`;
- `sqrt()`, `qnorm()`, `qnorm_field()`, checksum `get_data_sig()` and
  `crc32()`;
- `bcast(root=0)` broadcasts the selected points and their selection from
  `root` and returns `self`.

Assignment accepts a compatible `Field`, `SelectedField`, or
`SelectedPoints`; the destination must be initialized or can adopt a
compatible source layout. Do not initialize or replace the payload while a
NumPy view is active (`BufferError`; Python Cython helpers guard
`get_view_count() > 0` unconditionally, while the C++ assignment/move/init
preflights reject only the release of the last reference to a viewed slot).

---

## LatData Conversion, Serialization, and I/O

- `to_lat_data()` / `from_lat_data(ld)` convert to and from a `LatData`
  carrying the point data. All 23 `DataType` values are supported: the 7 base
  storage dtypes map to themselves; `ColorMatrix`, `WilsonMatrix`,
  `NonRelWilsonMatrix`, `SpinMatrix`, and `WilsonVector` (and their `*F`
  variants) map to `ComplexD`/`ComplexF`; `AdjointColorMatrix`/
  `AdjointColorMatrixF` map to `RealD`/`RealF`; `Coordinate` maps to `Int` and
  `CoordinateD` maps to `RealD`.
- `to_bytes(is_sync_node=True)` / `from_bytes(content, is_sync_node=True)`
  convert to and from a `bytes` payload; `from_bytes` requires `bytes`.
- `save(path, is_sync_node=True)` / `load(path, is_sync_node=True)` write and
  read the selected-points payload at a path and preserve an existing
  selection when the loaded point count matches.
- `to_lat_data` values follow the `DataType` metadata, including the base
  `Char` `.latc` extension where a file path is chosen by the caller.

`PointsSelection` separately provides `to_lat_data`/`from_lat_data`,
`save_str`/`load_str`, and `save`/`load` for the selection itself.

---

## NumPy Buffers and Indexing

`np.asarray(sp)` and `sp[:]` return a writeable, zero-copy view over the
selected points; `sp[idx]` reads/writes through the same view. The exact
shape follows the selected-point count, multiplicity, and element shape;
check `np.asarray(sp).shape` for a given field. `sp.n_points` reports the
number of selected points.

---

## Examples

```python
import numpy as np
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

psel = q.PointsSelection(geo)
sp = q.SelectedPoints(q.DataType.RealD, psel, 1)
sp.set_zero()
arr = np.asarray(sp)
arr[0, 0] = 1.0

print(sp.dtype, sp.n_points, sp.qnorm())
ld = sp.to_lat_data()
sp2 = q.SelectedPoints(q.DataType.RealD)
sp2.from_lat_data(ld)

q.end_with_mpi()
```
