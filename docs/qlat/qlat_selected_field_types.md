# `qlat.field` — Selected-Field Handles

Source: `qlat/qlat/field.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Element Types](#element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Mutation and Copying](#mutation-and-copying)
6. [NumPy Buffers and Indexing](#numpy-buffers-and-indexing)
7. [Shift, Reductions, and I/O](#shift-reductions-and-io)
8. [Examples](#examples)

---

## Overview

`SelectedField` is the public type-erased field on the sites selected by a
`FieldSelection`. It is a subclass of the private Cython handle
`SelectedFieldCore` and is exported as `qlat.SelectedField`. Just like
`Field`, it accepts only canonical `DataType` singletons and stores
`multiplicity` elements on every selected site.

The companion classes are `Field` (all sites) and `SelectedPoints` (selected
points). Domain aliases such as `SelProp` subclass `SelectedField` and fix a
`DataType` and/or multiplicity.

There is no public base class for selected fields: construct and use
`SelectedField` directly. Its dtype is exposed through `sf.dtype`; use
`sf.fsel` to inspect the attached selection.

---

## Element Types

`SelectedField(dtype, ...)` accepts any of the 23 canonical `DataType`
members, for example `q.DataType.RealD`, `q.DataType.ComplexD`, or
`q.DataType.WilsonMatrix`. See
[`../qlat-utils/qlat_types.md`](../qlat-utils/qlat_types.md) for the full
`DataType` vocabulary and metadata. `q.SUPPORTED_DTYPES` is the 7-member tuple
of base storage dtypes accepted by `LatData`.

---

## Construction

```python
q.SelectedField(dtype, fsel=None, multiplicity=0)
```

| Parameter | Type | Meaning |
|---|---|---|
| `dtype` | `DataType` | Required canonical element type |
| `fsel` | `FieldSelection` or `None` | Sites selected for this field |
| `multiplicity` | non-negative `int` | Number of elements per selected site |

A positive multiplicity allocates storage on the selected sites; multiplicity
zero attaches the selection but leaves the payload uninitialized. Passing a
non-`DataType` dtype, non-`FieldSelection` selection, or negative multiplicity
raises `TypeError`/`ValueError`.

`FieldSelection` can be constructed from a `Geometry` (full local selection),
from a `PointsSelection`, or as an empty selection; see
[`qlat_field_selection.md`](qlat_field_selection.md).

```python
fsel = q.FieldSelection(geo)                  # all local sites
sf = q.SelectedField(q.DataType.ComplexD, fsel, 1)
```

---

## Properties

| Property | Meaning |
|---|---|
| `dtype` | Canonical `DataType` |
| `geo` | Geometry of the field |
| `total_site` | `Coordinate` total lattice size |
| `multiplicity` | Elements per selected site |
| `n_elems` | Number of selected elements (sites times multiplicity) |
| `n_sites` | Number of local selected sites |
| `sizeof_m` | Byte size of one element |
| `initialized` | Whether storage is allocated |
| `fsel` | Attached `FieldSelection` |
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

`SelectedField` supports the common field operations:

- `set_zero()`, `set_rand(rng, upper=1.0, lower=0.0)`,
  `set_rand_g(rng, center=0.0, sigma=1.0)`;
- `assign(other)` and in-place `@=` for compatible fields;
- `copy()`, `zeros_like()`, `astype(dtype)`, `reinterpret(dtype)`;
- `sqrt()`, `qnorm()`, `qnorm_field()`, checksum `get_data_sig()` and
  `crc32()`;
- `shift(shift=None, is_reflect=False)` returns a new shifted selected field
  (the selection is shifted too); `glb_sum_tslice(t_dir=3)` returns a
  `SelectedPoints` slice sum.

Assignment (`@=` or `assign`) accepts a compatible `Field`, `SelectedField`,
or `SelectedPoints`; the destination must be initialized or can adopt a
compatible source layout. Do not initialize or replace the payload while a
NumPy view is active (`BufferError`; Python Cython helpers guard
`get_view_count() > 0` unconditionally, while the C++ assignment/move/init
preflights reject only the release of the last reference to a viewed slot).

---

## NumPy Buffers and Indexing

`np.asarray(sf)` and `sf[:]` return a writeable, zero-copy view over the
selected sites in linear index order. `sf[idx]` reads/writes through the same
view. The exact shape is exposed by the underlying buffer and follows the
selected-site count, multiplicity, and element shape; check
`np.asarray(sf).shape` for a given field. `sf.n_sites` and `sf.n_elems`
report the selected-site and selected-element counts.

---

## Shift, Reductions, and I/O

```python
sf.save(target, field_name=None, *, precision=None, endian="auto",
        new_size_node=None, skip_if_exists=False)
sf.load(source, field_name=None, *, precision=None, endian="auto",
        new_size_node=None)
```

`target`/`source` may be a path or a `ShuffledFieldsWriter`/
`ShuffledFieldsReader`. I/O is template-free and uses the same generic
`LatData` codec as `Field`, including the additive `.latc` recommendation for
`Char` storage. The field name defaults to the derived name when using an
archive.

`SelectedField` values can be passed to `glb_sum_tslice` and to many library
functions expecting a selected field; use `sf.assign(...)` or `@=` to copy
into an existing selected field without changing its selection.

---

## Examples

```python
import numpy as np
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

f = q.Field(q.DataType.RealD, geo, 1)
f.set_zero()
arr = np.asarray(f)
arr[0, 0] = 1.0

fsel = q.FieldSelection(geo)                # select all local sites
sf = q.SelectedField(q.DataType.RealD, fsel, 1)
sf.assign(f)                                # copy compatible values
print(sf.dtype, sf.n_sites, sf.n_elems, sf.qnorm())

q.end_with_mpi()
```
