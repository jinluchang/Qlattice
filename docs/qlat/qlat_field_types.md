# `qlat.field` — Generic Lattice Field Handles

Source: `qlat/qlat/field.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Element Types](#element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Mutation and Copying](#mutation-and-copying)
6. [Indexing and NumPy Buffers](#indexing-and-numpy-buffers)
7. [Shift and Gather/Scatter](#shift-and-gatherscatter)
8. [I/O](#io)
9. [Examples](#examples)

---

## Overview

`qlat.field` is the public pure-Python lattice-field API. The primary
type-erased field class is `Field`, a subclass of the private Cython handle
`FieldCore`. It stores one element per lattice site, with an integer
`multiplicity` for fields that carry several elements per site.

The public generic classes are:

- `Field` — elements on every site of a `Geometry`;
- `SelectedField` — elements on the sites of a `FieldSelection`;
- `SelectedPoints` — elements on the points of a `PointsSelection`.

Domain aliases subclass these generic classes and fix a `DataType` and/or
multiplicity: `GaugeField`, `GaugeTransform`, `GaugeMomentum`, `Prop`,
`SelProp`, `PselProp`, `SpinProp`, `FermionField4d`, `CommMarks`, and others.
Use the generic classes directly for all other element types and layouts.

Element types are selected only by canonical `DataType` singletons, for
example `q.DataType.RealD`, `q.DataType.ComplexD`, or
`q.DataType.ColorMatrix`. `f.dtype` returns a `DataType`; there is no
alternate type property and no string or NumPy-dtype coercion in field
constructors. See [`../qlat-utils/qlat_types.md`](../qlat-utils/qlat_types.md)
for the 23 canonical `DataType` names and their metadata.

---

## Element Types

`Field(q.DataType.<name>)` accepts any of the 23 canonical `DataType` members.
`q.SUPPORTED_DTYPES` is the 7-member tuple of base storage dtypes
`(RealD, RealF, ComplexD, ComplexF, Long, Int, Char)`; these are the dtypes
accepted by `LatData`. `Int64t`, `Int32t`, and `Int8t` are input aliases for
`Long`, `Int`, and `Char` when reading names.

The field's element shape and byte size follow the `DataType` metadata, for
example `ColorMatrix` has element shape `(3, 3)` of `complex128` (144 bytes),
`WilsonMatrix` has `(12, 12)` of `complex128`, and `RealD` has shape `()` of
`float64`.

---

## Construction

```python
q.Field(dtype, geo=None, multiplicity=0)
```

| Parameter | Type | Meaning |
|---|---|---|
| `dtype` | `DataType` | Required element type singleton |
| `geo` | `Geometry` or `None` | Local lattice geometry; `None` leaves the field uninitialized |
| `multiplicity` | non-negative `int` | Number of elements per site; positive values allocate storage |

Passing a non-`DataType` dtype, a non-`Geometry` geo, or a negative
multiplicity raises `TypeError`/`ValueError` respectively. A field with
`multiplicity == 0` is uninitialized with the geometry attached; a positive
multiplicity allocates and zero-initializes storage.

`Field.init_from_geo(geo, multiplicity=0)` re-initializes an existing
generic field. Domain aliases use their constructors (for example
`q.GaugeField(geo)` and `q.GaugeTransform(geo)`) and `assign`/re-binding.

Fields are also returned by many library functions; those results have
`dtype` set to the appropriate canonical `DataType`.

---

## Properties

| Property / method | Meaning |
|---|---|
| `dtype` | Canonical `DataType` of the field |
| `geo` | Geometry of the field |
| `total_site` | `Coordinate` total lattice size |
| `multiplicity` | Elements per site |
| `n_sites` | Number of local sites |
| `sizeof_m` | Byte size of one element |
| `local_volume` | Number of local sites |
| `initialized` / `is_initialized()` | Whether storage is initialized |
| `view_count` | Live NumPy/buffer host-view pins (read-only C++ `Memory` slot count) |
| `set_mem_type(name)` / `get_mem_type()` | Set/query the payload memory type (default `cpu`) |

Use `f.geo`, `f.total_site`, `f.local_volume`, and `f.n_sites` to query the
layout. `f.view_count` reports active NumPy/buffer views. `f.set_mem_type(name)`
and `f.get_mem_type()` control the payload memory type: the default is `cpu`
in all builds (including CUDA/HIP); `set_mem_type` accepts `Cpu`/`Acc`/`Uvm`/
`Both`/`Comm`/`CommAcc` and their lowercase spellings case-insensitively,
returns `None`, raises `TypeError` for a non-`str` and `ValueError` for an
invalid name, and raises `BufferError` while a NumPy/buffer view is live (a
same-type request is a no-op). A NumPy/buffer view (`np.asarray(f)`,
`memoryview(f)`, `f[:]`) first converts `Acc`/`Comm`/`CommAcc` payloads to
`Cpu` and keeps/syncs `Both`, then pins `view_count`. Cheap operations
(copy/assign/`astype`/selection) preserve or adopt the source memory type;
GPU-kernel compute operations may return or leave `Acc`; legacy
`Uvm`/`Comm`/`CommAcc` sources fall back to `Cpu`, split output is `Acc` only
for an explicit `Acc` source on GPU builds, merge output only for all explicit
`Acc` inputs, and the selected-shuffle auto destination is `Acc` only for
uniform explicit-`Acc` non-empty sources else `Cpu` (see
`docs/contents/cpp-structure.md`). At the C++ level, replacing a handle that
shares a viewed slot drops only a shared reference (preflights throw tagged
`BufferError` only when the last reference to a viewed slot would be
released); many Cython structural helpers check `get_view_count() > 0`
unconditionally, and in-place writes under a view remain allowed. `LatData` is
host-only `Cpu` and has no memory-type methods (it keeps `view_count`).

---

## Mutation and Copying

Common field methods include:

- `set_zero()`, `set_unit(...)`, `set_rand(...)`, `set_rand_g(...)`;
- `assign(other)` and in-place `@=` for compatible fields;
- `copy()` / `zeros_like()`, `astype(dtype)`, `reinterpret(dtype, ...)`;
- element-wise helpers `multiply(...)`, `reciprocal()`, `sqrt()`,
  `assign_real_part(...)`, `assign_complex_from_real(...)`,
  `assign_abs(...)`, `assign_ratio(...)`, and `assign_less_than(...)`;
- checksums `get_data_sig()`, `crc32()`, and global reductions `glb_sum()`,
  `qnorm()`, `qnorm_field()`, `glb_max()`, `glb_min()`, and
  `glb_sum_tslice(t_dir=3)`.

Arithmetic on NumPy views (`q.arr` via `np.asarray(f)`) updates the field
in place. Assignment (`@=` or `assign`) preserves the destination's
geometry and halo when it is already initialized; an uninitialized
destination adopts the source layout. Use `set_zero()` before accumulating.

---

## Indexing and NumPy Buffers

`np.asarray(f)` (and `f[:]`) returns a writeable, zero-copy NumPy view with
leading axes `(local_volume, multiplicity, *element_shape)`. Axis 0 is the
flat local site index; `f.__getitem__`/`f.__setitem__` operate on that view.
The `Buffer` protocol is implemented by `FieldCore`; no copy is made for
`np.asarray`, and writes through the view are immediately visible to the
field.

For a `Field` with geometry total site `L`, the local view length is
`geo.local_volume`, not `geo.total_site`. Use `f.get_xg(...)` to convert
between local flat indices and global coordinates.

---

## Shift and Gather/Scatter

- `shift(shift_coor, ...)` shifts field data on the lattice;
- `get_xg(...)` reads element values at global/local coordinates;
- `set_xg(...)` writes element values at global/local coordinates;
- `expanded`/`refresh_expanded` manage the communication-expanded halo when
  needed by shuffles and gathers;
- `release_buffer()` releases active views before re-initialization.

See `docs/qlat/qlat_field_selection.md` for selection construction and
`docs/qlat/qlat_fields_io.md` for the archive I/O layer.

---

## I/O

Field I/O is template-free and available on the generic classes:

```python
f.save(target, field_name=None, *, precision=None, endian="auto",
       new_size_node=None, skip_if_exists=False)
f.load(source, field_name=None, *, precision=None, endian="auto",
       new_size_node=None)
```

A `target`/`source` may be a path or a `ShuffledFieldsWriter`/
`ShuffledFieldsReader`. `precision` and `endian` are validated and passed
through to the `LatData` codec; `Char` storage uses the additive `.latc`
recommendation in the `.lat` family. There are no per-type `.pyx.in`/`.pxd.in`
templates or generated I/O wrappers: all field types use the same generic
`LatData` codec.

---

## Examples

```python
import numpy as np
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

f = q.Field(q.DataType.RealD, geo, 1)
f.set_zero()
arr = np.asarray(f)                    # shape (local_volume, 1)
arr[0, 0] = 1.0

f2 = q.Field(q.DataType.RealD, geo, 1)
f2.assign(f)
f3 = f.copy()
print(f.dtype, f.multiplicity, f.n_sites, f.qnorm())

q.end_with_mpi()
```
