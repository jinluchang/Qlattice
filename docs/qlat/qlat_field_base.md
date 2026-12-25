# `qlat.field` — Public Lattice Field Classes

Source: `qlat/qlat/field.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Constructors](#constructors)
3. [Properties](#properties)
4. [Operations](#operations)
5. [Selection and Serialization](#selection-and-serialization)
6. [I/O](#io)
7. [Examples](#examples)

---

## Overview

`qlat.field` is the public pure-Python lattice-field API. It provides three
type-erased generic classes:

| Class | Storage domain |
|---|---|
| `Field` | Every site of a `Geometry` |
| `SelectedField` | Sites selected by a `FieldSelection` |
| `SelectedPoints` | Points selected by a `PointsSelection` |

They are backed by the private Cython core handles (`FieldCore`,
`SelectedFieldCore`, `SelectedPointsCore`) and are the classes exported as
`qlat.Field`, `qlat.SelectedField`, and `qlat.SelectedPoints`. The former
public base classes are removed; use these generic classes directly. Element
types are selected only with canonical `DataType` singletons
(`q.DataType.RealD`, `q.DataType.ComplexD`, `q.DataType.ColorMatrix`, ...).
There is no alternate element-type argument or legacy alias; use `f.dtype`.

Domain aliases such as `GaugeField`, `Prop`, `SelProp`, `PselProp`,
`GaugeMomentum`, `SpinProp`, `FermionField4d`, `GaugeTransform`, and `CommMarks`
are convenience subclasses that fix a `DataType` and/or multiplicity.

---

## Constructors

```python
q.Field(dtype, geo=None, multiplicity=0)
q.SelectedField(dtype, fsel=None, multiplicity=0)
q.SelectedPoints(dtype, psel=None, multiplicity=0)
```

- `dtype` must be a `DataType` singleton, for example `q.DataType.RealD`,
  `q.DataType.ComplexD`, `q.DataType.ColorMatrix`, or `q.DataType.Char`.
  Passing a class, string, or NumPy dtype raises `TypeError`.
- `geo` is a `Geometry` or `None`; `fsel`/`psel` are the corresponding
  selection objects or `None`.
- `multiplicity` is a non-negative integer (default `0`); positive values
  allocate field storage.

```python
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))
f = q.Field(q.DataType.RealD, geo, 4)       # 4 real doubles per site
f.set_zero()
sf = q.SelectedField(q.DataType.ComplexD, fsel, 1)
sp = q.SelectedPoints(q.DataType.RealD, psel, 1)
```

`Field` also exposes `init_from_geo` for re-initialization; the generic
classes use `f.dtype`. `SelectedPoints` accepts
the integer, shuffle, and selection forms documented in its docstring.

---

## Properties

`Field`, `SelectedField`, and `SelectedPoints` expose `dtype`, `geo`,
`total_site`, `multiplicity`, `n_sites`, `sizeof_m`, `initialized`, and
`local_volume` where applicable. Selection containers additionally expose
`fsel` / `psel` and their sizes; `SelectedPoints` exposes `n_points` and
`points_dist_type`.

`Field`, `SelectedField`, `SelectedPoints`, `FieldSelection` and
`PointsSelection` also expose the read-only `view_count` property (the C++
`Memory` host-view pin) and `set_mem_type(name)`/`get_mem_type()` for the
payload or metadata memory type (names are accepted case-insensitively and
`get_mem_type()` returns the lowercase name; non-`str` raises `TypeError`,
invalid names raise `ValueError`, and a relocating change while a
NumPy/buffer view pins `view_count` raises `BufferError`). The
`Field`/`SelectedField`/`SelectedPoints` payloads default to `cpu` in all
builds; selection metadata defaults to `both` on CUDA/HIP and `cpu` on
CPU-only builds (`selection_metadata_mem_type()`). `LatData` is host-only
`Cpu` and exposes `view_count` only. At the C++ level field/selection
assignment/move/init and selection share/replacement preflights reject only
the release of the **last** reference to a viewed slot (a tagged `BufferError`;
dropping a shared reference while another handle keeps the slot alive
succeeds, `test_shared_viewed_selection_metadata_replacement_succeeds`); many
Cython structural helpers check `get_view_count() > 0` unconditionally, and
`LatData` mutators always raise while `view_count > 0`. In-place writes under a
view (same-size copies and writable NumPy views) remain allowed. Destination
memory-type policy is in `docs/contents/cpp-structure.md`.

Elements are accessed through the NumPy buffer interface. `np.asarray(f)` and
`f[:]` return writeable, zero-copy views; writes through the view update the
field. The buffer shape is `(local_volume, multiplicity, *elem_shape)` for
`Field`. Axis 0 is the flat local site index.

`f.dtype` is a canonical `DataType`; element/data-type metadata is available
through `DataType` (`name`, `to_numpy()`, `to_shape()`, `to_format()`,
`to_itemsize()`, `is_complex`, `is_integer`, and related properties).

---

## Operations

The public generic classes provide the shared field operations:

- `set_zero()`, `set_unit(...)`, `set_rand(rng, ...)`, `set_rand_g(rng, ...)`
  (where supported by the element type);
- in-place arithmetic `+=`, `-=`, `*=`, and `@=` assignment between compatible
  generic fields/selected containers;
- `copy()`, `zeros_like()`, `astype(dtype)`, `reinterpret(...)`, `shift(...)`,
  `set_xg(...)`, `get_xg(...)`, `get_data_sig(...)`, `crc32(...)`;
- global reductions `qnorm()`, `qnorm_field()`, `glb_sum()`,
  `glb_sum_tslice()`, `glb_max()`/`glb_min()` where applicable;
- `f.save(...)` / `f.load(...)` for field I/O, and `SelectedPoints`'
  `to_lat_data()`/`from_lat_data()`, `to_bytes()`/`from_bytes()`, `bcast()`.

Assignment with `@=` copies the source data into the destination and preserves
the destination geometry and halo when initialized; an uninitialized
destination adopts the source geometry.

---

## Selection and Serialization

`FieldSelection` and `PointsSelection` define site/point selections and provide
`save`, `load`, `to_psel`, `to_psel_local`, and `xg_arr` (where applicable).
`SelectedField` stores a `FieldSelection`; `SelectedPoints` stores a
`PointsSelection` or shuffle form. `SelectedPoints.save_str`/`load_str` belong
to `PointsSelection`, while `SelectedPoints` serializes through `save`/`load`
and `to_lat_data`/`from_lat_data`.

---

## I/O

Field I/O is template-free and available on the generic classes:

```python
f.save(path, precision=None, endian="auto", new_size_node=None)
f.load(path, precision=None, endian="auto", new_size_node=None)
f.save(writer, field_name="field", skip_if_exists=False)   # archive target
f.load(reader, field_name="field")                         # archive source
```

`ShuffledFieldsWriter`/`ShuffledFieldsReader` are the archive interfaces. The
`Char` data type uses the additive `.latc` extension in the `.lat` family;
`LatData` and field I/O preserve the `DataType` and byte representation.
No `.pyx.in`/`.pxd.in` or Tempita templates remain in the I/O implementation.

---

## Examples

```python
import numpy as np
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 4]))

f = q.Field(q.DataType.ColorMatrix, geo, 1)
f.set_zero()
a = np.asarray(f)                    # (local_volume, 1, 3, 3, 2)
a[0, 0] = q.mk_identity_color_matrix()

q.end_with_mpi()
```

See `docs/qlat/qlat_field_types.md`, `docs/qlat/qlat_field_selection.md`,
`docs/qlat/qlat_fields_io.md`, and `docs/file-io.rst` for the detailed clean
API pages.
