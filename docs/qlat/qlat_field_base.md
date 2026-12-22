# `qlat.field_base` — Base Classes for Lattice Fields

Source: `qlat/qlat/field_base.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Top-Level Generic Classes](#top-level-generic-classes)
   - [`Field`](#field)
   - [`SelectedField`](#selectedfield)
   - [`SelectedPoints`](#selectedpoints)
3. [`FieldBase` Class](#fieldbase-class)
   - [Type Casting](#type-casting)
   - [Arithmetic Operators](#arithmetic-operators)
   - [Element Access](#element-access)
   - [Serialization — Save and Load](#serialization--save-and-load)
   - [Endianness and Precision Conversion](#endianness-and-precision-conversion)
   - [Checksums](#checksums)
   - [Pickle Support](#pickle-support)
4. [`SelectedFieldBase` Class](#selectedfieldbase-class)
5. [`SelectedPointsBase` Class](#selectedpointsbase-class)
6. [Field Manipulation Utilities](#field-manipulation-utilities)
   - [`split_fields`](#split_fields)
   - [`merge_fields`](#merge_fields)
   - [`merge_fields_ms`](#merge_fields_ms)
   - [`mk_merged_fields_ms`](#mk_merged_fields_ms)
7. [Examples](#examples)

---

## Overview

`field_base` defines the three core abstract base classes that form the data
layer of qlat:

| Base class | Description | Top-level generic class |
|---|---|---|
| `FieldBase` | A lattice field defined on every site of a `Geometry` | `Field(dtype=None, *args, ctype=None, geo=None, multiplicity=None)` |
| `SelectedFieldBase` | A field defined only on sites selected by a `FieldSelection` | `SelectedField(dtype=None, *args, ctype=None, fsel=None, multiplicity=None)` |
| `SelectedPointsBase` | Data at a discrete set of points selected by a `PointsSelection` | `SelectedPoints(dtype=None, *args, ctype=None, psel=..., multiplicity=..., n_points=..., points_dist_type=..., is_reverse=False)` |

The top-level `qlat.Field`, `qlat.SelectedField` and `qlat.SelectedPoints` are
the **type-erased generic classes** defined in `field_types.pyx`,
`selected_field_types.pyx` and `selected_points_types.pyx`; they are not Python
factory functions and are not defined in `field_base.pyx`. Each wraps a
type-erased C++ handle plus a canonical `ElemType` tag and dispatches to the
matching typed implementation. There are no generated per-element
`Field{Type}`/`SelectedField{Type}`/`SelectedPoints{Type}` classes; domain
aliases (`GaugeField`, `Prop`, `SelProp`, `PselProp`, `GaugeMomentum`,
`SpinProp`, `FermionField4d`, `GaugeTransform`, `CommMarks`) are convenience
subclasses fixing `dtype`/`multiplicity`. `field_base_utils` provides the
pure-Python `_hidden_field`/`_hidden_selected_field`/`_hidden_selected_points`
helpers and split/merge helpers.

Each field stores an array of elements indexed by site (and a multiplicity
index within each site). Elements can be real/complex scalars or small fixed-size
matrices (e.g., `ColorMatrix`, `WilsonMatrix`). The `ctype` determines the
element type.

All field classes support NumPy array interface (`np.asarray(field)`) for
zero-copy interoperability with NumPy operations.

---

## Top-Level Generic Classes

### `Field`

```python
Field(dtype=None, *args, ctype=None, geo=None, multiplicity=None) -> Field
```

Create a type-erased generic `Field` of the given element type. `dtype` accepts
an ElemType class/alias, a `DataType` singleton, a name string, or a NumPy
dtype; `Int64t`/`Int32t`/`Int8t` canonicalize to `Long`/`Int`/`Char`. `ctype`
is a legacy synonym. `None` raises `TypeError`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `dtype`/`ctype` | `ElemType`/`DataType`/`str`/NumPy dtype | — | Element type (e.g., `ElemTypeRealD`, `ElemTypeComplexD`) |
| `geo` | `Geometry` or `None` | `None` | Lattice geometry; if `None`, field is uninitialized |
| `multiplicity` | `int` | `None` | Number of elements per site |

Positional forms `Field(dtype, geo, multiplicity)` and
`Field(ctype=..., geo=..., multiplicity=...)` are accepted.

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=4)  # 4 real doubles per site

q.end_with_mpi()
```

### `SelectedField`

```python
SelectedField(dtype=None, *args, ctype=None, fsel=None, multiplicity=None) -> SelectedField
```

Create a type-erased generic `SelectedField` defined only on the sites selected
by `fsel`. `dtype`/`ctype` follow the same canonicalization as `Field`.
`multiplicity == 0` stores `fsel` without allocating field storage.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `dtype`/`ctype` | `ElemType`/`DataType`/`str`/NumPy dtype | — | Element type |
| `fsel` | `FieldSelection` | `None` | Site selection |
| `multiplicity` | `int` | `None` | Number of elements per selected site |

### `SelectedPoints`

```python
SelectedPoints(dtype=None, *args, ctype=None, psel=_UNSET,
               multiplicity=_UNSET, n_points=_UNSET,
               points_dist_type=_UNSET, is_reverse=False) -> SelectedPoints
```

Create a type-erased generic `SelectedPoints` holding data at the points
specified by `psel`. The integer form
`SelectedPoints(dtype, n_points, multiplicity, points_dist_type)` requires
`points_dist_type`. The shuffle forms `(dtype, sp, ssp)`,
`(dtype, sp, ssp, is_reverse)` and `(dtype, sf, ssp)` are also accepted, with
public initializers `init_from_sp_ssp(sp, ssp=None, is_reverse=False)` and
`init_from_sf_ssp(sf, ssp)`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `dtype`/`ctype` | `ElemType`/`DataType`/`str`/NumPy dtype | — | Element type |
| `psel` | `PointsSelection` | — | Point selection |
| `multiplicity` | `int` | — | Number of elements per point |

---

## `FieldBase` Class

`FieldBase` is the abstract base class shared by the generic `Field` handle
and all field element types. It provides common operations shared by all
element types, including the in-place `@=` assignment (with a `Field` source it
calls the C++ `assign_field` and preserves an initialized destination's
geometry/halo; an uninitialized destination adopts the source geometry).

### Type Casting

#### `cast_from(other: FieldBase)`

Cast the raw bytes of `other` (which may have a different element type) into
`self`. The total byte size per site must match:
`other.multiplicity * other.sizeof_m == self.multiplicity * self.sizeof_m`.

`self` is re-initialized with `other.geo` and the appropriate multiplicity.

#### `get_data_sig(rng: RngState) -> float | complex`

Compute a deterministic signature of the field data by dotting with a random
±1 vector drawn from `rng`. Casts internally to `ComplexD` or `RealD` as
needed. The result is globally summed across all MPI ranks.

Useful for checksumming field data to detect corruption or divergence.

#### `as_field(ctype=ElemTypeComplexD) -> FieldBase`

Return a new `Field` of the specified `ctype` with the same content. Performs
type conversion if needed.

#### `from_field(f)`

Assign content from `f` into `self`, converting types if needed.

### Arithmetic Operators

`FieldBase` supports in-place arithmetic with other `FieldBase`,
`SelectedFieldBase`, and `SelectedPointsBase` objects.

#### `__iadd__` (`+=`)

```python
field += other_field
field += selected_field    # accumulates only at selected sites
field += selected_points   # accumulates at the corresponding sites
```

#### `__isub__` (`-=`)

```python
field -= other_field
field -= selected_field
field -= selected_points
```

#### `__imul__` (`*=`)

```python
field *= 2.0                        # scalar multiplication
field *= complex(1.0, 0.5)          # complex scalar multiplication
field *= other_field                # element-wise (other must be ComplexD or RealD)
```

### Element Access

Elements are accessed through the NumPy buffer interface. `np.asarray(f)` and
`f[:]` return the **same writeable, zero-copy view** of the field data; writes
through it change the field, and the view keeps the field's buffer alive.

#### Buffer layout

The buffer shape is

```
(local_volume, multiplicity, *elem_shape)
```

C-contiguous, where `local_volume` is the number of sites **on this MPI rank**
(`prod(geo.node_site)`, so `local_volume == total_volume` on a single rank),
`*elem_shape` is the element shape (`()` for scalar elements, `(3, 3)` for
`ColorMatrix`, `(12, 12)` for `WilsonMatrix`, ...). Axis 0 is the **flat local
site index**: the first coordinate varies fastest, matching
`geo.coordinate_from_index`. For a single-rank `4x4x4x4` lattice the site index
of local coordinate `(x, y, z, t)` is `x + 4*(y + 4*(z + 4*t))`.

```python
import qlat as q

geo = q.Geometry(q.Coordinate([4, 4, 4, 4]))
f = q.Field(q.ElemTypeColorMatrix, geo, 3)

a = np.asarray(f)              # (local_volume, 3, 3, 3), writeable, zero copy
a.shape[1] == f.multiplicity   # True
f[0, 0] = q.ColorMatrix()      # flat site 0, multiplicity 0
```

> **Note:** the coordinate components are in the same order as
> `q.Coordinate`, i.e. `(x, y, z, t)` — not `(t, z, y, x)`.

#### `__getitem__(idx)` / `__setitem__(idx, val)`

Index into the field as a NumPy array. Any valid NumPy index works, including
slices, `...`, `None` (newaxis), and boolean masks:

```python
arr = f[:]            # full array view (same as np.asarray(f))
v = f[0, 0]           # view of the element at flat site 0, multiplicity 0
f[0, 0] = np.eye(3)   # writes through to the field
f[0:2].shape          # (2, multiplicity, *elem_shape)
```

A `Coordinate` is **not** accepted as an index (it is a common mistake because
it looks like the C++ `get_elem` API). Use the flat local site index, or
`get_elem_xg(xg, m)` / `geo.index_from_coordinate(xl)`:

```python
xl = geo.coordinate_from_index(3)
i = geo.index_from_coordinate(xl)
f[i, 0]                       # correct: i == 3
f.get_elem_xg([0, 0, 0, 0], 0)  # global coordinate, collective
```

#### View lifetime

The array holds the field's buffer, so:

- Writing through the array changes the field; reading sees live data.
- Re-initializing the field while an array view is alive raises `ValueError`
  (`f.init_from_geo(...)`), because the buffer would be reallocated.
- Deleting the field while the array is alive is safe — the array keeps the
  data alive.

```python
a = np.asarray(f)
f.init_from_geo(geo)   # ValueError: can't re-init while being viewed
del a
f.init_from_geo(geo)   # ok now
```

#### Coordinate-ordered arrays

The buffer is flat over sites; to get an array indexed by `[x, y, z, t]`, see
[`docs/qlat/qlat_field_indexing.md`](qlat_field_indexing.md). In short, with
`loc = geo.node_site.to_list()` (the **local** dimensions) and `rev = loc[::-1]`:

```python
arr = a.reshape(*rev, f.multiplicity, *elem_shape).transpose(3, 2, 1, 0, 4, 5, 6)
# inverse (write back into the live field), no transpose after the reshape:
a[:] = arr.transpose(3, 2, 1, 0, 4, 5, 6).reshape(a.shape)
```

#### Efficiency

Creating a view has a cost per call. For repeated access, bind the array once
and index that:

```python
a = np.asarray(f)
for i in range(a.shape[0]):
    ... a[i, 0] ...
```

#### `get_elems(idx)` / `set_elems(idx, val)`

Get/set all multiplicity elements at site index `idx`.

#### `get_elem(idx, m=0)` / `set_elem(idx, m, val)`

Get/set a single element at site `idx`, multiplicity `m`.

#### `set_m(f1, m, m1)`

Set component `m` of `self` from component `m1` of `f1`.

### Serialization — Save and Load

Fields support direct (raw binary) and endianness-aware save/load, both to
local files and to shuffled field archives.

All `save_*` and `load_*` methods accept two calling conventions:
- **Local file:** `f.save_64("path/to/file")`
- **Shuffled archive:** `f.save_64(sfw, "field_name")` / `f.load_64(sfr, "field_name")`

#### `save_direct(path, *args, **kwargs) -> int`

Save the field directly without endianness or precision conversion.

#### `load_direct(path, *args, **kwargs) -> int`

Load the field directly. Geometry and multiplicity are determined during
loading. Returns the number of bytes read (0 on failure).

#### `save_64(path, *args, **kwargs) -> int`

Save with 64-bit endianness conversion:
- Local file → big-endian 64-bit
- Shuffled archive → little-endian 64-bit

#### `load_64(path, *args, **kwargs) -> int`

Load with 64-bit endianness conversion (inverse of `save_64`).

#### `save_double(path, *args, **kwargs) -> int`

Alias for `save_64`.

#### `load_double(path, *args, **kwargs) -> int`

Alias for `load_64`.

#### `save_float_from_double(path, *args, **kwargs) -> int`

Convert a double-precision field to single-precision, apply endianness
conversion, and save.

#### `load_double_from_float(path, *args, **kwargs) -> int`

Load a single-precision field and convert to double-precision.

### Endianness and Precision Conversion

#### `to_from_endianness(tag)`

Convert between native endianness and the specified endianness in-place.

| Tag | Meaning |
|---|---|
| `"big_32"` | Big-endian, 32-bit elements |
| `"big_64"` | Big-endian, 64-bit elements |
| `"little_32"` | Little-endian, 32-bit elements |
| `"little_64"` | Little-endian, 64-bit elements |

#### `float_from_double(f: FieldBase)`

Convert double-precision field `f` to single-precision in `self` (which must
be `Field`).

#### `double_from_float(ff: Field)`

Convert single-precision field `ff` to double-precision in `self`.

### Checksums

#### `crc32() -> int`

Compute a CRC-32 checksum of the raw field data.

### Pickle Support

`FieldBase` supports `pickle` via `__getstate__` / `__setstate__`. This only
works reliably on a single MPI node (or when all nodes hold identical data).

---

## `SelectedFieldBase` Class

`SelectedFieldBase` is the abstract base class shared by the generic
`SelectedField` handle and all selected-field element types. It mirrors
`FieldBase` but operates only on sites
selected by a `FieldSelection`.

Key differences from `FieldBase`:

- Initialized with a `FieldSelection` (`fsel`) instead of a `Geometry`.
- `__len__` returns `n_elems` (number of selected sites), not total sites.
- Arithmetic operators (`+=`, `-=`, `*=`) work only with other
  `SelectedFieldBase` instances.
- Provides `glb_sum_tslice(t_dir=3)` — globally sum the selected field over
  time slices, returning a `SelectedPoints`.

Methods `cast_from`, `get_data_sig`, `__getitem__`/`__setitem__`,
`get_elems`/`set_elems`, `get_elem`/`set_elem`, all `save_*`/`load_*`,
`to_from_endianness`, `float_from_double`, `double_from_float`, and pickle
support all behave analogously to `FieldBase` (see above).

---

## `SelectedPointsBase` Class

`SelectedPointsBase` is the abstract base class shared by the generic
`SelectedPoints` handle and all selected-points element types. It holds data at
a discrete set of lattice points selected by a `PointsSelection`.

Key differences from `FieldBase`:

- Initialized with a `PointsSelection` (`psel`) instead of a `Geometry`.
- `__len__` returns `n_points`.
- Provides `save_str()` / `load_str(content)` for text-based serialization.
- Provides restored `to_numpy()` / `from_numpy(arr)` methods for direct NumPy interop.
- Provides public `init_from_sp_ssp(sp, ssp=None, is_reverse=False)` and
  `init_from_sf_ssp(sf, ssp)` initializers used by the shuffle constructor forms.
- `get_data_sig` normalizes the result by `geo.num_node` when the points
  distribution type is `"g"` (global).
- Supports in-place arithmetic (`+=`, `-=`, `*=`) like `FieldBase`.

Methods `cast_from`, `get_data_sig`, `__getitem__`/`__setitem__`,
`get_elems`/`set_elems`, `get_elem`/`set_elem`, and pickle support all behave
analogously to `FieldBase` (see above).

---

## Field Manipulation Utilities

### `split_fields`

```python
split_fields(fs, f)
```

Split field `f` into a list of fields `fs` by the last axis of the
multiplicity. Each element of `fs` can be a pre-existing `FieldBase` (must
have matching `ctype`) or `None` (in which case a new `Field` is created).

### `merge_fields`

```python
merge_fields(f, fs)
```

Merge a list of fields `fs` into field `f` by concatenating along the
multiplicity axis. Inverse of `split_fields`.

### `merge_fields_ms`

```python
merge_fields_ms(f, fms)
```

Merge selected multiplicity components. `fms` is a list of `(field, m)` pairs.
For each output multiplicity index `m`, the data comes from `fms[m][0]` at
multiplicity `fms[m][1]`:

```python
f.get_elem(x, m) == fms[m][0].get_elem(x, fms[m][1])
```

### `mk_merged_fields_ms`

```python
mk_merged_fields_ms(fms) -> FieldBase
```

Convenience wrapper that creates and returns the merged field. Equivalent to:

```python
f = Field(dtype=fms[0][0].dtype)
merge_fields_ms(f, fms)
return f
```

---

## Examples

### Creating and Populating a Field

```python
import qlat as q
import numpy as np

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=4)

# Fill with random data
rng = q.RngState("seed")
f.set_rand(rng, 1.0, -1.0)

# Access as NumPy array
arr = np.asarray(f)
print(arr.shape)  # (n_sites, 4)

q.end_with_mpi()
```

### Arithmetic Operations

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f1 = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
f2 = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)

rng = q.RngState("seed")
f1.set_rand(rng, 1.0, -1.0)
f2.set_rand(rng, 1.0, -1.0)

f1 += f2        # element-wise addition
f1 *= 2.0       # scalar multiplication
f1 -= f2

q.end_with_mpi()
```

### Checksumming with `get_data_sig`

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f = q.Field(q.ElemTypeComplexD, geo, 4)
rng = q.RngState("init")
f.set_rand(rng, 1.0, -1.0)

sig = f.get_data_sig(q.RngState("sig"))
print(f"Signature: {sig}")

q.end_with_mpi()
```

### Type Casting Between Fields

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f_real = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=2)
rng = q.RngState("seed")
f_real.set_rand(rng, 1.0, -1.0)

f_complex = q.Field(q.ElemTypeComplexD)
f_complex.cast_from(f_real)  # RealD(mult=2) -> ComplexD(mult=1)

q.end_with_mpi()
```

### Save and Load

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
rng = q.RngState("seed")
f.set_rand(rng, 1.0, -1.0)

# Save to file (with endianness conversion)
f.save_double("field.dat")

# Load back
g = q.Field(q.ElemTypeRealD)
g.load_double("field.dat")

q.end_with_mpi()
```

### Splitting and Merging Fields

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=6)
rng = q.RngState("seed")
f.set_rand(rng, 1.0, -1.0)

# Split into 2 fields of multiplicity 3
fs = [None, None]
q.split_fields(fs, f)
print(fs[0].multiplicity)  # 3
print(fs[1].multiplicity)  # 3

# Merge back
g = q.Field(q.ElemTypeRealD)
q.merge_fields(g, fs)

q.end_with_mpi()
```

### Merging Selected Components

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
f0 = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=3)
f1 = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=3)
rng = q.RngState("seed")
f0.set_rand(rng, 1.0, -1.0)
f1.set_rand(rng, 1.0, -1.0)

# Merge: output[m] comes from f0[0] for m=0, f1[1] for m=1
fms = [(f0, 0), (f1, 1)]
f = q.mk_merged_fields_ms(fms)
print(f.multiplicity)  # 2

q.end_with_mpi()
```
