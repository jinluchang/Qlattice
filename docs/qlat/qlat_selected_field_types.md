# `qlat.selected_field_types` — Generic Selected-Field Handles

Source: `qlat/qlat/selected_field_types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Supported Element Types](#supported-element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Assignment and Copying](#assignment-and-copying)
6. [Mutation Operations](#mutation-operations)
7. [Shifting and Reflection](#shifting-and-reflection)
8. [I/O Operations](#io-operations)
9. [NumPy Buffer Protocol](#numpy-buffer-protocol)
10. [Serialization](#serialization)
11. [Selected-Field Type Dictionary](#selected-field-type-dictionary)
12. [Examples](#examples)

---

## Overview

`selected_field_types` declares the single generic
`SelectedField(SelectedFieldBase)` class. It stores field data only on a subset
of lattice sites identified by a `FieldSelection`, reducing memory and
communication costs when only part of the lattice is needed. The element type
is a runtime `dtype`, backed by the non-template C++ `SelectedField`
type-erased handle. There are no generated `SelectedField{Type}` classes and no
`.pyx.in`/`.pxd.in` or Tempita template; the domain alias `SelProp` (in the propagator module) is a
convenience subclass fixing `WilsonMatrix` and multiplicity 1.

## Supported Element Types

The dtype accepts the same canonical ElemType/DataType values as `Field`:
the five complex matrices (`ColorMatrix`, `WilsonMatrix`,
`NonRelWilsonMatrix`, `IsospinMatrix`, `SpinMatrix`), `WilsonVector`,
`ComplexD`/`ComplexF`, `RealD`/`RealF`, the integer values (`Long`, `Int`,
`Int64t`, `Int32t`, `Int8t`, `Char`), and `Coordinate`/`CoordinateD`.
`_canonicalize_ctype` accepts an ElemType class/alias, a `DataType` singleton,
a name string, or a NumPy dtype; `None` raises `TypeError`. Coordinate
containers support buffers/copy/assignment/swap/`set_zero`, but arithmetic,
random initialization, I/O and LatData conversion are intentionally not
supported.

## Construction

The generic constructor is:

```python
SelectedField(dtype=None, *args, ctype=None, fsel=None, multiplicity=None)
```

`ctype` is a legacy synonym for `dtype`. Accepted forms include:

```python
sf = q.SelectedField(dtype=q.ElemTypeRealD)                  # empty
sf = q.SelectedField(q.ElemTypeRealD)                        # dtype as positional arg
sf = q.SelectedField(dtype=q.ElemTypeRealD, fsel=fsel, multiplicity=1)
sf = q.SelectedField(q.ElemTypeRealD, fsel)                  # allocation with selection
sf = q.SelectedField(q.ElemTypeRealD, fsel, multiplicity)
sf = q.SelectedField(ctype=q.ElemTypeRealD, fsel=fsel, multiplicity=1)
```

`fsel` is a `FieldSelection` specifying which lattice sites are selected.
With `multiplicity == 0` the selected field stores `fsel` metadata without
allocating field storage; a nonzero multiplicity allocates storage. Selection
metadata is exposed as `self.fsel`; typed/generic copy construction shares
`fsel` cheaply. `FieldSelection` may also come from a `Psel`/selection builder;
see [`qlat.field_selection`](qlat_field_selection.md).

## Properties

| Property | Type | Description |
|---|---|---|
| `fsel` | `FieldSelection` | Selection of the stored lattice sites |
| `n_elems` | `int` | Number of selected sites |
| `total_site` | `Coordinate` | Total lattice dimensions |
| `multiplicity` | `int` | Number of elements per site |
| `sizeof_m` | `int` | Size of one element in bytes |
| `geo` | `Geometry` | Detached copy of the lattice geometry; editing it does not alter the field |

## Assignment and Copying

The `@=` operator assigns data. It does **not** change `self.fsel`.

```python
sf1 @= sf2                  # SelectedField ← SelectedField (fsel may differ)
sf  @= f                    # SelectedField ← Field (scatter into selected sites)
sf  @= sp                   # SelectedField ← SelectedPoints
```

| Method | Description |
|---|---|
| `copy(is_copying_data=True)` | `True`: deep data copy; `False`: fresh independent zeroed buffer and an independent `fsel` copy (same geometry/multiplicity/n_elems), never sharing the source metadata or data |
| `to_numpy()` / `from_numpy(arr)` | Direct NumPy buffer conversion/copy helpers on the base class |
| `set_zero()` | Set all elements to zero |
| `swap(f1)` | Swap contents with another `SelectedField` of the same type |
| `swap_cast(f1)` | Swap raw bytes with a `SelectedField` |
| `swap_sp_cast(sp, geo=None)` | Swap raw bytes (and optional geometry) with a generic `SelectedPoints` of `ElemTypeChar`; returns the resulting `Geometry`; the input `geo` is not modified and `psel`/`fsel` are unaffected |

```python
geo = sf.swap_sp_cast(sp)          # swap field data; returns resulting geometry
geo = sf.swap_sp_cast(sp, geo)     # optional geometry swap; rebind the result
```

Geometry updates use copy-on-write internally, so a `Geometry` reachable
through another field or a cache is not mutated; the `.geo` property is a
detached copy.

## Mutation Operations

```python
sf.set_zero()                                  # zero all elements
sf.set_rand(rng, upper=1.0, lower=0.0)        # uniform random
sf.set_rand_g(rng, center=0.0, sigma=1.0)     # Gaussian random
```

| Method | Description |
|---|---|
| `qnorm()` | Global squared norm (scalar float) |
| `qnorm_field()` | Per-site squared norm → `SelectedField` |

## Shifting and Reflection

```python
sf_shifted = sf.shift(shift, is_reflect=False)
```

Return a new shifted `SelectedField`. `self` is not modified. If `shift` is
`None` and `is_reflect` is `False`, returns a plain copy.

## I/O Operations

```python
total_bytes = sf.read_direct(filename)
total_bytes = sf.write_direct(filename)

total_bytes = sf.read_sfr_direct(sfr, filename)          # from ShuffledFieldsReader
total_bytes = sf.write_sfw_direct(sfw, filename)          # via ShuffledFieldsWriter
sf.write_sfw_direct(sfw, filename, skip_if_exist=True)   # skip if already written
```

The shuffled I/O methods (`read_sfr_direct`, `write_sfw_direct`) use a
`ShuffledBitSet` cache from the reader/writer for efficient data transfer.
`read_as_char` returns a generic `SelectedField` with `ElemTypeChar`.

## NumPy Buffer Protocol

All supported selected-field dtypes support zero-copy NumPy access through the
Python buffer protocol using `DataView`:

```python
arr = np.asarray(sf)    # shape: (n_elems, multiplicity, *element_shape)
```

`DataView` carries the extended `DataType` and leaf `format`, shape, itemsize
and byte strides; `SelectedField.view()` accepts host-accessible memory
(`Cpu`/`Both`/`Uvm` allowed; `Acc`/`CommAcc`/`Comm` and other memory raise a
tagged `ValueError: DataView: memory type must be Cpu, Both or Uvm; got ...`,
mapped to Python `ValueError`). `view_count` tracks live buffer
exports; mutating/reinitializing while `view_count > 0` is rejected. The
buffer protocol follows the same conventions as `Field` but with `n_elems`
(selected sites) instead of `n_sites` (local sites). Coordinate containers are
supported for buffers/copy/assignment/swap/`set_zero`, but their
arithmetic/random/I/O methods are not supported. On the C++ side the typed
templates are `SelectedFieldT<M>` (with `FieldT<M>`/`SelectedPointsT<M>`) and
are guarded by `IsBasicFieldType<M>`; the bare C++ `SelectedField` is the
type-erased handle.

## Serialization

```python
state = sf.__getstate__()     # serialize (single-node only)
sf.__setstate__(state)        # deserialize (single-node only)
```

Serialization only works when running on a single node or when all nodes hold
identical data.

## Selected-Field Type Dictionary

`selected_field_type_dict` is an empty legacy compatibility dictionary, not a
factory map. Construct the generic class with `dtype=...` instead:

```python
import qlat as q
assert q.selected_field_type_dict == {}
sf = q.SelectedField(dtype=q.ElemTypeRealD, fsel=fsel, multiplicity=1)
```

## Examples

```python
import qlat as q
import numpy as np

q.begin_with_mpi([1, 1, 1, 4])

geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

# Create a field and populate it
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
rng = q.RngState("seed-1")
f.set_rand_g(rng)

# Build a field selection (select all sites)
fsel = q.FieldSelection(geo, 0)

# Create a selected field
sf = q.SelectedField(dtype=q.ElemTypeRealD, fsel=fsel, multiplicity=1)
sf @= f                    # scatter from full field
print(f"n_elems: {sf.n_elems}")

# Access as NumPy array
arr = np.asarray(sf)
print(f"Shape: {arr.shape}")

# Restored direct NumPy conversion
sf2 = q.SelectedField(dtype=q.ElemTypeRealD, fsel=fsel, multiplicity=1)
sf2.from_numpy(sf.to_numpy())

# Norm
norm = sf.qnorm()
print(f"qnorm: {norm}")

# Copy and shift
sf_copy = sf.copy()
sf_shifted = sf.shift(q.Coordinate([1, 0, 0, 0]))

q.end_with_mpi()
```
