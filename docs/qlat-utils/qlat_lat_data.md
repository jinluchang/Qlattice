# `qlat_utils.lat_data` — Lattice Data Container

Source: `qlat-utils/qlat_utils/lat_data.pyx.in`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [LatData Types](#latdata-types)
3. [Construction](#construction)
4. [Dimension Metadata](#dimension-metadata)
5. [Data Access](#data-access)
6. [I/O Operations](#io-operations)
7. [MPI Operations](#mpi-operations)
8. [Arithmetic](#arithmetic)
9. [NumPy Buffer Protocol](#numpy-buffer-protocol)
10. [Serialization](#serialization)
11. [Examples](#examples)

---

## Overview

`lat_data` is a template module (`.pyx.in`) that generates `LatData` container
classes for multi-dimensional arrays with labeled dimensions and named indices.
Each `LatData` instance stores a ranked array where each dimension has a name
and optional string labels for its indices, making it suitable for
momentum-projected correlator data, per-site observables, and similar
structured lattice QCD datasets.

The generated classes support the NumPy buffer protocol for zero-copy array
access, MPI broadcast and global sum operations, and a human-readable
text-based file format.  Only `LatData` (double precision) provides display
and arithmetic; see [LatData Types](#latdata-types) and
[Arithmetic](#arithmetic).

---

## LatData Types

| Class | Element Type | Default `is_complex` | Storage (complex / real) |
|-------|--------------|----------------------|--------------------------|
| `LatData` | `RealD` (double) | `True` | `complex128` / `float64` |
| `LatDataRealF` | `RealF` (float) | `True` | `complex64` / `float32` |
| `LatDataInt` | `Int` (int32) | `False` | — / `int32` |
| `LatDataLong` | `Long` (int64) | `False` | — / `int64` |

All four classes share the container, metadata, NumPy buffer, MPI, I/O,
copy/assignment and pickle API, with per-class defaults and storage dtypes.
Only `LatData` has the display and arithmetic methods (`str()`, `show()`,
`qnorm()`, `+`, `-`, `*`, unary `-`/`+` and their in-place forms); the
`LatDataRealF`, `LatDataInt` and `LatDataLong` classes do not expose those
methods, and applying those operators to them raises `TypeError`.

`LatDataInt` and `LatDataLong` cannot store complex values: there is no complex
integer NumPy dtype.  `is_complex=True` is rejected with
`ValueError("<Class> does not support is_complex=True")` at every metadata
entry point (`mk_lat_data_int` / `mk_lat_data_long`, `set_info`,
`set_dim_sizes`, `from_numpy`, `from_list`, `__setstate__`), and the reserved
trailing `re-im` dimension name is rejected by `set_dim_name` (on the last real
dimension), `set_info`, `from_numpy` and `__setstate__`.  Loading a legacy file
or byte string that carries complex integer metadata also raises `ValueError`
instead of exposing a buffer NumPy cannot read.

---

## Construction

### Generated constructors

`LatData()`, `LatDataRealF()`, `LatDataInt()` and `LatDataLong()` take **no**
arguments.  The no-argument constructor creates an empty default object
(`ndim() == 0`, `is_complex() == False`, a zero-valued scalar in the class's
real storage dtype).  Extra positional or keyword arguments raise `TypeError`;
use the factory functions below or `set_info` to populate an object.

### `mk_lat_data(info_list, is_complex=True)`

Factory function to create a `LatData` with the given dimension layout.

```python
ld = q.mk_lat_data([["t", 8], ["p", 3]])
```

| Parameter | Description |
|-----------|-------------|
| `info_list` | List of `[dim_name, dim_size, dim_indices?]` entries |
| `is_complex` | Whether the last (innermost) dimension is complex (re/im) |

### `mk_lat_data_real_f(info_list, is_complex=True)`

Same as `mk_lat_data` but creates a `LatDataRealF` (single-precision).

### `mk_lat_data_int(info_list)`

Same as `mk_lat_data` but creates a `LatDataInt` (int32, non-complex).  The
optional `is_complex` keyword defaults to `False`; passing `True` raises
`ValueError`.

### `mk_lat_data_long(info_list)`

Same as `mk_lat_data` but creates a `LatDataLong` (int64, non-complex).  The
optional `is_complex` keyword defaults to `False`; passing `True` raises
`ValueError`.

### `set_info(info_list, is_complex=class default)`

Set the dimension layout on an existing instance and zero the data.  Each
`info_list` entry is `[dim_name, dim_size]` or
`[dim_name, dim_size, dim_indices]`.  `is_complex` defaults to `True` for
`LatData`/`LatDataRealF` and `False` for the integer variants; the integer
variants reject `True` with `ValueError`.

```python
ld = q.LatData()
ld.set_info([["t", 8], ["mom", 3, ["(0,0,0)", "(1,0,0)", "(1,1,0)"]]])
```

---

## Dimension Metadata

| Method | Description |
|--------|-------------|
| `ndim()` | Number of dimensions (excluding the implicit re/im axis) |
| `dim_name(dim)` | Name of dimension `dim` |
| `dim_size(dim)` | Size of dimension `dim` |
| `dim_names()` | List of all dimension names |
| `dim_sizes()` | List of all dimension sizes |
| `dim_indices(dim, is_filling_default=False)` | String labels for dimension `dim` |
| `dim_idx(dim, idx)` | Look up the integer index of a string label |
| `info(dim=None)` | Full info for one dimension, or all dimensions if `dim` is `None` |
| `is_complex()` | Whether the data has a complex (re/im) dimension |
| `set_dim_sizes(sizes, is_complex=class default)` | Resize the buffer (not zeroed; use `set_info` to zero) |
| `set_dim_name(dim, name, indices=None)` | Set name and optional labels for dimension `dim` |

The dimension index `dim` always refers to the real dimensions reported by
`ndim()`; the implicit trailing `re-im` dimension is not addressable.
`dim_name`, `dim_size`, `dim_indices`, `set_dim_name` and `info` validate
`0 <= dim < ndim()` with Python assertions (so a bad index raises
`AssertionError` under normal Python; the checks are stripped under `-O`).
`dim_idx` checks the same range explicitly and raises `RuntimeError` instead.

`dim_idx(dim, idx)` resolves `idx` to an integer index:

- On an unlabelled dimension, `idx` must be a whole-string integer:
  `"0"` .. `"size-1"`, or the default negative spelling `"-1"` .. `"-size"`
  (label `-i-1` means index `i`).  Non-integer labels such as `"x1"`, `"1x"`,
  `"1.5"` or `"missing"` raise `RuntimeError`.
- On a fully labelled dimension, a unique exact label match wins.  Duplicate
  exact labels are rejected as ambiguous.  If there is no exact match, a
  unique substring match is accepted (for example `"2"` can select `"t2"`);
  ambiguous or missing substrings raise `RuntimeError`.
- On a partially labelled dimension, a unique exact label match wins
  (duplicates rejected); otherwise only the default negative labels
  `-size` .. `-len(labels)-1` for the unlabelled suffix are accepted.

`dim_indices(dim, is_filling_default=True)` fills missing labels with the
default `-1`, `-2`, ... strings.  `set_dim_name(dim, name, indices=None)`
converts labels with `str`, replaces newlines with two spaces, and clears the
labels when `indices` is omitted.  Duplicate labels are allowed in metadata;
`dim_idx` rejects only ambiguous lookups.

`set_dim_sizes` defaults `is_complex` to the class default; the integer
variants reject `True` with `ValueError`.  `is_match(other)` compares dimension
names, sizes and complex/real layout; labels and values are ignored, and
comparing different `LatData*` variants raises `TypeError`.

---

## Data Access

`LatData` supports standard Python indexing via `__getitem__` and
`__setitem__`, backed by `np.asarray`:

```python
ld[0, 1] = 3.14
val = ld[0, 1]
```

### Conversion

| Method | Description |
|--------|-------------|
| `to_numpy()` | Copy data to a NumPy array |
| `from_numpy(arr, dim_names=None, is_complex=class default)` | Load from a NumPy array |
| `to_list()` | Flatten to a Python list |
| `from_list(val, is_complex=class default)` | Load from a flat Python list |
| `set_zero()` | Zero all elements (all four variants) |

`from_numpy` sets the shape and dimension names (default `"i"`, `"j"`, ...)
only when the object is initially empty; at least `arr.ndim` names are then
required and extra names are ignored.  On an already-shaped object it copies
the data and ignores `dim_names` and `is_complex` (except that the integer
variants still reject `is_complex=True` with `ValueError`).  `from_list`
creates a single dimension named `"i"` on an empty object and otherwise writes
into the existing shape and metadata.  `to_numpy()` returns an owning copy;
`np.asarray(ld)` is a zero-copy view.

---

## I/O Operations

| Method | Description |
|--------|-------------|
| `save(path)` | Save from node 0 |
| `load(path)` | Load from node 0 and broadcast |
| `save_node(path)` | Save on every node |
| `load_node(path)` | Load on every node (no broadcast) |
| `save_str()` | Serialize to a bytes object |
| `load_str(content)` | Deserialize from bytes |

All loaders are available on every variant.  Missing files, corrupt or
truncated data, and content written by a different variant raise
`RuntimeError`; `load_str(b"")` resets the object to the empty default.  For
`LatDataInt` and `LatDataLong`, a payload with legacy complex integer metadata
raises `ValueError` and leaves the target unchanged.  Calling `load_node`,
`load` or `load_str` while a NumPy view or `memoryview` is alive raises
`ValueError("can't load while being viewed")` before touching the data.

### `load_lat_data(path)`

Factory function: load a `LatData` (RealD) from file, from node 0 with
broadcast.

```python
ld = q.load_lat_data("data/prop.lat")
```

### `load_lat_data_real_f(path)`

Same but returns `LatDataRealF`.

### `load_lat_data_int(path)`

Same but returns `LatDataInt`; legacy complex integer content raises
`ValueError`.

### `load_lat_data_long(path)`

Same but returns `LatDataLong`; legacy complex integer content raises
`ValueError`.

---

## MPI Operations

| Method | Description |
|--------|-------------|
| `bcast(root=0)` | Broadcast data from `root` to all nodes |
| `glb_sum()` | Return a new `LatData` with global-summed data |
| `glb_sum_in_place()` | Global-sum in place |

---

## Arithmetic

Only `LatData` (the double-precision variant) supports arithmetic and display:
`LatDataRealF`, `LatDataInt` and `LatDataLong` do not expose these methods, so
applying `+`, `-`, `*` etc. to them raises `TypeError`.

| Operation | Description |
|-----------|-------------|
| `ld1 + ld2` | Element-wise addition |
| `ld1 - ld2` | Element-wise subtraction |
| `ld * scalar` | Scalar multiplication (Python `float` or `complex`) |
| `-ld` | Negation |
| `+ld` | Unary plus (returns the same object) |
| `ld += ld2` | In-place addition |
| `ld -= ld2` | In-place subtraction |
| `ld *= scalar` | In-place scalar multiplication |
| `ld.qnorm()` | Squared norm of the data vector |

A complex scalar on real `LatData` (`is_complex=False`) raises `RuntimeError`
for `*`, `*=`, and `scalar *`.  Operands with mismatched metadata raise
`RuntimeError`.  `-ld` returns a new negated object; `+ld` returns `ld` itself.

### Assignment (`@=`)

`ld1 @= ld2` replaces the metadata and data of `ld1` with a copy of `ld2` and
returns `ld1`.  The source may be the same variant, or `LatData` and
`LatDataRealF` may assign to each other; other types raise an `Exception`.
The assignment is rejected with `ValueError("can't load while being viewed")`
while a NumPy view is live on `ld1`.

---

## NumPy Buffer Protocol

All four classes implement the buffer protocol, enabling zero-copy NumPy array
and `memoryview` access:

```python
arr = np.asarray(ld)  # zero-copy view
```

The shape is `(dim0_size, dim1_size, ...)` over the real dimensions only.

| Class | Complex storage | Real storage | `memoryview` format (complex / real) |
|-------|-----------------|--------------|--------------------------------------|
| `LatData` | `complex128` | `float64` | `Zd` / `d` |
| `LatDataRealF` | `complex64` | `float32` | `Zf` / `f` |
| `LatDataInt` | — | `int32` | — / `i` |
| `LatDataLong` | — | `int64` | — / `q` |

For complex data the real/imaginary parts are encoded in the dtype, not as an
extra dimension.  `ld.view_count` counts live views.  While `view_count > 0`,
the mutating entry points `load_node`, `load`, `load_str`, `from_numpy`,
`from_list`, `set_info`, `set_dim_sizes`, `__setstate__` and `@=` raise
`ValueError` (the loaders use `"can't load while being viewed"`;
`set_dim_sizes` uses `"can't change shape while being viewed"`).  `to_numpy`,
`save_str`, `save_node`, `save` and `__getstate__` remain available while a
view is live.

---

## Serialization

All four `LatData*` variants pickle through `__reduce__`, which returns
`(type(self), (), self.__getstate__())` and therefore uses the no-argument
constructor.  `__getstate__` returns the five-item list
`[is_complex, dim_sizes, dim_names, dim_indices, data_arr]` (a NumPy copy in the
variant's storage dtype), and `__setstate__` restores it via
`from_numpy(..., is_complex=is_complex)`.  This preserves dimension metadata,
the real/complex layout and the data as an independent copy; pickle protocols
0, 1, 2 and `pickle.HIGHEST_PROTOCOL` all round-trip.  The saved `is_complex`
is restored exactly, so pickling an empty default `LatData()` or
`LatDataRealF()` keeps its real scalar buffer rather than the class default
complex layout.  `__getstate__` is allowed while a view is live, while
`__setstate__` raises `ValueError` if a view is live.  For `LatDataInt` and
`LatDataLong`, a state with `is_complex=True` or a trailing `re-im` dimension
name is rejected with `ValueError`.

---

## Examples

### Create and populate a LatData

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 8], ["mom", 3]], is_complex=True)
ld.set_dim_name(1, "mom", ["(0,0,0)", "(1,0,0)", "(1,1,0)"])
ld[0, 0] = 1.0 + 0.5j
if q.get_id_node() == 0:
    print("shape:", ld.dim_sizes())
    print("value:", ld[0, 0])
```

### Query dimension metadata

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 4], ["mom", 3, ["p0", "p1", "p2"]]], is_complex=True)
if q.get_id_node() == 0:
    print("ndim:", ld.ndim())               # 2
    print("dim_names:", ld.dim_names())     # ['t', 'mom']
    print("dim_sizes:", ld.dim_sizes())     # [4, 3]
    print("is_complex:", ld.is_complex())   # True
    print("dim_indices(1):", ld.dim_indices(1))  # ['p0', 'p1', 'p2']
    print("dim_idx(1, 'p1'):", ld.dim_idx(1, "p1"))  # 1
```

### Arithmetic operations

```python
import qlat_utils as q

ld_a = q.mk_lat_data([["t", 4]])
ld_b = q.mk_lat_data([["t", 4]])
ld_a[0] = 1.0
ld_b[0] = 2.0

ld_sum = ld_a + ld_b         # element-wise addition
ld_diff = ld_a - ld_b        # element-wise subtraction
ld_scaled = ld_a * 3.0       # scalar multiplication
ld_neg = -ld_a               # negation

ld_a += ld_b                 # in-place addition
ld_a *= 0.5                  # in-place scalar multiplication
if q.get_id_node() == 0:
    print("qnorm:", ld_a.qnorm())  # squared norm
```

### NumPy buffer protocol (zero-copy)

```python
import qlat_utils as q
import numpy as np

ld = q.mk_lat_data([["t", 4], ["x", 3]])
ld[0, 0] = 5.0
arr = np.asarray(ld)    # zero-copy view
arr[1, 1] = 7.0         # writes through to LatData
if q.get_id_node() == 0:
    print("ld[1,1]:", ld[1, 1])  # 7.0
```

### Pickle round-trip

```python
import qlat_utils as q
import pickle

ld = q.mk_lat_data([["t", 4], ["mom", 2, ["p0", "p1"]]])
ld[0, 0] = 1.0 + 0.5j
data = pickle.dumps(ld)
ld_restored = pickle.loads(data)
if q.get_id_node() == 0:
    print("dim_names:", ld_restored.dim_names())
    print("dim_indices(1):", ld_restored.dim_indices(1))
```

### save_str / load_str round-trip

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 4], ["p", 2]])
ld[0, 0] = 1.5
content = ld.save_str()     # serialize to bytes
ld2 = q.LatData()
ld2.load_str(content)       # deserialize
```

### Load from file and convert to NumPy

```python
import qlat_utils as q
import numpy as np

ld = q.load_lat_data("data/pion_corr.lat")
arr = np.asarray(ld)
if q.get_id_node() == 0:
    print("NumPy shape:", arr.shape)
```

### MPI global sum

```python
import qlat_utils as q

size_node_list = [[1, 1, 1, 1]]
q.begin_with_mpi(size_node_list)
ld = q.mk_lat_data([["t", 8]])
ld.set_zero()
# ... accumulate local data ...
ld.glb_sum_in_place()  # sum across all nodes
q.end_with_mpi()
```
