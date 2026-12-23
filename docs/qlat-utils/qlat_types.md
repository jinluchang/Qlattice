# `qlat_utils.types` — `DataType` and Buffer Protocol Support

Source: `qlat-utils/qlat_utils/types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [`DataType` Class](#datatype-class)
3. [`SUPPORTED_DTYPES` and Extensions](#supported-dtypes-and-extensions)
4. [Buffer Class](#buffer-class)
5. [Examples](#examples)

---

## Overview

`qlat_utils.types` defines the Python-level element/data-type vocabulary used
throughout Qlattice and the low-level buffer-protocol helper used by lattice
containers:

- **`DataType`** — a singleton selector mirroring `qlat::DataType`. Its 23
  canonical names cover real/complex scalars, coordinates, color matrices,
  Wilson/Isospin/Spin matrices, Wilson vectors, and their single-precision
  variants. `Int64t`, `Int32t`, and `Int8t` are input aliases for `Long`,
  `Int`, and `Char`.
- **`Buffer`** — a Cython-level implementation of the Python buffer protocol
  (`__getbuffer__` / `__releasebuffer__`) that exposes C++ memory as
  NumPy-compatible buffers without copying.

`DataType` is name/identity based, not a numeric enum: values are singletons
(`q.DataType.ComplexD is q.DataType.ComplexD`), have no public numeric
`.value`, and are compared by identity (`is`). It is the only public
element-type selector for `Field`, `SelectedField`, `SelectedPoints`, and
`LatData`.

Python access:

```python
import qlat_utils as q
# or with the qlat bundle:
# import qlat as q
```

---

## `DataType` Class

`DataType` is exported as `qlat_utils.DataType` and re-exported as
`qlat.DataType`. It is defined in `qlat-utils/qlat_utils/types.pyx`.

### Canonical Members

| Group | Members |
|---|---|
| Base scalar dtypes | `RealD`, `RealF`, `ComplexD`, `ComplexF`, `Long`, `Int`, `Char` |
| Coordinate types | `CoordinateD`, `Coordinate` |
| Color matrices | `ColorMatrix`, `ColorMatrixF`, `AdjointColorMatrix`, `AdjointColorMatrixF` |
| Wilson matrices | `WilsonMatrix`, `WilsonMatrixF`, `NonRelWilsonMatrix`, `NonRelWilsonMatrixF` |
| Isospin matrices | `IsospinMatrix`, `IsospinMatrixF` |
| Spin matrices | `SpinMatrix`, `SpinMatrixF` |
| Wilson vectors | `WilsonVector`, `WilsonVectorF` |

Input aliases: `DataType.Int64t` canonicalizes to `Long`, `DataType.Int32t` to
`Int`, and `DataType.Int8t` to `Char`.

### Construction and String Form

`DataType` values are singleton class attributes; the constructor cannot be
used to create new values. `DataType.from_str(name)` accepts canonical member
names and input aliases and returns the singleton; `dt.to_str()` and
`dt.name` return the canonical member name. `repr(dt)` is
`DataType.<name>`.

### Properties and Metadata

| Member | Meaning |
|---|---|
| `name` / `to_str()` | Canonical member name |
| `to_numpy()` / `leaf_numpy_dtype` | NumPy dtype of one leaf scalar |
| `from_numpy(value)` | `DataType` for a NumPy dtype/scalar class |
| `to_shape()` / `element_shape` | Shape of one element in leaf scalars |
| `to_itemsize()` | Byte size of one leaf scalar |
| `to_format()` | Buffer-protocol format string |
| `byte_size` | Byte size of one complete element |
| `storage_word_size` | Storage word size (bytes) of the element's base type |
| `is_complex` | Whether the leaf scalar is complex |
| `is_integer` | Whether the leaf scalar is integer |
| `is_lat_data_scalar` | Whether this is one of the 7 `LatData` storage dtypes |
| `supports_precision_io` | Whether field I/O supports precision conversion |

Cython code can bridge to the C++ enum with the `from_enum`/`to_enum` Cython
methods, or the exported `data_type_from_enum`/`data_type_to_enum` helpers.

---

## `SUPPORTED_DTYPES` and Extensions

`SUPPORTED_DTYPES` is the 7-member tuple of base storage dtypes:

```python
SUPPORTED_DTYPES == (
    DataType.RealD,
    DataType.RealF,
    DataType.ComplexD,
    DataType.ComplexF,
    DataType.Long,
    DataType.Int,
    DataType.Char,
)
```

Each of these is a valid `LatData(dtype=...)` storage type; all 23 canonical
`DataType` names are valid element types for `Field`/`SelectedField`/
`SelectedPoints`. `DEFAULT_DTYPE` is `DataType.ComplexD`.

`qlat_utils.lat_data.LAT_DATA_EXTENSIONS` maps the 7 storage dtypes to their
recommended `.lat` family extensions: all use `.lat` except `Char`, which uses
the additive `.latc` extension. The extension is conventional, not required
for decoding; see [`qlat_lat_data.md`](qlat_lat_data.md) and
[`../file-io.rst`](../file-io.rst).

---

## Buffer Class

`Buffer` is the internal Cython buffer-protocol implementation used by fields,
selections, and `LatData`. It is normally created implicitly by an object's
`__getbuffer__` and holds the pointer, length, strides, format, and item size
of the exposed memory. Applications should use `np.asarray(obj)` or the
writeable NumPy views returned by fields and `LatData`; `Buffer` itself is not
part of the public application API.

---

## Examples

### Querying Type Metadata

```python
import qlat as q

dt = q.DataType.ColorMatrix
print(dt.name)                 # ColorMatrix
print(dt.to_numpy())           # complex128
print(dt.to_shape())           # (3, 3)
print(dt.to_itemsize())        # 16
print(dt.byte_size)            # 144
print(dt.is_complex)           # True
print(dt.is_lat_data_scalar)   # False

print(q.DataType.from_str("Int64t") is q.DataType.Long)  # True
print(len(q.SUPPORTED_DTYPES))                            # 7
```

### Using `DataType` with Fields and `LatData`

```python
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))

f = q.Field(q.DataType.ComplexD, geo, 1)
f.set_zero()

ld = q.LatData(dtype=q.DataType.RealF)
print(ld.dtype.to_str())       # RealF

q.end_with_mpi()
```

See [`qlat_lat_data.md`](qlat_lat_data.md) for `LatData`, and
[`../qlat/qlat_field_types.md`](../qlat/qlat_field_types.md) for the generic
field API.
