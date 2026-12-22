# `qlat_utils.types` — Element Type Descriptors and Buffer Protocol Support

Source: `qlat-utils/qlat_utils/types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [`DataType` Class](#datatype-class)
3. [Buffer Class](#buffer-class)
4. [ElemType Hierarchy](#elemtype-hierarchy)
5. [Matrix Types](#matrix-types)
6. [Scalar Types](#scalar-types)
7. [Type Properties Reference](#type-properties-reference)
8. [Examples](#examples)

---

## Overview

`types` defines the Python-level type descriptors for the fundamental data types used in lattice QCD calculations. It provides:

- **`DataType`** — the 15-value singleton selector for the qlat-wide element/data vocabulary (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`, `ColorMatrix`, `WilsonMatrix`, `NonRelWilsonMatrix`, `IsospinMatrix`, `SpinMatrix`, `WilsonVector`, `Char`, `Coordinate`, `CoordinateD`), mirroring the C++ `qlat::DataType` enum. Only the six scalar dtypes are valid `LatData` storage dtypes; aliases `Int64t`/`Int32t`/`Int8t` canonicalize to `Long`/`Int`/`Char`.
- **`Buffer`** — a Cython-level implementation of the Python buffer protocol (`__getbuffer__` / `__releasebuffer__`) that allows C++ memory to be exposed as NumPy-compatible buffers without copying.
- **`ElemType` class hierarchy** — a family of descriptor classes, each encoding the shape, itemsize, format string, and byte-size of a specific C++ lattice type (e.g., `ColorMatrix`, `WilsonMatrix`, `ComplexD`, `RealD`, etc.).

These types serve as metadata bridges between C++ field storage and Python's buffer/NumPy ecosystem.

> **Scope note (`ElemType*`, `DataType`, and fields):** `ElemType*` remain the
> Python field/selected descriptors and legacy dispatch tags; there are no
> generated per-element `Field{Type}`/`SelectedField{Type}`/
> `SelectedPoints{Type}` classes, and the `field_type_dict` registries are
> empty legacy containers. The three `field_ctypes_*` category lists remain for
> internal dispatch. `DataType` is now the qlat-wide 15-value enum (`None = 0` is the C++-only
> invalid sentinel) used by `FieldElemType`, generic `Field`/`SelectedField`/
> `SelectedPoints`, `DataView` and `FieldT`/`SelectedFieldT`/`SelectedPointsT`
> through the installed `IsBasicFieldType<M>` trait. `LatData` still accepts
> only the six scalar dtypes (`is_lat_data_dtype`), and `SUPPORTED_DTYPES` is
> the six-member tuple; the selected-points `to_lat_data`/`from_lat_data`
> bridge is restricted to the supported scalar/matrix groups. Extended
> `DataType` members are not valid for `LatData(dtype=...)` and raise a tagged
> `ValueError`. `ElemType*` are still not accepted by `LatData(dtype=...)`.
> On the C++ side the in-memory LatData container is the element-tagged
> `LatDataT<T>` (element tags `ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`;
> its payload is `qlat::vector<T> res`), the type-erased handle is `LatData`
> (default `ComplexD` shape-() scalar in `Cpu` memory, preserving explicit
> `Uvm`/`Both`; copy construction cheap/shared, assignment deep, move cheap;
> `glb_sum(const LatData&)` deep-assigns its working copy (`LatData work; work =
> ld;`), leaving source/aliases unchanged), and `DataView` is the non-owning
> runtime-typed public-field struct with
> **eight** public fields (including `format`), no accessors or
> mutators/kernels. `DataView` accepts all 15 valid non-`None` `DataType`
> values; `check_dataview_mem_type` accepts host-accessible `Cpu`, `Both`
> (via its CPU side) and `Uvm`, while `Acc`/`Comm`/`CommAcc` and other memory
> types raise tagged `ValueError: DataView: memory type must be Cpu, Both or
> Uvm; got ...`. Its raw-byte
> `get_data(const DataView&)` overload is declared in `utils.h` (which includes
> `data-view.h`) and defined out-of-line in `lib/utils.cpp`, not in
> `data-view.h` itself. `DataType` is no longer a future seed: it is the
> current qlat-wide tag/variant vocabulary; see
> [the migration guide](../contents/latdata-migration.md).

Python access:

```python
import qlat_utils as q
```

---

## `DataType` Class

`DataType` is the singleton dtype selector for the current qlat-wide type
system. It is defined in `qlat_utils.types` and exported from
`qlat_utils.types`, `qlat_utils.c` and the `qlat_utils` top level; `qlat`
re-exports it as `q.DataType` / `q.c.DataType`. Direct `DataType(...)`
construction raises `TypeError`; class attributes are the only instances and
are not ints.

C++ defines `enum class DataType : std::uint32_t` in the installed,
self-contained, LatData-independent header
`qlat-utils/qlat_utils/include/qlat-utils/data-type.h`:

| Value | Member | Python `to_numpy()` leaf | `to_format()` | `to_itemsize()` | `to_shape()` |
|---|---|---|---|---|---|
| 0 | `None` (C++ only; invalid sentinel) | — | — | — | — |
| 1 | `ComplexD` | `complex128` | `Zd` | 16 | `()` |
| 2 | `RealD` | `float64` | `d` | 8 | `()` |
| 3 | `ComplexF` | `complex64` | `Zf` | 8 | `()` |
| 4 | `RealF` | `float32` | `f` | 4 | `()` |
| 5 | `Long` (`Int64t` alias) | `int64` | `q` | 8 | `()` |
| 6 | `Int` (`Int32t` alias) | `int32` | `i` | 4 | `()` |
| 7 | `ColorMatrix` | `complex128` | `Zd` | 16 | `(3, 3)` |
| 8 | `WilsonMatrix` | `complex128` | `Zd` | 16 | `(12, 12)` |
| 9 | `NonRelWilsonMatrix` | `complex128` | `Zd` | 16 | `(6, 6)` |
| 10 | `IsospinMatrix` | `complex128` | `Zd` | 16 | `(2, 2)` |
| 11 | `SpinMatrix` | `complex128` | `Zd` | 16 | `(4, 4)` |
| 12 | `WilsonVector` | `complex128` | `Zd` | 16 | `(12,)` |
| 13 | `Char` (`Int8t` alias) | `int8` | `b` | 1 | `()` |
| 14 | `Coordinate` | `int32` | `i` | 4 | `(4,)` |
| 15 | `CoordinateD` | `float64` | `d` | 8 | `(4,)` |

`Int64t`, `Int32t` and `Int8t` are singleton aliases of `Long`, `Int` and
`Char` respectively: `DataType.Int64t is DataType.Long`, and
`from_str("Int8t")` returns `DataType.Char`. `to_numpy()` maps each member to
its leaf NumPy dtype; `from_numpy()` accepts only the seven leaf names
(`complex128`, `float64`, `complex64`, `float32`, `int64`, `int32`, `int8`)
and maps `int8` to `Char`. `to_format()`/`to_itemsize()`/`to_shape()` expose the
leaf buffer metadata; `SUPPORTED_DTYPES` is still the six scalar LatData dtypes
and `DEFAULT_DTYPE` is `DataType.ComplexD`.

C++ `data-type.h` declares these free helpers (definitions in
`lib/lat-data-metadata.cpp`):

- `is_valid_dtype`: all 15 valid members; `None` is false.
- `is_lat_data_dtype`: only `ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`,
  `Int` (six scalar dtypes); `LatData`, `LatDataT` and `.lat` validation reject
  non-scalar dtypes.
- `dtype_is_complex`, `dtype_is_integer`, `dtype_name` (rejects `None` with a
  tagged `ValueError`), `dtype_from_name` (`None` for unknown names, including
  `"None"`, and aliases `Int64t`/`Int32t`/`Int8t` mapped to their canonical
  members), `can_cast`.
- `dtype_itemsize` (leaf item size), `dtype_format` (leaf struct format),
  `dtype_shape` (component shape appended after logical shape: matrices and
  vectors as above; `Char` empty; both Coordinate types `(4,)`),
  `dtype_byte_size` (total bytes per logical element, e.g. `sizeof(ColorMatrix)`,
  `sizeof(Coordinate)`, `sizeof(CoordinateD)`), matching the Python
  `ElemType*` metadata and the buffer shape/itemsize contract.

The installed `IsBasicLatDataType<M>` trait still classifies the six scalar
LatData element tags: primary in `type-traits.h` with `value=false`,
`is_complex=false`, `dtype=DataType{}` (0 = `None`), `ElementaryType` from
`IsBasicDataType<M>`, `get_type_name()=="unknown_type"`; its six full
specializations are in `data-type.h`. `IsBasicFieldType<M>` is the installed
field-element trait used by `FieldT`/`SelectedFieldT`/`SelectedPointsT`
(class heads use `QLAT_ENABLE_IF(IsBasicFieldType<M>::value)`):

- Primary in `type-traits.h`: `value=false`, `is_complex=false`,
  `dtype=DataType{}` (`None`), `get_type_name()=="unknown_type"`.
- 15 canonical specializations in `data-type.h`:
  `ColorMatrix`, `WilsonMatrix`, `NonRelWilsonMatrix`, `IsospinMatrix`,
  `SpinMatrix`, `WilsonVector`, `ComplexD`, `ComplexF`, `RealD`, `RealF`,
  `Long`, `Int`, `Char`, `Coordinate`, `CoordinateD`; each has `value=true`,
  matching `dtype`, `is_complex` from `IsBasicDataType<M>`, `ElementaryType`,
  and `get_type_name()` equal to the member name.
- Internal compatibility specializations set `dtype = DataType::None` and are
  not public field tags: `array<M,N>` partial (`value = IsDataValueType<M>::value`),
  `AdjointColorMatrix`, and the single-precision variants
  `ColorMatrixF`, `WilsonMatrixF`, `NonRelWilsonMatrixF`, `IsospinMatrixF`,
  `SpinMatrixF`, `WilsonVectorF`, `AdjointColorMatrixF`. Only the 15 canonical
  specializations plus these internals and qlat's `ManyMagneticMoments` /
  `RngState` are field traits; `uint8_t` is not an `IsBasicFieldType`/`FieldT`
  element (`IsBasicFieldType<uint8_t>` is removed). `IsBasicDataType<uint8_t>`
  remains for raw bytes, while raw-byte field storage uses `FieldT<Char>` and
  `CompressedEigenSystemData` now derives from `FieldT<Char>` (its byte I/O
  views that storage through `uint8_t`). The regression guard asserts `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`. Qlat additionally
  specializes `IsBasicFieldType<ManyMagneticMoments>` in `projection.h`
  (`value=true`, `dtype=None`, internal SelectedPoints element only). Qlat
  additionally defines a local compatibility-only specialization
  `IsBasicFieldType<RngState>` in `qlat/qlat/include/qlat/field-rng.h`
  (`value=true`, `is_complex=false`, `dtype=DataType::None`,
  `ElementaryType=RngState`, `get_type_name()=="RngState"`); it is not one of
  the 15 canonical tags and is not exposed through the Python type-erased
  `Field` registry.

`Coordinate` and `CoordinateD` are valid `Field`/`SelectedField`/
`SelectedPoints` container elements in C++ (`FieldT<Coordinate>`,
`SelectedPointsT<CoordinateD>`, ...), Cython and PXD. Container init, buffers,
copy/assignment, swap and `set_zero` work; arithmetic, random initialization,
I/O and `to_lat_data`/`from_lat_data` are guarded out/not generated for them.

The installed self-contained `type-traits.h` owns the defaulted
`QLAT_ENABLE_IF` macro, its no-default `QLAT_ENABLE_IF_ND` companion, and the
generic primary structs `IsBasicDataType`, `IsDataValueType`,
`IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`,
`IsBasicLatDataType` and `IsBasicFieldType` in `namespace qlat` (primary-only;
specializations remain in their original headers). `IsDataContainerType` has
primary `value=false`, `ElementaryType` and `get_type_name()`; its wrapper
specializations map `FieldT`/`SelectedFieldT`/`SelectedPointsT`/`vector`
families to the inner type, `GaugeFieldT<D>` to `ColorMatrixT<D>` and
`Propagator4dT<D>` to `WilsonMatrixT<D>`, with conditional `value`. The former
`GetBasicDataType` name is removed. The qlat-level
`qlat/qlat/include/qlat/type-traits.h` defines the `IsMpiDataType` primary;
`qlat/mpi.h` retains its five specializations and helpers. `qlat::is_same`/
`qlat::is_same_v` are removed: use `std::is_same_v` with `<type_traits>`.

## Buffer Class

```cython
cdef class Buffer:
    def __cinit__(self, object obj=None, int ndim=1, int itemsize=1,
                  char* fmt=NULL, char* buf=NULL)
```

A Cython extension type that implements the Python buffer protocol. Instances are not typically created directly by users; they are used internally by field types to expose their data as buffer-compatible objects.

### Constructor Parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `obj` | `object` | `None` | Parent object that owns the memory. Its `release_buffer()` method is called when the buffer is released. |
| `ndim` | `int` | `1` | Number of dimensions |
| `itemsize` | `int` | `1` | Size in bytes of a single element |
| `fmt` | `char*` | `NULL` | Format string for the buffer protocol (e.g. `'Zd'` for complex double) |
| `buf` | `char*` | `NULL` | Pointer to the raw memory |

### Internal Methods

| Method | Description |
|---|---|
| `set_buffer(buffer, flags)` | Populate a `Py_buffer` struct for the buffer protocol |
| `set_data_view(view)` | Install `DataView.format`, `itemsize`, shape and byte strides into the buffer (`format` defaults to `"B"` only when empty); used by `LatData`, generic `Field`/`SelectedField`/`SelectedPoints` and typed wrappers |
| `set_dim_size(dim, size)` | Set the size of dimension `dim` |
| `update_strides_from_shape()` | Compute C-contiguous strides from the current shape |
| `get_len()` | Return total byte length (`itemsize * product of shape`) |

### Buffer Protocol

`Buffer` implements `__getbuffer__` and `__releasebuffer__`, making it compatible with `memoryview`, `np.asarray()`, and any Python API that accepts the buffer protocol. When the buffer is released, the parent object's `release_buffer()` method is called; field/LatData objects increment/decrement their `view_count` and reject structural/re-init mutations while a view is alive. `set_data_view` carries the extended `DataView.dtype`/`format`/`shape`/`itemsize`/strides, including the explicit-leaf `Char` format (`b`) and component shapes for matrices, vectors and coordinates.

The stride and length computations are overflow-safe for accepted shapes:
`update_strides_from_shape()` saturates a stride at `PY_SSIZE_T_MAX` when the
product would overflow (all strides stay non-negative) and `get_len()` returns
`0` for any zero-size shape before a huge product can overflow.  Normal shapes
keep their original row-major strides and byte length (for example float64
shape `(0, 2)` has strides `(16, 8)`).  This is the BUG-1 fix; for a legal
huge-empty shape such as `(0, 2147483647, 2147483647)`, `memoryview` works with
the saturated strides while `np.asarray` raises NumPy's "array is too big"
limit.  See
[`qlat_lat_data.md`](qlat_lat_data.md#huge-empty-metadata-limitation).

---

## ElemType Hierarchy

`ElemType` is the base class for all element type descriptors. Each subclass encodes the metadata for a specific C++ lattice data type.

```python
class ElemType:
    name = ""
```

All subclasses provide the following class-level attributes:

| Attribute | Type | Description |
|---|---|---|
| `name` | `str` | Human-readable type name |
| `sizeof_m` | `int` | Total byte size of the C++ type |

All subclasses also provide the following Python-accessible static methods (wrappers around the internal `cdef` methods):

| Method | Return Type | Description |
|---|---|---|
| `py_format()` | `str` | Buffer protocol format string (e.g., `'Zd'` for complex double) |
| `py_itemsize()` | `int` | Byte size of one scalar element |
| `py_ndim()` | `int` | Number of dimensions |
| `py_shape()` | `tuple` | Dimension sizes |
| `py_size()` | `int` | Total byte size of the type |

---

## Matrix Types

These types represent 2D matrix structures used in lattice QCD calculations. All use `ComplexD` (complex double, `'Zd'`) as their scalar element type, so an item occupies 16 bytes.

### `ElemTypeColorMatrix`

3×3 complex color matrix. Used for SU(3) gauge links.

| Property | Value |
|---|---|
| `name` | `"ColorMatrix"` |
| `ndim` | `2` |
| `shape` | `(3, 3)` |
| `itemsize` | 16 bytes |
| `size` | 144 bytes |

### `ElemTypeWilsonMatrix`

12×12 complex Wilson (Dirac-spinor × color) matrix.

| Property | Value |
|---|---|
| `name` | `"WilsonMatrix"` |
| `ndim` | `2` |
| `shape` | `(12, 12)` |
| `itemsize` | 16 bytes |
| `size` | 2304 bytes |

### `ElemTypeNonRelWilsonMatrix`

6×6 complex non-relativistic Wilson matrix.

| Property | Value |
|---|---|
| `name` | `"NonRelWilsonMatrix"` |
| `ndim` | `2` |
| `shape` | `(6, 6)` |
| `itemsize` | 16 bytes |
| `size` | 576 bytes |

### `ElemTypeIsospinMatrix`

2×2 complex isospin matrix.

| Property | Value |
|---|---|
| `name` | `"IsospinMatrix"` |
| `ndim` | `2` |
| `shape` | `(2, 2)` |
| `itemsize` | 16 bytes |
| `size` | 64 bytes |

### `ElemTypeSpinMatrix`

4×4 complex Dirac spin matrix.

| Property | Value |
|---|---|
| `name` | `"SpinMatrix"` |
| `ndim` | `2` |
| `shape` | `(4, 4)` |
| `itemsize` | 16 bytes |
| `size` | 256 bytes |

### `ElemTypeWilsonVector`

12-component complex Wilson vector (Dirac spin × color).

| Property | Value |
|---|---|
| `name` | `"WilsonVector"` |
| `ndim` | `1` |
| `shape` | `(12,)` |
| `itemsize` | 16 bytes |
| `size` | 192 bytes |

---

## Scalar Types

These types represent scalar (0-dimensional) primitive types.

### `ElemTypeComplexD`

Complex double precision (`std::complex<double>`).

| Property | Value |
|---|---|
| `name` | `"ComplexD"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'Zd'` |
| `itemsize` | 16 bytes |

### `ElemTypeComplexF`

Complex single precision (`std::complex<float>`).

| Property | Value |
|---|---|
| `name` | `"ComplexF"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'Zf'` |
| `itemsize` | 8 bytes |

### `ElemTypeRealD`

Double precision real (`double`).

| Property | Value |
|---|---|
| `name` | `"RealD"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'d'` |
| `itemsize` | 8 bytes |

### `ElemTypeRealF`

Single precision real (`float`).

| Property | Value |
|---|---|
| `name` | `"RealF"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'f'` |
| `itemsize` | 4 bytes |

### `ElemTypeLong`

64-bit signed integer (`Long`).

| Property | Value |
|---|---|
| `name` | `"Long"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'q'` |
| `itemsize` | 8 bytes |

### `ElemTypeInt`

32-bit signed integer (`int`).

| Property | Value |
|---|---|
| `name` | `"Int"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'i'` |
| `itemsize` | 4 bytes |

### `ElemTypeChar`

Signed character (`char`).

| Property | Value |
|---|---|
| `name` | `"Char"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'b'` |
| `itemsize` | 1 byte |

### `ElemTypeInt64t`

64-bit signed integer (`int64_t`).

| Property | Value |
|---|---|
| `name` | `"Int64t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'q'` |
| `itemsize` | 8 bytes |

### `ElemTypeInt32t`

32-bit signed integer (`int32_t`).

| Property | Value |
|---|---|
| `name` | `"Int32t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'i'` |
| `itemsize` | 4 bytes |

### `ElemTypeInt8t`

8-bit signed integer (`int8_t`).

| Property | Value |
|---|---|
| `name` | `"Int8t"` |
| `ndim` | `0` |
| `shape` | `()` |
| `format` | `'b'` |
| `itemsize` | 1 byte |

---

## Type Properties Reference

> **Note:** The tables below document the full type metadata. `name` and `sizeof_m` are class attributes. `py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, and `py_size()` are Python-accessible static methods (wrappers around internal `cdef` methods).

### Matrix Types Summary

| Type | Name | Shape | Item Format | Element Size | Total Size |
|---|---|---|---|---|---|
| `ElemTypeColorMatrix` | `ColorMatrix` | `(3, 3)` | `Zd` | 16 B | 144 B |
| `ElemTypeWilsonMatrix` | `WilsonMatrix` | `(12, 12)` | `Zd` | 16 B | 2304 B |
| `ElemTypeNonRelWilsonMatrix` | `NonRelWilsonMatrix` | `(6, 6)` | `Zd` | 16 B | 576 B |
| `ElemTypeIsospinMatrix` | `IsospinMatrix` | `(2, 2)` | `Zd` | 16 B | 64 B |
| `ElemTypeSpinMatrix` | `SpinMatrix` | `(4, 4)` | `Zd` | 16 B | 256 B |
| `ElemTypeWilsonVector` | `WilsonVector` | `(12,)` | `Zd` | 16 B | 192 B |

### Scalar Types Summary

| Type | Name | Format | Size |
|---|---|---|---|
| `ElemTypeComplexD` | `ComplexD` | `Zd` | 16 B |
| `ElemTypeComplexF` | `ComplexF` | `Zf` | 8 B |
| `ElemTypeRealD` | `RealD` | `d` | 8 B |
| `ElemTypeRealF` | `RealF` | `f` | 4 B |
| `ElemTypeLong` | `Long` | `q` | 8 B |
| `ElemTypeInt` | `Int` | `i` | 4 B |
| `ElemTypeChar` | `Char` | `b` | 1 B |
| `ElemTypeInt64t` | `Int64t` | `q` | 8 B |
| `ElemTypeInt32t` | `Int32t` | `i` | 4 B |
| `ElemTypeInt8t` | `Int8t` | `b` | 1 B |
| `ElemTypeCoordinate` | `Coordinate` | `i` | 4 B (shape `(4,)`, total 16 B) |
| `ElemTypeCoordinateD` | `CoordinateD` | `d` | 8 B (shape `(4,)`, total 32 B) |

`Coordinate`/`CoordinateD` are valid field and selection container elements.
They use the generic `Field`, `SelectedField`, and `SelectedPoints` handles
with `dtype=ElemTypeCoordinate` (or `ElemTypeCoordinateD`); there are no
generated `FieldCoordinate`/`SelectedFieldCoordinate`/`SelectedPointsCoordinate`
classes. Init, buffers, copy/assignment, swap and `set_zero` are supported,
while arithmetic, random initialization, I/O and `to_lat_data`/`from_lat_data`
are not supported. `ElemType` is not a `DataType`;
`DataType` adds the matching 15 tags, and Python `DataType.to_shape()` for
Coordinate/CoordinateD is `(4,)`.

---

## Examples

### Querying Type Metadata

```python
import qlat_utils as q
from qlat_utils.types import ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeRealD

# ColorMatrix: 3x3 complex double, total size 144 bytes
print(ElemTypeColorMatrix.name)       # "ColorMatrix"
print(ElemTypeColorMatrix.sizeof_m)   # 144

# WilsonMatrix: 12x12 complex double
print(ElemTypeWilsonMatrix.name)      # "WilsonMatrix"
print(ElemTypeWilsonMatrix.sizeof_m)  # 2304

# Scalar type
print(ElemTypeRealD.name)            # "RealD"
print(ElemTypeRealD.sizeof_m)        # 8
```

### Buffer Protocol Usage

The `Buffer` class is used internally by field types. A typical pattern:

```python
import numpy as np
import qlat_utils as q
from qlat_utils.types import Buffer, ElemTypeComplexD

# Buffer is typically created internally by field objects.
# When a field exposes its data via the buffer protocol,
# NumPy can access it without copying:
#   arr = np.asarray(field_buffer)
# The parent object controls memory lifetime via release_buffer().
```

### Using ElemType for Array Construction

```python
import numpy as np
from qlat_utils.types import ElemTypeColorMatrix

# Construct a zero-filled array matching the ColorMatrix layout
# ColorMatrix is 3x3 complex double (sizeof_m = 144 bytes)
shape = (3, 3)
dtype = np.complex128                 # matches 'Zd' format
mat = np.zeros(shape, dtype=dtype)
print(mat.nbytes)                     # 144, matches ElemTypeColorMatrix.sizeof_m
```

### Querying Type Properties via Python-Accessible Methods

All ElemType subclasses expose `py_format()`, `py_itemsize()`, `py_ndim()`,
`py_shape()`, and `py_size()` as static methods callable from Python:

```python
from qlat_utils.types import ElemTypeColorMatrix, ElemTypeWilsonMatrix
from qlat_utils.types import ElemTypeComplexD, ElemTypeRealD, ElemTypeLong

# ColorMatrix: 3x3 complex double
assert ElemTypeColorMatrix.py_ndim() == 2
assert ElemTypeColorMatrix.py_shape() == (3, 3)
assert ElemTypeColorMatrix.py_itemsize() == 16
assert ElemTypeColorMatrix.py_size() == 144
assert ElemTypeColorMatrix.py_format() == 'Zd'

# WilsonMatrix: 12x12 complex double
assert ElemTypeWilsonMatrix.py_ndim() == 2
assert ElemTypeWilsonMatrix.py_shape() == (12, 12)
assert ElemTypeWilsonMatrix.py_itemsize() == 16
assert ElemTypeWilsonMatrix.py_size() == 2304

# Scalar types have ndim == 0 and empty shape
assert ElemTypeComplexD.py_ndim() == 0
assert ElemTypeComplexD.py_shape() == ()
assert ElemTypeComplexD.py_itemsize() == 16
assert ElemTypeComplexD.py_size() == 16

assert ElemTypeRealD.py_ndim() == 0
assert ElemTypeRealD.py_format() == 'd'
assert ElemTypeRealD.py_itemsize() == 8

assert ElemTypeLong.py_ndim() == 0
assert ElemTypeLong.py_format() == 'q'
assert ElemTypeLong.py_itemsize() == 8
```

### Building a NumPy Array from Type Metadata

Use the Python-accessible methods to programmatically construct arrays whose
layout matches a given ElemType, without hardcoding shape or dtype:

```python
import numpy as np
from qlat_utils.types import ElemTypeSpinMatrix, ElemTypeWilsonVector

fmt_to_dtype = {
    'Zd': np.complex128,
    'Zf': np.complex64,
    'd': np.float64,
    'f': np.float32,
    'q': np.int64,
    'i': np.int32,
    'b': np.int8,
}

def make_array(elem_type, count):
    dtype = fmt_to_dtype[elem_type.py_format()]
    shape = (count,) + elem_type.py_shape()
    return np.zeros(shape, dtype=dtype)

# 10 SpinMatrix elements: shape (10, 4, 4), dtype complex128
arr = make_array(ElemTypeSpinMatrix, 10)
assert arr.shape == (10, 4, 4)
assert arr.dtype == np.complex128
assert arr.nbytes == 10 * ElemTypeSpinMatrix.py_size()

# 5 WilsonVector elements: shape (5, 12), dtype complex128
vec = make_array(ElemTypeWilsonVector, 5)
assert vec.shape == (5, 12)
assert vec.nbytes == 5 * ElemTypeWilsonVector.py_size()
```

### Iterating Over All ElemType Subclasses

```python
import numpy as np
from qlat_utils.types import (
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
)

all_types = [
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
]

for t in all_types:
    assert t.py_size() == t.sizeof_m, f"{t.name}: py_size()={t.py_size()} != sizeof_m={t.sizeof_m}"
    if t.py_ndim() > 0:
        expected = t.py_itemsize() * int(np.prod(t.py_shape()))
    else:
        expected = t.py_itemsize()
    assert t.py_size() == expected, f"{t.name}: py_size()={t.py_size()} != expected={expected}"
```

### Verifying Consistency Between Properties

```python
import numpy as np
from qlat_utils.types import (
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
)

all_types = [
    ElemTypeColorMatrix, ElemTypeWilsonMatrix, ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix, ElemTypeSpinMatrix, ElemTypeWilsonVector,
    ElemTypeComplexD, ElemTypeComplexF, ElemTypeRealD, ElemTypeRealF,
    ElemTypeLong, ElemTypeInt, ElemTypeChar, ElemTypeInt64t,
    ElemTypeInt32t, ElemTypeInt8t,
]

for t in all_types:
    assert t.py_size() == t.sizeof_m, f"{t.name}: py_size()={t.py_size()} != sizeof_m={t.sizeof_m}"
    if t.py_ndim() > 0:
        expected = t.py_itemsize() * int(np.prod(t.py_shape()))
    else:
        expected = t.py_itemsize()
    assert t.py_size() == expected, f"{t.name}: py_size()={t.py_size()} != expected={expected}"
    assert isinstance(t.name, str) and len(t.name) > 0
    assert isinstance(t.py_ndim(), int) and t.py_ndim() >= 0
    assert isinstance(t.py_shape(), tuple)
    assert isinstance(t.py_itemsize(), int) and t.py_itemsize() > 0
    assert isinstance(t.py_size(), int) and t.py_size() > 0
    assert isinstance(t.py_format(), str) and len(t.py_format()) > 0
```
