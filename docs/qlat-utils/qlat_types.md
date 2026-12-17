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

- **`DataType`** — the six-member singleton selector for LatData storage dtypes (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`), mirroring the C++ `qlat::DataType` enum and bridging to canonical NumPy dtypes via `from_numpy`/`to_numpy`.
- **`Buffer`** — a Cython-level implementation of the Python buffer protocol (`__getbuffer__` / `__releasebuffer__`) that allows C++ memory to be exposed as NumPy-compatible buffers without copying.
- **`ElemType` class hierarchy** — a family of descriptor classes, each encoding the shape, itemsize, format string, and byte-size of a specific C++ lattice type (e.g., `ColorMatrix`, `WilsonMatrix`, `ComplexD`, `RealD`, etc.).

These types serve as metadata bridges between C++ field storage and Python's buffer/NumPy ecosystem.

> **Scope note (`ElemType*` vs. `DataType`):** `ElemType*` remain the
> Field/Selected element-type descriptors with their existing class API,
> registry and C++ Field dispatch, all unchanged in this release. The `LatData`
> dtype system uses the six `DataType` singletons (`ComplexD`, `RealD`,
> `ComplexF`, `RealF`, `Long`, `Int`), which mirror the six-value C++ enum
> `qlat::DataType` in its self-contained installed header
> `qlat-utils/qlat_utils/include/qlat-utils/data-type.h` (independent of
> LatData; includes `complex.h` and `type-traits.h` and is included directly
> by `lat-data.h` and
> `data-view.h`). `DataType` is not `ElemType*`: `ElemType*` are not accepted by
> `LatData(dtype=...)` and raise `TypeError`. The only current bridge is the
> selected-points `to_lat_data`/`from_lat_data` mapping; full migration of
> `ElemType*` to a shared type vocabulary is future work. On the C++ side the
> in-memory container is the element-tagged `LatDataT<T>` (element tags
> `ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`; the old concrete
> `LatData*` structs are removed), the type-erased handle is `LatData`, and
> `DataView` is the non-owning runtime-typed public-field struct (seven public
> fields, no accessors or mutators/kernels; its raw-byte
> `get_data(const DataView&)` overload is declared in `utils.h` (which
> includes `data-view.h`) and defined out-of-line in `lib/utils.cpp` next to
> `get_data(const std::string&)`, not in `data-view.h` itself). The generic
> `DataType` name
> is intentionally a seed for a future qlat-wide type system (a later step),
> not a claim that the full qlat-wide type system exists in this release. See
> [the migration guide](../contents/latdata-migration.md).

Python access:

```python
import qlat_utils as q
```

---

## `DataType` Class

`DataType` is the singleton dtype selector for the six LatData storage dtypes.
It is defined in `qlat_utils.types` and exported from `qlat_utils.types`,
`qlat_utils.c` and the `qlat_utils` top level; `qlat` re-exports it as
`q.DataType` / `q.c.DataType`. Direct `DataType(...)` construction raises
`TypeError`; the six class attributes are the only instances and are not ints.
C++ defines the enum as `enum class DataType : std::uint32_t` with
`ComplexD = 1`, `RealD = 2`, `ComplexF = 3`, `RealF = 4`, `Long = 5`,
`Int = 6`; `Long` maps to `int64` and `Int` maps to `int32`. Its installed
`data-type.h` header is independent of LatData, self-contained and
standalone-compilable: it includes `<qlat-utils/complex.h>` (for the six
element-tag aliases) and `<qlat-utils/type-traits.h>` (for `qlat::is_same`),
plus `<cstdint>`/`<type_traits>`, and is included directly
by `lat-data.h` and `data-view.h`. Include `data-type.h` directly when only
the enum or the two functions are needed.
The installed self-contained `type-traits.h` (`qacc.h` + `<type_traits>`)
owns the defaulted `QLAT_ENABLE_IF` macro, its no-default `QLAT_ENABLE_IF_ND`
companion, and `qlat::is_same`; `complex.h` includes it for compatibility, and
only `QLAT_ENABLE_IF` and `qlat::is_same` moved from `complex.h`
(`QLAT_ENABLE_IF_ND` is new; the `is_real`/`is_complex` domain traits stay).
There is no `qlat::is_same_v`; 13 direct `std::is_same_v` uses remain
intentional exceptions, and the sole direct `std::is_same` is the wrapper in
`type-traits.h`.
The minimal `lat-data.h` includes `complex.h`, `data-type.h` and
`type-traits.h` directly. `LatDataT` has the direct class-head
`QLAT_ENABLE_IF(is_supported_element_by_lat_data<T>())` guard (second
defaulted bool class parameter; in-class `static_assert` retained; layout
unchanged); the 29 element helpers and 14 split definitions are unguarded
plain templates, and the 5 out-of-line `LatDataT` member definitions use
`QLAT_ENABLE_IF_ND(is_supported_element_by_lat_data<T>()) B` in the private
`lib/lat-data-templates-impl.h` (all 5 `QLAT_ENABLE_IF_ND` uses are in the
impl). The 9 closed helper definitions (`is_initialized`, `clear`,
`lat_data_size`, `is_zero`, `get_data`, `set_zero`, `is_matching`, no-`VecS`
`lat_data_get`/`lat_data_get_const`), the 5 member definitions and the 3
`LatData::as_typed`/`from_typed` definitions live in that impl with explicit
instantiations in `lib/lat-data-templates.cpp` (102 new targeted symbols: 54
helper + 30 class-member + 18 `as_typed`/`from_typed`; existing 14
families/84 symbols unchanged); the 5 non-template `LatDim` helpers
(`lat_info_size`, `lat_dim_idx(Long)`, `idx_name`, `operator==`, `operator!=`)
are `API` definitions in `lib/lat-io.cpp`. `lat-data-func.h` keeps the 5
open-`VecS`/3 complex-factor header templates, 4 constants, 2 enums and 3
exception structs (0 `inline ` definitions, 0 member definitions, 0
`QLAT_ENABLE_IF_ND`); `lat_info_size` and `lat_data_size` keep their defaults
only in the header declarations.
`data-type.h` statically asserts the underlying type and all six values, and the Cython
extern enum and C++ `LatDataPayload` variant use the same Long-before-Int
order. The Cython `extern enum` in `everything.pxd` is only a binding
declaration. The header defines two independent constexpr function templates
in namespace `qlat`: `is_supported_element_by_lat_data<T>()` (an SFINAE-safe predicate for
the six tags) and `element_to_data_type<T>()` (maps a supported tag to
`DataType`; its `static_assert` fires only for an unsupported `T`).
`from_typed`/`as_typed` and the unguarded free element helpers use
`is_supported_element_by_lat_data<T>()`; `from_typed` uses
`element_to_data_type<T>()` for the dtype. The former public
`LatDataElementTraits` struct and its six specializations are removed; there is
no public replacement trait type. See
[`qlat_lat_data`](qlat_lat_data.md#c-containers-and-dataview) for the element
API and removed-helper notes.

| Member | C++ enum value | Canonical `np.dtype` | C++ element tag | Complex |
|---|---|---|---|---|
| `DataType.ComplexD` | `qlat::DataType::ComplexD = 1` | `complex128` | `ComplexD` | yes |
| `DataType.RealD` | `qlat::DataType::RealD = 2` | `float64` | `RealD` | no |
| `DataType.ComplexF` | `qlat::DataType::ComplexF = 3` | `complex64` | `ComplexF` | yes |
| `DataType.RealF` | `qlat::DataType::RealF = 4` | `float32` | `RealF` | no |
| `DataType.Long` | `qlat::DataType::Long = 5` | `int64` | `Long` | no |
| `DataType.Int` | `qlat::DataType::Int = 6` | `int32` | `Int` | no |

| Operation | Behaviour |
|---|---|
| `DataType.ComplexD`, `.RealD`, `.ComplexF`, `.RealF`, `.Long`, `.Int` | the six singletons; identity, equality (`==`) and hash are by member |
| `DataType(...)` | raises `TypeError`; instances are not `int` |
| `DataType.from_str(value)` | member names only; non-`str` raises `TypeError`; any other string raises `ValueError` |
| `DataType.from_numpy(value)` | converts via canonical `np.dtype(value).name`; accepts `np.dtype`, canonical/NumPy strings (including byte-order forms), NumPy scalar classes and other dtype-like values for the six supported dtypes; `None` or invalid dtype raises `TypeError`; a valid but unsupported dtype raises `ValueError` (listing the supported `DataType` member names); a `DataType` value raises `TypeError` |
| `dt.to_str()`, `str(dt)` | member name (`"ComplexD"`, `"RealD"`, ...) |
| `repr(dt)` | `DataType.<member>` |
| `dt.to_numpy()` | canonical native `np.dtype` |
| `copy.copy(dt)`, `copy.deepcopy(dt)`, pickle | preserve the singleton (`__reduce__` uses `DataType.from_str`) |
| `DataType.from_enum(enum)`, `dt.to_enum()` | Cython bridges to/from the C++ enum (`data_type_from_enum` / `data_type_to_enum` helpers) |

`DataType.from_str("ComplexD")` returns `DataType.ComplexD`;
`DataType.from_str("complex128")` raises `ValueError`. The NumPy bridge is
`DataType.from_numpy("complex128")`, `DataType.from_numpy(np.dtype("complex128"))`
or `DataType.from_numpy(np.complex128)`, each returning `DataType.ComplexD`.
`dt.to_numpy()` is the only place where a `DataType` produces a `np.dtype`
directly; `LatData.dtype` itself is always a `DataType`, while
`LatData.to_numpy().dtype` and `np.asarray(ld).dtype` remain `np.dtype`.
Canonical NumPy dtype strings are confined to this NumPy bridge
(`from_numpy`/`to_numpy` and NumPy-facing displays); pickle v1, CLI
diagnostics, C++ `dtype_name`/`dtype_from_name`, and LatData error messages use
`DataType` member names.

`DEFAULT_DTYPE` (`DataType.ComplexD`) and `SUPPORTED_DTYPES` (the six-member
tuple in table order) are exported from `qlat_utils.lat_data` and re-exported
at the package top level; they are `DataType` values, not `np.dtype` objects.
Every `dtype=` argument in `LatData` accepts `DataType` only (or `None` where
the argument is optional); strings, `np.dtype` objects, NumPy scalar classes
and `ElemType*` values raise `TypeError`.

On the C++ side, `DataType` helpers are `is_valid_dtype(DataType)`,
`dtype_is_complex(DataType)`, `dtype_is_integer(DataType)`,
`dtype_name(DataType)` and `dtype_from_name(name, dtype)`; the old enum names
`Complex128`/`Float64`/`Complex64`/`Float32`/`Int32`/`Int64` are removed.
`dtype_name` returns the member name, and `dtype_from_name` accepts member
names only (canonical NumPy strings return false).
See [`qlat_lat_data`](qlat_lat_data.md#datatype-class) for the `LatData` API and
[the migration guide](../contents/latdata-migration.md) for the mapping.

---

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
| `set_dim_size(dim, size)` | Set the size of dimension `dim` |
| `update_strides_from_shape()` | Compute C-contiguous strides from the current shape |
| `get_len()` | Return total byte length (`itemsize * product of shape`) |

### Buffer Protocol

`Buffer` implements `__getbuffer__` and `__releasebuffer__`, making it compatible with `memoryview`, `np.asarray()`, and any Python API that accepts the buffer protocol. When the buffer is released, the parent object's `release_buffer()` method is called.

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
