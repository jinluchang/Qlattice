# `qlat.field_type_dict` — Field Element-Type Dispatch Lists

Source: `qlat/qlat/field_type_dict.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Type Dictionaries](#type-dictionaries)
   - [`field_type_dict`](#field_type_dict)
   - [`selected_field_type_dict`](#selected_field_type_dict)
   - [`selected_points_type_dict`](#selected_points_type_dict)
3. [Element-Type Category Lists](#element-type-category-lists)
   - [`field_ctypes_complex`](#field_ctypes_complex)
   - [`field_ctypes_double`](#field_ctypes_double)
   - [`field_ctypes_float`](#field_ctypes_float)
   - [`field_ctypes_long`](#field_ctypes_long)
   - [`field_ctypes_char`](#field_ctypes_char)
4. [Internal Lists](#internal-lists)
5. [Examples](#examples)

---

## Overview

`field_type_dict` provides the element-type category lists used by Qlattice's
field I/O, serialisation, and dispatch machinery. Other modules consult these
lists to determine which C++ code path to invoke for a given element type (e.g.
`ColorMatrix`, `WilsonVector`, `ComplexD`, `RealD`, `Long`, `Char`).

The three dictionaries (`field_type_dict`, `selected_field_type_dict`,
`selected_points_type_dict`) are now **empty legacy compatibility containers**.
The generated `Field{Type}`/`SelectedField{Type}`/`SelectedPoints{Type}`
modules that used to populate them no longer exist; there is no per-element
concrete class to map a dtype to. Field construction always uses the generic
`Field`/`SelectedField`/`SelectedPoints` classes with `dtype=...`. The category
lists remain and are what internal dispatch uses; they group the `ElemType*`
classes by numeric representation (complex, double, float, long, char).

> **Scope note:** the `ElemType*` values are still separate from `DataType`
> values. `DataType` has 15 valid members (plus the `Int64t`/`Int32t`/`Int8t`
> aliases), and `IsBasicFieldType<M>` drives the C++ `FieldT`/`SelectedFieldT`/
> `SelectedPointsT` templates. `LatData` itself still accepts only the six
> scalar dtypes (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`);
> `is_lat_data_dtype` is the scalar predicate. The selected-points
> `to_lat_data`/`from_lat_data` bridge is limited to the supported scalar/matrix
> groups documented in
> [`qlat_selected_points_types.md`](qlat_selected_points_types.md); see
> [the migration guide](../contents/latdata-migration.md).

---

## Type Dictionaries

### `field_type_dict`

```python
field_type_dict: dict
```

An empty `{}` legacy compatibility dictionary. It no longer maps `ElemType`
keys to `Field{Type}` classes; construct `q.Field(dtype=...)` instead. The
module object itself is available as `qlat.field_type_dict` (and the dictionaries
are also importable from `qlat.field_type_dict`).

### `selected_field_type_dict`

```python
selected_field_type_dict: dict
```

An empty `{}` legacy compatibility dictionary. It no longer maps `ElemType`
keys to `SelectedField{Type}` classes; construct `q.SelectedField(dtype=...)`
with a `FieldSelection` instead.

### `selected_points_type_dict`

```python
selected_points_type_dict: dict
```

An empty `{}` legacy compatibility dictionary. It no longer maps `ElemType`
keys to `SelectedPoints{Type}` classes; construct `q.SelectedPoints(dtype=...)`
with a `PointsSelection` instead.

---

## Element-Type Category Lists

Each list groups `ElemType*` values from `qlat_utils` by their underlying
numeric representation. These are used internally to dispatch to the
appropriate C++ template specialisation.

### `field_ctypes_complex`

```python
field_ctypes_complex = [
    ElemTypeColorMatrix,
    ElemTypeWilsonMatrix,
    ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix,
    ElemTypeSpinMatrix,
    ElemTypeWilsonVector,
    ElemTypeComplexD,
]
```

Element types backed by complex-valued (double-precision) data. Includes all
spin-color matrix types and scalar complex.

### `field_ctypes_double`

```python
field_ctypes_double = [
    ElemTypeColorMatrix,
    ElemTypeWilsonMatrix,
    ElemTypeNonRelWilsonMatrix,
    ElemTypeIsospinMatrix,
    ElemTypeSpinMatrix,
    ElemTypeWilsonVector,
    ElemTypeComplexD,
    ElemTypeRealD,
    ElemTypeCoordinateD,
]
```

Element types stored as double-precision real numbers. Superset of
`field_ctypes_complex` plus `ElemTypeRealD` and `ElemTypeCoordinateD`.

### `field_ctypes_float`

```python
field_ctypes_float = [
    ElemTypeComplexF,
    ElemTypeRealF,
]
```

Single-precision element types.

### `field_ctypes_long`

```python
field_ctypes_long = [
    ElemTypeCoordinate,
    ElemTypeLong,
    ElemTypeInt64t,
]
```

Integer (64-bit) element types, including `ElemTypeCoordinate`.

### `field_ctypes_char`

```python
field_ctypes_char = [
    ElemTypeChar,
    ElemTypeInt8t,
]
```

Byte-level element types.

> **Note:** `field_ctypes_char` is defined in `qlat.field_type_dict`; it is
> also available through the qlat package export. Access it as
> `qlat.field_type_dict.field_ctypes_char` or via
> `import qlat.field_type_dict as ftd; ftd.field_ctypes_char`.

---

## Internal Lists

These are not exported in `__all__` but are available within the module:

| Name | Contents |
|---|---|
| `field_ctypes_complex_f` | `[ElemTypeComplexF]` |
| `field_ctypes_complex_or_complex_f` | Union of complex and single-precision complex |
| `field_ctypes_double_or_float` | Union of double and float categories |

---

## Examples

### Inspecting the Type Dictionaries

```python
import qlat as q
import qlat.field_type_dict as ftd

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

assert ftd.field_type_dict == {}
assert ftd.selected_field_type_dict == {}
assert ftd.selected_points_type_dict == {}
print("All three legacy type dictionaries are empty.")

q.end_with_mpi()
```

### Checking Element-Type Categories

```python
import qlat as q
import qlat.field_type_dict as ftd

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

print("Complex element types:")
for et in q.field_ctypes_complex:
    print(f"  {et}")

print("\nDouble element types:")
for et in q.field_ctypes_double:
    print(f"  {et}")

print("\nFloat element types:")
for et in q.field_ctypes_float:
    print(f"  {et}")

print("\nLong element types:")
for et in q.field_ctypes_long:
    print(f"  {et}")

print("\nChar element types:")
for et in ftd.field_ctypes_char:
    print(f"  {et}")

q.end_with_mpi()
```

### Using Type Lists for Dispatch

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

def is_complex_type(elem_type):
    return elem_type in q.field_ctypes_complex

def is_double_type(elem_type):
    return elem_type in q.field_ctypes_double

for et in q.field_ctypes_double:
    print(f"{et}: complex={is_complex_type(et)}, double={is_double_type(et)}")

q.end_with_mpi()
```
