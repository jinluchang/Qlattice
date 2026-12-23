# `qlat.field_type_dict` — Internal Field-Type Dispatch Tables

Source: `qlat/qlat/field_type_dict.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Registries](#registries)
3. [Category Lists](#category-lists)
4. [Recommended Usage](#recommended-usage)
5. [Examples](#examples)

---

## Overview

`qlat.field_type_dict` contains internal dispatch tables used by legacy
routines in Qlattice. It is not the public element-type API: public element
types are the canonical `DataType` singletons documented in
[`../qlat-utils/qlat_types.md`](../qlat-utils/qlat_types.md), and all generic
fields (`Field`, `SelectedField`, `SelectedPoints`) accept only
`DataType` values.

The module exports empty legacy registries plus category lists used to decide
which internal code path handles a given element type. The internal entries
of those lists are implementation details and should not be passed to public
constructors as type selectors.

---

## Registries

| Name | Current content | Purpose |
|---|---|---|
| `field_type_dict` | `{}` | Legacy field type registry; empty |
| `selected_field_type_dict` | `{}` | Legacy selected-field registry; empty |
| `selected_points_type_dict` | `{}` | Legacy selected-points registry; empty |

These dictionaries are retained for import compatibility only. Do not add
repository-facing type descriptors to them; use `DataType` and the public
generic classes.

---

## Category Lists

The module also defines internal category lists used by dispatch helpers:

- `field_ctypes_char`
- `field_ctypes_complex`
- `field_ctypes_double`
- `field_ctypes_float`
- `field_ctypes_long`

They are imported by internal modules and are not intended as a user-facing
`DataType` catalog. Some entries are private dispatch tags; others are
canonical `DataType` values. Treat their contents as opaque and use
`DataType` member names (`DataType.RealD`, `DataType.ComplexD`,
`DataType.ColorMatrix`, ...) in application code.

---

## Recommended Usage

Use `q.DataType.<name>` as the only element-type selector:

```python
f = q.Field(q.DataType.RealD, geo, 1)
sf = q.SelectedField(q.DataType.ComplexD, fsel, 1)
```

To test or inspect a field's type, use `f.dtype` (a `DataType`) and compare by
identity with a canonical member, for example `f.dtype is q.DataType.RealD`.
Do not use the legacy dictionaries or category lists for type checks in new
code.

---

## Examples

```python
import qlat as q

print(q.field_type_dict)                 # {}
print(q.selected_field_type_dict)        # {}
print(q.selected_points_type_dict)       # {}

f = q.Field(q.DataType.RealD, q.Geometry(q.Coordinate([4, 4, 4, 8])), 1)
assert f.dtype is q.DataType.RealD
```
