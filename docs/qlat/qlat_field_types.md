# `qlat.field_types` — Generic Lattice Field Handles

Source: `qlat/qlat/field_types.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Field Element Types](#field-element-types)
3. [Construction](#construction)
4. [Properties](#properties)
5. [Mutation Operations](#mutation-operations)
6. [Global Reductions](#global-reductions)
7. [Element Access by Coordinate](#element-access-by-coordinate)
8. [Field Shifting and Reflection](#field-shifting-and-reflection)
9. [I/O Operations](#io-operations)
10. [Assignment and Copying](#assignment-and-copying)
11. [NumPy Buffer Protocol](#numpy-buffer-protocol)
12. [Field Type Dictionary](#field-type-dictionary)
13. [Examples](#examples)

---

## Overview

`qlat.field_types` declares the single generic `Field(FieldBase)` class. It is
backed by the non-template C++ `Field` type-erased handle, and the element type
(`dtype`) is a runtime property. There are no generated per-element
`Field{Type}` classes, no `.pyx.in`/`.pxd.in` or Tempita template, and no `set_field_f_f_*`
helpers. Code that needs a type-specific field uses `q.Field(dtype=...)`;
domain aliases such as `GaugeField`, `Prop`, and `SpinProp` live in their own
modules as convenience subclasses that fix `dtype`/`multiplicity`.

The C++ side still has the typed `FieldT<M>` template (and
`SelectedFieldT<M>`/`SelectedPointsT<M>`); the Python/Cython surface exposes
only the generic handles and their bases. The C++ `FieldRank`/`FieldIndex`
names remain aliases of `FieldM` and are not Python classes.

## Field Element Types

The supported dtypes are the ElemType/DataType values below. The runtime
`dtype` property is a canonical type; `_canonicalize_ctype` accepts an ElemType
class or alias (for example `Int64t` becomes `Long`), a `DataType` singleton, a
name string (`"RealD"`, `"float64"`, `"CD"`, ...), or a NumPy dtype. Passing
`None` raises `TypeError`.

| Element type | Element shape |
|---|---|
| `ColorMatrix` | 3×3 complex (`(2, 3)`) |
| `WilsonMatrix` | 4×3 complex (`(2, 12)`) |
| `NonRelWilsonMatrix` | 2×3 complex (`(2, 6)`) |
| `IsospinMatrix` | 2×2 complex (`(2, 2)`) |
| `SpinMatrix` | 4×4 complex (`(2, 4)`) |
| `WilsonVector` | complex vector, length 12 (`(1, 12)`) |
| `ComplexD`, `ComplexF` | complex scalar |
| `RealD`, `RealF` | real scalar |
| `Long`, `Int`, `Int64t`, `Int32t`, `Int8t`, `Char` | signed integer scalar |
| `Coordinate`, `CoordinateD` | 4-component coordinate (`(4,)`) |

`Coordinate` and `CoordinateD` are valid field/selected container elements:
init, buffers/copy/assignment/swap and `set_zero` are supported, while
arithmetic, random initialization, I/O and `to_lat_data`/`from_lat_data`
conversions are intentionally not supported for them.

## Construction

The generic constructor is:

```python
Field(dtype=None, *args, ctype=None, geo=None, multiplicity=None)
```

`ctype` is a legacy synonym for `dtype`. Accepted forms include:

```python
f = q.Field(dtype=q.ElemTypeRealD)               # empty field
f = q.Field(q.ElemTypeRealD)                     # dtype as positional arg
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
f = q.Field(q.ElemTypeRealD, geo, 1)             # one real double per site
f = q.Field(q.ElemTypeRealD, geo, 3)             # multiplicity 3
f = q.Field(ctype=q.ElemTypeRealD, geo=geo, multiplicity=1)
```

`geo` is a `Geometry` defining the lattice; the multiplicity is the number of
elements per site. When `geo` is omitted the field is empty until
`init_from_geo`/`init` is called. `field_type_dict` no longer maps dtypes to
constructors: use the generic `Field` with `dtype=...`.

## Properties

| Property | Type | Description |
|---|---|---|
| `geo` | `Geometry` | Detached copy of the field's lattice geometry; editing it does not alter the field |
| `total_site` | `Coordinate` | Total lattice dimensions |
| `n_sites` | `int` | Number of local sites stored on this node |
| `multiplicity` | `int` | Number of elements per site |
| `sizeof_m` | `int` | Size of one element in bytes |

The generic handle delegates to its type-erased implementation; `dtype`
reports the canonical element type.

## Mutation Operations

```python
f.set_zero()                            # set all elements to zero
f.set_unit(coef=1.0+0j)                 # set to unit matrix/scalar (times coef)
f.set_rand(rng, upper=1.0, lower=0.0)   # uniform random in [lower, upper)
f.set_rand_g(rng, center=0.0, sigma=1.0)  # Gaussian random
```

`rng` is an `RngState` object for reproducible random number generation.
Operations that need arithmetic/random support reject coordinate and other
unsupported dtypes.

## Global Reductions

These methods perform MPI reductions across all nodes and return the generic `SelectedPoints` (dtype matches the field):

```python
sp = f.glb_sum()             # global sum → SelectedPoints (n_points=1)
sp = f.glb_sum_tslice(t_dir=3)  # sum per timeslice → SelectedPoints

# Available for RealD, RealF, Long, Int, Int64t, Int32t:
sp = f.glb_max()             # global maximum → SelectedPoints (n_points=1)
sp = f.glb_min()             # global minimum → SelectedPoints (n_points=1)
```

```python
norm = f.qnorm()             # global squared norm (scalar float)
f_n = f.qnorm_field()        # per-site squared norm → Field (RealD)
```

## Element Access by Coordinate

Read/write individual elements or collections of elements specified by
coordinate arrays:

```python
sp = f.get_elems_xg(xg_arr)       # get elements at coordinates → SelectedPoints
f.set_elems_xg(xg_arr, val)       # set elements at coordinates from value

sp = f.get_elem_xg(xg_arr, m)     # get single multiplicity m at coordinates
f.set_elem_xg(xg_arr, m, val)     # set single multiplicity m at coordinates
```

`xg_arr` can be an `xg` coordinate, `xg_list`, or `xg_arr`.

## Field Shifting and Reflection

```python
f1 = f.shift(shift, is_reflect=False)  # return shifted copy (self is unchanged)
```

If `shift` is `None`, returns a copy. Otherwise, the field is shifted
cyclically by the given coordinate. If `is_reflect=True`, coordinates are
negated after shifting.

## I/O Operations

```python
f.read_direct(filename, new_size_node=None)
f.write_direct(filename, new_size_node=None)

f.read_sfr_dynamic(sfr, filename)           # read from ShuffledFieldsReader
f.write_sfw_dynamic(sfw, filename, skip_if_exist=False)  # write via ShuffledFieldsWriter
```

The field dtype is retained by the generic handle; the `read_as_char` path
returns a generic `Field` with `ElemTypeChar` rather than a concrete class.

## Assignment and Copying

The `@=` operator assigns field data and accepts generic `Field`,
`SelectedField`, or `SelectedPoints`. Assigning from another `Field` copies the
source data into the destination while preserving the destination geometry and
halo when the destination is already initialized; the source geometry must be
included in the destination geometry and multiplicities must match. An
uninitialized destination adopts the source geometry. The C++ entry point is
`assign_field(Field&, const Field&)`, which calls `FieldT::operator=`.

```python
f1 @= f2                         # copy field data (destination geo/halo preserved)
f1 @= selected_field              # scatter SelectedField into Field
f1 @= selected_points             # scatter SelectedPoints into Field
```

Other assignment and swap methods:

```python
f2 = f.copy(is_copying_data=True)  # deep data copy
f3 = f.copy(is_copying_data=False)  # fresh zeroed data, same geo/multiplicity (no data sharing)
f.swap(f1)                         # swap data with another Field
f.swap_cast(f1)                    # swap with Field (byte-cast)
geo = f.swap_sp_cast(sp)           # swap with SelectedPoints; return resulting geometry
geo = f.swap_sp_cast(sp, geo)      # optional geometry swap; geo input is not modified
```

`swap_sp_cast(sp, geo=None)` requires a generic `SelectedPoints` with
`ElemTypeChar` dtype. It returns the resulting `Geometry`; rebind the variable
(`geo = f.swap_sp_cast(sp, geo)`). The supplied `geo` is copied and never
modified in place, and the field's `.geo` property is a detached copy. Geometry
updates use copy-on-write internally, so a `Geometry` reachable through another
field or cache is not mutated.

## NumPy Buffer Protocol

All supported field dtypes implement the Python buffer protocol, enabling
zero-copy NumPy access:

```python
arr = np.asarray(f)               # shape: (n_sites, multiplicity, *element_shape)
arr = np.asarray(f, dtype=np.float64)       # real components only
arr = np.asarray(f, dtype=np.complex128)    # complex components only
```

For scalar types (RealD, ComplexD, Int, etc.), the element shape is empty.
For matrix types, element dimensions appear after the multiplicity axis.

## Field Type Dictionary

`qlat.field_type_dict` still exports `field_type_dict`,
`selected_field_type_dict`, and `selected_points_type_dict`, but all three are
now empty legacy compatibility dictionaries: the generated concrete classes
that used to populate them no longer exist. The category lists
(`field_ctypes_complex`, `field_ctypes_complex_f`,
`field_ctypes_complex_or_complex_f`, `field_ctypes_double`,
`field_ctypes_double_or_float`, `field_ctypes_float`, `field_ctypes_long`,
`field_ctypes_char`) remain and are what internal dispatch uses.

```python
import qlat as q
from qlat import field_type_dict as ftd

assert ftd.field_type_dict == {}
assert q.selected_field_type_dict == {}
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
```

`qlat.Field` is the generic class (not a factory returning a concrete typed
class); `_impl` holds the typed implementation while the wrapper exposes the
type-erased handle surface.

## Examples

```python
import qlat as q
import numpy as np

q.begin_with_mpi([[1, 1, 1, 4]])

# Create a geometry and a generic field
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))
f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)

# Set to Gaussian random
rng = q.RngState("seed-42")
f.set_rand_g(rng, center=0.0, sigma=1.0)

# Access as NumPy array (zero-copy)
arr = np.asarray(f)
print(f"Shape: {arr.shape}")            # (local_sites, multiplicity)

# Set zero and set a site to 1
f.set_zero()
f.set_elem_xg(q.Coordinate([0, 0, 0, 0]), 0, 1.0)
sp = f.get_elem_xg(q.Coordinate([0, 0, 0, 0]), 0)
print(f"Value: {np.asarray(sp)}")

# Global sum
sp_sum = f.glb_sum()
total = np.asarray(sp_sum).ravel()[0]
print(f"Total sum: {total}")

# Copy and shift
f_shift = f.shift(q.Coordinate([1, 0, 0, 0]))

# I/O
f.write_direct("field.dat")
f2 = q.Field(dtype=q.ElemTypeRealD)
f2.read_direct("field.dat")

q.end_with_mpi()
```
