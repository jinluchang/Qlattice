# `qlat.geometry` — Lattice Geometry and MPI Decomposition

Source: `qlat/qlat/geometry.pyx`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [`Geometry` Class](#geometry-class)
   - [Constructors](#constructors)
   - [Properties](#properties)
   - [Coordinate Mapping](#coordinate-mapping)
   - [Site Queries](#site-queries)
   - [Display and Pickle](#display-and-pickle)
3. [Empty Geometry — the Empty-But-Safe Contract](#empty-geometry--the-empty-but-safe-contract)
4. [`geo_resize` Function](#geo_resize-function)
5. [`geo_eo` Function](#geo_eo-function)
6. [Geometry Ownership and Copy-on-Write](#geometry-ownership-and-copy-on-write)
7. [Examples](#examples)

---

## Overview

`geometry` defines the `Geometry` class, which describes how a 4-D lattice is
decomposed across MPI nodes. A `Geometry` stores:

- The **total lattice dimensions** (`total_site = size_node * node_site`).
- The **local node site dimensions** (`node_site`) — the portion of the
  lattice owned by this MPI process.
- The **MPI grid layout** (`size_node`, `coor_node`, `id_node`).
- **Halo expansion** (`expansion_left`, `expansion_right`) — extra sites
  beyond the local volume needed for stencil operations.
- **Even/odd partitioning** (`eo`) — 0 for full lattice, 1 for odd sites,
  2 for even sites.

Every `Field` in qlat is defined on a `Geometry`. The geometry determines
which sites each MPI process stores, how indices map to coordinates, and
how halo regions are managed.

```python
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
print(geo)                    # Geometry([4, 4, 4, 8])
print(geo.local_volume)      # 512
print(geo.total_volume)      # 512

q.end_with_mpi()
```

---

## `Geometry` Class

### Constructors

#### `Geometry()`

Create an empty but safe geometry: an uninitialized geometry node with all
extents zero, zero volumes and no accessor that divides by a zero extent. See
[Empty Geometry — the Empty-But-Safe Contract](#empty-geometry--the-empty-but-safe-contract).

#### `Geometry(total_site: Coordinate)`

Initialize from the total lattice dimensions. The MPI grid (`size_node`) and
this process's position (`coor_node`) are determined from the global `geon`
(set by `begin_with_mpi`).

| Parameter | Type | Description |
|---|---|---|
| `total_site` | `Coordinate` | Total lattice dimensions, e.g. `Coordinate([4, 4, 4, 8])` |

```python
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))
```

#### `Geometry(id_node, size_node, node_site)`

Initialize from an integer node index without calling MPI functions.

| Parameter | Type | Description |
|---|---|---|
| `id_node` | `int` | Linear node index |
| `size_node` | `Coordinate` | MPI grid dimensions |
| `node_site` | `Coordinate` | Local site dimensions per node |

The relationship is:
```python
coor_node = q.coordinate_from_index(id_node, size_node)
id_node = q.index_from_coordinate(coor_node, size_node)
total_site = size_node * node_site
```

#### `Geometry(coor_node, size_node, node_site)`

Initialize from a coordinate node index without calling MPI functions.

| Parameter | Type | Description |
|---|---|---|
| `coor_node` | `Coordinate` | This node's position in the MPI grid |
| `size_node` | `Coordinate` | MPI grid dimensions |
| `node_site` | `Coordinate` | Local site dimensions per node |

---

### Properties

#### `total_site -> Coordinate`

The total lattice dimensions: `size_node * node_site`.

#### `total_volume -> int`

Total number of sites in the full lattice: `product(total_site)`.

#### `spatial_volume -> int`

Total number of spatial sites: `total_volume / total_site[3]`. Returns `0` for
an empty geometry (zero time extent) instead of dividing by zero.

#### `local_site -> Coordinate`

Local site dimensions on this node. Same as `node_site`.

#### `local_volume -> int`

Number of sites on this node. For even/odd geometries (`eo != 0`), this is
half the product of `node_site`.

#### `local_volume_expanded -> int`

Number of sites including halo regions: `product(node_site_expanded)`.
For even/odd geometries, this is half.

#### `eo -> int`

Even/odd flag: `0` (full lattice), `1` (odd sites only), `2` (even sites
only).

#### `expansion_left -> Coordinate`

Halo expansion on the negative (left) side of each direction.

#### `expansion_right -> Coordinate`

Halo expansion on the positive (right) side of each direction.

#### `id_node -> int`

Linear index of this MPI process within the grid.

#### `num_node -> int`

Total number of MPI processes: `product(size_node)`. `0` for an empty geometry,
whose node grid is not initialized yet.

#### `coor_node -> Coordinate`

This process's position in the MPI grid (e.g., `Coordinate([0, 0, 0, 0])`
for the first process).

#### `size_node -> Coordinate`

Dimensions of the MPI grid (e.g., `Coordinate([1, 1, 1, 2])` for 2 nodes
along the time direction).

#### `node_site -> Coordinate`

Local site dimensions per node. Same as `local_site`.

#### `is_only_local -> bool`

`True` if the geometry has no halo expansion (i.e., `expansion_left` and
`expansion_right` are both zero).

---

### Coordinate Mapping

#### `coordinate_g_from_l(xl: Coordinate) -> Coordinate`

Convert a local coordinate `xl` to a global coordinate `xg`:

```
xg = xl + coor_node * node_site
```

#### `coordinate_l_from_g(xg: Coordinate) -> Coordinate`

Convert a global coordinate `xg` to a local coordinate `xl`:

```
xl = xg - coor_node * node_site
```

#### `index_from_coordinate(xl: Coordinate) -> int`

Map a local coordinate to a linear site index. Returns `0 <= index <
local_volume()`.

#### `coordinate_from_index(index: int) -> Coordinate`

Map a linear site index back to a local coordinate. Inverse of
`index_from_coordinate`. Returns the zero coordinate for an empty geometry,
which owns no site.

#### `index_from_g_coordinate(xg: Coordinate) -> int`

Map a global coordinate to a local linear site index. Combines
`coordinate_l_from_g` and `index_from_coordinate`.

#### `g_coordinate_from_index(index: int) -> Coordinate`

Map a local linear site index to a global coordinate. Combines
`coordinate_from_index` and `coordinate_g_from_l`. Returns the zero coordinate
for an empty geometry.

---

### Site Queries

#### `is_local(xl: Coordinate) -> bool`

Return whether the local coordinate `xl` falls within the unexpanded local
volume (`0 <= xl[mu] < node_site[mu]` for each direction, or `size_node[mu]
== 1`). Also checks even/odd consistency if `eo != 0`.

#### `is_local_xg(xg: Coordinate) -> bool`

Return whether the global coordinate `xg` falls within this node's local
volume. Internally converts to a local coordinate and calls `is_local`.

#### `xg_arr() -> numpy.ndarray`

Return a NumPy array of shape `(local_volume, 4)` containing the global
coordinate of every local site. Requires `field_selection` module.

---

### Display and Pickle

#### `__str__` / `__repr__` / `show()`

Return a human-readable string. For a plain geometry:
```
Geometry([4, 4, 4, 8])
```
For a geometry with expansion or even/odd:
```
Geometry([4, 4, 4, 8], expan_left=[1, 1, 1, 1], expan_right=[1, 1, 1, 1], eo=0)
```

#### `__getstate__` / `__setstate__`

Pickle support. The state is node-dependent: it includes `size_node`,
`coor_node`, `node_site`, `expansion_left`, and `expansion_right`. Pickling
and unpickling on different MPI grids may produce different geometries.

---

## Empty Geometry — the Empty-But-Safe Contract

`Geometry()` with no arguments builds an **empty but safe** object. It is a
valid `Geometry` whose global geometry node has not been initialized yet, so
every lattice extent is zero:

| Property | Value for `Geometry()` |
|---|---|
| `total_site` | `[0, 0, 0, 0]` |
| `local_site`, `node_site` | `[0, 0, 0, 0]` |
| `size_node` | `[0, 0, 0, 0]` (the node grid is not known yet) |
| `coor_node` | `[0, 0, 0, 0]` |
| `num_node` | `0` (`product(size_node)`) |
| `id_node` | `0` |
| `eo` | `0` |
| `expansion_left`, `expansion_right` | `[0, 0, 0, 0]` |
| `is_only_local` | `False` (the geometry is not initialized) |
| `total_volume`, `spatial_volume` | `0` |
| `local_volume`, `local_volume_expanded` | `0` |
| `str` / `repr` / `show()` | `Geometry([0, 0, 0, 0])` |

The important part is that **nothing crashes**: every size and volume
accessor returns `0` for a zero extent instead of dividing by it.  The
coordinate maps behave the same way:

- `coordinate_from_index(index)` and `g_coordinate_from_index(index)` return
  the zero coordinate `Coordinate()` (an empty geometry owns no site, so no
  index is valid).
- `index_from_coordinate(xl)` and `index_from_g_coordinate(xg)` return `0`.
- `xg_arr()` returns an empty array of shape `(0, 4)`.
- `coordinate_g_from_l` / `coordinate_l_from_g` are plain translations and are
  unaffected.

A geometry with a single zero extent (for example
`Geometry(0, Coordinate([1,1,1,1]), Coordinate([4,4,4,0]))`) is empty in the
same way: `total_volume`, `spatial_volume` and the local volumes are `0`
(while `num_node` and `is_only_local` keep their usual values, `1` and
`True`), and the same accessors stay safe.

Before this contract was introduced, `Geometry().spatial_volume` performed
`total_volume / (node_site[3] * size_node[3])` and killed the interpreter with
`SIGFPE` (integer divide by zero); `coordinate_from_index` and
`g_coordinate_from_index` did the same via the zero `node_site` extents.  See
qlat-issue-9 in `tmp/qlat-ref-reorg/qlat-issues.md`.

`Geometry()` remains usable before `q.begin_with_mpi()`; only
`Geometry(total_site)` (which needs the global `size_node`) requires the
initialization.

```python
import qlat as q

geo = q.Geometry()
print(geo.total_site.to_list())   # [0, 0, 0, 0]
print(geo.num_node)               # 0
print(geo.spatial_volume)         # 0  (used to be SIGFPE)
print(geo.coordinate_from_index(0).to_list())   # [0, 0, 0, 0]
print(repr(geo))                  # Geometry([0, 0, 0, 0])
```

---

## `geo_resize` Function

```python
geo_resize(geo, expansion_left=None, expansion_right=None) -> Geometry
```

Create a copy of `geo` with the specified halo expansion. This is the
primary way to add halo regions to a geometry for stencil operations
(e.g., computing gauge links that require neighboring sites).

| Parameter | Type | Default | Description |
|---|---|---|---|
| `geo` | `Geometry` | — | Source geometry |
| `expansion_left` | `None`, `int`, `list`, or `Coordinate` | `None` (→ 0) | Halo expansion on the negative side |
| `expansion_right` | `None`, `int`, `list`, or `Coordinate` | `None` (→ 0) | Halo expansion on the positive side |

When an `int` is given, the same thickness is applied to all four directions.
When a `list` is given, it is converted to a `Coordinate`.

**Note:** When `size_node[mu] == 1` (i.e., the lattice is not partitioned in
direction `mu`), the expansion in that direction is forced to zero because no
halo exchange is needed. On a single-node layout (`size_node = [1,1,1,1]`),
all expansions are zero.

```python
geo_base = q.Geometry(q.Coordinate([4, 4, 4, 8]))
geo_expanded = q.geo_resize(geo_base, 1)                # expand both sides by 1
geo_asymmetric = q.geo_resize(geo_base, [1,1,1,0], [1,1,1,0])  # no time-direction expansion
```

---

## `geo_eo` Function

```python
geo_eo(geo, eo=0) -> Geometry
```

Create a copy of `geo` with the even/odd flag set to `eo`.

| Parameter | Type | Default | Description |
|---|---|---|---|
| `geo` | `Geometry` | — | Source geometry |
| `eo` | `int` | `0` | `0` = full lattice, `1` = odd sites, `2` = even sites |

```python
geo_base = q.Geometry(q.Coordinate([4, 4, 4, 8]))
geo_odd = q.geo_eo(geo_base, 1)
print(geo_odd.eo)              # 1
print(geo_odd.local_volume)    # 256 (half of 512)
```

---

## Geometry Ownership and Copy-on-Write

`Geometry` has value semantics at the Python boundary: `geo_resize` and
`geo_eo` return a new `Geometry` and never modify the source.  The `.geo`
properties of `Field`, `SelectedField`, `SelectedPoints`, `PointsSelection`
and `FieldSelection` also return detached `Geometry` copies; editing such a
copy does not change the underlying field or selection.

On the C++ side `Field` and `SelectedField` store `box<Geometry>`. Geometry
boxes are always `MemType::Both` (host+Acc in CUDA/HIP builds, host-only in
CPU-only builds): `set_geo_box` ignores its `MemType` argument and installs a
fresh owning `Both` geometry, `ensure_geo_box_both`/`copy_geo_box_both` enforce
`Both` for shared/copied handles, and `swap_geo_boxes` enforces `Both` on both
swapped boxes. Default construction, init, copy/move construction, copy/move
assignment, generic `Field`/`SelectedField` handles, `FieldSelection`'s
`FieldRank`/`FieldIndex`, caches and `set_geo_from_psel` all maintain `Both`,
while `set_mem_type` changes only the field payload. Cheap copies (including
`Field`/`SelectedField` copy construction and copy-on-write-style handle reuse
via `box<Geometry>`/`swap_box_handles`) share the geometry through `MemoryView`,
but updates install a fresh owning `Geometry` rather than mutating geometry
reachable through a shared, cached or aliased handle. `set_geo`/`set_geo_eo`
(C++ only) validate and reinstall the geometry; `FieldT`/`SelectedFieldT`
`init`/`init_zero`, copy assignment, `as_type`, `set_field_from_pointer` and the
geometry cache box helpers likewise allocate fresh `Both` geometry.
`set_field_from_pointer` has no `is_copy`: it shares an existing bank slot found
by `memory_view_find_bank_slot` and installs fresh geometry. Geometry cache
getters return `const Geometry&`, and `make_geo_from_psel` / `set_geo_from_psel`
keep `PointsSelection` geometry interop independent of the source storage.

`Field`/`SelectedField` `swap_sp_cast(f1, geo=None)` follows the same rule:
it returns the resulting `Geometry` (the caller rebinds the variable), and
the optional `geo` input is copied and never modified.  See
[qlat-core](../contents/qlat-core.md) and
[C++ structure](../contents/cpp-structure.md) for the full
contract and the static/C++ test coverage.

---

## Examples

### Basic Geometry Construction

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

print(f"total_site: {geo.total_site}")         # [4, 4, 4, 8]
print(f"local_site: {geo.local_site}")         # depends on num_node
print(f"total_volume: {geo.total_volume}")     # 512
print(f"local_volume: {geo.local_volume}")     # 512 / num_node
print(f"size_node: {geo.size_node}")           # depends on MPI config
print(f"id_node: {geo.id_node}")               # 0 .. num_node-1

q.end_with_mpi()
```

### Coordinate Mapping

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)

# Local coordinate to global
xl = q.Coordinate([1, 2, 3, 4])
xg = geo.coordinate_g_from_l(xl)
print(f"local {xl.to_list()} -> global {xg.to_list()}")

# Global coordinate to local
xl_back = geo.coordinate_l_from_g(xg)
assert xl == xl_back

# Coordinate <-> index
idx = geo.index_from_coordinate(xl)
xl_from_idx = geo.coordinate_from_index(idx)
assert xl == xl_from_idx

q.end_with_mpi()
```

### Geometry with Halo Expansion

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo_base = q.Geometry(total_site)
geo_exp = q.geo_resize(geo_base, 1)

print(f"local_volume: {geo_exp.local_volume}")                # 512
print(f"local_volume_expanded: {geo_exp.local_volume_expanded}")
print(f"expansion_left: {geo_exp.expansion_left.to_list()}")
print(f"expansion_right: {geo_exp.expansion_right.to_list()}")
print(f"is_only_local: {geo_exp.is_only_local}")

# On a single-node layout, expansion is forced to zero in all directions
# because size_node[mu] == 1 means no halo exchange is needed.
# Output:
#   expansion_left:  [0, 0, 0, 0]
#   expansion_right: [0, 0, 0, 0]
#   is_only_local:   True

# On a multi-node layout (e.g., size_node = [1, 1, 1, 2]):
#   expansion_left:  [1, 1, 1, 1]
#   expansion_right: [1, 1, 1, 1]
#   is_only_local:   False

q.end_with_mpi()
```

### Even/Odd Geometry

```python
import qlat as q

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)

geo_odd = q.geo_eo(geo, 1)
geo_even = q.geo_eo(geo, 2)

print(f"full local_volume: {geo.local_volume}")       # 512
print(f"odd  local_volume: {geo_odd.local_volume}")   # 256
print(f"even local_volume: {geo_even.local_volume}")  # 256

q.end_with_mpi()
```

### Pickle Round-Trip

```python
import qlat as q
import pickle

size_node_list = [
    [1, 1, 1, 1],
]

q.begin_with_mpi(size_node_list)

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)

data = pickle.dumps(geo)
geo2 = pickle.loads(data)
assert geo == geo2

# With expansion
geo_exp = q.geo_resize(geo, 1)
data2 = pickle.dumps(geo_exp)
geo_exp2 = pickle.loads(data2)
assert geo_exp == geo_exp2

q.end_with_mpi()
```
