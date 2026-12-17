# `qlat.contract_pion` — Pion Two-Point Contraction

Source: `qlat/qlat/contract_pion.pyx`

> **Note:** Update this document when updating the source file.

## Outline

- `contract_pion_field(prop, tslice)` — pion correlator on one time slice.

## Overview

This module computes the pion two-point correlation function from a
single quark propagator on a specified lattice time slice.  It supports
both dense `Prop` (Propagator4d) and selected `SelProp` inputs, dispatching
to the appropriate C++ backend in each case.

The result is returned as a base `LatData` object containing the correlator
values.  The `@timer` decorator provides automatic profiling.

## API Reference

### `contract_pion_field(prop, tslice)`

Compute the pion two-point function from `prop` on time slice `tslice`.

| Parameter | Type | Description |
|---|---|---|
| `prop` | `Prop` or `SelProp` | Quark propagator (dense or selected). |
| `tslice` | `int` | Lattice time slice index. |

**Returns:** base `LatData` — pion correlator for the given time slice.
The C++ result is the element-tagged `LatDataT<ComplexD>` container (complex
`ComplexD` elements stored directly, no hidden `re-im` dimension); the Python
wrapper returns the single base `LatData` class with dtype `DataType.ComplexD`
(a real result would be `DataType.RealD`).  The metadata is the table layout: a single logical
dimension `tsep` of size `total_site[3]` (indices `0` .. `total_site[3] - 1`);
`shape`/`info()` are logical and expose no extra hidden axis.

**Raises:** `Exception` if `prop` is not `Prop` or `SelProp`.

**Decorated with:** `@timer`

## Examples

```python
import qlat as q

q.begin_with_mpi([[1, 1, 1, 4]])

total_site = q.Coordinate([4, 4, 4, 8])
geo = q.Geometry(total_site)
rs = q.RngState("seed")

prop = q.Prop(geo)
prop.set_rand(rs.split("prop-1"))

ld = q.contract_pion_field(prop, tslice=0)
print(ld)

q.end_with_mpi()
```
