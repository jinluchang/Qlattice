# `qlat_utils.c` — Central C Extension Loader and API Aggregator

Source: `qlat-utils/qlat_utils/c.py`

> **Note:** Update this document when updating the source file.

## Outline

- Native shared-library loading (`libqlat-utils.so` / `.dylib`)
- Re-export of all public symbols from submodules
- Coordinate operations (integer and floating-point)
- RNG state management
- Matrix types: `WilsonMatrix`, `SpinMatrix`, `ColorMatrix`
- Element types for typed field containers (`ElemType*`, unchanged)
- MPI / node utilities
- Timer and profiling system
- File-system helpers with caching and sync variants
- QAR archive I/O
- Lattice data container (`LatData` single class + `DataType` selector)

## Overview

`qlat_utils.c` is the single entry point that **loads the compiled C++ shared
library** into the Python process and then **re-exports every public symbol**
from the internal submodules (`timer`, `cutils`, `types`, `coordinate`,
`lat_data`, `rng_state`, `qar`, `mat`).  Importing this module is equivalent
to importing the entire low-level C-backed API of `qlat-utils`.

Before loading the library the module temporarily enables `RTLD_GLOBAL` so
that dependent Cython extensions can resolve symbols from the same shared
object.

## Detailed Sections

### Shared-Library Loading

```python
# Automatically locates and loads libqlat-utils.so (or .dylib on macOS)
# Uses RTLD_GLOBAL so that Cython extensions link against the same object.
```

The path is resolved relative to the package directory under `lib/`.

### Coordinate Operations

Functions for mapping between lattice coordinates and linear indices, and for
modular / signed-modular arithmetic used in momentum-space and periodic
boundary conditions:

| Function | Description |
|----------|-------------|
| `Coordinate`, `CoordinateD` | Integer and double coordinate types |
| `mod_coordinate(c, L)` | `c mod L` (standard modular) |
| `smod_coordinate(c, L)` | Signed modular: result in `[-L/2, L/2)` |
| `smod_sym_coordinate(c, L)` | Symmetric signed modular |
| `middle_mod_coordinate(c, L)` | Midpoint modular |
| `coordinate_from_index(index, size)` | Map linear index to coordinate tuple |
| `index_from_coordinate(coordinate, size)` | Map coordinate tuple to linear index |

The `_d` variants operate on double-precision coordinates.

### RNG State

`RngState` is a reproducible pseudo-random number generator with a seed
hierarchy.  `get_data_sig` computes a deterministic signature of a data
buffer, and `random_permute` produces a random permutation.

### Matrix Types and Operations

Three fixed-size matrix types used in lattice QCD spin-color algebra:

- **`WilsonMatrix`** — 12×12 complex matrix (spin ⊗ color)
- **`SpinMatrix`** — 4×4 complex matrix (spin space only)
- **`ColorMatrix`** — 3×3 complex matrix (color space only)

Key operations follow a naming convention `mat_<op>_<type1>_<type2>`:

| Prefix | Operation |
|--------|-----------|
| `mat_tr_` | Trace |
| `mat_mul_` | Multiplication |
| `mat_add_` | Addition |

Scalar multiplication uses `mat_mul_a_*`.  Gamma matrices are accessed via
`get_gamma_matrix`.  `wilson_matrix_g5_herm` computes the g5-hermitian
conjugate, and `mat_epsilon_contraction_wm_wm_wm` performs the epsilon
contraction over three Wilson matrices.

### Element Types

`ElemType*` classes describe the element type stored in `Field`/`SelectedField`
containers (e.g. `ElemTypeComplexD`, `ElemTypeWilsonMatrix`, `ElemTypeRealF`).
They are used by the higher-level `Field` and `SelectedField` classes and are
unchanged in this release. They are **not** `DataType` values: `ElemType*`
objects are rejected as `LatData(dtype=...)` inputs with `TypeError`. The only
bridge is the selected-points `to_lat_data`/`from_lat_data` mapping. The
Python-visible dtype selector is the `DataType` class (in `qlat_utils.types`,
re-exported here); on the C++ side the enum `qlat::DataType` lives in its self-contained
installed header `qlat-utils/qlat_utils/include/qlat-utils/data-type.h`
(independent of LatData and standalone-compilable; includes `complex.h` for
the tag aliases, `type-traits.h` and `types.h`, plus
`<cstdint>`/`<string>`/`<type_traits>`; included
directly by `lat-data.h` and `data-view.h`) with `None = 0` (C++-only
invalid/absent sentinel) and the six valid members `ComplexD`, `RealD`,
`ComplexF`, `RealF`, `Long`, `Int` (`enum class DataType : std::uint32_t`;
`Long=5`, `Int=6`). `everything.pxd` carries only the Cython extern binding
(six valid members, matching Python). The element predicate/mapping is the
`IsBasicLatDataType<M>` trait (primary in `type-traits.h`, six full
specializations in `data-type.h`; `value`, `is_complex`, `dtype`,
`ElementaryType = typename IsBasicDataType<M>::ElementaryType`, and
`get_type_name()`); `data-type.h` includes `types.h` for the mappings.
Unsupported types have `value=false`, `dtype=DataType::None`,
`ElementaryType=IsBasicDataType<M>::ElementaryType` (`char` maps to `Char`)
and `get_type_name()=="unknown_type"`; because `DataType::None` is an enum
value, `IsBasicLatDataType<DataType::None>` is invalid template syntax. The
old `is_supported_element_by_lat_data<T>()`/`data_type_from_element<T>()`
helpers are removed (no aliases). The header also declares the dtype helpers
`is_valid_dtype`, `dtype_is_complex`, `dtype_is_integer`, `dtype_name`,
`dtype_from_name` (returns `DataType`; unknown -> `None`) and `can_cast`;
these helpers are in namespace `qlat`; `dtype_name(None)` rejects with a
tagged `ValueError`. The former public
`LatDataElementTraits` struct/specializations are removed; the public
replacement is `IsBasicLatDataType`. The installed
self-contained `type-traits.h` owns `QLAT_ENABLE_IF` and its no-default
`QLAT_ENABLE_IF_ND` companion, plus the six generic primary trait structs
`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`,
`IsDataContainerType` and `IsBasicLatDataType` in `namespace qlat`; their
specializations remain in their original headers, with the six
`IsBasicLatDataType` specializations in `data-type.h`. `IsDataContainerType`
(the former `GetBasicDataType`, removed with no alias) has primary
`value=false` with `ElementaryType`/`get_type_name()`, and ten qlat wrapper
specializations with conditional `value` from `IsBasicDataType`
(`GaugeFieldT` uses `ColorMatrixT`, `Propagator4dT` uses `WilsonMatrixT`);
unsupported-inner wrappers are false. qlat-utils `types.h` stays 37
`IsBasicDataType` (generic `WilsonVectorT<T>` added, dormant
`ColorMatrixT<RealDD>` removed) + 2 `IsDataValueType`; `IsDataVectorType` has
10 specializations (8 in `utils.h`, 2 in `vector.h`, including
`ConstVector`/`ConstArray`), giving 71 specializations including the qlat
Geometry registration. The separate
installed qlat-level `qlat/qlat/include/qlat/type-traits.h` owns the
`IsMpiDataType` primary; `qlat/mpi.h` includes it and retains the five
specializations and helpers. `qacc.h` is retained for installed-header
compatibility. `qlat::is_same`/`qlat::is_same_v` are removed: use
`std::is_same_v` directly with `<type_traits>` (152 direct uses; value-only on
NVCC). The C++ storage is the element-tagged `LatDataT<T>` container, guarded
at its class head with
`QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` (second defaulted bool
class parameter; in-class `static_assert` retained; layout unchanged); the 29
element helpers and 14 split definitions are unguarded plain templates. The
closed helper definitions (including `get_data_const`), 5 `LatDataT` member
definitions and 3 `LatData::as_typed`/`from_typed` definitions are in private
`lib/lat-data-templates-impl.h` with explicit instantiations in
`lib/lat-data-templates.cpp` (the 8 LatDataT-related `QLAT_ENABLE_IF_ND` uses
are all in the impl: 5 members + 3 complex-factor operators). The 5 non-template `LatDim`
helpers are `API` definitions in `lib/lat-data.cpp`; `lat-data-func.h` holds the
5 open-`VecS` and 3 complex-factor header templates plus declarations, with no
public constants, status/error enums or exception structs (0 `inline `
definitions, 0 member definitions, 0 `QLAT_ENABLE_IF_ND`). The old concrete
`LatData*` structs and old public error types are removed; public errors use
standard tagged exceptions (`qassert`/`qerr` prefixes, mapped by
`qlat_latdata_handler`), `check_consistency(const LatInfo&, DataType)` returns
an empty string or the raw first metadata error, and `qnorm` is approximate-only
(`RealD`/Python float). Read-only accessors return `ConstVector`
(`get_elems_const`, `lat_data_get_const`, the 19 `get_data_const` overloads);
`Vector::as_const()` returns `ConstVector` and `Array::as_const()` returns the
new `ConstArray`, one-way; public data containers are guarded derived classes
over unguarded generic bases, and no new `get_data`/`get_data_const` overloads
were added. Its generic name is intentionally a seed for the future qlat-wide
type system (a later step). See
[the migration guide](../contents/latdata-migration.md).

### MPI / Node Utilities

| Function | Description |
|----------|-------------|
| `get_id_node()` | MPI rank of the current process |
| `get_num_node()` | Total number of MPI processes |
| `sync_node()` | Global MPI barrier |
| `mpi_auto_error(local_error="", priority=0)` | Consensus error selection across ranks (all ranks call; empty ignored; highest priority wins, ties lowest rank; selected message returned byte-exact; single rank returns locally; transport failures throw) |

### Timer and Profiling

A hierarchical, scope-based timer system:

| Function / Class | Description |
|------------------|-------------|
| `Timer` | Start/stop timer (enabled by default) |
| `TimerNone` | No-op timer for disabled timers |
| `timer(name)` | Decorator / context manager |
| `timer_verbose(name)` | Timer that prints on destruction |
| `timer_flops(name, flops)` | Timer with FLOP count for MFLOP/s reporting |
| `get_time()` | Current wall-clock time |
| `get_total_time()` | Elapsed time since start |
| `get_remaining_time()` | Time left before the configured limit |
| `timer_display()` | Print accumulated timer statistics |
| `timer_reset()` | Reset all timer counters |

`displayln` and `displayln_info` are the standard output functions; the latter
prepends MPI rank information.

### File-System Helpers

Wrapper functions that add logging (`_info` suffix), MPI-synchronous variants
(`_sync_node` suffix), and an `is_directory` cache layer:

- `qls`, `qls_all` — directory listing
- `qmkdir`, `qmkdir_p`, `qrename`, `qremove`, `qremove_all`
- `does_file_exist`, `is_directory`, `is_regular_file`
- Cache-aware: `is_directory_cache`, `clear_is_directory_cache`

### QAR Archive I/O

QAR is a simple tar-like archive format used by Qlattice:

- `qar_create`, `qar_extract`, `qar_build_index`
- `QarFile`, `QFile` — file-handle wrappers
- `qcat`, `qcat_bytes`, `qtouch`, `qappend` — convenience I/O
- `compute_crc32` — CRC-32 checksum

### Lattice Data (`LatData`)

`LatData` is a single class for ranked arrays with named dimensions, commonly
used for per-site or per-momentum data.  Its full storage dtype is one of
`DataType.ComplexD` (default), `DataType.RealD`, `DataType.ComplexF`,
`DataType.RealF`, `DataType.Long` or `DataType.Int`
(`DEFAULT_DTYPE`/`SUPPORTED_DTYPES` are exported here; `DataType` itself is
also exported here and from `qlat_utils.types`). `dtype=` arguments accept
`DataType` values only, or `None` where optional;
`DataType.from_str`/`DataType.from_numpy` convert external strings/NumPy dtypes.
`mk_lat_data(info_list, *, dtype=None)` creates a shaped-zero instance;
`load_lat_data(path, *, dtype=None)` reads a `.lat` file on node 0 and
broadcasts it (the dtype is inferred unless an explicit target is given).
`LatData()` is the shape-`()` scalar of `DataType.ComplexD`; there is no
unshaped state.

The old typed Python names (`LatDataRealF`, `LatDataInt`, `LatDataLong`,
`mk_lat_data_real_f`, `mk_lat_data_int`, `mk_lat_data_long`,
`load_lat_data_real_f`, `load_lat_data_int`, `load_lat_data_long`) and dtype
alias strings are removed; the C++ concrete container structs are replaced by
element-tagged `LatDataT<Element>`. See
[`qlat_utils.lat_data`](qlat_lat_data.md) and
[the migration guide](../contents/latdata-migration.md) for details, `.lat`
compatibility, the v1 4-tuple pickle state and the old-pickle rejection
policy.

## Examples

### Load the library and inspect available symbols

```python
import qlat_utils as q

# The module is loaded; all sub-symbols are available
print("Number of MPI nodes:", q.get_num_node())
print("Node ID:", q.get_id_node())
```

### Use coordinate helpers

```python
import qlat_utils as q

size = q.Coordinate([4, 4, 4, 8])
coord = q.coordinate_from_index(13, size)
print("Index 13 ->", coord)           # [1, 3, 0, 0]
idx = q.index_from_coordinate(coord, size)
print("Back to index:", idx)          # 13

disp = q.smod_coordinate(q.Coordinate([3, 0, 0, 0]), q.Coordinate([4, 4, 4, 4]))
print("smod(3, 4) =", disp[0])       # -1
```

### Matrix operations

```python
import qlat_utils as q

gamma = q.get_gamma_matrix(0)        # gamma_0 SpinMatrix
wm = q.WilsonMatrix()                # zero 12x12 matrix
tr = q.mat_tr_wm(wm)                # trace
wm2 = q.mat_mul_wm_wm(wm, wm)       # matrix multiply
wm_herm = q.wilson_matrix_g5_herm(wm)  # g5-hermitian conjugate
```

### Timer usage

```python
import qlat_utils as q

t = q.Timer("my-section")
t.start()
# timed block
t.stop()

@q.timer_verbose_fname("important-function")
def expensive():
    pass
```

### QAR archive

```python
import qlat_utils as q

# Create an archive from a directory
q.qar_create("output.qar", "data_dir")

# Extract it
q.qar_extract("output.qar", "extracted_dir")
```
