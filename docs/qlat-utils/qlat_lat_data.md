# `qlat_utils.lat_data` — Lattice Data Container

Source: `qlat-utils/qlat_utils/lat_data.pyx`

> **Note:** Update this document when updating the source file.
>
> **Migration:** the old typed `LatData*` classes, `is_complex=` inputs,
> Python shims and dtype alias strings are gone; see
> [Migrating LatData](../contents/latdata-migration.md) for the full old→new
> mapping, the `DataType` selector, the removed names, and known limitations.

## Outline

1. [Overview](#overview)
2. [Dtype Model](#dtype-model)
3. [`DataType` Class](#datatype-class)
4. [Shape Model](#shape-model)
5. [Construction and Initialisation](#construction-and-initialisation)
6. [Dimension Metadata](#dimension-metadata)
7. [Public Metadata and `.lat` Encoding](#public-metadata-and-lat-encoding)
8. [Data Access and Conversion](#data-access-and-conversion)
9. [Norms, Display, and NumPy-View Arithmetic](#norms-display-and-numpy-view-arithmetic)
10. [NumPy Buffer Protocol and Views](#numpy-buffer-protocol-and-views)
11. [LatData `.lat` File I/O](#latdata-lat-file-io)
12. [Pickle](#pickle)
13. [MPI Operations](#mpi-operations)
14. [Errors and Exceptions](#errors-and-exceptions)
15. [Removed Legacy Names and Scope Boundary](#removed-legacy-names-and-scope-boundary)
16. [Examples](#examples)

---

## Overview

`qlat_utils.lat_data` implements a **single** `LatData` class: a
multi-dimensional array with named dimensions, optional string labels, a
`DataType` storage selector, and a zero-copy NumPy buffer. It is used for
momentum-projected correlator tables, per-site observables, HVP tables and
similar structured lattice-QCD data.

There is one class for all seven base LatData `DataType` members (`ComplexD`,
`RealD`, `ComplexF`, `RealF`, `Long`, `Int`, `Char`). The same non-arithmetic
method surface is available on every dtype;
there is no per-class method subset and no `is_complex=` input parameter —
complexness is part of the dtype. `LatData.dtype` returns a `DataType`
singleton; `to_numpy()` returns an owning NumPy copy and `np.asarray(ld)`
returns a writable zero-copy NumPy view, both with `.dtype` equal to
`ld.dtype.to_numpy()`. Python `LatData` arithmetic operators and `set_zero()`
are removed; array arithmetic uses the writable view (see
[Norms, Display, and NumPy-View Arithmetic](#norms-display-and-numpy-view-arithmetic)).

The module also exports the factories `mk_lat_data(info_list, *, dtype=None)`
and `load_lat_data(path, *, dtype=None)`, plus the constants `DEFAULT_DTYPE`
and `SUPPORTED_DTYPES`. `DataType` itself is defined in
[`qlat_utils.types`](qlat_types.md) and is also re-exported from
`qlat_utils`, `qlat_utils.c` and (normally) `qlat`; see the
[`DataType` class section](#datatype-class). The old Python shims and alias
strings are removed; see
[Removed Legacy Names and Scope Boundary](#removed-legacy-names-and-scope-boundary).

> **Scope boundary:** the Python-visible dtype system is the `DataType`
> selector defined in `qlat_utils.types` and mirroring the C++ `qlat::DataType`
> enum in `data-type.h`. All 23 canonical `DataType` values are the element
> types for generic `Field`, `SelectedField`, and `SelectedPoints`; `LatData`
> accepts the 7 base storage dtypes. The legacy element-descriptor classes are
> removed from the public API; use `DataType` and `Field`/`SelectedField`/
> `SelectedPoints` directly. See the
> [migration guide](../contents/latdata-migration.md) for the historical
> old-to-new mapping.

`LatData` writes and reads the **current** `.lat` format (the same bytes old
qlat wrote and read); there is no new file format and no versioned `.lat`
header. The recommended extensions are `.lat` for the base dtypes and the
additive `.latc` for `Char` (`LAT_DATA_EXTENSIONS`). The format carries no
`dtype` field: the storage dtype is inferred from the element-kind header plus
the trailing hidden `re-im` dimension; `Char` uses the `lat-io-char-glimpse`
header.
Old pickles are **not** supported; new pickles use the v1 4-tuple state
(`"v1"`, dtype member name, dims, little-endian NumPy data or `None`; see
[Pickle](#pickle)).

---

## Dtype Model

### Module-level dtype objects

| Name | Value | Notes |
|------|-------|-------|
| `DEFAULT_DTYPE` | `DataType.ComplexD` | default dtype of `LatData()`/`mk_lat_data`; identical to `LatData().dtype` |
| `SUPPORTED_DTYPES` | `(DataType.RealD, DataType.RealF, DataType.ComplexD, DataType.ComplexF, DataType.Long, DataType.Int, DataType.Char)` | the seven base `DataType` singletons (`DEFAULT_DTYPE` is `DataType.ComplexD`) |

### Supported dtypes

| `DataType` member | C++ element tag | Canonical `np.dtype` | complex | Buffer format | Itemsize |
|---|---|---|---|---|---|
| `DataType.ComplexD` (default) | `ComplexD` | `complex128` | yes | `Zd` | 16 |
| `DataType.RealD` | `RealD` | `float64` | no | `d` | 8 |
| `DataType.ComplexF` | `ComplexF` | `complex64` | yes | `Zf` | 8 |
| `DataType.RealF` | `RealF` | `float32` | no | `f` | 4 |
| `DataType.Long` | `Long` | `int64` | no | `q` | 8 |
| `DataType.Int` | `Int` | `int32` | no | `i` | 4 |
| `DataType.Char` | `Char` | `int8` | no | `b` | 1 |

`dtype=` accepts only `DataType` values; the canonical NumPy names in the
table are the `to_numpy()`/`from_numpy()` and NumPy-interface vocabulary (for
example `np.asarray(ld).dtype` and NumPy dtype arguments), not additional
`dtype=` spellings, pickle strings, CLI labels or C++ diagnostics. The old
natural alias strings are removed. complex integers are **not** a dtype
(`DataType.Long`/`DataType.Int` are always real); `bool`, `float16`/`bfloat16`, unsigned integers, `object`,
structured types and `longdouble`/`complex256` are not LatData storage
dtypes.

`DataType` itself has **23 valid members** (`RealD` through `WilsonVectorF`,
values 1-23; `None=0` is the C++-only sentinel) plus the
`Int64t`/`Int32t`/`Int8t` aliases of `Long`/`Int`/`Char`. Those extended
members describe field elements, selected containers and `DataView` buffers;
`LatData` remains restricted to the seven base storage dtypes above.
`is_lat_data_dtype` is the seven-member scalar predicate, while
`is_valid_dtype` accepts all 23; `LatData(dtype=DataType.ColorMatrix)` (or any
other non-scalar tag) raises a tagged `ValueError`. `DataType` helpers
`dtype_name`, `dtype_from_name` (with the three aliases),
`dtype_itemsize`, `dtype_format`, `dtype_shape`, `dtype_byte_size`,
`dtype_is_complex` and `dtype_is_integer` cover all 23 tags; `DataType.Char`
uses leaf format `b`, and both Coordinate tags have leaf shape `(4,)` and
byte sizes matching `sizeof(Coordinate)`/`sizeof(CoordinateD)`.

In C++ the in-memory storage is the element-tagged template
`LatDataT<Element>` with `Element` one of `ComplexD`, `RealD`, `ComplexF`,
`RealF`, `Long`, `Int`, `Char`. There are **no** separate concrete container structs
(the old `LatDataComplexD`, `LatDataRealD`, `LatDataComplexF`, `LatDataRealF`,
`LatDataInt`, `LatDataLong` names are removed) and no aliases for them. The
type-erased, dtype-tagged C++ handle is `LatData`; in C++ it is **not** a
mixed real/complex storage container, and `DataView` is the non-owning
runtime-typed view returned by `LatData::view()`. complex values are stored
directly as `ComplexD`/`ComplexF` elements in memory; there is no hidden
`re-im` axis or re/im-splitting representation outside the `.lat` codec
(see
[Public Metadata and `.lat` Encoding](#public-metadata-and-lat-encoding)).
The C++ enum is `qlat::DataType`, defined in its own self-contained,
LatData-independent installed header
`qlat-utils/qlat_utils/include/qlat-utils/data-type.h`
(standalone-compilable and independent of LatData; includes
`<qlat-utils/complex.h>` for the tag aliases, `<qlat-utils/type-traits.h>`
for the generic traits/macros and `<qlat-utils/types.h>` for the
`IsBasicDataType` specializations, plus `<cstdint>`/`<string>`/`<type_traits>`;
included directly by `lat-data.h` and `data-view.h`). Include `data-type.h`
directly when only the enum, the `IsBasicLatDataType` specializations or the
dtype helpers are needed. It is
declared `enum class DataType : std::uint32_t`; `None = 0` is the
invalid/absent sentinel and the 23 valid members are `RealD = 1` through
`WilsonVectorF = 23` (`Long` maps to `int64`, `Int` to `int32`, `Char` to
`int8`, `Coordinate` to four int32 components and `CoordinateD` to four
float64 components); only the seven base tags are `is_lat_data_dtype`. The header statically asserts the
`std::uint32_t` underlying type, the 23 valid values (`RealD=1` through
`WilsonVectorF=23`) and `None = 0`; the Cython extern enum (all 23 members plus
`None`, matching Python) and the C++ `LatDataPayload` variant use the same
Long-before-Int order. `DataType` is now the qlat-wide tag/variant vocabulary
(`FieldElemType`, generic `Field`/`SelectedField`/`SelectedPoints`, `DataView`,
`FieldT`/`SelectedFieldT`/`SelectedPointsT`), while `LatData`/`LatDataT` keep
only the seven base scalar tags.

The Cython `extern enum` in `everything.pxd` is a binding declaration, not a
second C++ definition. Element classification and mapping is the header-only
`IsBasicLatDataType<M>` trait: the primary is in `type-traits.h`
(`template <typename M>`, opaque `enum class DataType : std::uint32_t;`
forward declaration, `value=false`, `is_complex=false`, `dtype=DataType{}`
(0 = `None`), `ElementaryType = typename IsBasicDataType<M>::ElementaryType`,
`get_type_name()=="unknown_type"`; it does not include `data-type.h`/
`complex.h`/`types.h`), and its seven full specializations are in
`data-type.h` (`value=true`; matching `dtype`; `ElementaryType` from the
concrete `IsBasicDataType<...>::ElementaryType`; `get_type_name()` equal to
`ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`/`Char`; `is_complex` true only
for `ComplexD`/`ComplexF`). `data-type.h` includes `types.h` for those
mappings; its `IsBasicFieldType<M>` primary is in `type-traits.h` (same
defaults, `dtype=DataType{}`/`None`), with 23 canonical field specializations
covering every member of `QLAT_DATA_TYPE_TUPLE`; internal compatibility
specializations may keep `dtype=DataType::None`;
qlat adds `ManyMagneticMoments` in `projection.h` and the qlat-local
compatibility-only `RngState` specialization in `field-rng.h` (`value=true`,
`is_complex=false`, `dtype=DataType::None`, `ElementaryType=RngState`,
`get_type_name()=="RngState"`; not a canonical tag and not in the Python
Field registry). `uint8_t` is not an `IsBasicFieldType`/`FieldT` element
(`IsBasicFieldType<uint8_t>` is removed): `IsBasicDataType<uint8_t>` remains
for raw bytes, while raw-byte field storage uses `FieldT<Char>` and
`CompressedEigenSystemData` now derives from `FieldT<Char>` (its byte I/O
views that storage through `uint8_t`). The regression guard asserts `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`. Unsupported types keep
`value=false`, `dtype=DataType::None`, `get_type_name()=="unknown_type"` and
`ElementaryType=IsBasicDataType<M>::ElementaryType` (so `char` maps to
`Char`, not literal `char`); because `DataType::None` is an enum value, not
a type, `IsBasicLatDataType<DataType::None>` is invalid template syntax. The
former `is_supported_element_by_lat_data<T>()` and
`data_type_from_element<T>()` helpers are removed (no aliases). The header
also declares the dtype helpers in namespace `qlat`: `is_valid_dtype`,
`dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name` and
`can_cast` (definitions in `lib/lat-data-metadata.cpp`).
`is_valid_dtype(DataType::None)` is false, `dtype_name(None)` rejects with a
tagged `ValueError`, `dtype_from_name` returns `DataType` (unknown names,
including `"None"`, return `DataType::None`) and `can_cast` rejects/false for
`None`. The `LatDataT` class-head
`QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` guard and its in-class
`static_assert`, `from_typed`/`as_typed`, and the unguarded free element
helpers use `IsBasicLatDataType<T>::value`; `from_typed` uses
`IsBasicLatDataType<T>::dtype`. The former public `LatDataElementTraits`
struct and its seven specializations are removed; the public replacement is
`IsBasicLatDataType`.

### C++ headers and explicit instantiation

- `qlat-utils/qlat_utils/include/qlat-utils/lat-data.h` is the **minimal**
  installed header. It includes `<qlat-utils/complex.h>`,
  `<qlat-utils/data-type.h>`, `<qlat-utils/type-traits.h>` and the needed
  standard headers, and defines `LatDim`/`LatInfo`, `LatDataT`,
  `LatDataPayload`, `DataType` (through `data-type.h`) and `LatData`. It
  declares the public static factory
  `LatData::from_info(const LatInfo&, const DataType)` (defined in
  `lib/lat-data-any.cpp`; see the C++ containers section). It
  forward-declares `DataView` and `QFile`; include `data-view.h`/`qar.h`
  explicitly when calling `view()` or using `QFile` methods. The raw-byte
  `get_data(const DataView&)`/`get_data_const(const DataView&)` overloads are
  declared in `utils.h` (which includes `data-view.h`) and defined out-of-line
  in `lib/utils.cpp` next to the string overloads; include `utils.h` for them,
  while `data-view.h` remains standalone and has no `get_data`/`get_data_const`.
- `qlat-utils/qlat_utils/include/qlat-utils/lat-data-func.h` is installed and
  includes `lat-data.h`. It holds the declarations (including the 5
  non-template `LatDim` helpers and `get_data`/`get_data_const`,
  `lat_data_get`/`lat_data_get_const`, `glb_sum_in_place`, `bcast`, `glb_sum`,
  `LatDataT` `qnorm`, `check_consistency`, `cast`) and the 5 open-`VecS` / 3
  complex-factor
  header templates (not fully seven-instantiable). It has **no public
  header constants, public status/error enums or exception structs**: the five
  header/glimpse strings are hidden constants in private
  `lib/lat-data-internal.h`/`lib/lat-data-file.cpp`, the MPI status/priority
  protocol is private, and public code throws standard tagged exceptions (see
  [Errors and exceptions](#errors-and-exceptions)). The closed helper
  definitions (including `get_data_const`), 5 `LatDataT` member definitions
  and 3 `LatData::as_typed`/`from_typed` definitions live in the private
  non-installed `qlat-utils/qlat_utils/lib/lat-data-templates-impl.h` with
  explicit instantiations in `lib/lat-data-templates.cpp`; the 5 non-template
  `LatDim` helpers (`lat_info_size`, `lat_dim_idx(Long)`, `idx_name`,
  `operator==`, `operator!=`) are `API` definitions in `lib/lat-data.cpp`.
  `lat_info_size` and `lat_data_size` keep their defaults only in the header
  declarations. The header has 0 `inline ` definitions, 0
  `LatDataT<T, B>::` definitions and 0 `QLAT_ENABLE_IF_ND` occurrences. There
  is no compatibility shim: `lat-data.h` alone does not provide these
  functions; include `lat-data-func.h` explicitly (it includes the base
  header).
- `qlat-utils/qlat_utils/lib/lat-data-internal.h` is a **non-installed**
  internal header (not present in the installed environment) holding the
  metadata/shape limits, the MPI descriptor, the header/glimpse
  constants, `qlat::detail::is_valid_utf8`, and the hidden private payload
  codec declarations `qlat::detail::encode_payload`/`decode_payload`;
  public code must not include it.
- `qlat-utils/qlat_utils/include/qlat-utils/type-traits.h` is an installed,
  self-contained header (includes `<qlat-utils/qacc.h>`, `<cstdint>`,
  `<string>` and `<type_traits>`). It owns the defaulted `QLAT_ENABLE_IF`
  macro, its no-default `QLAT_ENABLE_IF_ND` companion, and the seven generic
  primary trait structs `IsBasicDataType`, `IsDataValueType`,
  `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`,
  `IsBasicLatDataType` and `IsBasicFieldType` in `namespace qlat`; all specializations remain in
  their original headers (`IsDataContainerType` in qlat vector-utils,
  `IsBasicLatDataType` in `data-type.h`). `IsDataContainerType` has
  `value=false` in the primary and ten wrapper specializations with
  conditional `value` from `IsBasicDataType` (`Field`/`SelectedField`/`vector`
  families inner type; `GaugeFieldT<D>` `ColorMatrixT<D>`; `Propagator4dT<D>`
  `WilsonMatrixT<D>`); unsupported-inner wrappers are false.
  `IsBasicLatDataType` primary/seven specializations are described above; the
  opaque DataType forward declaration avoids an include cycle. The `qacc.h`
  include is retained for
  installed-header compatibility/transitive include contract.
  `qlat::is_same`/`qlat::is_same_v` are removed: use `std::is_same_v` directly
  with a direct `<type_traits>` include (152 direct uses). On NVCC use is
  value-only (`if constexpr`, static asserts, macro conditions); ODR-use,
  address, reference or function-pointer use in device code is unsupported.
  `data-type.h`, `lat-data.h`, `lat-data-func.h` and `sprng-sha256.h` include
  `type-traits.h` directly. The separate installed qlat-level
  `qlat/qlat/include/qlat/type-traits.h` (includes only `<mpi.h>` and
  `<string>`) owns the `IsMpiDataType` primary; `qlat/mpi.h` includes it and
  retains all five specializations (`int8_t`, `int32_t`, `int64_t`, `RealF`,
  `RealD`) plus its helpers.
- **Explicit instantiation:** 14 element-helper function-template families
  (`lat_data_alloc`, in-place `glb_sum_in_place`, `bcast`, `show`, `print`,
  `qnorm`, scalar `operator*=`, both scalar `operator*` orders, `+=`, `-=`,
  `+`, binary `-` and unary `-`) are declared in `lat-data-func.h` with
  `extern template` declarations for the seven supported element types
  (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`, `Char`) and defined in
  `qlat-utils/qlat_utils/lib/lat-data-templates.cpp` via the private
  non-installed `lat-data-templates-impl.h`. A second block explicitly
  instantiates the moved definitions for the same seven types, including
  `get_data_const` (the closed helpers, 5 `LatDataT` members and 3
  `LatData::as_typed`/`from_typed`; the seven `get_data_const` symbols are the
  ABI additions from the read-only-view work). `LatDataT` uses the direct
  class-head guard
  `template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>`
  (`struct API LatDataT`), adding a second defaulted bool class parameter; the
  in-class `static_assert` is retained, the data/member layout is unchanged,
  and `LatDataT<T>` uses stay unchanged via the default. The 29 element-helper
  templates and 14 split definitions are unguarded plain template functions;
  the closed helper definitions (`is_initialized`, `clear`, `lat_data_size`,
  `is_zero`, `get_data`, `get_data_const`, `set_zero`, `is_matching`, and the
  no-`VecS` `lat_data_get`/`lat_data_get_const`), the 5 `LatDataT` member
  definitions (constructor, `init`, `ndim`, both `data` overloads) and the 3
  `LatData::as_typed`/`from_typed` definitions live in the private impl. The
  five member definitions use
  `QLAT_ENABLE_IF_ND(IsBasicLatDataType<T>::value) B` and the three
  complex-factor operator definitions use `QLAT_ENABLE_IF_ND(is_complex<T>()) B`
  (8 LatDataT-related uses total, all in the impl, 0 in the LatData header).
  In source code (excluding test guards) there are 100 `QLAT_ENABLE_IF` uses
  and 28 `QLAT_ENABLE_IF_ND` uses: 8 in the private LatData impl, 16 in qlat
  `core.h` (the `SelectedPoints` definition plus 15 out-of-line
  Field/SelectedField/SelectedPoints definitions), and 4 in `handle.h` (the
  `ConstVector`/`ConstArray` definitions plus the out-of-line
  `Vector::as_const`/`Array::as_const` definitions), with 0 direct
  `std::enable_if_t` function guards. The removed
  `LatDataElementReturn<T, R>` alias is asserted absent by the static
  guards, so unrelated explicit template calls (for example
  `qnorm<ColorMatrix>`) still fail to match instead of instantiating
  `LatDataT<T>`. The defaulted bool class parameter changes `LatDataT` class
  arity and mangled names — default uses mangle as `LatDataT<T, true>` — so
  this is a full rebuild; only the default `B=true` specialization is
  explicitly instantiated (`B=false` is an implementation-detail default with
  no current use); function parameter lists, calling conventions, data layout
  and explicit `<T>` calls are preserved.

### C++ containers and `DataView`

- `LatDataT<Element>` is the only C++ container template. Free arithmetic on
  `LatDataT<T>` returns `LatDataT<T>`, and `set_zero(LatDataT<T>&)` is
  declared in `lat-data-func.h` and defined in the private
  `lib/lat-data-templates-impl.h` (with the other moved element helpers; see
  above); these are independent of `DataView` (there is no `set_zero`
  overload for `DataView`).
  Element validity and the element-to-`DataType` mapping come from the
  `IsBasicLatDataType<T>` trait (`value`/`dtype`, primary in `type-traits.h`,
  seven specializations in `data-type.h`); `from_typed`/`as_typed` use the
  trait. The former public `LatDataElementTraits` struct/specializations are
  removed; `IsBasicLatDataType` is the public replacement.
- The unused `IsLatDataElement<T>` and `is_lat_data_element_v<T>` helpers were
  removed (use `IsBasicLatDataType<T>::value`); the old
  `IsConcreteLatData`, `ConcreteLatDataFromElement` and `AlwaysFalse` helpers
  are removed as well. Generic `IsDataVectorType`/`IsDataValueType`/
  `IsGetDataType` infrastructure remains for other types (their primary
  definitions are in `type-traits.h`; specializations stay in their original
  headers), but the unused
  `IsDataVectorType<LatDataT<T>>` specialization was removed; all `LatDataT<T>`
  operations use the dedicated `lat-data-func.h` overloads (explicitly
  instantiated for the seven types; the closed helpers including
  `get_data_const`, 5 member and 3 `LatData::as_typed`/`from_typed`
  definitions live in the impl, while the 5 open-`VecS` and 3 complex-factor
  templates remain in the header).
- External generic code that relied on `is_data_vector_type<LatDataT<T>>()` or
  `is_get_data_type<LatDataT<T>>()` (or generic data-vector routines such
  as `get_data_char`, `assign`, `all_gather` or `operator==`) must use those
  dedicated overloads, or restore the specialization if external compatibility
  is needed. The helper cleanup is header-level for enum layout/values
  and Python APIs; the explicit-instantiation split, the class-head guard and
  the moved definition split change template mangled names and require a full
  rebuild (see above).
- `LatData` is the type-erased handle holding a `std::variant` over the seven
  `LatDataT<T>` containers plus the full `DataType`. Each `LatDataT<T>` payload
  is `qlat::vector<T> res` (a `MemoryView`-backed owning vector), so copy
  construction is a cheap shared-storage copy, copy assignment is a deep data
  copy and move construction/assignment is cheap/noexcept; the `LatData`
  handle follows the same cheap-copy-construction/deep-assignment/cheap-move
  semantics. The C++ `examples-cpp/lat-data` probe verifies this contract on
  `LatData` (`copy shares storage`, `copy shared storage is writable`,
  `copy assign independent`, `copy assign target value`, `copy assign separate
  storage`), so shared copy construction and independent deep assignment are
  exercised. `collective_glb_sum_core` deep-assigns its working `LatData`
  (`LatData work; work = ld;`), so `glb_sum(const LatData&)` leaves its source
  and shared aliases untouched; the shared-copy audit also fixed
  `contract_two_point_wall_snk_function` (`qlat/qlat/include/qlat/contract-pion.h`)
  and `lat_data_cratio`/`lat_data_cratio_sqrt`/
  `get_wall_src_prop_norm_ratio_compute` in
  `examples-cpp/__load-select-data__/compute-wall-src-prop-norm-ratio.h` by
  deep-assigning their const `LatDataT<ComplexD>` inputs. `LatData` defaults
  to `DataType::ComplexD` with host-only `Cpu` memory and has no
  `set_mem_type`/`get_mem_type`: construction, copy assignment, `cast`,
  save/load, MPI collectives and payload encoding stage a legacy non-`Cpu`
  payload (`Uvm`/`Both`/`Acc`) into a `Cpu` copy before use
  (`lat_data_cpu_copy`/`lat_data_ensure_cpu`), and a live host view blocks
  replacement (`assert_no_host_views`, tagged `BufferError`). The handle's
  `get_view_count()`/`acquire_view()`/`release_view()`/
  `assert_no_host_views()` forward to the payload vector's shared `Memory`
  slot pin. It is
  `struct API LatData` with public fields `LatDataPayload data` and
  `DataType dtype`; all qlat C++ record types are public-member structs with
  no redundant `public:` labels and no trailing-underscore field names. The
  C++ `dtype()` accessor is removed (read `ld.dtype`); the Python
  `LatData.dtype` property remains. The public, non-explicit constructor
  `LatData(LatDataPayload&& payload, const DataType dtype_arg)` validates and
  adopts a caller-built payload; the former nested `RawTag` tag and tagged
  constructor are removed, and `from_typed` uses this untagged constructor.
  `LatData::from_typed<T>(const LatDataT<T>&)` wraps a container (the template
  argument may be deduced); `as_typed<T>()` returns a `LatDataT<T>&` (or const
  reference) and throws a standard tagged `TypeError` on a mismatch (no public
  error enums/structs). The old `LatDataTypedView` wrapper is removed.
  `LatData::from_info(const LatInfo&, const DataType)` is the public static
  factory (declared in `lat-data.h`, defined in `lib/lat-data-any.cpp`): it
  validates dtype/metadata and allocates an owned zero-filled container of
  the requested dtype, preserving names/labels; a scalar has one element and
  an empty/huge-empty shape has zero elements, without NumPy or payload-byte
  conversion. It is exposed to Cython as `cc.LatData.from_info` through the
  public `everything.pxd` static-method binding; Cython `from_numpy`/
  `from_list`/`astype`/`set_info`/`set_dim_sizes` and pickle restore allocate
  through it and fill through transient NumPy views with `np.copyto(...,
  casting="no")`.
  `encode_payload`/`decode_payload` are **private** hidden helpers
  (`qlat::detail`) declared only in the non-installed
  `lib/lat-data-internal.h` and defined in `lib/lat-data-any.cpp`; they are
  used by the `.lat`/MPI codec implementations and C++ `cast`, have no
  installed-header or Cython/pxd declaration, and are not public API. Public
  serialization uses `save`/`load` and the `.lat`/MPI wire formats.
- The C++ collectives are free functions declared in `lat-data-func.h`:
  `Int bcast(LatData& ld, const Int root)`,
  `Int glb_sum_in_place(LatData& ld)` and
  `LatData glb_sum(const LatData& ld)`; `bcast` and `glb_sum_in_place` return
  `0` on success (transport status code; failures throw tagged exceptions).
  The Python `LatData.bcast`/`glb_sum_in_place` methods return self and
  `glb_sum` returns a copy; they ignore the C++ `Int`. `collective_glb_sum_core`
  deep-assigns its working copy (`LatData work; work = ld;`), so the copying
  form leaves `ld` and any shared aliases unchanged; `bcast` and collective
  `load` also construct independent decoded results. There are no C++
  `LatData` member `bcast`/`glb_sum*` calls. Their definitions are in the
  library (`lib/lat-data-mpi.cpp`), not in the header. `bcast(LatDataT<T>&,
  Int)` remains `void`; in-place `glb_sum_in_place` on `LatDataT<T>`, scalar
  `T&` and `Vector<M>` returns `Int`, while out-of-place `glb_sum` remains.
- **Data containers and read-only C++ views:** `handle.h` provides the
  unguarded generic bases `HandleGeneric`, `ConstHandleGeneric`,
  `VectorGeneric`, `ConstVectorGeneric`, `ArrayGeneric` and
  `ConstArrayGeneric`; public data wrappers `Handle`, `ConstHandle`,
  `Vector`, `ConstVector`, `Array` and the new `ConstArray` are guarded
  derived classes (`QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a
  defaulted bool; third parameter after `N` for arrays) with inherited
  constructors, defaulted special members, one-way non-const to const
  conversions and `as_const()`. `Vector<M>` and `ConstVector<M>` remain
  16-byte views; `Array<M, N>` and `ConstArray<M, N>` are pointer-sized
  standard-layout views (`ArrayGeneric` is access-only). `ConstVector` and
  `ConstArray` are `IsDataVectorType` specializations (10 total: 8 in
  `utils.h`, 2 in `vector.h`), so `IsGetDataType` derives true through the
  generic chain; no new `get_data`/`get_data_const` overloads were added.
  Defaulted bool parameters change mangled names (`Vector<M, true>`,
  `ConstArray<M, N, true>`, etc.) and require a full rebuild; `handle.h`
  includes `type-traits.h` and needs `IsDataValueType<M>` specializations
  visible (include `types.h` or a header including it) before instantiating
  public wrappers. `Vector::as_const()` returns `ConstVector`,
  `Array::as_const()` returns `ConstArray`, and `ConstVector`/`ConstArray`
  `as_const()` return themselves; there is no reverse conversion. Read-only accessors return
  `ConstVector`: `Field`/`SelectedField`/`SelectedPoints` `get_elems_const`,
  `LatDataT<T>` `lat_data_get_const`, `LatDataT<T>` `get_data_const` and the
  19 `get_data_const` overloads (scalar, qlat/std arrays, `std::vector`,
  `Vector`, `Array`, `Handle`, `ConstHandle`, `Vector` + `Long` size,
  `std::string` -> `ConstVector<char>`, `DataView` -> `ConstVector<Char>` raw
  bytes, qlat `vector`, `box`, `LatDataT<T>` element view, `SelectedPoints`,
  `Field`, `SelectedField`, `DistData`, `vector_gpu`). The 19 mutable `get_data` overloads and all write
  paths remain `Vector`; `get_elems` returns `Vector` and `Field` signatures
  are unchanged; write callers stay on `get_data`. `get_data_size`
  uses `get_data_const`; `qnorm_double(ConstVector,ConstVector)` and
  `crc32`/`crc32_par` ConstVector overloads support read-only callers.
  `get_data_const` is C++-only (no Cython/pxd exposure). Two read-only
  helper-boundary locals and pre-existing const leaks (`get_data_char` etc.,
  GPU pointer writes) are documented in `tmp/get-data-const-impl-state.md`.
- **Memory types and `MemType::Both`:** `MemType` in `qacc.h` has the order
  `Cpu, Acc, Uvm, Both, Comm, CommAcc, SIZE`; `Both` is a container-only
  label. `show(MemType::Both)` is `"both"`; `q_default_mem_type` now defaults
  to `cpu` in all builds and accepts `cpu`/`acc`/`uvm`/`comm`/`comm_acc`;
  `q_default_mem_type=both` is rejected as a process default
  (`q_default_mem_type=both is not supported; Both is explicit-only`).
  `MemType` is exposed to Cython/Python through `qlat_utils.types`
  `parse_mem_type_name`/`mem_type_to_name` (backing the Python handle
  `set_mem_type(str)`/`get_mem_type()`/`view_count` API described below), and
  `LatData` is host-only `Cpu` with a `view_count` property but no memory-type
  setter/getter. Default `Cpu` applies to `vector`/`vectorGeneric`,
  `FieldT`/`SelectedFieldT`/`SelectedPointsT` payloads and `LatData` (the
  handles' `set_mem_type` changes only their payload); `box`/`boxGeneric` keep
  default `MemType::Both` (empty and value constructors); selection metadata
  (`PointsSelection::xgs`, the four `FieldSelection` members) defaults to
  `selection_metadata_mem_type()` (`Both` on CUDA/HIP, explicit `Cpu` on
  CPU-only builds). `Uvm` selection is removed outside
  `qlat/qlat/include/qlat/vector_utils`: `Uvm` remains in the enum and is
  supported as a legacy/compatibility type (explicit env/API use, legacy
  read-only inputs such as `field-fft.cpp`'s `get_eff_mem_type(...) == Uvm`
  checks, and explicit `vector_utils` use). `Both` is explicit-only and used
  carefully (2x memory on CUDA/HIP) for small host+device containers: constant
  matrix boxes (`SpinMatrixConstantsT`/`ColorMatrixConstants`), selection
  metadata (`selection_metadata_mem_type()`: `Both` on CUDA/HIP, explicit
  `Cpu` on CPU-only), geometry tables (`geo_to_nv`'s `Nv`/`nv`/`mv`,
  host-filled then `sync_to_acc` on CUDA, `Cpu` on CPU-only) and geometry
  boxes. In CUDA/HIP builds a default-`Both` box is dual Cpu+Acc; host
  writes after construction update only the CPU copy until an explicit sync, so
  initialize the host array before boxing (or use an explicit Acc box) when a
  qacc kernel reads it. `prop_smear` fills `mom_factors_v` before constructing
  its default-`Both` `mom_factors` box, and the audit found no other mutable
  host-written generic box; `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`
  guards this path in CUDA/cudasupport. The memory helpers (`get_eff_mem_type` among them), both `alloc_mem`/both
`free_mem` overloads, `copy_mem`, `set_mem`, `get_copy_exec_mem_type`,
`sync_after_write`, `clear_mem_cache`/`clear_all_caches`,
`displayln_malloc_stats` and `MemoryView` live in the installed minimal
`memory.h` (191 lines; includes `config.h`, `env.h`, `qacc.h`, `qassert.h`,
`timer.h`, `<cstddef>` and, at the end, `<qlat-utils/memory-device.h>` — the
installed internal `memory-device.h`, 146 lines, listed next to `memory.h` in
`qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h` and
holds the `qacc`/device inline definitions, so both include orders are
self-contained and no non-installed header is included by an installed header;
the guarded `<malloc.h>` moved with `displayln_malloc_stats` to `lib/cache.cpp`;
it does not include `vector.h`, `handle.h`, `utils.h`, `qacc-func.h`, `cache.h`
or STL containers). `MemoryStats`/`MemCache`, `alloc_mem_alloc`/`free_mem_free`,
the tuning helpers (`get_mem_chunk_size`, `get_chunked_mem_size`,
`get_mem_cache_max_size`, `get_alloc_mem_max_size`,
`get_effective_alignment`, `get_mem_stats`, `get_mem_cache`) are declared `API`
in non-installed `qlat-utils/qlat_utils/lib/memory-internal.h` and defined
out-of-line in `lib/vector.cpp` (`get_mem_chunk_size`, `get_mem_cache_max_size`
and `get_mem_cache` reject dual Both via `qassert(not is_both_dual_mem_type)`
and map CPU-only Both through `get_storage_mem_type`; `get_effective_alignment`
rejects Both through `get_alignment`; `get_alloc_mem_max_size`/`get_mem_stats`
take no MemType). `MemoryViewMap`/`get_memory_view_map` and the memory bank are
also in `memory-internal.h`; `lib/vector.cpp` and `lib/cache.cpp` include it.
`vector.h` includes `memory.h` and retains `vector`/`box` using public
`MemoryView` methods; `qacc-func.h` and `cache.h` include `memory.h` (`cache.h`
no longer includes `vector.h`); the old `get_memory()` methods are removed.
`everything.pxd` no longer declares the `Memory` cppclass and keeps only the
`memory.h` extern block with `displayln_malloc_stats`, `clear_mem_cache` and
`clear_all_caches`.

The installed `memory.h` (191 lines) and `memory-device.h` (146 lines) split
declarations from device definitions. `memory.h` keeps the `MemoryView` layout
fields and all public declarations and includes `<qlat-utils/memory-device.h>`
at the end; `memory-device.h` includes `<qlat-utils/memory.h>`, holds the
`qacc`/device definitions and declares the public
`memory_view_find_bank_slot`. The allowlisted `qacc` items are declared in
`memory.h` and defined inline in `memory-device.h`: `qacc bool
is_both_dual_mem_type`, `qacc MemType get_storage_mem_type`, and `MemoryView`'s
`qacc` `data()`, `data_acc()`, `get_p_acc()` and `null()`. Device-pass special
members are `qacc` declarations under `#ifdef QLAT_IN_ACC` in `memory.h` and
raw/no-map `qacc` definitions in `memory-device.h`; host special members and
`clear()` are `API` declarations in `memory.h` defined out-of-line in
`lib/vector.cpp` under `#ifndef QLAT_IN_ACC`. Neither installed memory header
has inline function definitions or `API inline`; the public-surface guard
enforces this and checks the allowlisted `qacc` markers and external-memory
tokens. Other non-template functions are out-of-line `API` declarations
(`get_alignment`, `get_mem_type_comm_use_acc`, `is_same_mem_type`,
`get_eff_mem_type`, `get_comm_mem_type`, `is_same_comm_mem_type`,
`get_copy_exec_mem_type(MemType, MemType)`, `sync_after_write(MemoryView&,
MemType)` in `lib/vector.cpp`; `displayln_malloc_stats` in `lib/cache.cpp`;
`clear_mem_cache`/`clear_all_caches`, `alloc_mem`/`free_mem`/`copy_mem`/
`set_mem` and the `MemoryView` host/bank/adopt methods out-of-line).
`get_alignment` unconditionally `qassert(mem_type != MemType::Both)`; non-Both
env behavior is unchanged, low-level `alloc_mem`/`free_mem`/`copy_mem`/`set_mem`
already assert Both, and container storage maps through `get_storage_mem_type()`
with `(Both and not is_both_dual_mem_type) ? Cpu : mem_type`;
`is_same_mem_type`/`get_eff_mem_type` use `is_both_dual_mem_type`,
`MemoryView::data_acc()` delegates to `get_p_acc()`, the `p_acc` swap is
collapsed into one final swap, and `MemCache::init` asserts not dual Both and
labels storage via `get_storage_mem_type`; the tuning/stat/mem-cache helpers are
declared `API` in `memory-internal.h` with out-of-line definitions in
`lib/vector.cpp`, and `set_zero(vector<M>&)` delegates to
`set_zero(vectorGeneric<M>&)`.

`MemoryView` has exactly public `Long memory_index = -1`, `void* p = NULL`,
and `void* p_acc = NULL` only under `#ifdef QLAT_USE_ACC` (16 bytes CPU-only,
24 bytes CUDA/HIP); it has no `mem_type`, `size`, `n`, refcount or map node,
is standard-layout and is not trivially copyable. Its bank-facing public
declarations are `get_slot_mem_type`, `set_mem_type`, `set_slot_mem_type`
(compatibility alias), `get_slot_size`, `get_slot_ref_count`, `is_slot_owned`,
`is_slot_external`, `is_slot_empty`, `can_write_slot`, `get_storage_p`,
`get_storage_p_acc`, `sync_to_acc`, `sync_to_cpu`, `clear_owned_storage`,
`get_view_count`, `acquire_view`, `release_view`,
`assert_no_host_views(operation)`, `check_set_mem_type(mem_type)`,
`check_consistency`, static `sync_bank`, the host factory
`adopt_owned(Long size, MemType, Long alignment=1)` (allocates and owns a fresh
slot through `Memory`'s owned constructor) and
`adopt_external(p, p_acc, size, mem_type, alignment)`, and
`memory_view_find_bank_slot(p, size, mem_type, alignment)` (declared in
`memory-device.h`, defined in `lib/vector.cpp`). `MemoryView::set_mem_type` is
the sole public bank/type-change entry: it validates the live index,
registration and refcount-map size, waits for bank synchronization, calls the
private friend `Memory::set_mem_type` (storage-only, no index/map propagation),
refreshes `p`/`p_acc` for every registered `MemoryView` of the slot via
`memory_bank_refresh_views`, and revalidates the slot; `set_slot_mem_type`
forwards to it, and the old `memory_bank_set_mem_type` is removed.
`get_view_count()` returns the shared slot's host-view pin count (0 for a
slotless/unregistered handle); `acquire_view()` increments it (first
registering a zero-size typed slot for a slotless empty container);
`release_view()` decrements it (normal path non-throwing);
`assert_no_host_views(operation)` throws the tagged `BufferError`;
`check_set_mem_type(target)` is the non-mutating preflight that throws the same
external-`RuntimeError`/active-view `BufferError` that `set_mem_type` would.
`Memory::set_mem_type` rejects external memory with `qerr` including same-type
and zero-size calls, allows shared owned slots, preserves `ref_count`, relabels
zero-size or `is_same_mem_type` slots, and for a changed layout allocates/copies
a temporary `Memory` and swaps. A positive `Memory.view_count` blocks the
change with a tagged
`"BufferError: Memory::set_mem_type: cannot change memory type from ... to ...
while N host view(s) are active"` (external memory throws first; same-type is a
no-op). `adopt_external` validates size, positive
power-of-two alignment within `Int`, and non-NULL storage for nonempty data; it
creates an external `Memory` record with `ref_count=1`, marks
`is_external_memory=true`, maps the pointers and inserts the bank/index-map
slot; CPU-only builds assert `p_acc == NULL`. The old `adopt_borrowed`,
`is_slot_borrowed`, `is_view`, `is_borrowed` and `set_view*` names are removed.
`memory_view_find_bank_slot` matches pointer, size, mem_type and valid
alignment, prefers a matching owned slot over external slots, errors with a
metadata-mismatch message when the pointer exists with different metadata, and
errors when the pointer is absent; the old `find_bank_slot` name is gone.
Host out-of-line paths read/write/swap `p_acc` directly under `#ifdef
QLAT_USE_ACC`; `data()` uses `p` on the host and `get_p_acc()` on the device,
`data_acc()` calls `get_p_acc()` and asserts it is non-NULL (so it errors in
CPU-only builds), and `null()` checks `p == NULL and get_p_acc() == NULL`.

`struct API Memory` is internal to `lib/memory-internal.h`; its public fields
are, in order, `p`, conditional `p_acc`, `Long size`, `mutable MemType
mem_type`, `Int alignment = 1`, `bool is_external_memory = false` and the public
`Long view_count = 0`, then one private non-negative `Long ref_count` at the
end (friends `MemoryView` and the four `memory_view_*` helpers). The added
`view_count` grows the record by 8 bytes: a recompiled probe against the final
build-7 environments measures `Memory` 48 bytes CPU-only and 56 bytes CUDA/HIP
with `alignof(Memory) == 8` (and `MemoryView` 16/24, `vector<int>` 24/32,
`box<int>` 16/24), see `tmp/integration/sizeof-probe/probe.cpp` run via
`run-probe.sh`; it is not part of the installed ABI. The
default constructor is an empty record (`ref_count=0`); the owned constructor
`Memory(Long size, MemType, Long alignment=1)` allocates and owns storage with
`ref_count=1` (dual Both allocates Cpu+Acc and frees the Cpu side if the Acc
allocation fails; zero size creates an owned zero-size typed slot without
allocating); the explicit-pointer constructor `Memory(void* p, void* p_acc,
Long size, MemType, Long alignment=1)` always wraps external storage
(`is_external_memory=true`, `ref_count=1`) and never allocates or frees. Copy
construction/assignment are deleted; move construction/assignment are
`noexcept`, transfer the record and reset the source; the destructor frees owned
storage; `swap`, `clear`, `reset` (alias of `clear`) and `clear_storage(target)`
are available (clear/reset release owned storage; `clear_storage` keeps a live
zero-size typed slot and preserves the refcount, never freeing external
storage). Public refcount mutators are `add_ref`/`increase_ref_count` and
`release_ref`/`decrease_ref_count`; public accessors are `get_ref_count()`,
`get_p()`, `get_p_acc()`, `get_size()`, `get_mem_type()`, `get_alignment()`,
`data_size()`, `is_owned()`, `is_external()`, `is_empty()`, `set_zero()`,
`copy_from()`, `sync_to_acc()`, `sync_to_cpu()` and `check_sync_range()`.
`is_owned()` is `ref_count > 0 and not is_external_memory`, `is_external()` is
`ref_count > 0 and is_external_memory`, and `is_empty()` is `ref_count == 0`.
On last release an owned slot frees raw storage (both sides for CUDA/HIP Both)
with `Memory::alignment`; an external slot clears the record without freeing;
`p`/`p_acc`/`size` clear and `alignment` resets to 1. Alignment remains owned
by each record. `alloc_mem`/`free_mem` are called only by `Memory` (and tests).
`view_count` is shared by every `MemoryView` handle of the slot, independent of
`ref_count`, moved/swapped with the record, reset on moved-from/unused slots,
preserved by `clear_storage` only when zero, and guarded on release/bank-slot
reuse. `Memory::set_mem_type` is a private storage-only friend of `MemoryView`
(no bank index/map propagation); external memory is rejected with `qerr`
(including same-type and zero-size calls), shared owned slots are allowed with
the refcount preserved, zero-size or `is_same_mem_type` slots just relabel, and
a changed layout allocates/copies a temporary `Memory` and swaps; a positive
`view_count` throws the tagged `BufferError` above.

`vectorGeneric<M>` has `MemoryView memory_view; Long n = 0;` and
`boxGeneric<M>` has `MemoryView memory_view;` only (CPU-only 24/16 bytes,
CUDA/HIP 32/24 bytes); neither embeds `Memory` or has direct
`memory_index`/`mem_type` fields. `get_memory_index()` returns
`memory_view.memory_index`; host-only `get_mem_type()` reads the slot through
the public `MemoryView`. Copy construction and box-handle copies
share/register; moves transfer and leave the source empty; deep copy
assignment and `std::vector` assignment require an empty or sole-owned
destination. `clear()`/`init()`/`resize(0)` and `set_mem_type()` preserve
types through bank-backed zero-size typed-empty slots. `set_mem_type` accepts
shared owned slots in place and rejects external slots; there is no detach
path. For plain elements, `vectorGeneric::set_mem_type` calls
`MemoryView::set_mem_type`; for non-plain elements it calls
`relocate_non_plain_elements(target)`: copy-construct the old elements into a
temporary CPU-owned `MemoryView`, destroy the old elements, change the shared
slot through `MemoryView::set_mem_type` (the sole bank entry),
placement-copy-construct the target elements in the new storage, and destroy
the temporary; a copy/construction failure cleans up the temporary and restores
the old type/data in the same slot (refcount/index preserved), while a failure
during the restore path calls `std::terminate`. Non-plain `vectorGeneric`
storage is placement-constructed/destroyed. Non-plain containers are
`Cpu`-only: only `Cpu`, `Comm` and legacy `Uvm` targets are allowed;
`Acc`/`CommAcc`/`Both` throw a tagged
`"ValueError: vector: non-plain element type is Cpu-only; MemType '<name>' is
not supported"` (the `box:` analogue for `boxGeneric`). The old
`Acc`/`CommAcc` -> managed-`Uvm` fallback is removed, and `Both` eligibility is
`is_plain_vector_element` (trivially copyable + trivially destructible).
`boxGeneric` has no element-lifetime support for non-plain `M`: it performs raw
`copy_mem`/storage operations without construction or destruction, so non-plain
box use is unsupported and not lifetime-safe; use `vectorGeneric` for non-plain
elements. All `set_view*` methods are removed; cheap byte-cast sharing is
`qlat::vector_share_cast` (used by `as_type` and selected-field projections),
and `qswap`/`qswap_cast` swap `MemoryView`/`n`.

The host bank is the single out-of-line `std::vector<Memory>&`; empty indices
are reused LIFO; `memory_bank_sync()` is wait-only,
`memory_bank_refresh_views(index)` recomputes and propagates `p`/`p_acc`, and
`memory_bank_clear_owned_storage(index, target)` (sole-owned only) calls
`Memory::clear_storage(target)`: owned storage is released, external storage is
never freed, and the zero-size typed slot/refcount/map entry are retained.

The
DSO-local index map is `MemoryViewMap = std::map<Long,
std::set<MemoryView*>>`, exposed read-only by `get_memory_view_map()`
(host-only); a live owned or external slot with count N has exactly N
registered live host views; empty slots and index -1 are absent; device copies
are not registered. Strict access: host uses `p`, device uses
`get_p_acc()`/`p_acc`; a missing required pointer gives a tagged host error or
device assert with no fallback and no `MemType`/Both probe; Cpu/Comm have host
only, Acc/CommAcc have Acc only in CUDA/HIP (CPU-only `get_p_acc()` is NULL),
Uvm has both in CUDA (host only in CPU-only), Both has host+Acc in CUDA (host
only in CPU-only); typed empty/default direct data access errors, while
zero-element `get_data*` returns an empty `Vector`. All `MemoryAcc`,
`get_memory_bank_acc*`, `memory_bank_acc*`, per-TU symbol/helper,
`get_memory_acc` and `qacc_memory_*` mirror APIs are removed; the old
mirror/two-TU test files are removed; `qacc_forNB` launches directly,
`qacc_for` keeps `qacc_barrier`, and no RDC is required. `qacc_forNB` is
asynchronous: callers must not mutate/free captured slots until synchronized;
last release/`set_mem_type` wait, other mutations need caller sync. User
`MemType::Uvm` storage and `qacc_MallocManaged` are unchanged and unrelated to
the removed bank mirror. `Field` assignment uses
`get_copy_exec_mem_type`/`sync_after_write`; `set_field_from_pointer` has no
`is_copy` and shares an existing bank slot found by
`memory_view_find_bank_slot` (prefers owned; metadata mismatch or absent
pointer errors), rejects Both and installs fresh geometry. `FieldG`/`SelectedFieldG` Base `field` uses `adopt_owned` for the owned
`field_gpu` path: it allocates fresh owned `MemoryView` storage with
`adopt_owned(size, target, alignof(M))`, sets the base `field.n`, copies the
legacy `field_gpu` data into it (after `MemoryView::sync_bank()` and
`copy_mem`) and releases the legacy `vector_gpu` buffer through its original
path; `field_gpu` then aliases the base storage (`is_copy=true`). Raw-pointer/
`vector_gpu` overloads and `set_field(FieldT<M>&, M*, ...)` alias external
storage with `adopt_external` and preserve in-place writeback; external aliases
do not keep the source allocation alive, and `clear_copy` releases the base
record and clears the external handle without freeing the external buffer.
`FieldG::set_ghost_field`/`SelectedFieldG::set_ghost_field` copy path
(`copy_data`) uses `data_acc()` under `QLAT_USE_ACC` and `data()` in CPU-only
builds (where `data_acc()` would error because there is no `p_acc` member).

No bank, map or `MemoryView` internals are exposed to Cython; Cython code uses
`data()`/`size()`/`get_memory_index()` and never `.memory`. A source-wide
audit of 83 `.pyx`/`.pxd` files (no `.pyx.in`/`.pxd.in` templates) finds zero `p_acc`,
`memory_bank_alignment`, `memory_bank_`, `memory_index`, `MemoryView` or
`cppclass Memory`; the qlat-utils guard checks all six tokens in its package,
and the qlat guard checks `p_acc`. The public layouts remain `MemoryView`
16/24, `vector` 24/32, `box` 16/24 and measured `FieldT`/`SelectedFieldT`/
`FieldSelection` 56/64/168 CPU-only and 72/80/216 CUDA/HIP (previous Memory ownership pass; the current generic `Field`/`SelectedField`/`SelectedPoints` handles are separate type-erased classes). `test_memtype_both.cpp`
includes `memory.h` before `vector.h` and asserts the public layouts,
external-adoption/bank-sharing lifecycle and
strict-access/Both/qacc/alloc-alignment/low-level API contract (including
`get_alignment(MemType::Both)` throws and non-Both alignments are positive), not
`Memory` layout; `test_memtype_both.py` now has eight tests (the six below
plus `test_constant_boxes_use_both_not_uvm` and
`test_cython_memtype_and_latdata_surface`; C++ contract, public-surface
token/inline-policy guard over installed `memory.h` + `memory-device.h`, the
API/static-state out-of-line guard, standalone `memory.h` compile probe,
`test_memory_device_header_self_contained`, expanded Cython/PXD guard), and
the public-surface guard requires
`adopt_external`/`is_slot_external`/`memory_view_find_bank_slot` and the removal
of the old view/bank names. With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). The memory-policy migration adds the `Memory.view_count`/`MemoryView` pin tokens and `BufferError` guard, `is_host_accessible`/`is_device_accessible`/`ensure_acc`/`ensure_cpu`/`get_device_ptr`/`stage_acc_copy`/`stage_cpu_copy`/`HostReadView`/`with_host_write` tokens, the non-plain `Cpu`-only `ValueError` texts (and absence of the old `Uvm` fallback), and the new C++ sections `test_view_count_lifecycle_and_guard`, `test_non_plain_device_rejection_and_both_trait`, `test_accessibility_and_staging_helpers` and `test_latdata_host_only_cpu_and_views`; the new `test_memtype_parser.py` has four tests for `parse_mem_type_name`/`mem_type_to_name`, and `test_lat_data.py` adds `test_view_count_backed_by_cpp_is_readonly`. The task-260 ABI break from inline-`Memory` handles
and earlier `MemoryAcc`/unconditional-`p_acc` layouts remains historical. Under
the task-262 API/static policy, installed headers declare stateful getters as
`API` declarations with out-of-line definitions and must not define `API
inline` or `API static` function bodies; the
`test_api_functions_with_static_state_are_out_of_line` guard enforces this for
installed qlat-utils headers (all 85 `API inline` removed; 8 CPS-only legacy
stripped). Deliberate blockers left inline are the QUDA-only headers, CPS-only
`cps-pio.h`/`cps-utils.h`, the broken `utils_mcg_reduction.h`,
qacc/device/template statics, macro-expanded `TIMER*`/`SYNC_NODE`/`Qcheck`, the
legacy/unbuilt `qlat-analysis.h`, `old/`, `qlat-grid`/`qlat-cps`, and
Cython/PXD.

There are no `_both` environment knobs or cache buckets: Both reuses the
Cpu/Acc alignment, chunk and cache settings (e.g. `q_alignment_cpu`/
`q_alignment_acc` and `q_mem_cache_max_size_acc`), mapped to the Cpu settings in
CPU-only builds. Storage and execution policy depend on `QLAT_USE_ACC`:
- In CUDA/HIP builds (`QLAT_USE_ACC` defined), Both is dual Cpu + Acc storage on
  owning `qlat::vector`/`box` (never `Uvm`): the internal `Memory` record holds
  the Cpu copy in `p` and the Acc copy in `p_acc`; `get_eff_mem_type(Both)` is
  `Acc`; `is_same_mem_type` matches Both only with Both; the internal
  alignment/chunk/cache/`MemCache` queries reject Both; `data_acc()`,
  `get_data_acc`/`get_data_acc_const` and `get_data_char_acc` return the Acc
  copy; `sync_to_acc`/`sync_to_cpu` copy; `set_zero` zeroes both copies.
- In CPU-only builds (`QLAT_USE_ACC` undefined), Both behaves as Cpu: one Cpu
  block in the internal `Memory` record's `p` field (no `p_acc` field at all),
  never `Uvm`; `get_eff_mem_type(Both)` is `Cpu`; `get_storage_mem_type` maps
  Both to Cpu; `is_same_mem_type` treats Both like Cpu (same as Cpu/Acc/Uvm,
  not Comm/CommAcc); `get_alignment` rejects Both in all builds
  (`qassert(mem_type != MemType::Both)`), with no Both forwarding; the
  out-of-line helpers `get_mem_chunk_size`, `get_mem_cache_max_size`,
  `get_mem_cache` and `MemCache::init` reject dual Both
  (`qassert(not is_both_dual_mem_type)`) while CPU-only Both maps to Cpu through
  `get_storage_mem_type`, and allocation/stats/cache accounting uses the Cpu
  slot; explicit acc accessors require `p_acc` (absent; `get_p_acc()` NULL) and
  error rather than aliasing the host view; whole/range sync validates its
  ranges then no-ops; assignment, `resize`/`resize_zero`, clear/copy,
  `qswap`/`qswap_cast`, `set_zero`, box paths and Both<->Cpu/Acc conversions
  treat Both as Cpu. In both modes low-level qacc alloc/free/copy/set/memset and
  internal `MemCache` add/del/gc still reject Both (container-only); the Both
  cache slot stays inert/skipped. `check_mem_type` reports the physical Cpu/Acc
  type (or Uvm for managed pointers; Cpu in CPU-only builds), never Both. The
  owning `vectorGeneric` carries `MemoryView memory_view` + `Long n` and
  `boxGeneric` only `MemoryView memory_view`; ownership is the plain non-negative
  bank `ref_count` plus `is_external_memory` (copy construction shares/registers,
  move transfers and empties the source); an empty Both container has `size ==
  0`, `p == NULL`, `p_acc == NULL` in CUDA/HIP and a typed empty slot when its
  type is remembered; CPU-only has no `p_acc` field. `set_mem_type`,
  copy/move/assignment, `resize`/`resize_zero`, `qswap`/`qswap_cast` support
  Both; raw `Vector`/`ConstVector`/`Handle`/`Array` views reject Both while
  cheap copies/`MemoryView` shares preserve the label. `data()`/`operator[]`/
  `get_data` stay context-selected (host -> Cpu, `QLAT_IN_ACC` -> Acc); the
  explicit surface is `data_acc()`, `get_data_acc`/`get_data_acc_const`,
  `get_data_char_acc`, and strict explicit-only `sync_to_acc`/`sync_to_cpu`
  (range forms on `vector`, whole forms on `box`; empty box sync is a no-op;
  there is no `copy_to_acc`/`copy_to_host` API). Sync is safe for every MemType:
  it returns for zero count, validates ranges, copies only for a CUDA/HIP dual
  Both, and is a no-op otherwise (no Both-requiring assert). Explicit acc
  accessors (`data_acc`, `get_data_acc*` and `get_data_char_acc`) require
  `p_acc` and error when it is absent/NULL (Cpu, Comm, CPU-only Both/Uvm, typed
  empty/default); there is no fallback to the host pointer. `Field`,
  `SelectedField`, `SelectedPoints`, `FieldSelection` and `PointsSelection`
  propagate Both (whole/range sync, with Field/SelectedField including the whole
  geo; FieldSelection is whole-object only); wrappers do not probe Both and sync
  unconditionally; in CPU-only builds explicit acc accessors error (`p_acc`
  absent; `get_p_acc()` NULL) and all whole/range syncs are range-validated
  no-ops, while CUDA/HIP selects the Acc copy and copies. `FieldG`/
  `SelectedFieldG` and `vector_gpu` remain single-sided and reject Both in both
  builds, as do `set_field` and representative `vector_utils` helpers;
  `vector_utils`/MPI/QUDAs and `vector_to_acc` are not migrated.

No HIP toolchain was available; the default, CUDA and cudasupport variants were
built and tested for task-236, after the task-239 `memory.h` header split
(`vector.cpp` includes `qacc-func.h` for `qacc_ErrCheck` in CUDA builds), after
the task-242 `Memory` refactor, for task-245 Geometry copy-on-write, for
task-250 `Memory.size`/`vector.n`, for task-253 memory bank/refcount/CUDA
`memory_bank_acc`, for task-257 Acc-memory `memory_bank_acc` (no UVM mirror),
for task-260 `MemoryView`/index map (removing `MemoryAcc` and the mirror), for
task-262 conditional `MemoryView::p_acc`/CPU-only layouts and the FieldG
fallback, for the task-262 public-surface simplification, the task-262 memory.h
inline-policy follow-up, the task-262 memory-device header split and the
task-262 external-memory/remaining view-API cleanup. Clang was not run;
cudasupport was built and its selected checks passed.

Known residual limitations and caveats (memory-policy migration): the legacy host-oriented `qlat/qlat/include/qlat/vector_utils/` helpers are excluded from the `Uvm`-selection removal, keep explicit internal `Uvm` staging, are not migrated to `Both`, and representative helpers reject `Both`; raw host-pointer extraction in `vector_utils`, MPI and QUDAs paths remains follow-up, and no HIP toolchain was available. External non-owned payloads (`MemoryView::adopt_external`, `set_field_from_pointer`, `FieldG` raw-pointer aliases, `set_ghost_field_pointer`) are non-owning aliases that do not keep the source allocation alive; `Memory::set_mem_type` refuses external memory (`RuntimeError: ... external memory cannot change memory type`, including same-type calls), so compute/helpers needing another memory type raise rather than stage a copy. Pre-existing latent bug in `qlat/qlat/include/qlat/qed.h` line 149: `set_stochastic_qed_field_mass` calls `set_mom_stochastic_qed_field_mass(f, geo, mass, rs)` without the required `multiplicity` argument (definition at lines 109-112 takes `f, geo, multiplicity, mass, rs`); the template is uninstantiated and untouched by the migration. The pre-existing `qlat/qlat_gpt.py` copy-plan cache (`mk_qlat_gpt_copy_plan`, lines 79-129) creates a temporary `Field f_qlat` and `buf = memoryview(f_qlat)` and stores the plan in the process-wide `cache_qlat_gpt_copy_plan` (line 120); the cached plan keeps that temporary field/buffer host-view pin alive for the cache lifetime (untouched by the migration). The full `--group tests` gate was run default-only for build 7; cudasupport was verified by its build, direct suites and 20 example runs, and five pre-existing lint items remain (listed under current evidence).

Current evidence is the final memory-policy build 7 (2026-12-24, run dir `tmp/integration/runs/20261224-190906`, HEAD `d29cc57434d2f1adc9d77ed660b806efbe89ba95`, source fingerprint `9d3f28cffcee6c0ef9798e978a7f472e1f144141df1fd8928da202cdb825b445`): the default and cudasupport Nix builds pass (exit 0, 351.5 s / 697.7 s), producing `/nix/store/7szx2b6n2kp6jrmlm7ygvhlbyaclzd3n-qlat-jhub-env` and `/nix/store/vcwawx12wh83c1lwgx1k108j0g5n5g24-qlat-jhub-env-cudasupport`; the qlat-utils Nix install check is a cached derivation reporting **709 passed, 3357 subtests** (`tmp/integration/runs/20261224-160643/build-*.log`, unchanged since that build), the qlat Nix install check reports **278 passed, 1071 subtests** in both environments (21.26 s default, 38.49 s cudasupport, 0 skipped), and the direct suites report qlat-utils **709 passed, 3368 subtests** (11.49 s / 38.24 s), qlat **278 passed, 1071 subtests** (24.69 s / 46.81 s), qlat-ref **444 passed, 423 subtests** (40.76 s / 41.15 s) and repo-tests **7 passed, 2 subtests** (9.87 s / 10.85 s), all with 0 skipped/0 xfailed. All 40 example runs pass (20 per environment: 18 examples-py including `cqlat-vec-props`, plus `smear-tests` and `fft-shuffle-tests` in C++; cudasupport `cqlat-vec-props` PASS 3.907 s), and no reference `.log`/`.log.json` was regenerated. The full `--group tests` gate was run for the default environment only (exit 0, 19:30:53 -> 19:35:06, 252.2 s, 11 builds covering examples-py, examples-py-gpt, examples-cpp, examples-cpp-grid, examples-py-cps, repo-tests and qlat-tests; evidence `tmp/integration/gate-tests-build7.log`); cudasupport was verified by its build, direct suites and 20 example runs rather than a full gate. `lint.py --check` flags only five pre-existing lint items (`examples-py-gpt/gpt-qlat-data-gen-demo.py` full-file diff; `qlat/qlat/include/qlat/selected-field.h`, `qlat/qlat/include/qlat/selected-points.h`, `qlat/qlat/lib/qed.cpp`, `qlat/qlat/lib/selected-points.cpp`); all other changed files are clean and `git diff --check` is clean. The tree has 146 changed non-tmp paths (including `AGENTS.md`, 16 `docs/` paths, 15 test files and 16 example paths; 5 untracked non-tmp test files).

Previous evidence for the CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both, `IsBasicFieldType<uint8_t>` removal and template-Cython removal pass was the template-Cython removal build: the final default build (`tmp/task-cython-template-default2.log`, exit 0, 11 builds, result `/nix/store/ckc8jci4j42yjmkg63i20qnmfa0nry96-qlat-jhub-env`) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.57 s; qlat-utils **693 passed, 3078 subtests** in 9.52 s from `tmp/task-cython-template-default1.log` (source/tests unchanged since; default2 reuses the qlat-utils store result). The template-Cython machinery is removed: `qlat/qlat/tempita.py` and `qlat-utils/qlat_utils/tempita.py` are deleted; the former `c.py` template is removed and `qlat/qlat/c.py` is now a plain checked-in loader installed directly by `qlat/qlat/meson.build` in `py_files` (no `custom_target`); there are no `.pyx.in`/`.pxd.in` templates or Tempita references left, and all Cython sources are plain `.pyx`/`.pxd`. The plain `c.py` keeps a load-bearing import order (`.mpi` before `.field_base`; `field_base -> mpi_utils -> mpi -> mpi_utils`) with `# ruff: noqa: I001`: Ruff sorting broke `pythonImportsCheck` in the intermediate build (`tmp/task-cython-template-default1.log`: `ImportError: cannot import name glb_sum`), while the final build's `pythonImportsCheck = ["qlat"]` verifies the import. Tests/guards are updated for plain `.pyx`/`.pxd` suffixes and the `lib/libqlat.so`/`lib/libqlat.dylib` built-tree marker (`_path_guard.py`, `test_path_guard.py`, `__init__.py`, `test_lat_data.py`, `test_memtype_both_contract.py`, qlat-utils `test_memtype_both.py`); `test_lat_data_compat.py` drops the `.pyx.in`/`.pxd.in` absence loop, `test_packaging.py` drops the tempita `BUILD_ONLY_MODULES` exclusion/test, and `examples-py/cqlat-fields.py` points at `c.py`. qlat-utils test count drops from 694 tests/3083 subtests to **693 tests/3078 subtests** (one tempita-only packaging test and template-only subtests removed); qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new tests/examples). Source-state final lint and diff checks are clean (`tmp/task-cython-template-lint-final.log`: `No changes needed.`; `tmp/task-cython-template-diffcheck-final.log`); no CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. The final default build's docs derivation ran before this docs-only template-reference update; the updated pages are docs-only changes. Test details: qlat-utils remains **22 modules, 693 tests / 3078 subtests** (existing `TestExtendedDataTypeClass` 2 tests, the DataView/DataType/LatData static guards, and the uint8_t raw-byte field-trait guard remain) and qlat remains **197 tests** (8 modules: `test_ref_parity.py` 46 including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`, `TestCoordinateContainers` 4, `TestGenericFieldCythonGuards` 2, `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py` 11, and `TestGlbSumLatData.test_glb_sum_method_preserves_source`); the C++ `examples-cpp/lat-data` probe still verifies shared copy construction and independent deep assignment. Previous evidence is historical: the `IsBasicFieldType<uint8_t>` removal / compressed-eigen Char build (`tmp/task-uint8-default5.log`, exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.58 s; qlat-utils cached from `tmp/task-uint8-default3.log` 694 passed/3083 subtests in 9.41 s; direct final-env `tmp/task-uint8-qlat-utils-final.log` 694 passed in 8.86 s; `CompressedEigenSystemData : FieldT<Char>`; probe `tmp/task-uint8-compressed-probe-run-final.log` CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`; the uint8_t trait/test-guard updates); the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `-cuda1.log`, `-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes, 2-rank `prop-smear`/`smear-api` passes and `TestSmearParity` pre/post-fix runs; the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with 2-rank `glb_sum`/`test_lat_data.py`/docs-lat_data passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14/38.02 s, qlat 193+2 skipped/584 in 7.75/22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (`tmp/build-current10.log`:
qlat-utils 694/3083 in 9.81 s, qlat 192 passed, 2 skipped, 584 subtests in
7.72 s) and build20 evidence (`tmp/field-generic-build20.log`: qlat-utils
694/3083 in 9.14 s, qlat 188+2 skipped/572 in 6.97 s; docs derivation failed on
stale concrete-class autosummary) are historical.

For the previous task-262 Memory ownership refactor and non-plain vector fix, the default, CUDA
and cudasupport Nix builds/install checks exit 0 (12/12/8 derivations in
4m18s/10m2s/10m4s; logs `tmp/memown-*-build*.log`). The qlat-utils Nix install
checks report **692 passed, 3061 subtests** (8.87 s default, 38.85 s CUDA,
38.99 s cudasupport) and the qlat Nix install checks report **184 passed, 2
skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport), the
two skips being the sibling-tree static guards absent from a qlat-only source
build. The direct one-rank suites report qlat-utils **692 passed** (11.92 s
default, 33.85 s CUDA, 33.79 s cudasupport; no subtest count in that direct
environment) and qlat **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s
cudasupport). The C++ `dist-io` and `selected-field` examples pass in default,
CUDA and cudasupport (exit 0; `tmp/memown-examples-*`). The full two-rank suite
was not rerun; the last default two-rank check ran `tests/test_mpi.py` only and
reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was
not rerun for this refactor (**gate held**); `lint.py --check` and
`git diff --check` were not rerun for this docs-only pass. The previous
task-262 external-memory and remaining view-API cleanup default, CUDA and
cudasupport installs exit 0; its qlat-utils Nix checks reported **692 passed,
3061 subtests** (8.92/36.62/36.53 s), its qlat Nix checks **184 passed, 2
skipped, 564 subtests** (7.16/21.99/21.94 s), its direct qlat-utils suite
**692 passed, 3073 subtests** (8.71/8.57/8.57 s), its direct qlat suite **186
passed, 564 subtests** (7.84/7.87/7.88 s), and its gate **400.9 s** (all 14
builds).

The previous task-262
API/static-audit and MemoryView/view/geometry cleanup Nix checks reported
qlat-utils **692 passed, 3061 subtests** (8.86 s default, 37.35 s CUDA, 37.38 s
cudasupport) and qlat **183 passed, 2 skipped, 564 subtests** (7.13 s default,
21.90 s CUDA, 22.00 s cudasupport); its direct one-rank suites reported
qlat-utils **692 passed** (9.60/34.38/34.19 s; no subtest count in that direct
environment) and qlat **185 passed** (7.88/20.19/20.75 s), and its gate finished
in **404.3 s** (all 14 builds). The earlier task-262 memory-device Nix checks
were qlat-utils 691/3061 (8.89/38.34/37.13 s) and qlat 182+2 skipped/564
(7.07/21.76/21.80 s), its direct suites qlat-utils 691/3073
(9.29/34.58/35.65 s) and qlat 184/564 (7.79/20.57/22.70 s), its earlier
two-rank run 184 passed, 566 subtests per rank (13.31/13.14 s default,
23.89/23.91 s CUDA), and its gate 399.5 s (all 14 builds). Historical task-262
memory.h inline-policy evidence was qlat-utils 690/3050 (7.78/31.33/31.43 s),
qlat 182+2 skipped/564 (7.12/22.67/22.77 s), direct not rerun (earlier
public-surface direct 690/7.36 s and 184/7.74 s; no subtest count in that
direct environment), selected `selected-shuffle --cuda` and C++ `selected-field
--cudasupport`, group gate 254.3 s (all 10 builds). Earlier task-262
public-surface evidence was qlat-utils 690/3050 (7.71/31.51/31.43 s), qlat
182+2 skipped/564 (7.14/22.33/22.39 s), direct 690/7.36 s and 184/7.74 s,
selected `gpt-qlat-auto-simple --cudasupport`, group gate 250.8 s. Earlier
task-262 follow-up evidence was qlat-utils 688/3039 (7.79/35.15 s), qlat
182+2 skipped/564 (7.69/22.88 s), direct qlat-utils 688/3051 (10.09/29.62 s)
and qlat 184/564 (8.07/23.12 s), gate 409.1 s. Task-253 Nix was qlat-utils
687/3039 (7.96/31.19 s), qlat 181+2 skipped/564 (7.59/25.62 s), gate 282.3 s;
task-250 Nix 11.18/37.50 s and 8.63/23.05 s; task-245 direct 687/3051
(7.24/26.26 s) and 183/564 (8.00/22.02 s); task-242 default 7.39 s and its
two-rank 174 per rank remain historical. Gate history is 400.9 s for the
external-memory and remaining view-API cleanup, 404.3 s for the previous
API/static audit and MemoryView/view/geometry cleanup, 399.5 s for the earlier
memory-device update, 254.3 s for the inline-policy update, 409.1 s for the
earlier task-262 follow-up, 436.4 s for task-260 (14/14 builds), 350.3 s for
task-257, 282.3 s for task-253, 305.0 s for task-242, 422.0 s for task-245 (13
derivations), 255.2 s for task-250 and 250.8 s for the task-262 public-surface
update. The qlat-utils `test_memtype_both.py` had six tests in that
pre-migration build (now eight: the six below plus
`test_constant_boxes_use_both_not_uvm` and
`test_cython_memtype_and_latdata_surface`; the memory-policy migration also
adds the `test_view_count_lifecycle_and_guard`,
`test_non_plain_device_rejection_and_both_trait`,
`test_accessibility_and_staging_helpers` and
`test_latdata_host_only_cpu_and_views` C++ sections, the
`test_memtype_parser.py` module (4 tests) and
`test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`): the C++
public-API contract (`test_memtype_both.cpp`: `MemoryView`/vector/box layouts
and lifecycle, external adoption/bank-slot sharing, typed-empty, strict access,
get_data, Both, sync/mutations, qacc closures, alloc alignment and low-level
API; `get_alignment(MemType::Both)` throws and non-Both alignments are positive;
no `Memory` layout), the public-surface token/inline-policy guard over installed
`memory.h` and installed internal `memory-device.h` (no inline function
definitions or `API inline`; `API` declarations for every moved function;
`memory.h`'s include of `memory-device.h`; declarations in `memory.h` versus
out-of-class `qacc` definitions and `#ifdef QLAT_IN_ACC` special members in
`memory-device.h`; the allowlisted `qacc` markers declared in `memory.h` and
defined in `memory-device.h`; `adopt_external`/`is_slot_external`/
`memory_view_find_bank_slot` required and `is_view`/`set_view`/
`adopt_borrowed`/`is_slot_borrowed` rejected), the standalone `memory.h` compile
probe, `test_memory_device_header_self_contained`, the expanded Cython/PXD
guard, and the `test_api_functions_with_static_state_are_out_of_line` guard
(installed qlat-utils headers forbid `API inline` and `API static` function
bodies, require `API` on `get_all_caches`, and map the moved static-state
getters to out-of-line definitions with no inline definitions). With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). qlat
`test_memtype_both_contract.py` now has six tests: the no-Both-probe/sync-helper
guard, the wrapper/FieldG/`vector_gpu` rejection guards, the Cython/PXD `p_acc`
guard, and the API/static-state out-of-line guard (installed qlat headers forbid
`API inline` and `API static` function bodies, require `API` declarations for
the moved state/cache getters, and assert `expand_tags`/`get_io_vec_cache` have
no inline definitions in a `.cpp`). for the previous Memory ownership pass, qlat counted **186** (Nix 184+2
skipped/564). `test_geometry_cow.cpp` reads `h.memory_view.p` and adds the
FieldG owned/external alias, in-place writeback and `set_field_from_pointer`
external-sharing checks; `test_geometry_cow.py` has 11 tests including
`test_no_field_selected_view_apis` and
`test_copy_without_data_allocates_fresh_metadata_preserving_objects`. The public layouts are CPU `MemoryView` 16,
`vector<int>` 24, `box<int>` 16, `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and
`FieldSelection` 168; CUDA `MemoryView` 24, `vector<int>` 32, `box<int>` 24,
`FieldT<Char>` 72, `SelectedFieldT<Char>` 80 and `FieldSelection` 216. The
internal `Memory` record grew by the public `Long view_count` (previously 40
bytes CPU-only and 48 bytes CUDA/HIP; 48/56 measured in build 7 with
`alignof(Memory) == 8`) with `bool is_external_memory` and
`Long view_count` following `Int alignment` and the private `ref_count` at the
end; it is not part of the installed surface.

The task-236 CPU-only/CUDA wrapper smokes remain recorded and were not rerun
through task-262; there is no committed qlat runtime wrapper test for CPU-only
Both. The memory bank/index-map statics are process-lived (single host thread),
the bank never shrinks, and raw custom kernels/streams outside
`qacc_for`/`qacc_forNB` must respect the host-closure/device-raw model and
synchronize before mutating or freeing captured slots. The historical task-243
two-rank run before the geometry tests reported 174 passed per rank.
  The historical task-243 two-rank run before the geometry tests reported 174
  passed per rank.
- `LatData::view()` / `view() const` returns a `DataView`
  (`qlat-utils/qlat_utils/include/qlat-utils/data-view.h`, a separate public
  header; `lat-data.h` only forward-declares `DataView`, so include
  `data-view.h` when using `view()` or its fields): `DataView` is a
  `struct API DataView` with **eight** public fields `DataType dtype`,
  `const void* data`, `void* data_mut`,
  `std::size_t element_count`, `std::size_t itemsize`,
  `std::vector<Long> shape`, `std::vector<Long> strides` and
  `std::string format`. It is a non-template, runtime-typed, non-owning view
  with no `LatInfo`, names or ownership. There are no accessors and no mutators
  or arithmetic kernels: read the fields directly; `shape` is the full Python
  buffer shape (logical shape followed by the dtype component shape), `strides`
  in bytes, `itemsize` the leaf size and `format` the leaf struct format
  (`Zd`/`Zf`/`d`/`f`/`q`/`i`/`b`) derived from the extended `DataType` helpers;
  a shape-`()` scalar dtype has empty `shape`/`strides` and
  `element_count == 1`. `Char` is an explicit leaf layout (format `b`, empty
  component shape), and matrix/vector/Coordinate dtypes carry their component
  shapes (`(3,3)`, `(12,)`, `(4,)`, ...). `DataView` accepts every valid
  non-`None` `DataType` (`is_valid_dtype`), not only the seven LatData dtypes.
- **Host-accessible memory:** `check_dataview_mem_type(mem_type)` accepts
  host-accessible `MemType::Cpu`, `MemType::Both` (its CPU side) and
  `MemType::Uvm`; `Acc`, `CommAcc`, `Comm` and every other memory type throw a
  tagged `std::invalid_argument` with
  `"ValueError: DataView: memory type must be Cpu, Both or Uvm; got ..."`,
  mapped to Python `ValueError`. `LatData::view()`, typed
  `FieldT`/`SelectedFieldT`/`SelectedPointsT::view()`, generic
  `Field`/`SelectedField`/`SelectedPoints::view()`, selection
  `FieldSelection::view()`/`PointsSelection::view()`, and the Python buffer
  protocol all call this shared check. C++ `DataView` itself carries no
  lifetime guard; the owning `LatData`/field must outlive the view, while the
  Python buffer protocol pins the C++ `Memory` slot (`view_count`) and rejects
  structural mutation or re-init while a view is live. `LatData` is host-only
  `Cpu` and has no memory-type setter/getter. The typed/generic field payloads
  follow `get_default_mem_type()`, which now defaults to `Cpu` in all builds
  (`q_default_mem_type` overridable with `cpu`/`acc`/`uvm`/`comm`/`comm_acc`,
  rejecting `both`; an explicit `Uvm`/`Both` label is preserved).
- `data` is the const pointer and `data_mut` is the const-only marker: it is
  null for `LatData::view() const` and for a default-constructed view, and
  non-null for a mutable view. The default constructor has
  `dtype == DataType.ComplexD`, both pointers null, `element_count == 0`,
  `itemsize == 0`, empty `shape`/`strides` and empty `format`. The validating constructors
  `DataView(const void* data, DataType dtype, const std::vector<Long>& shape)`
  and `DataView(void* data, DataType dtype, const std::vector<Long>& shape)`
  derive `itemsize`, `element_count` and `strides` and validate the
  dtype/shape limits, throwing `std::invalid_argument` for an invalid dtype,
  `shape.size() > 32`, a negative or oversized dimension (greater than
  `2^31 - 1`), or shape-product overflow; a legal huge-empty shape is
  accepted. A null data pointer is allowed; pass a typed pointer when the raw
  pointer is null because untyped `nullptr` is ambiguous between the two
  pointer constructors.
- Direct writes to the public fields bypass validation; treat the fields as
  read-only after construction. `LatData::view()` of empty data has null data
  pointers and retains the zero dimension, while a direct-constructed empty
  view retains the pointer supplied to its constructor and keeps non-negative
  strides. The owner `LatData` must outlive the view and must not be
  structurally replaced while it is in use; C++ has no lifetime guard (the
  Python buffer protocol keeps its own view guard, so the Python path is
  unaffected).
- **Raw-byte `get_data`/`get_data_const`:** `Vector<Char> get_data(const
  DataView& view)` and `ConstVector<Char> get_data_const(const DataView&
  view)` are declared in
  `qlat-utils/qlat_utils/include/qlat-utils/utils.h` (which includes
  `data-view.h`) and defined out-of-line in
  `qlat-utils/qlat_utils/lib/utils.cpp` next to the `std::string` overloads.
  They are found through `utils.h` or headers that include it. They return
  flat non-owning `Vector<Char>`/`ConstVector<Char>` views over the raw bytes,
  mirroring the `std::string` overloads. They are non-template raw-byte
  overloads (no element-type parameter) with no Cython/Python API, and are
  free functions, not `DataView` member accessors. They read the const
  `view.data` pointer (`data_mut` remains directly available on the public
  field). They validate the `DataType`; `element_count == 0` returns an empty
  view after dtype validation; for non-empty views they validate `itemsize`,
  require a non-null `data` pointer, and reject a byte count that does not fit
  `Long`. Invalid metadata throws untagged `std::invalid_argument`
  (`get_data(DataView)`/`get_data_const(DataView)` messages), consistent with
  the `DataView` constructors; these C++-only helpers are intentionally
  untagged.
- The handle exposes `set_info_in_place(const LatInfo&)` for in-place logical
  metadata replacement. The canonical element-byte codec is now private
  (`qlat::detail::encode_payload`/`decode_payload`): its declarations live
  only in the non-installed `lib/lat-data-internal.h`, its definitions in
  `lib/lat-data-any.cpp`, and it is used by `.lat`/MPI and C++ `cast` (not
  pickle). `is_valid_dtype`,
  `dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name` and
  `can_cast` are the `DataType` helpers (declared in `data-type.h`, namespace
  `qlat`); `dtype_name` emits member names, `dtype_from_name` accepts
  member names only and returns `DataType` (`None` for unknown names), and
  `dtype_name(DataType::None)` rejects with a tagged `ValueError`.

The C++ struct style and member-order rules (including the dependency/ABI
exceptions) are recorded in `AGENTS.md`; the API migration mapping is in the
[migration guide](../contents/latdata-migration.md).

### Accepted `dtype=` inputs

`dtype=` accepts:

- a `DataType` singleton: `DataType.ComplexD`, `DataType.RealD`,
  `DataType.ComplexF`, `DataType.RealF`, `DataType.Long` or `DataType.Int`;
- where the argument is optional, `None` — the existing default/adopt or
  convert semantics in the placement table below are unchanged.

To convert an external value, use `DataType.from_str(value)` for a
`DataType` member-name string or `DataType.from_numpy(value)` for a NumPy
dtype-like value (see [`DataType` Class](#datatype-class)).

Rejected inputs:

- any `str` (canonical NumPy names such as `"complex128"`, member names such
  as `"ComplexD"`, and old aliases) raises `TypeError`;
- any `np.dtype` object, NumPy scalar class, Python numeric type and removed
  legacy element-descriptor object raises `TypeError` — these are not
  `DataType` values; use
  `DataType.from_numpy` if a NumPy bridge is intended;
- other wrong Python types (`int`, `list`, arrays, NumPy scalar instances) raise
  `TypeError`.

The collective `load`/`load_lat_data` path reports a local non-`DataType` error
as a collective `ValueError` on all ranks, preserving its existing error
taxonomy.

`.dtype` is a read-only `DataType` property; assignment raises `AttributeError`.
`ld.dtype is DataType.ComplexD` (or `==`), `ld.dtype.to_numpy() ==
np.dtype("complex128")`, and `np.asarray(ld).dtype == np.dtype("complex128")`
hold; `ld.dtype == "complex128"` and `ld.dtype == np.complex128` are `False`;
compare within one representation.

### `dtype=` placement

| Where | Rule |
|---|---|
| `LatData(dtype=...)`, `mk_lat_data(..., dtype=...)` | optional; `None` means `DataType.ComplexD` |
| `astype(dtype, ...)` | required; must be a `DataType` |
| `set_info`, `set_dim_sizes`, `from_numpy`, `from_list` | optional on a shape-`()` scalar initializer (establishes the dtype); on a non-scalar `dtype` must be omitted or equal the current dtype, otherwise `ValueError` |
| `load`, `load_node`, `load_str`, `load_lat_data` | optional; `None` adopts the `.lat` file dtype, explicit `DataType` converts under `same_kind` |
| `bcast`, `glb_sum*`, `@=`, `copy`, `set_dim_name`, `save*`, `to_numpy`, `to_list`, `is_match` | not accepted; they preserve or adopt a dtype |

`from_numpy`/`from_list` never infer dtype from the input array/list. To build
an object of a given dtype, construct or `set_info` with `dtype=` first, or use
`astype`.

---

(datatype-class)=
## `DataType` Class

`DataType` is the Python/Cython singleton selector for the qlat-wide 23-value
dtype vocabulary. It is defined in `qlat_utils/qlat_utils/types.pyx`, exported
from `qlat_utils.types`, `qlat_utils.c` and the `qlat_utils` top level, and
re-exported by `qlat` (`q.DataType`, `q.c.DataType`).

| Operation | Behaviour |
|---|---|
| `DataType.RealD`, `.RealF`, `.ComplexD`, `.ComplexF`, `.Long`, `.Int`, `.Char`, `.CoordinateD`, `.Coordinate`, `.ColorMatrix`, `.ColorMatrixF`, `.AdjointColorMatrix`, `.AdjointColorMatrixF`, `.WilsonMatrix`, `.WilsonMatrixF`, `.NonRelWilsonMatrix`, `.NonRelWilsonMatrixF`, `.IsospinMatrix`, `.IsospinMatrixF`, `.SpinMatrix`, `.SpinMatrixF`, `.WilsonVector`, `.WilsonVectorF` | the 23 singleton members (`None` is C++-only); identity, equality and hash are by member |
| `DataType.Int64t`, `.Int32t`, `.Int8t` | singleton aliases of `Long`, `Int`, `Char` |
| `DataType(...)` | direct construction raises `TypeError`; instances are not `int` values |
| `DataType.from_str(value)` | member-name strings (including the aliases and `"Char"`/`"Coordinate"`); non-`str` raises `TypeError`; unknown strings raise `ValueError` |
| `DataType.from_numpy(value)` | converts via canonical `np.dtype(value).name`; accepts the seven leaf NumPy names (`complex128`, `float64`, `complex64`, `float32`, `int64`, `int32`, `int8`) mapping `int8` to `Char`; `None`/invalid dtype raises `TypeError`; valid unsupported dtype raises `ValueError`; a `DataType` value is rejected with `TypeError` |
| `dt.to_str()`, `str(dt)` | canonical member name (aliases report `"Long"`/`"Int"`/`"Char"`; extended members report their own names) |
| `repr(dt)` | `DataType.<member>` |
| `dt.to_numpy()` | leaf native `np.dtype`: seven base scalar dtypes (including `Char` `int8`) plus matrix/vector `complex128`/`complex64` and `Coordinate`/`CoordinateD` |
| `dt.to_format()`, `dt.to_itemsize()`, `dt.to_shape()` | leaf buffer format, leaf item size and component shape (matrices `(3,3)` etc., vector `(12,)`, coordinates `(4,)`; `Char` shape `()`) |
| `copy.copy(dt)`, `copy.deepcopy(dt)`, pickle | preserve the singleton (`__reduce__` uses `DataType.from_str`) |
| `DataType.from_enum(enum)`, `dt.to_enum()` | Cython bridges to/from the C++ `qlat::DataType` enum; `data_type_from_enum`/`data_type_to_enum` are module-level helpers |

The module constants `DEFAULT_DTYPE` (`DataType.ComplexD`) and
`SUPPORTED_DTYPES` (the seven base singleton tuple) are the LatData contract:
`LatData.dtype` is one of the seven, and `LatData(dtype=...)` rejects every
extended tag with a tagged `ValueError`. Extended `DataType` values are used by
generic fields/selections, `DataView` and buffer metadata; `dtype_shape`/
`dtype_itemsize`/`dtype_format`/`dtype_byte_size` are the C++ helpers that
supply those shapes, leaf sizes, formats and per-element byte sizes and agree
with the Python `DataType` metadata (`Char` `b`, Coordinate/CoordinateD `(4,)`).
The C++ `is_lat_data_dtype` predicate remains true only for the seven base tags,
while `is_valid_dtype` accepts all 23.

On the C++ side, `qlat::DataType` is the enum in `data-type.h`
(`enum class DataType : std::uint32_t`; `None=0`; `RealD=1`, `RealF=2`,
`ComplexD=3`, `ComplexF=4`, `Long=5`, `Int=6`, `Char=7`; the remaining 16
members follow `QLAT_DATA_TYPE_TUPLE`, ending at `WilsonVectorF=23`). Python
exposes all 23 valid
members plus the three aliases (`None` is C++-only). Helpers
`is_valid_dtype(DataType)`, `dtype_is_complex(DataType)`,
`dtype_is_integer(DataType)`, `dtype_name(DataType)`,
`dtype_from_name(name)` (returns `DataType`, `None` for unknown names),
`dtype_itemsize`, `dtype_format`, `dtype_shape`, `dtype_byte_size`, `can_cast`
and `is_lat_data_dtype` live in namespace `qlat`; the old enum member names
(`Complex128`, `Float64`, `Complex64`, `Float32`, `Int32`, `Int64`) are removed.
`is_valid_dtype(DataType::None)` is false and `dtype_name(None)` rejects with a
tagged `ValueError`; `dtype_from_name` accepts member names and the three
integer aliases. Cython declarations can use `cqlat_utils.DataType` for the
enum and `DataType.from_enum`/`to_enum` for the Python singleton bridge.

---

## Shape Model

Every `LatData` object is shaped: it is exactly one of **scalar**, **empty**, or
**regular**.

| Category | Predicate | `shape` | Elements |
|---|---|---|---|
| scalar | `is_scalar() == True`, `ndim() == 0` | `()` | one |
| empty | `is_empty() == True` (at least one zero-size dimension) | tuple with a zero | zero |
| regular | neither of the above | all dims nonzero | product of dims |

- `shape` is a read-only property equal to `tuple(dim_sizes())`.
- There is **no** unshaped state, no `LatDataState`, and no `is_shaped()`
  method. Empty logical metadata is the shape-`()` scalar, never "unshaped".
- `LatData()` is the **shape-`()` scalar of `DataType.ComplexD`** with one zero
  logical element. This is the deliberate default change: the old bare
  `LatData()` was real `float64` storage. Use `LatData(dtype=DataType.RealD)`
  for real double.
- `mk_lat_data([])`, `set_info([])`, and `set_dim_sizes([])` produce the same
  shape-`()` scalar (with the object's / requested dtype).
- `copy(False)` returns the shape-`()` scalar zero object of the same dtype;
  `copy()`/`copy(True)` preserves dtype, shape, metadata and data.
- `@=` is a whole-object copy adopting the RHS dtype, shape, metadata and
  values; it does not convert.
- `repr(ld)` is `LatData(dtype=DataType.<member>, shape=...)`; `str(ld)` is the
  formatted table produced by `show()`.

---

## Construction and Initialisation

| Call | Behaviour |
|---|---|
| `LatData(*, dtype=None)` | shape-`()` scalar zero; default `DataType.ComplexD` |
| `mk_lat_data(info_list, *, dtype=None)` | shaped-zero factory; `info_list == []` gives the shape-`()` scalar |
| `ld.set_info(info_list, *, dtype=None)` | replace metadata and zero the data; `dtype=` only allowed on a shape-`()` scalar |
| `ld.set_dim_sizes(dim_sizes, *, dtype=None)` | resize (not zeroed; use `set_info` to zero); existing names/labels are kept for unchanged dims; `dtype=` only on a shape-`()` scalar |
| `ld.set_dim_name(dim, name, indices=None)` | metadata-only rename/label change; allowed while viewed |
| `ld.from_numpy(val, dim_names=None, *, dtype=None)` | fill from a `np.ndarray`; returns `self` |
| `ld.from_list(val, *, dtype=None)` | fill from a built-in `list`; returns `self` |
| `ld.astype(dtype, *, casting="same_kind")` | new object converted with NumPy `ndarray.astype` semantics; `dtype` must be a `DataType` |
| `ld.copy(is_copying_data=True)` | new object; `False` gives the scalar zero of the same dtype |

`info_list` entries are `[dim_name, dim_size]` or `[dim_name, dim_size,
dim_indices]`.

There is no `set_zero()` method. Zero an existing object through the writable
zero-copy view (`view = np.asarray(ld); view[...] = 0; del view`), or create a
new zero object with `LatData(dtype=...)` / `mk_lat_data(..., dtype=...)`.

### `from_numpy`

- `val` must be a `np.ndarray`; `dim_names` must be a list or `None`.
- On a shape-`()` scalar the object adopts `val.shape` (a 0-d array gives the
  scalar), with default names `i`, `j`, ... (at most 26 default names) or the
  supplied `dim_names`; `dtype=` (a `DataType`) may establish the target dtype.
- On a non-scalar the shape must equal `val.shape` (otherwise `ValueError`),
  `dim_names` (if supplied) must equal the current names, and `dtype=` (a
  `DataType`) must be omitted or equal the current dtype.
- Conversion to the object's dtype uses `same_kind` casting; complex→real and
  float→int are rejected with `TypeError`. The array's own dtype is never used
  to change the object's dtype.

### `from_list`

- `val` must be a built-in `list` (a tuple or `np.ndarray` raises `TypeError`).
- On a scalar, a non-empty list produces shape `(len(val),)` with dimension
  name `"i"`; an empty list produces the empty shape `(0,)`.
- On a non-scalar, `len(val)` must equal the current element count.
- Values are converted under `same_kind` to the object's dtype.

### `astype`

`astype` always returns a **new** object (even for the same dtype), copies
names/labels/sizes/shape, and uses NumPy `ndarray.astype` casting semantics.
With the default `casting="same_kind"`, complex→real and float→int are rejected
with `TypeError`; `casting="unsafe"` truncates/discards per NumPy. Unknown
casting strings raise `ValueError`. The supported casting modes are NumPy's
`"no"`, `"equiv"`, `"safe"`, `"same_kind"`, and `"unsafe"`.

---

## Dimension Metadata

### Query methods

| Method | Description |
|---|---|
| `ndim()` | number of logical dimensions (`len(info())`) |
| `shape` | `tuple(dim_sizes())`; `()` for the scalar |
| `dim_names()` | list of dimension names |
| `dim_sizes()` | list of dimension sizes |
| `dim_name(dim)` | name of dimension `dim` |
| `dim_size(dim)` | size of dimension `dim` |
| `dim_indices(dim, is_filling_default=False)` | stored labels for dimension `dim`; with `is_filling_default=True` fills the missing suffix with `"-1"`, `"-2"`, ... |
| `dim_idx(dim, idx)` | resolve a string label to an integer index |
| `info(dim=None)` | `[[name, size, labels], ...]`, or one `[name, size, labels]` entry when `dim` is given; `[]` for the scalar |
| `is_complex()` | `True` iff `dtype` is `DataType.ComplexD`/`DataType.ComplexF` |

`dim` is an integer in `[0, ndim())`; an out-of-range (or non-integer) `dim`
raises `IndexError` (`TypeError` for non-integers/bool). A scalar has no
dimensions, so every `dim` query on it raises `IndexError`. `dim_idx` requires
a `str` index (`TypeError` otherwise) and raises `KeyError` for a missing /
out-of-range label and `ValueError` for a malformed or ambiguous label.

`dim_idx(dim, idx)` resolution rules:

- unlabelled dimension: `idx` must be a whole-string integer (`"0"` ..
  `"size-1"`, or the default negative spelling `"-1"` .. `"-size"`); malformed
  text raises `ValueError`, out-of-range raises `KeyError`;
- fully labelled dimension (`len(labels) == size`): unique exact match wins;
  otherwise a unique substring match is accepted; duplicate exact labels or an
  ambiguous substring raises `ValueError`; no match raises `KeyError`;
- partially labelled dimension: unique exact match wins; otherwise only the
  default negative labels `-size` .. `-len(labels)-1` for the unlabelled suffix
  are accepted (`KeyError` if not); malformed text raises `ValueError`.

`dim_indices(dim, is_filling_default=False)` returns the stored labels only;
with `is_filling_default=True` the missing entries are filled with `"-1"`,
`"-2"`, ... . `set_dim_name(dim, name, indices=None)` requires a `str` name,
coerces label entries with `str`, preserves newlines/quotes/NUL in memory, and
clears the labels when `indices` is `None`; a label list longer than the
dimension raises `ValueError`. Duplicate labels are allowed in metadata;
`dim_idx` rejects only ambiguous lookups.

### Metadata and shape limits

The public API and the `.lat` parser/writer share one safe limit set;
exceeding any limit raises `ValueError`.

| Limit | Value |
|---|---|
| maximum dimensions | 32 |
| dimension-name length | 1024 UTF-8 bytes |
| label length | 1024 UTF-8 bytes |
| labels per dimension | 1,000,000 |
| total labels | 4,000,000 |
| dimension size | 2,147,483,647 (`2^31 - 1`) |
| `.lat` header size (through `END_HEADER\n`) | 64 MiB |

Element-count/payload products are checked for overflow; overflowing
intermediate products are rejected even when a zero dimension makes the final
count zero. Old `.lat` files outside these limits are rejected as a documented
compatibility limit (previous-release readers had fewer caps).

### `is_match`

`is_match(other)` returns `True` iff `other` is a `LatData` with the same
`dtype`, dimension names and dimension sizes. Labels are ignored. A differing
dtype gives `False` (it does not raise); a non-`LatData` argument raises
`TypeError`. Scalar matches only scalar, empty matches only empty with the same
dims.

---

## Public Metadata and `.lat` Encoding

Public metadata has **no reserved dimension names**: any dimension name and
label text is allowed in memory, including `re-im` and names starting with `~`.
`info()` and `info(dim)` return the logical names and labels; pickles store the
logical names.  There is no hidden metadata axis in `info()`, `shape`,
`ndim()`, the NumPy buffer, pickle data or MPI payloads: all of them are
logical.

Complexness is encoded **only at the `.lat` codec boundary**.  The
`.lat` file format represents a complex value by a trailing metadata dimension
named `re-im` with size 2 and labels `["re", "im"]` (see
[LatData `.lat` File I/O](#latdata-lat-file-io)); the codec adds that dimension
when writing and recognises it when reading, translating to/from the public
`DataType.ComplexF`/`DataType.ComplexD` dtype.  It never appears in the public
API or in-memory metadata.  In-memory storage is element-typed: complex data is
a `ComplexD`/`ComplexF` element array in `LatDataT<ComplexD>`/`LatDataT<ComplexF>`
containers (not a real container with a hidden axis or re/im-splitting logic).

The `.lat` format has **no** name escaping: it stores logical names
literally and appends the trailing `re-im` dimension for complex data.
Therefore saving raises `ValueError` for metadata the old format cannot
represent:

- any dimension name or label containing `"`, `\n`, or NUL;
- a non-complex object whose **last** public dimension is named `re-im`
  (previous-release readers would treat it as the file's complex dimension).
  For a complex object
  a last public `re-im` is safe because the codec appends its trailing `re-im`
  dimension after it.

Arbitrary metadata remains valid in memory; these are serialization limits
only.  The `.lat` format is read and written with its five file
element-kind headers (`RealD`/`ComplexD`, `RealF`/`ComplexF`, `Long`, `Int`,
`Char`); `Char` uses the additive `.latc` recommendation and header. A
previous-release qlat reader is type-specific (its RealD-family reader reads `DataType.RealD`/
`DataType.ComplexD` files, its RealF-family reader reads `DataType.RealF`/
`DataType.ComplexF`, its Long reader reads `DataType.Long`, its Int reader reads
`DataType.Int`; the previous `load_lat_data` defaulted to the RealD family).
The new generic loader auto-detects all five element-kind headers and maps them
to the seven base `DataType` values; previous-release type-specific readers can still
read new files whose metadata is old-representable.

---

## Data Access and Conversion

| Method | Description |
|---|---|
| `ld[idx]` | NumPy indexing on the zero-copy view; returns a NumPy scalar/array view |
| `ld[idx] = val` | writes through the buffer with NumPy assignment/casting |
| `np.asarray(ld)` | writable zero-copy `np.ndarray` view that pins the buffer (the replacement for the removed arithmetic and `set_zero` surface) |
| `to_numpy()` | owning `np.ndarray` copy with `dtype == ld.dtype.to_numpy()` and shape `ld.shape` |
| `from_numpy(val, dim_names=None, *, dtype=None)` | fill from an ndarray (see above) |
| `to_list()` | flat row-major Python list: `[]` empty, `[v]` scalar, element list otherwise |
| `from_list(val, *, dtype=None)` | fill from a flat Python list |
| `astype(dtype, *, casting="same_kind")` | new converted `LatData` |
| `copy(is_copying_data=True)` | new object; `False` returns the scalar zero |
| `is_complex()` | derived from dtype |

`to_numpy()` copies and does not pin the buffer; `np.asarray(ld)` is the
writable zero-copy view that pins it and is the supported replacement for
removed Python `LatData` arithmetic and `set_zero()` (see
[NumPy Buffer Protocol and Views](#numpy-buffer-protocol-and-views)).

---

## Norms, Display, and NumPy-View Arithmetic

Python `LatData` has **no arithmetic operators** (`+`, `-`, `*`, `*=`, `+=`,
`-=`, unary `-`/`+`) and **no `set_zero()`**. All seven base dtypes still expose
`qnorm()`, `show()`/`str(ld)` and the whole-object `@=`. Use the writable
zero-copy view returned by `np.asarray(ld)` for array arithmetic; `to_numpy()`
is an owning copy and must not be used for in-place operations:

| Operation | Replacement with the writable view |
|---|---|
| `ld.set_zero()` | `view = np.asarray(ld); view[...] = 0; del view` |
| `ld1 + ld2` / `ld1 - ld2` | `out = ld1.copy(); v = np.asarray(out); v += np.asarray(ld2)` (or `-=`); `del v` |
| `ld += other` / `ld -= other` | `v = np.asarray(ld); v += np.asarray(other)` (or `-=`); `del v` |
| `ld * scalar` / `ld *= scalar` | out-of-place: `out = ld.copy(); v = np.asarray(out); v *= scalar; del v`; in-place: `v = np.asarray(ld); v *= scalar; del v` |
| `-ld` | copy then `v[...] = -v` (not `v *= -1` when preserving complex signed-zero behavior); `del v` |
| `+ld` | removed; use `ld` or `ld.copy()` |
| `ld1 @= ld2` | unchanged whole-object copy (adopts RHS dtype/shape/metadata/values; `BufferError` if destination has a live view; RHS view is fine) |
| `ld.qnorm()` | approximate-only: always Python `float` for all seven base dtypes (double accumulator; former exact integer qnorm removed) |
| `show()`, `str(ld)` | unchanged formatted table text for all shapes and dtypes (integers in decimal) |

The view arithmetic is NumPy array arithmetic, not the removed typed
`LatData` operation:

- check `ld1.dtype == ld2.dtype` and `ld1.is_match(ld2)` explicitly when the
  operands must agree; there are no implicit dtype/metadata checks or
  `LatData` result objects;
- NumPy broadcasting, casting and dtype rules apply; a scalar factor keeps its
  NumPy rules rather than the removed `LatData` scalar-kind matrix; arithmetic
  results are `np.ndarray`/views, not `LatData`, and no metadata is propagated;
- integer overflow follows NumPy's array arithmetic, not the removed C++
  no-wrap policy; `glb_sum`/`glb_sum_in_place` retain the C++/MPI policy;
- keep a named view alive through the sequence of operations and release it
  (`del view`) before structural changes or a guarded collective;
- `__array_ufunc__ = None` remains, so applying a NumPy ufunc directly to a
  bare `LatData` object raises `TypeError`; convert with `np.asarray(ld)`
  first. `__array_priority__` and `__pos__` are removed.

`@=` is also available when no view is live on the destination. `qnorm()`,
`show()`, `astype()`, `copy()` and all metadata/file/collective methods remain
unchanged.

### Integer overflow policy

C++ `LatDataT<T>` free arithmetic and the free `LatData` collectives
`glb_sum`/`glb_sum_in_place` use ordinary C++/MPI `Int`/`Long` arithmetic
(there are no `DataView` arithmetic kernels); `Char` keeps the historical
bitwise-XOR `glb_sum` reduction (consistent with
[`qlat_mpi.md`](../qlat/qlat_mpi.md)).
The old `int32_wrap_*`/`int64_wrap_*` helpers and their Cython declarations are
removed, and overflow behavior is not pinned or wrapped. Signed integer
overflow is undefined behavior in C++ (and MPI integer reduction overflow is
not guaranteed to wrap), so do not rely on wraparound results. Python
`LatData` arithmetic and `set_zero()` are removed; NumPy-view arithmetic uses
NumPy's dtype/casting/overflow semantics. Cast/`astype` conversion semantics
are unchanged (including two's-complement payload bytes; see
[`file-io.rst`](../file-io.rst)), and shape/stride checks remain overflow-safe.
`qnorm` is approximate-only: the single public type-erased
`RealD qnorm(const LatData&)` (namespace `qlat`) uses a double
accumulator for all seven base dtypes (integer elements convert to double), and
`LatDataT<T>::qnorm` returns `RealD`. The old LatData
`qnorm_double`/`qnorm_int_limbs`/`qnorm_int_decimal` helpers are removed, and
Python `qnorm()` always returns float for all seven base dtypes (the former exact
integer qnorm is a feature loss). Empty gives `0.0`; the scalar gives the
squared modulus of its one element. The separate `Vector`/`Field`
`qnorm_double` helpers remain.

---

## NumPy Buffer Protocol and Views

`LatData` implements the buffer protocol. `np.asarray(ld)` and `memoryview(ld)`
are writable zero-copy views with logical shape `ld.shape`, dtype
`ld.dtype.to_numpy()`,
and the buffer format/itemsize in the
[dtype table](#supported-dtypes). The scalar is 0-d; an empty object has its
zero-size dimensions. `LatData` is host-only `Cpu` memory (legacy non-Cpu
payloads are staged to `Cpu`) and accepts `Cpu`/`Both`/`Uvm` for
`view()`/buffer exports; other memory types raise the tagged `ValueError` from
the shared `check_dataview_mem_type` check.

Typed and generic `Field`/`SelectedField`/`SelectedPoints` (`FieldT<M>`,
`SelectedPointsT<M>`, `Field`, `SelectedField`, `SelectedPoints`) also
implement the buffer protocol through `DataView`: `np.asarray(f)` /
`memoryview(f)` expose shape `(n_sites|n_elems|n_points, multiplicity,
*dtype_shape)` with the extended leaf `format`/`itemsize` (e.g. `Char` format
`b`, Coordinate shape `(4,)`), `view_count` is the C++ `Memory` slot pin for
live exports, and re-init/structural mutators are rejected while
`view_count > 0`. More precisely, C++ field/selection assignment/move/init and
selection share/replacement preflights throw only when the operation would
release the **last** reference to a viewed slot (dropping a shared reference
while another handle keeps the slot alive succeeds, tested by
`test_shared_viewed_selection_metadata_replacement_succeeds`), while many
Cython structural helpers check `get_view_count() > 0` unconditionally and
`LatData` mutators always raise while `view_count > 0`; in-place writes under a
view remain allowed. `LatData` is host-only `Cpu`; the field containers default
to `get_default_mem_type()`, which is now `Cpu` in all builds, only when no
explicit memory type was given; an explicit `Uvm`/`Both` label is preserved.
A Python buffer/NumPy view first converts `Acc`/`Comm`/`CommAcc` storage to
`Cpu` and only syncs/preserves `Both`; any relocating `set_mem_type` while
`view_count > 0` raises `BufferError` (same-type is a no-op).

`view_count` is a read-only diagnostic count of live buffer exports (assignment
raises `AttributeError`); normal code should not depend on it. `release_buffer`
is an internal buffer-protocol detail.

### Python memory-type API

`FieldCore`, `SelectedFieldCore`, `SelectedPointsCore`, `PointsSelectionCore`
and `FieldSelectionCore` (inherited by the public `Field`, `GaugeField`,
`GaugeTransform`, `GaugeMomentum`, `CommMarks`, `Prop`, `SpinProp`,
`FermionField4d`, `SelectedField`, `SelProp`, `SelectedPoints`, `PselProp`,
`PointsSelection` and `FieldSelection` classes) expose:

- `set_mem_type(name)` (returns `None`): accepts the six C++ `MemType` names
  (`Cpu`, `Acc`, `Uvm`, `Both`, `Comm`, `CommAcc`) and their lowercase /
  underscore spellings (`cpu`, `acc`, `uvm`, `both`, `comm`, `comm_acc`,
  `commacc`), case-insensitively; non-`str` raises `TypeError`
  (`"set_mem_type: mem_type must be a str, got ..."`) and an invalid name
  raises `ValueError` (`"set_mem_type: invalid mem_type '...'; expected one of
  Cpu, Acc, Uvm, Both, Comm, CommAcc"`). Changing the type while a host view is
  active raises `BufferError` (`host view` in the message); a same-type request
  is a no-op, including while viewed.
- `get_mem_type()`: returns the lowercase canonical name (`cpu`, `acc`, `uvm`,
  `both`, `comm`, `comm_acc`).
- `view_count` (read-only property): the C++ `Memory` slot pin count.

`LatData` has `view_count` but no `set_mem_type`/`get_mem_type`;
`Geometry`, `CommPlan`, the matrix classes and plan/metadata objects have no
memory-type API. The parser helpers live in `qlat_utils.types`
(`parse_mem_type_name`, `mem_type_to_name`) and are declared in
`qlat-utils/qlat_utils/everything.pxd` together with the `MemType` enum.
`qlat/qlat/field.py` and `qlat/qlat/field_selection.py` document the Python
boundary rule: pure-Python operations convert only the objects whose host
memory they actually read or write, while direct C++-backed Cython calls follow
the C++ policy (cheap operations preserve, compute operations may return or
leave `Acc`).

Migration count note: the final memory-policy build (build 7) reports
qlat-utils **709 tests / 3357 subtests** in the Nix install check (cached
derivation; direct **709/3368**) and qlat **278 tests / 1071 subtests** (Nix
**278 passed, 1071 subtests** in both default and cudasupport environments, 0
skipped; direct 278/1071), with qlat-ref **444/423** and repo-tests **7/2**. The
migration adds `test_memtype_parser.py` (4 tests), `test_mem_type_api.py` (18
tests), `test_no_uvm_selection.py` (12 tests), `test_memory_policy.py` (6
tests), `test_view_count_backed_by_cpp_is_readonly` in `test_lat_data.py`, and
two tests in `test_memtype_both.py`.

### Guarded operations (`BufferError` while a view is live)

`set_info`, `set_dim_sizes`, `from_numpy`, `from_list`, `load`, `load_node`,
`load_str`, `@=`, `__setstate__`, and the **receiving** targets of `bcast`
raise `BufferError` if `view_count > 0`. For `bcast` the root's view is allowed
(the root is read only); for `load` every rank's target (including node 0) must
be unviewed.

Allowed while viewed: `__setitem__` (including writes and in-place operations
through the live writable `np.asarray(ld)` view, such as `view[...] = 0`,
`view += ...`, `view -= ...`, `view *= ...` and `view[...] = -view`),
`glb_sum_in_place`, metadata-only `set_dim_name`, and reads (`to_numpy`,
`to_list`, `save`, `save_str`, `__getstate__`, `astype`, `copy`, `is_match`,
`qnorm`, `show`), plus `glb_sum` (which returns a new object). The removed
`LatData` operators (`+=`, `-=`, `*=`) and `set_zero()` are not available;
their view-based replacements are listed in
[Norms, Display, and NumPy-View Arithmetic](#norms-display-and-numpy-view-arithmetic).

### Pinned views and the `np.frombuffer(ld)` caveat

The view guards rely on the buffer being held for the lifetime of the view.
Use a **pinned** idiom so `view_count` stays positive while the array is in use:

```python
arr = np.asarray(ld)                 # pins: view_count == 1
view = memoryview(ld)                # pins: view_count == 1
arr = np.frombuffer(memoryview(ld))  # pins through the memoryview
```

**Known limitation:** `np.frombuffer(ld)` called directly on a `LatData` is
*not* safe as a pinned view. NumPy releases the transitional `Py_buffer` it
obtains from the object immediately after constructing the ndarray, so the
returned ndarray has `base` set to the `LatData` but `ld.view_count == 0`. A
subsequent guarded operation (for example `set_info`) then succeeds and the
array reads stale storage. This is a pre-existing NumPy/buffer hazard (the
pre-redesign classes behaved the same way), not a regression of the dtype
system; it is not changed in this release. Use `np.asarray(ld)`,
`memoryview(ld)`, or `np.frombuffer(memoryview(ld))` instead. Note that
`ld.view_count` is a cooperative guard, not a security boundary:
`release_buffer` is Python-visible and trusts its `Buffer` argument, so direct
misuse is out of contract.

### Huge-empty metadata limitation

A legal empty shape can have large nonzero trailing dimensions, for example
`(0, 2147483647, 2147483647)`. The `Buffer` stride/`get_len` computations were
fixed to be overflow-safe: strides saturate at `PY_SSIZE_T_MAX` instead of
wrapping negative, and `nbytes` remains `0`, with all strides non-negative
(BUG-1 fix; normal shapes keep their original strides, e.g. shape `(0, 2)`
float64 has strides `(16, 8)`).

For such huge-empty objects:

- `info()`, `show()`, `memoryview(ld)` (with non-negative saturated strides) and
  pickle protocols 0-5 **work**;
- `np.asarray(ld)` raises NumPy's `ValueError` ("array is too big"), and
  `to_numpy()`/`to_list()` and any conversion going through NumPy (including
  `astype`) raise the same NumPy limit error because they reshape/allocate
  through NumPy;
- the object is left unchanged and `view_count` stays `0` after the failed
  `np.asarray`.

This is a NumPy addressable-size limit for this metadata, not data corruption;
do not rely on converting huge-empty metadata to NumPy arrays.

---

## LatData `.lat` File I/O

| Method | Behaviour |
|---|---|
| `save(path)` | write `.lat` on node 0 only; no-op on other ranks; atomic temp+rename |
| `save_node(path)` | write `.lat` locally on the calling rank; atomic temp+rename |
| `save_str()` | return the complete `.lat` bytes |
| `load(path, *, dtype=None)` | **collective**: node 0 reads the `.lat` file, then broadcasts dtype/shape/metadata/payload; returns `self` |
| `load_node(path, *, dtype=None)` | local load; returns `self` |
| `load_str(content, *, dtype=None)` | local load from `bytes`; returns `self` |
| `load_lat_data(path, *, dtype=None)` | collective load returning a **new** `LatData`; dtype auto-detected unless `dtype` is given |

`path` is `str`, `bytes`, or `os.PathLike`. `dtype=None` adopts the dtype
inferred from the file; an explicit `dtype` converts the loaded values under
`same_kind` (illegal complex→real or float→int conversion raises `TypeError`;
the file's shape/metadata are preserved). `load` is a whole-object replacement
adopting the file's shape (scalar/empty/regular) and metadata; on any failure
the target is unchanged. `load_str(b"")` is invalid content (`ValueError`) and
does not reset the object. The `.lat` format is the sole file format; there is
no new/versioned `.lat` variant or fallback format.

The file extension is conventional only. The **element-kind header line inside
the file is authoritative**:

| Element-kind header line | Conventional suffix | File element kind | `DataType` without trailing `re-im` | `DataType` with trailing `re-im` |
|---|---|---|---|---|
| `#!/usr/bin/env lat-io-glimpse` | `.lat` | `RealD` | `DataType.RealD` | `DataType.ComplexD` |
| `#!/usr/bin/env lat-io-real-f-glimpse` | `.latf` | `RealF` | `DataType.RealF` | `DataType.ComplexF` |
| `#!/usr/bin/env lat-io-int-glimpse` | `.lati` | `Int` | `DataType.Int` | **invalid** (no complex int) |
| `#!/usr/bin/env lat-io-long-glimpse` | `.latl` | `Long` | `DataType.Long` | **invalid** (no complex int) |

Complexness is encoded only by a **trailing** metadata dimension named
`re-im`, size 2, labels exactly `["re", "im"]`; its presence selects the
complex dtype of that element family. A trailing dim named `re-im` with other
size/labels, or a complex `Long`/`Int` file, is rejected with `ValueError`. A
non-trailing public `re-im` dim in an old file is read as an ordinary
dimension.

### Byte layout

The format is the old unversioned qlat format: no magic, no version, no dtype
field, no payload-length field, and no trailer CRC.

```text
<element-kind header line>
data_size
<decimal payload bytes>
<old metadata: show(info)>
crc32: <8 uppercase hex digits>
END_HEADER
<payload: data_size bytes, little-endian, row-major>
```

The metadata text is `ndim: <N>` followed by one line per stored
dimension, `"<name>"[<size>]: "<label0>" "<label1>" ...` (labels optional),
where `N` includes the trailing `re-im` dimension for complex dtypes. `crc32`
is CRC-32/ISO-HDLC (zlib) of the payload bytes exactly as stored (little-endian);
for an empty payload it is `00000000`. The payload is contiguous C-order in
little-endian form (interleaved re/im for complex, two's complement for
integers), with no padding. A reader consumes exactly `data_size` payload
bytes and ignores bytes after the declared payload; that behaviour is preserved,
while truncation and CRC/data-size mismatches raise `ValueError`.

Shape and dtype cases (all `.lat`-writable and `.lat`-readable):

- **scalar** `()`: real/int metadata has `ndim: 0` and `data_size =
  sizeof(T)`; a complex scalar has `ndim: 1` with the trailing `re-im` dim and
  `data_size = 2 * sizeof(T)`;
- **empty** shape (zero-size dim, e.g. `(0,)` or `(2, 0)`): `data_size = 0`,
  CRC `00000000`, metadata still carries names/labels/sizes;
- **regular** shape: `data_size = product(shape) * element bytes`.

### Load validation and errors

Malformed/0-byte/headerless files, unknown headers, truncation, bad
`data_size`/`ndim`/dim lines/`crc32`/`END_HEADER`, non-UTF-8 metadata or
violated limits, `data_size` mismatch, a complex `Long`/`Int` header, and CRC
mismatch all raise `ValueError`. A missing or unreadable file raises
`FileNotFoundError`/`OSError` (a path that is a directory raises `ValueError`).
Errors from the node-0 reader in a collective `load`/`load_lat_data` are
propagated to every rank by the MPI status protocol (see
[MPI Operations](#mpi-operations)); no rank hangs and no rank returns a
partially loaded object.

---

## Pickle

New pickles use a 4-tuple state whose first element is the exact version
string `"v1"`:

```python
state = ("v1", "ComplexD", dims, data)
# dims: [["t", 3, ["t0", "t1", "t2"]], ...]; scalar dims == []
# data: owning, explicit little-endian, C-order np.ndarray with shape
#       tuple(dim sizes), or None for every empty/huge-empty shape
```

- `state[1]` is a `DataType` member name (`ComplexD`, `RealD`, `ComplexF`,
  `RealF`, `Long`, or `Int`); canonical NumPy dtype strings are not accepted.
- `state[2]` is the logical dims metadata (`[name, size, labels]` entries;
  no hidden `re-im`).
- `state[3]` is the data: an owning, explicit little-endian, C-order
  `np.ndarray` of shape `tuple(dim sizes)` for a non-empty object (a 0-d
  ndarray for a scalar), and `None` for every empty/huge-empty shape,
  including `(0, 2147483647, 2147483647)`. There are no payload/CRC, format or
  dict fields; `__getstate__` copies the array.
- `__getstate__` emits `"v1"`; `__setstate__` requires an exact 4-tuple,
  validates the version as the exact string `"v1"` (unknown, legacy or
  unversioned values raise `ValueError`; non-tuple/old dict/list states raise
  `TypeError`), the dtype member name, dims names/sizes/labels, and the exact
  `np.ndarray` allowlist (subclasses, bytes, lists and custom objects are
  rejected): canonical little-endian dtype, shape and C-contiguity, with
  `None` iff the object is empty. All validation happens before assignment,
  so a failed `__setstate__` leaves the object unchanged; `__setstate__` is
  view-guarded and `__getstate__` is allowed while viewed.
- Protocols 0-5 round-trip scalar, empty and regular objects. `__reduce__`
  returns `(LatData, (), state)`; all instances pickle as the single base
  `LatData` class (there are no shim/subclass objects). In-memory storage is
  element-typed and the hidden `re-im` dimension is never present in the
  pickle state.
- Old pickle states are **not** supported and there is no legacy reader: old
  dict/`v1`-bytes states, old 5-element lists, typed-class dicts, unversioned
  3-tuples and canonical-NumPy-string dtype states are rejected
  (`ValueError`/`TypeError`). Regenerate old pickles with the old release or
  use the `.lat` route.

---

## MPI Operations

| Method | Behaviour |
|---|---|
| `bcast(root=0)` | collective whole-object broadcast; every rank adopts the root's dtype, shape, metadata and payload; returns `self` |
| `glb_sum_in_place()` | collective in-place global sum; returns `self` |
| `glb_sum()` | collective global sum returning a new `LatData` (receiver unchanged) |

The C++ counterparts are the free functions `bcast(LatData&, Int)` and
`glb_sum_in_place(LatData&)` (returning `Int`, 0 on success; failures throw
tagged exceptions) and `glb_sum(const LatData&)` (returning a new `LatData`),
declared in `lat-data-func.h` (defined in `lib/lat-data-mpi.cpp`); these
Python methods wrap them and return self/copy (ignoring the C++ `Int`).
`bcast(LatDataT<T>&, Int)` remains `void`; in-place `glb_sum_in_place` on
`LatDataT<T>`, scalar `T&` and `Vector<M>` returns `Int`; out-of-place
`glb_sum` remains.

The public `mpi_auto_error(local_error, priority=0)` helper implements the
multi-rank error consensus (C++ in
`qlat-utils/include/qlat-utils/mpi-auto.h`/`lib/mpi-auto.cpp`, Python in
`timer.pyx`, exported top-level from `qlat_utils`/`qlat`): all ranks call it
together, an empty local error is ignored, highest priority wins (ties lowest
rank), the selected message is returned byte-exact without tag parsing, the
single-rank path returns locally, and transport/oversize failures throw
`std::runtime_error`. See
[`qlat_timer.md`](qlat_timer.md#node-and-mpi-helpers).

Collective rules (all ranks must issue the same collective in the same order;
the Cython preflight exchanges a local error record before entering the public
C++ collective, so local argument errors are reported on all ranks instead of
hanging peers):

- **Cython preflight (Python wrappers):** before public `LatData.bcast` and
  collective `load`/`load_lat_data`, the Cython layer builds a local error
  record and calls `mpi_auto_error` once. Local path/dtype/root errors carry
  priority 4; a live view on a receiving/load target carries a `BufferError`
  with priority 3, so local argument validation wins over a receiver view.
  Highest priority wins, ties choose the lowest rank, and all ranks raise the
  selected mapped exception and message. Only on empty consensus is the
  public C++ `bcast`/`load` entered. The old local-status helpers
  (`bcast_with_local_status`/`load_with_local_status`) and their plumbing are
  removed.
- **`bcast`:** `root` must be an integer node index. A `bool`, non-integer,
  array or non-indexable root raises `TypeError`; an integer root outside
  `int32` or the node range raises `ValueError`; both are preflighted
  collectively (priority 4), so every rank raises the selected error. Root
  and receivers may have any shaped dtype/shape/metadata (no unshaped or
  shaped-root rule); the root's view is allowed, while a live view on a
  receiving target raises `BufferError` collectively (preflight priority 3).
- **`glb_sum` / `glb_sum_in_place`:** all ranks must have the same dtype and
  `ndim` (a disagreement is a collective `RuntimeError`), and the same logical
  dimension names/sizes (labels are ignored; mismatch is a collective
  `RuntimeError`). The reduction preserves dtype, shape and metadata; integer
  dtypes use ordinary C++/MPI signed-integer arithmetic (overflow is not
  guaranteed to wrap); there is no promotion. `glb_sum()` returns rank 0's
  labels and `glb_sum_in_place()` keeps the calling rank's labels (names and
  sizes must still agree). Scalar/empty operands participate when agreement
  holds. Views are allowed. The copying form leaves the operand and any shared
  aliases unchanged; `TestGlbSumLatData.test_glb_sum_method_preserves_source`
  covers all seven base dtypes at 1 and 2 ranks, and
  `test_glb_sum_copy_all_dtypes_and_shapes` asserts source preservation after
  `q.glb_sum` dispatch.
- **`load` / `load_lat_data`:** all ranks must pass the same explicit target
  `dtype` (all `None` or the same dtype); mismatch is a collective
  `RuntimeError`. Node 0 reads the file; file/format errors are reported on all
  ranks (`FileNotFoundError`/`OSError` for I/O, `ValueError` for invalid
  content), and an illegal explicit target conversion is a collective
  `TypeError`. Every `load` target (including node 0) must be unviewed
  (`BufferError`); `load_lat_data` has no target object. Local path/dtype/root
  errors have preflight priority 4 and the receiver live-view `BufferError`
  priority 3.

Status-to-exception mapping for the C++ collective protocol below the Cython
preflight: `0` OK; `1` `ValueError` (including collective dtype normalization
failures and the out-of-range `bcast` root); `2` `BufferError` (live target
view); `3` invalid file/content `ValueError`; `4` file I/O
`FileNotFoundError`/`OSError`; `5` inter-rank disagreement `RuntimeError`; `6`
illegal explicit conversion `TypeError`. The public C++ protocol's precedence
is `4 -> 3 -> 1 -> 2 -> 6 -> 5`, with the lowest rank as tie-break; the
Cython preflight uses priority 4 (local path/dtype/root) over 3 (receiver
view), lowest rank on ties, and returns the selected message byte-exact.
`metadata_crc` is a local integrity check, never an equality predicate. A
wrong *number* of collective calls remains an MPI precondition.

One nuance: for collective `load`/`load_lat_data`, a wrong-type `dtype` (for
example `dtype=5`) is normalized into a collective `ValueError` on all ranks,
whereas local `load_node`/`load_str` raise `TypeError` for the same wrong type.

---

## Errors and Exceptions

Method names appear in every message; no bare `Exception` and no `assert` is
used for user-facing validation (checks remain active under `python -O`).

The former public C++ LatData exception structs and status/error-kind enums
are removed. Public C++ throws standard exceptions: `std::invalid_argument`
for invalid argument/precondition errors and `std::runtime_error` for
runtime/collective/I/O errors, with canonical `what()` prefix
`"<PythonExceptionName>: <message>"` (`ValueError`, `TypeError`,
`BufferError`, `FileNotFoundError`, `OSError`, `RuntimeError`).
`qassert`/`Qassert`/`qassert_info`/`Qassert_info` print their diagnostic and
throw tagged `std::invalid_argument` (`ValueError`); `qerr`/`Qerr` throw
tagged `std::runtime_error` (`RuntimeError`); `qwarn`/`Qwarn` do not throw;
device/`QLAT_IN_ACC` and `SKIP_ASSERT` branches keep abort/assert behavior.
The Cython handler `qlat_latdata_handler` parses/strips the first `": "` tag,
maps it to the Python exception, and maps untagged standard exceptions by C++
type (all `except +` declarations in qlat-utils/qlat/qlat-grid/qlat-cps use
it; no private bridge). A few C++ families are intentionally untagged and
still map by type: `get_data(DataView)`/`get_data_const(DataView)`,
`rng-state.cpp` parse errors, `mpi-auto.cpp` transport errors,
`selected-points` dtype mismatch and some vector_utils validation sites.
`check_consistency(const LatInfo&, DataType)` returns an empty string when
consistent and the raw first validation reason otherwise; it does not check
payload/CRC/header size.

| Situation | Exception |
|---|---|
| `dtype=` differing on a non-scalar; invalid metadata/limits; shape mismatch; bad casting string | `ValueError` |
| non-`DataType` `dtype` at local APIs (`str` including member/canonical/old alias spellings, `np.dtype`, NumPy scalar classes, Python numeric types, removed legacy descriptors, `int`, ...); non-`LatData` `@=`/`is_match` operand; non-ndarray `from_numpy`; non-list `from_list` | `TypeError` |
| non-`DataType` `dtype` passed to collective `load`/`load_lat_data` (local error normalized) | `ValueError` (all ranks) |
| `DataType.from_str` non-`str`; `DataType.from_numpy` `None`/invalid dtype/`DataType` argument | `TypeError` |
| `DataType.from_str` unknown member name; `DataType.from_numpy` valid but unsupported NumPy dtype | `ValueError` |
| a live view on a guarded operation | `BufferError` |
| `dim` out of range | `IndexError` |
| `dim_idx` label missing/out of range | `KeyError` |
| `dim_idx` malformed/ambiguous label | `ValueError` |
| assignment to read-only `dtype`/`shape`/`view_count` | `AttributeError` |
| `.lat` invalid content | `ValueError` |
| file missing/unreadable/write failure | `FileNotFoundError`/`OSError` |
| collective disagreement between ranks | `RuntimeError` |
| non-integer/`bool` `bcast` root | `TypeError` |
| out-of-range integer `bcast` root | `ValueError` (all ranks) |
| old pickle state / unknown or invalid pickle version | `ValueError` (`TypeError` for a non-tuple/old dict or list state type) |

---

## Removed Legacy Names and Scope Boundary

The old typed names are **removed**; there are no shims, `DeprecationWarning`s,
alias strings or fallback readers:

| Removed name | Replacement |
|---|---|
| `LatDataRealF()` | `LatData(dtype=DataType.ComplexF)` for complex, `LatData(dtype=DataType.RealF)` for real |
| `LatDataInt()` | `LatData(dtype=DataType.Int)` |
| `LatDataLong()` | `LatData(dtype=DataType.Long)` |
| `mk_lat_data_real_f(info, *, is_complex=...)` | `mk_lat_data(info, dtype=DataType.ComplexF)` / `dtype=DataType.RealF` |
| `mk_lat_data_int(info)` / `mk_lat_data_long(info)` | `mk_lat_data(info, dtype=DataType.Int)` / `dtype=DataType.Long` |
| `load_lat_data_real_f(path)` / `load_lat_data_int(path)` / `load_lat_data_long(path)` | `load_lat_data(path)` (dtype auto-detected) |
| `_DTYPE_ALIASES` and all string `dtype=` inputs (`"complex128"`, `"float64"`, `"ComplexD"`, `"RealD"`, ...) | `DataType` members; convert external values with `DataType.from_str` or `DataType.from_numpy` |
| `ld.set_zero()` | writable view `view = np.asarray(ld); view[...] = 0; del view`, or a new zero object |
| `ld1 + ld2`, `ld1 - ld2`, `ld += other`, `ld -= other`, `ld * scalar`, `ld *= scalar`, `-ld`, `+ld` | copy (if out-of-place) plus writable `np.asarray(ld)` view with `+=`/`-=`/`*=`/`view[...] = -view`; results are NumPy arrays, not `LatData` |

All old `is_complex=` method keywords and `mk_lat_data(..., is_complex=...)`
are likewise unsupported; migrate them to `dtype=DataType.<member>`. `.lat` reading is provided by the generic file codec, not by the removed typed
names. Old pickles are rejected and must be regenerated with the old release.

On the C++ side the `DataView` accessors and all seven `DataView` mutators
(`zero_in_place`, `add_in_place`, `sub_in_place`, `neg_in_place`,
`mul_in_place_int`, `mul_in_place_real`, `mul_in_place_complex`) are removed;
use the public `DataView` fields for inspection and writable NumPy views for
Python arithmetic. `LatDataT<T>` free arithmetic and `set_zero(LatDataT<T>&)`
remain; generic `set_zero` does not accept `DataView`. The seven concrete
containers `LatDataComplexD`,
`LatDataRealD`, `LatDataComplexF`, `LatDataRealF`, `LatDataInt` and
`LatDataLong` and `LatDataChar` and the `LatDataTypedView` wrapper are removed. Use
`LatDataT<Element>` with the element tags, `LatData::from_typed` /
`as_typed<Element>()` on the type-erased `LatData` handle, and the runtime
`DataView` for type-erased element access (see the
[migration guide](../contents/latdata-migration.md)). The
`qlat_utils` Cython declarations expose only the single handle-backed `LatData`
class and `latdata_lat_data_from_any`; the old element-typed Cython helper
families are removed.

The C++ surface also removes `LatDataCastMode` (unused), the former nested
`RawTag` tag and its tagged raw constructor, the trivial accessor
`LatData::dtype()`, the old public exception structs/status enums (with their
`kind`/`status` fields and accessors), and the public `LatDataElementTraits`
struct and its seven specializations. Use
`IsBasicLatDataType<T>::value`/`::dtype`
for element validity and mapping, the public fields
`LatData::data`/`LatData::dtype`, standard tagged exceptions and
`check_consistency`; the untagged `LatData(LatDataPayload&&, const DataType)`
constructor is the validated payload constructor. `MSCGOptionalBool` uses the
public fields `set`/`value` instead of the former trailing-underscore members.

The generic fields (`Field`, `SelectedField`, `SelectedPoints`) and `LatData`
share the canonical `DataType` vocabulary; use `DataType.<member>` as the only
element-type selector. The selected-points
`to_lat_data`/`from_lat_data` methods convert between selected points and the
base `LatData` with the `DataType` value described in
[`qlat_selected_points_types`](../qlat/qlat_selected_points_types.md). See the
[migration guide](../contents/latdata-migration.md) for the historical mapping,
C++ `LatDataT`/handle/`DataView` migration, and compatibility notes.

---

## Examples

### Create and populate a LatData

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 8], ["mom", 3]])
ld.set_dim_name(1, "mom", ["(0,0,0)", "(1,0,0)", "(1,1,0)"])
ld[0, 0] = 1.0 + 0.5j
if q.get_id_node() == 0:
    print("dtype:", ld.dtype)              # ComplexD (default)
    print("shape:", ld.shape)              # (8, 3)
    print("value:", ld[0, 0])
```

Use an explicit dtype for real or integer data:

```python
import qlat_utils as q

profile = q.mk_lat_data([["t", 4]], dtype=q.DataType.RealD)
hist = q.mk_lat_data([["i", 16]], dtype=q.DataType.Int)
real_f = q.LatData(dtype=q.DataType.RealF)  # shape-() scalar DataType.RealF
real_f.set_info([["t", 4]])
```

### Query dimension metadata

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 4], ["mom", 3, ["p0", "p1", "p2"]]])
if q.get_id_node() == 0:
    print("ndim:", ld.ndim())               # 2
    print("shape:", ld.shape)               # (4, 3)
    print("dim_names:", ld.dim_names())     # ['t', 'mom']
    print("dim_sizes:", ld.dim_sizes())     # [4, 3]
    print("is_complex:", ld.is_complex())   # True
    print("dim_indices(1):", ld.dim_indices(1))  # ['p0', 'p1', 'p2']
    print("dim_idx(1, 'p1'):", ld.dim_idx(1, "p1"))  # 1
```

### Shape categories

```python
import qlat_utils as q

scalar = q.LatData()                     # shape (), DataType.ComplexD scalar zero
empty = q.mk_lat_data([["t", 0]])
regular = q.mk_lat_data([["t", 4]])
if q.get_id_node() == 0:
    print(scalar.is_scalar(), scalar.shape)    # True ()
    print(empty.is_empty(), empty.shape)       # True (0,)
    print(regular.is_scalar(), regular.is_empty())
```

### Dtype conversion

```python
import qlat_utils as q

corr = q.mk_lat_data([["t", 8]])
corr[0] = 1.0 + 0.5j
monitor = corr.astype(q.DataType.ComplexF)        # new object, DataType.ComplexF
real = corr.astype(q.DataType.RealD, casting="unsafe")  # explicit lossy cast
```

### NumPy-view arithmetic

```python
import qlat_utils as q
import numpy as np

ld_a = q.mk_lat_data([["t", 4]])
ld_b = q.mk_lat_data([["t", 4]])
ld_a[0] = 1.0
ld_b[0] = 2.0

ld_sum = ld_a.copy()
sum_view = np.asarray(ld_sum)
sum_view += np.asarray(ld_b)  # writable zero-copy view; same dtype/metadata checked by caller
del sum_view

ld_diff = ld_a.copy()
diff_view = np.asarray(ld_diff)
diff_view -= np.asarray(ld_b)
del diff_view

ld_scaled = ld_a.copy()
scaled_view = np.asarray(ld_scaled)
scaled_view *= 0.5
del scaled_view

ld_neg = ld_a.copy()
neg_view = np.asarray(ld_neg)
neg_view[...] = -neg_view     # works for complex signed zero (not *= -1)
del neg_view

zero_view = np.asarray(ld_a)
zero_view[...] = 0            # replacement for the removed ld_a.set_zero()
del zero_view
if q.get_id_node() == 0:
    print("qnorm:", ld_sum.qnorm())  # squared norm (method remains)
```

### NumPy buffer protocol (pinned, zero-copy)

```python
import qlat_utils as q
import numpy as np

ld = q.mk_lat_data([["t", 4], ["x", 3]])
ld[0, 0] = 5.0
arr = np.asarray(ld)    # zero-copy view; pins ld while arr is alive
arr[1, 1] = 7.0         # writes through to LatData
if q.get_id_node() == 0:
    print("ld[1,1]:", ld[1, 1])  # 7.0
```

Do **not** use raw `np.frombuffer(ld)` as the pinned view; use `np.asarray(ld)`,
`memoryview(ld)`, or `np.frombuffer(memoryview(ld))` (see the caveat above).

### Pickle round-trip

```python
import qlat_utils as q
import pickle

ld = q.mk_lat_data([["t", 4], ["mom", 2, ["p0", "p1"]]], dtype=q.DataType.RealD)
ld[0, 0] = 1.5
ld_restored = pickle.loads(pickle.dumps(ld))
if q.get_id_node() == 0:
    print("dtype:", ld_restored.dtype)          # RealD
    print("dim_names:", ld_restored.dim_names())
    print("dim_indices(1):", ld_restored.dim_indices(1))
```

Old dict/`v1`-bytes, 5-element, typed-class, unversioned and
canonical-NumPy-string pickle states are not accepted; regenerate old pickles
with the old release (or use the `.lat` route).

### save_str / load_str round-trip

```python
import qlat_utils as q

ld = q.mk_lat_data([["t", 4], ["p", 2]], dtype=q.DataType.RealF)
ld[0, 0] = 1.5
content = ld.save_str()     # .lat bytes
ld2 = q.LatData()
ld2.load_str(content)       # adopts dtype/shape/metadata; returns ld2
```

### Load from a `.lat` file and convert to NumPy

```python
import qlat_utils as q
import numpy as np

ld = q.load_lat_data("data/pion_corr.lat")   # collective; dtype auto-detected
arr = np.asarray(ld)                          # pinned zero-copy view
if q.get_id_node() == 0:
    print("dtype:", ld.dtype, "numpy dtype:", arr.dtype, "shape:", arr.shape)
```

An old `.lat`, `.latf`, `.lati` or `.latl` file is read as its header dictates
and keeps its `.lat` dtype family; pass `dtype=` to convert under `same_kind`.

### MPI broadcast and global sum

```python
import qlat_utils as q
import numpy as np

size_node_list = [[1, 1, 1, 1]]
q.begin_with_mpi(size_node_list)
ld = q.mk_lat_data([["t", 8]], dtype=q.DataType.Long)
ld_view = np.asarray(ld)
ld_view[...] = 0
del ld_view
# ... accumulate local data ...
ld.glb_sum_in_place()      # collective sum; default C++/MPI integer arithmetic (no wrap guarantee)
q.end_with_mpi()
```

`ld.bcast(root=0)` is the collective whole-object broadcast; root and receivers
may have any shape and dtype, and every rank ends with the root's object.
