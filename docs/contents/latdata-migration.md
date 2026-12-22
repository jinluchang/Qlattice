# Migrating to the Single-Class LatData, DataType, and C++ LatDataT/DataView

This guide covers migrating Python, Cython, C++ and CLI users from the old
typed `LatData` classes and string/`np.dtype` dtype arguments to the **single
Python `LatData` class plus the `DataType` singleton selector**, and from the
old C++ concrete `LatData*` structs to the element-tagged `LatDataT<T>`
container, the type-erased `LatData` handle and the public-field `DataView`. The
complete API references are
[`qlat_utils.lat_data`](../qlat-utils/qlat_lat_data.md) and
[`qlat_utils.types`](../qlat-utils/qlat_types.md).

The `.lat` **file format is unchanged**: old `.lat` files remain
readable, and new files remain readable by previous-release type-specific
readers when their metadata is old-representable.  The format has no `dtype`
field and its bytes are unchanged; dtype is inferred from the element-kind
header plus the hidden `re-im` dimension. Old **pickles are not
supported**; new pickles use the v1 4-tuple state
`("v1", dtype_member_name, dims, data)` where `data` is an owning little-endian
C-order `np.ndarray` for non-empty objects and `None` for empty/huge-empty
shapes; old dictionary, 5-element, typed-class, unversioned and
canonical-NumPy-string states are rejected. The Python typed-name shims
and dtype alias strings are removed, and the six element-typed C++ container
structs are removed. Python `LatData` arithmetic operators and `set_zero()` are
removed; use the writable NumPy view (`np.asarray(ld)`), and the former Python
wrapper class in `qlat_utils.data` is removed while the module's helper
functions remain. Downstream Cython code that cimports old concrete LatData
types must be rebuilt against the new handle/`DataView` ABI, and C++ in-memory
consumers use `LatDataT<T>` with the six element tags, the type-erased `LatData`
handle for `.lat` I/O, and C++17.

---

## Scope boundary: `ElemType*` and the qlat type system

The Python-visible dtype system is now the **`DataType` class**, mirroring the
15-value C++ enum `qlat::DataType` (`None=0` C++-only; six scalar LatData tags
plus nine extended field/DataView tags):

- **Active change:** the single `LatData` class; its six scalar `DataType`
  values (the extended 15-value `DataType` vocabulary is used by fields,
  selections and `DataView`);
  `DataType` validation/conversion (`from_str`, `from_numpy`, `to_str`,
  `to_numpy`); the scalar/empty/regular shape model; `astype`/copy/conversion;
  the removal of Python `LatData` arithmetic/`set_zero()` in favour of the
  writable NumPy view; `.lat` I/O; pickle; buffer/MPI encoding; the
  element-tagged C++ `LatDataT<T>` container; the type-erased C++ `LatData`
  handle; the public-field C++ `DataView`; and the handler-based Cython
  bindings.
  In-memory storage holds `ComplexD`/`ComplexF`/`RealD`/`RealF`/`Long`/`Int`
  elements directly; the hidden trailing `re-im` dimension and the
  re/im-splitting logic exist **only** inside the `.lat` codec.
- **C++ side naming:** the C++ enum is `qlat::DataType`, defined in its own
  self-contained installed, LatData-independent header
  `qlat-utils/qlat_utils/include/qlat-utils/data-type.h`
  (standalone-compilable; includes `<qlat-utils/complex.h>` for the tag
  aliases, `<qlat-utils/type-traits.h>` for the generic traits/macros and
  `<qlat-utils/types.h>` for the `IsBasicDataType` specializations, plus
  `<cstdint>`/`<string>`/`<type_traits>`; included directly by `lat-data.h` and
  `data-view.h`), declared `enum class DataType : std::uint32_t`. `None = 0`
  is the invalid/absent sentinel; the 15 valid members are `ComplexD = 1`,
  `RealD = 2`, `ComplexF = 3`, `RealF = 4`, `Long = 5`, `Int = 6`,
  `ColorMatrix = 7`, `WilsonMatrix = 8`, `NonRelWilsonMatrix = 9`,
  `IsospinMatrix = 10`, `SpinMatrix = 11`, `WilsonVector = 12`, `Char = 13`,
  `Coordinate = 14`, `CoordinateD = 15`; Python adds aliases
  `Int64t`/`Int32t`/`Int8t`. `LatDataPayload` still uses only the six scalar
  containers in Long-before-Int order, and `is_lat_data_dtype` is the six-tag
  predicate. `data-type.h` statically asserts the underlying type, the 15
  valid values and `None = 0`; the Cython extern enum carries all 15 valid
  members plus `None`, matching Python. The Cython `extern enum` in
  `everything.pxd` is a binding declaration only. Element classification and
  mapping is the header-only `IsBasicLatDataType<M>` trait: its primary is in
  `type-traits.h` (`template <typename M>`, opaque
  `enum class DataType : std::uint32_t;` forward declaration, `value=false`,
  `is_complex=false`, `dtype=DataType{}` (0 = `None`),
  `ElementaryType = typename IsBasicDataType<M>::ElementaryType`,
  `get_type_name()=="unknown_type"`; no `data-type.h`/`complex.h`/`types.h`
  include), and its six full specializations are in `data-type.h` (`value=true`,
  matching `dtype`, `ElementaryType` from the concrete
  `IsBasicDataType<...>`, `get_type_name()` equal to
  `ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`, `is_complex` true only
  for `ComplexD`/`ComplexF`). `data-type.h` includes `types.h` for those
  mappings. Unsupported types keep `value=false`, `dtype=DataType::None`,
  `get_type_name()=="unknown_type"` and
  `ElementaryType=IsBasicDataType<M>::ElementaryType` (so `char` maps to
  `Char`, not literal `char`); because `DataType::None` is an enum value,
  `IsBasicLatDataType<DataType::None>` is invalid template syntax. The old
  `is_supported_element_by_lat_data<T>()` and `data_type_from_element<T>()`
  helpers are removed (no aliases). `data-type.h` declares the dtype helpers
  `is_valid_dtype`, `is_lat_data_dtype`, `dtype_is_complex`, `dtype_is_integer`,
  `dtype_name`, `dtype_from_name` (aliases `Int64t`/`Int32t`/`Int8t`
  canonicalize), `dtype_itemsize`, `dtype_format`, `dtype_shape`,
  `dtype_byte_size` and `can_cast` in namespace `qlat` (definitions in
  `lib/lat-data-metadata.cpp`). `is_valid_dtype(None)` is false,
  `is_lat_data_dtype` accepts only the six scalar tags, `dtype_name(None)`
  rejects with a tagged `ValueError`, and `dtype_from_name` returns
  `DataType` (`None` for unknown names, including `"None"`). `IsBasicFieldType<M>`
  (primary in `type-traits.h`, 15 canonical specializations in `data-type.h`)
  is the field/selection element trait; its internal compatibility
  specializations (`array<M,N>` partial, `AdjointColorMatrix`, seven
  `*F` matrix/vector variants) keep `dtype=DataType::None`, and qlat adds
  `ManyMagneticMoments` (`dtype=None`) in `projection.h` plus the qlat-local
  compatibility-only `RngState` specialization in `field-rng.h` (`value=true`,
  `is_complex=false`, `dtype=DataType::None`, `ElementaryType=RngState`,
  `get_type_name()=="RngState"`; not one of the 15 canonical tags and not
  exposed through the Python Field classes). `uint8_t` is not an
  `IsBasicFieldType`/`FieldT` element (`IsBasicFieldType<uint8_t>` is removed):
  `IsBasicDataType<uint8_t>` remains for raw bytes, while raw-byte field
  storage uses `FieldT<Char>` and `CompressedEigenSystemData` now derives from
  `FieldT<Char>` (its byte I/O views that storage through `uint8_t`). The regression guard asserts `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`. The former public `LatDataElementTraits` struct and six
  specializations are removed; the public replacement is `IsBasicLatDataType`.
  The old
  `Complex128`/`Float64`/`Complex64`/`Float32`/`Int32`/`Int64` names are gone.
  `DataType` is now the qlat-wide tag/variant vocabulary for generic
  `Field`/`SelectedField`/`SelectedPoints`, `FieldT`/`SelectedFieldT`/
  `SelectedPointsT`, `DataView` and the Python generic classes; `LatData`
  retains only its six scalar tags.
- **Generic type traits:** `type-traits.h` includes `<qlat-utils/qacc.h>` (kept
  for installed-header compatibility), `<cstdint>`, `<string>` and
  `<type_traits>`, and owns the defaulted `QLAT_ENABLE_IF` macro, its
  no-default `QLAT_ENABLE_IF_ND` companion, and the seven generic primary trait
  structs `IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`,
  `IsGetDataType`, `IsDataContainerType`, `IsBasicLatDataType` and
  `IsBasicFieldType` in `namespace qlat`. All specializations remain in their original headers
  (`types.h`/`utils.h`/`vector.h`/vector-utils; the ten `IsDataContainerType`
  wrapper specializations are in qlat vector-utils, the six
  `IsBasicLatDataType` specializations are in `data-type.h`; the unused
  `IsDataVectorType<LatDataT<T>>` specialization stays removed).
  `IsDataContainerType` (the former `GetBasicDataType`, removed with no
  alias) has primary `value=false` with `ElementaryType`/`get_type_name()`
  and ten wrapper specializations with conditional `value` from
  `IsBasicDataType` (`Field`/`SelectedField`/`vector` inner type,
  `GaugeFieldT<D>` -> `ColorMatrixT<D>`, `Propagator4dT<D>` ->
  `WilsonMatrixT<D>`), so unsupported-inner wrappers are false. The
  new installed qlat-level `qlat/qlat/include/qlat/type-traits.h` includes
  only `<mpi.h>` and `<string>` and defines the `IsMpiDataType` primary;
  `qlat/mpi.h` includes it and retains the five specializations (`int8_t`,
  `int32_t`, `int64_t`, `RealF`, `RealD`) plus its helpers.
  qlat-utils `types.h` remains 37 `IsBasicDataType` + 2 `IsDataValueType`
  specializations (including `RngState`; net composition: generic
  `WilsonVectorT<T>` partial added and dormant `ColorMatrixT<RealDD>` full
  specialization removed), and `IsDataVectorType` now has 10 specializations
  (8 in `utils.h`: `Vector`, `std::vector`, `Array`, `ConstVector`,
  `ConstArray`, `Handle`, `ConstHandle`, `std::string`; 2 in `vector.h`:
  `vector`, `box`). The qlat-level
  `IsBasicDataType<Geometry>` specialization lives in
  `qlat/qlat/include/qlat/core.h` immediately after the `Geometry` class
  (like `RngState` in `types.h`): `value=true`, `is_complex=false`,
  `ElementaryType=Char`, `get_type_name()=="Geometry"`. There is no direct
  `IsDataValueType<Geometry>` specialization; it derives `true`, and
  `IsDataVectorType<Geometry>`/`IsGetDataType<Geometry>` also derive `true`.
  Geometry is defined only in qlat `core.h`, so the registration is qlat-level
  (not in qlat-utils `types.h`).
  `Field`/`SelectedField` class heads and the `SelectedPoints` forward
  declaration use `QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a second
  defaulted bool, while the `SelectedPoints` definition and 15 out-of-line
  member definitions use `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)`
  (`... B` with `Class<M, B>`); no derived guards, and default uses mangle as
  `FieldT<M, true>`, `SelectedFieldT<M, true>`, and `SelectedPointsT<M, true>`,
  requiring a full qlat/Cython rebuild plus dependent C++ example rebuild.
  Cython/pxd one-argument declarations are unchanged.
  `qlat::is_same` and `qlat::is_same_v` are removed; code uses
  `std::is_same_v` directly with a direct `<type_traits>` include (152 direct
  uses). On NVCC, `std::is_same_v` is value-only (`if constexpr`, static
  asserts, macro conditions); ODR-use, address, reference or function-pointer
  use in device code is unsupported.
- **Data-container constraints and read-only C++ views:** `handle.h` provides
  unguarded generic bases `HandleGeneric`, `ConstHandleGeneric`,
  `VectorGeneric`, `ConstVectorGeneric`, `ArrayGeneric`, `ConstArrayGeneric`;
  public data wrappers `Handle`, `ConstHandle`, `Vector`, `ConstVector`,
  `Array` and the new `ConstArray` are guarded derived classes
  (`QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a defaulted bool; third
  parameter after `N` for arrays), with inherited constructors, defaulted
  special members, one-way non-const to const conversions and `as_const()`.
  `Vector<M>`/`ConstVector<M>` remain 16-byte views; `Array<M, N>`/
  `ConstArray<M, N>` are pointer-sized standard-layout views
  (`ArrayGeneric` is access-only); `Vector::as_const()` returns `ConstVector`,
  `Array::as_const()` returns `ConstArray`, and `ConstVector`/`ConstArray`
  `as_const()` return themselves; there is no reverse conversion. `ConstVector`/
  `ConstArray` are `IsDataVectorType` specializations (10 total: 8 `utils.h` +
  2 `vector.h`), so `IsGetDataType` derives true, but no new
  `get_data`/`get_data_const` overloads were added. Read-only accessors return
  `ConstVector`: `Field`/`SelectedField`/`SelectedPoints` `get_elems_const`,
  `LatDataT` `lat_data_get_const` and the 19 `get_data_const` overloads
  (scalar, qlat/std arrays, `std::vector`, `Vector`, `Array`, `Handle`,
  `ConstHandle`, `Vector` + `Long` size, `std::string` -> `ConstVector<char>`,
  `DataView` -> raw-byte `ConstVector<Char>`, qlat `vector`, `box`,
  `LatDataT<T>` element view, `SelectedPoints`, `Field`, `SelectedField`,
  `DistData`, `vector_gpu`). Mutable `get_data` overloads (19)
  and all write paths remain `Vector`; `get_elems` returns `Vector` and
  `Field` signatures are unchanged; write callers stay on `get_data`.
  `get_data_size` uses `get_data_const`; `qnorm_double(ConstVector,ConstVector)`
  and `crc32`/`crc32_par` ConstVector overloads support read-only callers.
  `get_data_const` is C++-only (no Cython/pxd exposure).
- **C++ containers:** there are no concrete `LatDataComplexD`, `LatDataRealD`,
  `LatDataComplexF`, `LatDataRealF`, `LatDataInt` or `LatDataLong` structs.
  `LatDataT<Element>` with element tags `ComplexD`/`RealD`/`ComplexF`/`RealF`/
  `Long`/`Int` is the only container template. The C++ `LatData` handle is
  type-erased (not a mixed real/complex storage container), and `DataView` is
  the non-owning runtime-typed public-field struct.
- **Field handles and registries:** the existing `ElemType*` classes in
  `qlat_utils.types` keep their class API, static metadata, alias pairs and
  buffer formats, and remain accepted by the generic `Field`/`SelectedField`/
  `SelectedPoints` `dtype=`/`ctype=` constructor (`_canonicalize_ctype` also
  accepts `DataType` singletons, name strings and NumPy dtypes). The generated
  per-element `Field{Type}`/`SelectedField{Type}`/`SelectedPoints{Type}` classes
  and the populated `field_type_dict` registries are removed; the three dicts
  remain empty legacy containers, and only the `field_ctypes_*` category lists
  are used for dispatch. C++ `FieldT`/`SelectedFieldT`/`SelectedPointsT` are
  typed templates behind the non-template type-erased handles.
- **The only bridge now:** the explicit selected-points mapping in
  [`qlat_selected_points_types`](../qlat/qlat_selected_points_types.md)
  (`SelectedPoints*.to_lat_data`/`from_lat_data`). It derives the `DataType`
  value and visible `v` dimension from the old `ElemType` group and returns or
  accepts the base `LatData`.
- **Future work (not part of this release):** a shared qlat-wide type
  vocabulary (`QType`), Field/Selected `.ctype` migration, registries,
  templates and C++ dispatch changes. Do not add `QType` or change `ElemType*`
  now.

---

## `DataType` and the dtype table

`DataType` is a Python/Cython singleton class defined in `qlat_utils.types` and
exported as `qlat_utils.DataType`, `qlat_utils.types.DataType`,
`qlat_utils.c.DataType`, and (through the normal re-exports) `qlat.DataType` /
`qlat.c.DataType`. A Python `LatData.dtype` property returns one of these
singletons.

| `DataType` member | C++ enum value | Canonical NumPy dtype | C++ element tag | Buffer format | Itemsize | Complex |
|---|---|---|---|---|---|---|
| `DataType.ComplexD` | `DataType::ComplexD = 1` | `complex128` | `ComplexD` | `Zd` | 16 | yes |
| `DataType.RealD` | `DataType::RealD = 2` | `float64` | `RealD` | `d` | 8 | no |
| `DataType.ComplexF` | `DataType::ComplexF = 3` | `complex64` | `ComplexF` | `Zf` | 8 | yes |
| `DataType.RealF` | `DataType::RealF = 4` | `float32` | `RealF` | `f` | 4 | no |
| `DataType.Long` | `DataType::Long = 5` | `int64` | `Long` | `q` | 8 | no |
| `DataType.Int` | `DataType::Int = 6` | `int32` | `Int` | `i` | 4 | no |
| `DataType.ColorMatrix` | `DataType::ColorMatrix = 7` | `complex128` | — (`FieldT<ColorMatrix>`) | `Zd` | 16 | yes |
| `DataType.WilsonMatrix` | `DataType::WilsonMatrix = 8` | `complex128` | — (`FieldT<WilsonMatrix>`) | `Zd` | 16 | yes |
| `DataType.NonRelWilsonMatrix` | `DataType::NonRelWilsonMatrix = 9` | `complex128` | — | `Zd` | 16 | yes |
| `DataType.IsospinMatrix` | `DataType::IsospinMatrix = 10` | `complex128` | — | `Zd` | 16 | yes |
| `DataType.SpinMatrix` | `DataType::SpinMatrix = 11` | `complex128` | — | `Zd` | 16 | yes |
| `DataType.WilsonVector` | `DataType::WilsonVector = 12` | `complex128` | — | `Zd` | 16 | yes |
| `DataType.Char` | `DataType::Char = 13` | `int8` | — (`FieldT<Char>`) | `b` | 1 | no |
| `DataType.Coordinate` | `DataType::Coordinate = 14` | `int32` | — (`FieldT<Coordinate>`) | `i` | 4 | no |
| `DataType.CoordinateD` | `DataType::CoordinateD = 15` | `float64` | — (`FieldT<CoordinateD>`) | `d` | 8 | no |

Only the six scalar rows are LatData storage dtypes; the extended rows are
field/selection/`DataView` tags. `DEFAULT_DTYPE` is `DataType.ComplexD`;
`SUPPORTED_DTYPES` is the tuple
`(DataType.ComplexD, DataType.RealD, DataType.ComplexF, DataType.RealF,
DataType.Long, DataType.Int)`. Both are exported from `qlat_utils.lat_data`,
`qlat_utils.c` and the package top level.

### Constructing and inspecting `DataType`

- The 15 members are singletons (`none` is C++-only); `DataType.Int64t`,
  `.Int32t` and `.Int8t` are aliases of `Long`, `Int` and `Char`.
  `DataType(...)` direct construction raises `TypeError`; `DataType` instances
  are **not** ints.
- `DataType.from_str(s)` accepts **member names and the three aliases**
  (`"ComplexD"`, ..., `"Char"`, `"Coordinate"`, `"CoordinateD"`, `"Int8t"`, ...).
  A non-string raises `TypeError`; any other string (including canonical NumPy
  spellings and old enum names) raises `ValueError`.
- `DataType.from_numpy(value)` is the NumPy bridge used by
  `np.dtype(value).name`: it accepts a `np.dtype`, canonical or NumPy dtype
  strings (including byte-order forms), NumPy scalar classes and other
  dtype-like values, and maps the seven leaf names `complex128`, `float64`,
  `complex64`, `float32`, `int64`, `int32` and `int8` (`int8` maps to `Char`;
  `Long` maps to `int64`, `Int` to `int32`). `None` or an invalid dtype raises
  `TypeError`; a valid but unsupported NumPy dtype raises `ValueError`; a
  `DataType` value is rejected with `TypeError`. `to_numpy()` maps all 15
  members to their leaf NumPy dtype.
- `dt.to_str()` and `str(dt)` return the member name; `repr(dt)` is
  `DataType.<member>`. `dt.to_numpy()` returns the canonical native `np.dtype`;
  `LatData.to_numpy().dtype` and `np.asarray(ld).dtype` remain `np.dtype`
  objects.
- Identity, equality and hash are by member; `copy.copy`/`copy.deepcopy` and
  pickle preserve the singleton (`DataType.from_str` is used to unpickle).
- Cython users can use `DataType.from_enum(enum)` / `dt.to_enum()` (and the
  module helpers `data_type_from_enum` / `data_type_to_enum`) to bridge between
  the Python singleton and the C++ enum.

### `dtype=` accepts `DataType` only

Every `dtype=` argument accepts a `DataType` singleton or (where optional)
`None`; `None` retains its existing meaning. This covers `LatData`,
`mk_lat_data`, `load_lat_data`, `set_info`, `set_dim_sizes`, `from_numpy`,
`from_list`, `load`, `load_node` and `load_str`; `astype` requires a `DataType`.

- Strings (canonical NumPy names, `DataType` member-name strings such as
  `"ComplexD"`/`"RealD"`, and any old alias strings), `np.dtype` objects,
  NumPy scalar classes and `ElemType*` objects are rejected with `TypeError` at
  the local API boundary; use `DataType.from_str`/`from_numpy` to convert
  externally supplied values.
- The collective `load`/`load_lat_data` path keeps its existing error taxonomy:
  a local non-`DataType` error is reported as `ValueError` on all ranks rather
  than hanging.
- Old dtype spellings are not accepted; convert explicitly:

| Old caller spelling | New `DataType` value | NumPy bridge (when NumPy dtype is intended) |
|---|---|---|
| `"complex128"`, `"ComplexD"`, `np.complex128`, `np.dtype("complex128")` | `DataType.ComplexD` | `np.dtype("complex128")` |
| `"float64"`, `"RealD"`, `np.float64`, `np.dtype("float64")` | `DataType.RealD` | `np.dtype("float64")` |
| `"complex64"`, `"ComplexF"`, `np.complex64`, `np.dtype("complex64")` | `DataType.ComplexF` | `np.dtype("complex64")` |
| `"float32"`, `"RealF"`, `np.float32`, `np.dtype("float32")` | `DataType.RealF` | `np.dtype("float32")` |
| `"int64"`, `"Long"`, `np.int64`, `np.dtype("int64")` | `DataType.Long` | `np.dtype("int64")` |
| `"int32"`, `"Int"`, `np.int32`, `np.dtype("int32")` | `DataType.Int` | `np.dtype("int32")` |

In new code, use `DataType.from_str("ComplexD")` when converting a member-name
string and `DataType.from_numpy(value)` when converting a NumPy dtype-like
value. `LatData.dtype` itself is a `DataType`; use `.to_numpy()` only at NumPy
boundaries (for example `np.asarray(ld).dtype` or saving with NumPy).

Canonical NumPy dtype strings are only the NumPy-bridge vocabulary: they are
accepted by `from_numpy`, emitted/displayed by NumPy interfaces, and are not
used for the pickle v1 `dtype` field, `lat-data-diff` labels, C++
`dtype_name`/`dtype_from_name`, or LatData diagnostics, which all use
`DataType` member names.

---

## Changed defaults and the shape model

- **Default:** `LatData()` is the shape-`()` **scalar of `DataType.ComplexD`**
  with one zero logical element. The old bare `LatData()` was real `float64`
  storage. Use `LatData(dtype=DataType.RealD)` when old bare-real behaviour was
  relied on.
- **No unshaped state:** `LatDataState`, the old unshaped state, `is_shaped()`
  and the old "shaped vs unshaped" branching are gone. Every object is scalar
  (`shape == ()`), empty (at least one zero-size dim), or regular.
  `is_scalar()`/`is_empty()` replace `is_shaped()`; where old code checked
  `is_shaped()`, use `not is_empty()` (scalar or regular) or the two predicates
  directly.
- **No unshaped I/O/pickle/MPI:** the shape categories are ordinary metadata /
  data cases in `.lat`, pickle and MPI. There is no root-shaped or
  unshaped-root rule; `bcast` roots and receivers may have any shape.
- **`copy(False)`** returns the shape-`()` scalar zero object of the same
  dtype; the old "empty object with a real buffer" behaviour is gone.
- **`@=`** is a whole-object copy adopting the RHS dtype, shape, metadata and
  values; there is no cross-kind conversion matrix.
- **`is_match`** returns `False` for differing dtype/metadata (it no longer
  raises `TypeError` across variants); a non-`LatData` argument still raises
  `TypeError`.
- **Uniform API:** all six `DataType` members expose `show`, `qnorm` and the
  same non-arithmetic method surface; the old RealD-only method absence is
  gone. Inappropriate calls raise `TypeError` (`show`/`qnorm` work for all
  six).
- **Python arithmetic and `set_zero()` removed:** `LatData` no longer defines
  `__add__`/`__radd__`, `__sub__`/`__rsub__`, `__mul__`/`__rmul__`,
  `__iadd__`/`__isub__`/`__imul__`, `__neg__`, `__pos__`,
  `__array_priority__` or `set_zero()`. `__array_ufunc__ = None` and the
  Cython `__getbuffer__` buffer protocol remain. Use a writable zero-copy view:
  `view = np.asarray(ld)`; `view[...] = 0`, `view += other_view`,
  `view -= other_view`, `view *= factor`, and for complex negation use
  `view[...] = -view` (not `*= -1`, which can change signed-zero bits).
  `to_numpy()` is an owning copy and must not be used for in-place work.
  View arithmetic follows NumPy: check dtype and metadata explicitly with
  `ld1.dtype == ld2.dtype` / `ld1.is_match(ld2)`, expect NumPy broadcasting,
  casting, overflow and `np.ndarray` results, not `LatData` objects or
  metadata propagation; direct NumPy ufuncs on a bare `LatData` still raise
  `TypeError` because `__array_ufunc__ = None`. The generic `q.set_zero(obj)`
  helper still works for Fields and matrices but no longer works for
  `LatData`.
- **Default C++ integer arithmetic:** C++ `LatDataT<T>` free arithmetic and
  in-place `glb_sum_in_place` use ordinary C++/MPI `Int`/`Long` arithmetic
  instead of Python/NumPy modulo-wrap emulation. The old
  `int32_wrap_*`/`int64_wrap_*` helpers and their Cython declarations are
  removed; overflow behavior is not pinned or wrapped (signed C++ overflow is
  undefined behavior, and MPI integer reduction overflow is not guaranteed to
  wrap). There are no `DataView` arithmetic/mutator kernels; `DataView` is
  read/write through its public fields, and Python arithmetic uses NumPy's
  dtype/casting/overflow rules through the writable view. Cast/`astype`
  semantics, two's-complement payload bytes and shape/stride guards are
  unchanged. `qnorm` is approximate-only (a double accumulator for all dtypes;
  Python always returns float), so the former exact integer qnorm is gone.
- **View guards:** guarded operations raise `BufferError` (not `ValueError`);
  `load_str` is now guarded like the other mutators.
- **`load`/`load_node`/`load_str`** return `self` (old code that ignored the
  return value still works).
- **`repr(ld)`** is `LatData(dtype=DataType.<member>, shape=...)`.
- **No `to_xarray`** (already absent).
- **No `is_complex=` inputs:** `set_info`, `set_dim_sizes`, `from_numpy`,
  `from_list` and generic `mk_lat_data` take `dtype=` only. `is_complex()` is
  still available as a query derived from dtype.

---

## Old→new Python mapping

| Old | New |
|---|---|
| Old bare `LatData()` (real `float64` scalar storage) | `LatData(dtype=DataType.RealD)` — new `LatData()` is `DataType.ComplexD` |
| Old `LatData()` + `from_numpy(arr)` with default complex target | `LatData().from_numpy(arr)` (target `DataType.ComplexD`; shape adopted) |
| Old real-double `from_numpy(..., is_complex=False)` | `LatData(dtype=DataType.RealD).from_numpy(arr)` or `LatData().from_numpy(arr, dtype=DataType.RealD)` on a scalar initializer |
| Old `LatDataRealF()` bare (old bare real `float32`) | Removed shim; use `LatData(dtype=DataType.ComplexF)` for complex or `LatData(dtype=DataType.RealF)` for real |
| Old `LatDataRealF()` + default shape initialisers | `LatData(dtype=DataType.ComplexF)`, or `dtype=DataType.RealF` for real |
| Old `LatDataInt()` / `LatDataLong()` | `LatData(dtype=DataType.Int)` / `LatData(dtype=DataType.Long)` |
| `mk_lat_data(info, is_complex=True)` | `mk_lat_data(info)` (default `DataType.ComplexD`) |
| `mk_lat_data(info, is_complex=False)` | `mk_lat_data(info, dtype=DataType.RealD)` |
| `mk_lat_data_real_f(info, is_complex=True/False)` | `mk_lat_data(info, dtype=DataType.ComplexF)` / `dtype=DataType.RealF` |
| `mk_lat_data_int(info)` / `mk_lat_data_long(info)` | `dtype=DataType.Int` / `dtype=DataType.Long` |
| `set_dim_sizes(sizes, is_complex=False)` on RealD/RealF | `set_dim_sizes(sizes, dtype=DataType.RealD)` / `DataType.RealF` on a shape-`()` scalar, or construct with that dtype |
| `set_info(info, is_complex=False)` on RealD/RealF | `set_info(info, dtype=DataType.RealD)` / `DataType.RealF` on a shape-`()` scalar |
| `from_list(vals, is_complex=False)` on RealD/RealF | construct/initialise with the target dtype, then `from_list(vals)` |
| `load_lat_data_real_f(path)` | `load_lat_data(path)` (auto dtype; old `.latf` files read as `DataType.RealF`/`DataType.ComplexF`) |
| `load_lat_data_int(path)` / `load_lat_data_long(path)` | `load_lat_data(path)` (auto dtype) |
| `LatDataRealF().load(path)` | `LatData().load(path)` (auto-inferred `.lat` dtype/shape) |
| `monitor = LatDataRealF(); monitor @= corr` | `monitor = corr.astype(DataType.ComplexF)` or `monitor = LatData(dtype=DataType.ComplexF); monitor.from_numpy(corr.to_numpy())` |
| `isinstance(x, LatDataInt)` | `x.dtype == DataType.Int` (or `isinstance(x, LatData)` for the base) |
| `ld.dtype == "int32"` / `ld.dtype == np.int32` | `ld.dtype == DataType.Int`; use `ld.to_numpy().dtype` or `np.asarray(ld).dtype` for NumPy dtype comparisons |
| `astype("complex64")` | `astype(DataType.ComplexF)` |
| `dtype="float64"` / `dtype=np.float64` | `dtype=DataType.RealD` |
| `x.is_complex()` | unchanged (derived from dtype) |
| `x.is_shaped()` | removed; use `x.is_scalar()`/`x.is_empty()` or `not x.is_empty()` |
| `ld.set_zero()` | `view = np.asarray(ld); view[...] = 0; del view`, or construct a new zero object |
| `ld1 + ld2`, `ld1 - ld2`, `ld * factor`, `-ld`, `+ld`, `ld += other`, `ld -= other`, `ld *= factor` | copy (for out-of-place use) then writable `np.asarray(ld)` view with `+=`/`-=`/`*=`/`view[...] = -view`; NumPy broadcasting/casting rules apply and results are `np.ndarray`, not `LatData` |
| Former `qlat_utils.data` wrapper class | removed; use `LatData` and writable NumPy views; the module's helper functions remain |
| `ld.shape`/dims with hidden re/im | `shape`/`ndim()`/`info()` are logical only; the trailing `re-im` dimension exists only in the `.lat` encoding |
| Old `.lat` files written by old qlat | **readable** by the generic loader (all four element-kind headers) |
| Old dictionary/`v1`-bytes, 5-element and typed-class pickle states | **not readable**; regenerate with the old release (current pickles use the v1 4-tuple state) |
| Old typed Cython ABI (`cdef LatDataX`, typed `.xx`) | not preserved; rebuild external Cython code against the single `LatData` handle and `DataView` |
| Old `is_complex=` method keywords | removed; use `dtype=` with `DataType` |

---

## Removed legacy names

The final API has **no Python shims and no dtype alias strings**. The following
names and inputs are removed:

- Python classes `LatDataRealF`, `LatDataInt`, `LatDataLong`.
- Factories `mk_lat_data_real_f`, `mk_lat_data_int`, `mk_lat_data_long`.
- Loaders `load_lat_data_real_f`, `load_lat_data_int`, `load_lat_data_long`.
- Python `LatData` arithmetic (`__add__`/`__radd__`, `__sub__`/`__rsub__`,
  `__mul__`/`__rmul__`, `__iadd__`/`__isub__`/`__imul__`, `__neg__`, `__pos__`,
  `__array_priority__`) and `set_zero()`; use the writable NumPy view
  (`np.asarray(ld)`) and release it before structural changes.
  `__array_ufunc__ = None` and the `__getbuffer__` buffer protocol remain.
- The former `qlat_utils.data` wrapper class; the module's helper functions
  remain.
- The C++ `DataView` accessors and seven mutators
  (`zero_in_place`, `add_in_place`, `sub_in_place`, `neg_in_place`,
  `mul_in_place_int`, `mul_in_place_real`, `mul_in_place_complex`); use the
  public `DataView` fields for inspection and Python NumPy views for
  arithmetic. C++ `LatDataT<T>` free arithmetic/`set_zero` remain, and generic
  C++ `set_zero` does not accept `DataView`.
- `_DTYPE_ALIASES`, and every string spelling as a `dtype=` input — both old
  canonical/alias strings (for example `"float64"`, `"RealD"`) and the new
  member-name strings when passed to `dtype=`. Use `DataType.from_str` or
  `DataType.from_numpy` to convert external input first.
- The C++ concrete container structs `LatDataComplexD`, `LatDataRealD`,
  `LatDataComplexF`, `LatDataRealF`, `LatDataInt`, `LatDataLong`, and the
  removed C++ `LatDataTypedView` wrapper.
- The unused C++ `LatDataCastMode` enum; the former nested `RawTag` tag and
  its tagged raw constructor; the trivial accessor `LatData::dtype()`; the old
  public LatData exception structs and public status/error-kind enums (with
  their `kind`/`status` fields and accessors); and the trailing-underscore
  fields `data_`, `dtype_`, `kind_`, `status_`, `set_`, `value_`. Use the
  public fields `data`/`dtype`, `MSCGOptionalBool` `set`/`value`, and the
  standard tagged exceptions; `check_consistency(const LatInfo&, DataType)`
  returns an empty string or the raw first metadata error; the public
  `LatData(LatDataPayload&&, DataType)` constructor is the validated payload
  constructor.
- The old `lat-io` header path under
  `qlat-utils/qlat_utils/include/qlat-utils/` (renamed to `lat-data.h`;
  helper/function declarations now live in `lat-data-func.h` with moved
  definitions in `lib/lat-data-templates-impl.h`/`lib/lat-data-templates.cpp`
  and the non-template `LatDim` helpers in `lib/lat-data.cpp`; internal
  limits/MPI declarations live in non-installed `lib/lat-data-internal.h`);
  `lat-data.cpp` and the `lat-data-*` CLI/example names are the current names (the old `lat-io.cpp`/`lat-io-*` names are retained here as historical migration references).

There is no deprecation window or implicit fallback for these names: callers
must update to `DataType` + the single `LatData` class. `.lat` support
comes from the file codec itself, not from the removed typed names. Old pickles
are rejected and must be regenerated with the old release.

---

## `.lat` compatibility and old pickles

The `.lat` **file format is unchanged** and carries no `dtype` field:
the four headers, metadata text,
CRC and trailing-`re-im` payload layout are the same bytes old qlat wrote and
read. Complexness is encoded only at the codec boundary; in-memory storage is
element-typed and logical metadata has no hidden `re-im` dimension. Older
type-specific qlat readers can read new files when the metadata is
old-representable.

New pickles use the 4-tuple state
`("v1", dtype_member_name, dims, data)`. The dtype element is a `DataType`
member name (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`); `dims`
is the logical metadata; `data` is an owning, explicit little-endian, C-order
`np.ndarray` of shape `tuple(dim sizes)` for a non-empty object (0-d for a
scalar) and `None` for every empty/huge-empty shape. There are no
payload/CRC, format or dict fields; the hidden `re-im` dimension is never
present. `__setstate__` requires an exact 4-tuple and validates the version
as the exact string `"v1"`, the dtype member name, the dims names/sizes/labels,
and the exact `np.ndarray` allowlist (canonical little-endian dtype, shape,
C-contiguity; `None` iff empty) before atomically assigning. Old dictionary
and `v1`-bytes states, old 5-element lists, typed-class dicts, unversioned
3-tuples and canonical-NumPy-string dtype states are **not** supported and are
rejected (`ValueError`; `TypeError` for a non-tuple/old dict or list state).
Regenerate old pickles or use `.lat`. The `.lat` bytes and MPI payloads still
use the canonical element-byte image (now a private `qlat::detail` codec);
pickle v1 instead stores the NumPy data array directly. The pickle dtype
element is a serialization detail, while the Python property `LatData.dtype`
is a `DataType`. See
[`qlat_lat_data.md`](../qlat-utils/qlat_lat_data.md#latdata-lat-file-io) for the
file-layout details.

---

## qlat Python/Cython and MPI changes

- `q.bcast_lat_data*` and `q.glb_sum_lat_data*` work for all six `DataType`
  dtypes via `LatData.bcast`/`glb_sum*`; dtype, shape and metadata are
  preserved. `bcast_lat_data_in_place` mutates and returns the same object;
  `bcast_lat_data` copies first. In-place global-sum helpers mutate and return
  the same object; non-in-place helpers return a copy.
- Root handling and collective preflight: the Cython `LatData.bcast` and
  collective `load`/`load_lat_data` build a local error record and call
  `mpi_auto_error` before the public C++ collective. Non-integer/`bool`/array
  roots and invalid path/dtype arguments have priority 4; an out-of-range
  integer root is reported with `ValueError`; a receiver live-view `BufferError`
  has priority 3, so local path/dtype/root errors win over the receiver view.
  Highest priority wins, ties choose the lowest rank, and all ranks raise the
  selected exception/message. Only on empty consensus is the public
  `bcast`/`load` entered. The old local-status helpers
  (`bcast_with_local_status`/`load_with_local_status`) and their plumbing are
  removed. Python `LatData.bcast`/`glb_sum_in_place` return self and
  `glb_sum` returns a copy; the C++ `bcast(LatData&, Int)` and
  `glb_sum_in_place(LatData&)` return `Int` transport codes (0 on success),
  which the wrappers ignore.
- `q.glb_sum` dispatches Python `int` and all `np.integer` scalars through the
  long-integer path; `q.glb_sum_np` accepts all six canonical NumPy dtypes,
  preserves the exact input dtype/shape (including 0-d, empty and
  non-contiguous inputs, restoring non-native byte order), and no longer routes
  `int64` through `float`. Unsupported NumPy dtypes raise `ValueError`;
  non-ndarray input raises `TypeError`.
- Integer global sums (`q.glb_sum*`, `LatData.glb_sum*` and the C++ MPI
  adapters `glb_sum_long_vec_mpi`/`glb_sum_int_vec_mpi`) use the generic
  signed-integer allreduce; the old unsigned-MPI modulo-wrap path is removed.
  In-range integer sums remain exact (including `int64` beyond `2^53`), but
  overflow is not guaranteed to wrap. Python `LatData.glb_sum_in_place` returns
  self and `bcast` returns self; the C++ `Int` transport return is ignored by
  wrappers. See the integer-arithmetic policy in
  [`qlat_lat_data.md`](../qlat-utils/qlat_lat_data.md#integer-overflow-policy).
- `q.DataType` and `q.c.DataType` are the same object as
  `qlat_utils.DataType` (`q.DEFAULT_DTYPE is q.DataType.ComplexD` and
  `q.SUPPORTED_DTYPES` is the six-member tuple). qlat's Python/Cython callers
  pass `DataType` members directly; NumPy APIs inside qlat use
  `DataType.from_numpy(x.dtype)` or `ld.to_numpy().dtype` at the boundary.
- `PointsSelection.to_lat_data()` returns a base `LatData` with
  `dtype=DataType.Int` and the logical `idx`/`mu` layout (first `idx` label
  `"total_site"`, `mu` size 4); `from_lat_data(ld)` validates Python type,
  dtype and that layout. `bcast_via_ld(root)` keeps non-zero-root handling;
  `save_str`/`load_str` preserve the node-0 content contract with a collective
  broadcast. Old `.lati` files remain readable.
- `SelectedPoints*` adapter mapping (the only bridge between the old
  `ElemType` groups and `DataType`):

| Old selected-points `ElemType` group | New `LatData.dtype` | Visible `v` size |
|---|---|---|
| `ColorMatrix` | `DataType.ComplexD` | 9 |
| `WilsonMatrix` | `DataType.ComplexD` | 144 |
| `NonRelWilsonMatrix` | `DataType.ComplexD` | 36 |
| `IsospinMatrix` | `DataType.ComplexD` | 4 |
| `SpinMatrix` | `DataType.ComplexD` | 16 |
| `WilsonVector` | `DataType.ComplexD` | 12 |
| `ComplexD` | `DataType.ComplexD` | 1 |
| `ComplexF` | `DataType.ComplexF` | 1 |
| `RealD` | `DataType.RealD` | 1 |
| `RealF` | `DataType.RealF` | 1 |
| `Long`, `Int64t` | `DataType.Long` | 1 |
| `Int`, `Int32t` | `DataType.Int` | 1 |
| `Int8t`, `Char` | unsupported; no `to_lat_data`/`from_lat_data` | — |
| `Coordinate`, `CoordinateD` | unsupported; no `to_lat_data`/`from_lat_data` | — |

  The logical layout is `idx` x `m` x `v` (no hidden axis is exposed in
  `shape`/`info()`). `from_lat_data` validates non-`LatData` input with
  `TypeError` and dtype/shape/name/size mismatches with `ValueError` before any
  C++ conversion. `SelectedPoints*.ctype` remains the old `ElemType*`
  vocabulary, the C++ containers are `FieldT`/`SelectedFieldT`/
  `SelectedPointsT` behind generic type-erased handles, and Python top-level
  `SelectedPoints` is generic with an `ElemType` tag (no generated concrete
  classes or populated registry). In
  C++ the adapter fills the matching `LatDataT<Element>` container
  (for example `LatDataT<Int>` for `PointsSelection` and the matching
  `LatDataT<ComplexD>`/`ComplexF`/`RealD`/`RealF`/`Long`/`Int` for the
  selected-points groups); Python always exposes the single base `LatData`
  class with the dtype from the mapping above.
- qlat's Cython bindings are handle-based: the Python/Cython layer declares
  `cdef class LatData` wrapping the C++ `LatData` handle and has **no** LatData
  element-typed classes or `.xx` element views. qlat C++ wrapper functions take
  and return the `LatData` handle and internally use `LatDataT<Element>`,
  `LatData::from_typed` and `as_typed<Element>()`; for example the
  selected-points adapter wrappers
  `lat_data_from_points_selection`/`lat_data_from_selected_points` operate on
  the handle. qlat field/matrix element types (`ElemType*`/Field dispatch)
  remain allowed and unchanged.
- The Cython NumPy/allocation paths now use the public C++ factory
  `LatData::from_info(const LatInfo&, DataType)` (exposed as
  `cc.LatData.from_info` through `everything.pxd`). `from_numpy`/`from_list`/
  `astype` allocate an owned zero-filled object through the factory and copy
  through transient NumPy views with `np.copyto(..., casting="no")`;
  `to_numpy` copies from a transient `np.asarray(self)` view; `set_info`/
  `set_dim_sizes` and pickle restore use the factory. The private helpers
  `_any_from_info_and_payload` and `_zero_payload`, the `zlib` import and all
  Cython `encode_payload`/`decode_payload` calls were removed. Public Python
  methods, signatures and error semantics are unchanged.
- `q.contract_pion_field` and `q.contract_chvp3_field` return a base `LatData`
  whose dtype is derived from the C++ result: `DataType.ComplexD` when the
  result is complex (the current pion and HVP tables), `DataType.RealD` for a
  real result. The returned metadata is the C++ table layout (`tsep` for the
  pion, `tsep`/`mu` for the HVP).
- `qlat_scripts.v1.gen_data` uses the generic loader (`load_lat_data`) for both
  `.lati` and `.lat` files; old `.lati` files still infer `DataType.Int`.

---

## FieldT/type-erasure and generic Field handles

This refactor completes the qlat-wide type vocabulary started by DataType:

- **C++ templates renamed.** The typed containers are `FieldT<M>`,
  `SelectedFieldT<M>` and `SelectedPointsT<M>`, guarded by
  `IsBasicFieldType<M>::value` (forward declaration of `SelectedPointsT`
  defaulted; definition `QLAT_ENABLE_IF_ND`). The 15 public field elements are
  `ColorMatrix`, `WilsonMatrix`, `NonRelWilsonMatrix`, `IsospinMatrix`,
  `SpinMatrix`, `WilsonVector`, `ComplexD`, `ComplexF`, `RealD`, `RealF`,
  `Long`, `Int`, `Char`, `Coordinate`, `CoordinateD`. The single-precision
  matrix/vector `*F` types are internal compatibility specializations with
  `dtype=DataType::None`, not public field tags; `ManyMagneticMoments` is a
  qlat internal `SelectedPointsT` element (`dtype=None`) in `projection.h`,
  and `RngState` has a qlat-local compatibility-only specialization in
  `field-rng.h` (`value=true`, `is_complex=false`, `dtype=DataType::None`,
  `ElementaryType=RngState`, `get_type_name()=="RngState"`; not canonical and
  not exposed through the Python Field registry). Derived templates such as
  `FieldM` inherit `FieldT<M>`.
- **Bare C++ names are type-erased handles.** `Field`, `SelectedField` and
  `SelectedPoints` are non-template runtime handles over a `FieldElemType`
  (`DataType`) tag plus `std::variant` (`FieldPayload`/
  `SelectedFieldPayload`/`SelectedPointsPayload`) of the 15 canonical typed
  classes. Constructors are default or take `(elem_type, geo/multiplicity)` /
  `(elem_type, fsel/psel, multiplicity)` / `n_points`/`points_dist_type`;
  `DataType::None` or unsupported tags throw tagged
  `std::invalid_argument` (`"ValueError: Field: ..."`). `from_typed<M>` shares
  the typed payload, `as_typed<M>()` returns the variant member or throws
  `qerr` on wrong active type; `make_field_handle`/
  `make_selected_field_handle`/`make_selected_points_handle` are wrappers.
  Handle API: `is_initialized`, `get_multiplicity`, `get_geo`, `view()`/
  `view() const`, with `get_n_elems`/`get_fsel` or `get_n_points`/
  `get_points_dist_type`/`get_psel` for selections; `share_*_selection`/
  `clear_*_selection` manage embedded metadata.
- **Copy semantics.** Typed `FieldT`/`SelectedFieldT`/`SelectedPointsT` copy
  construction is cheap shared storage (vector/box share), copy assignment is
  deep, and move is cheap/noexcept. Generic handles copy-construct cheaply
  (variant payload/selection metadata shared), use deep `operator=` via
  `lib/field-handle.cpp` and cheap move. Selection metadata (`fsel`/`psel`) is
  part of the typed object and is shared cheaply on C++ copy construction.
  Python `.copy(is_copying_data=False)` gives fresh zeroed data and **independent**
  `fsel`/`psel` copies with the same geometry/multiplicity/shape;
  `.copy(is_copying_data=True)` deep-copies data. `qlat-ref` mirrors the
  fresh-array-no-data-sharing semantics for `copy(False)`.
- **Python top-level classes are generic.** `qlat.Field`, `qlat.SelectedField`
  and `qlat.SelectedPoints` are generic type-erased classes; constructors are
  `Field(dtype=None, *args, ctype=None, geo=None, multiplicity=None)`,
  `SelectedField(dtype=None, *args, ctype=None, fsel=None, multiplicity=None)`,
  `SelectedPoints(dtype=None, *args, ctype=None, psel=..., multiplicity=...,
  n_points=..., points_dist_type=..., is_reverse=False)`.
  The generated `Field{Type}`/`SelectedField{Type}`/`SelectedPoints{Type}`
  classes and the populated `field_type_dict` registries are **removed**; the
  three legacy dicts remain empty. Domain alias classes (`GaugeField`,
  `GaugeTransform`, `GaugeMomentum`, `Prop`, `SelProp`, `PselProp`,
  `SpinProp`, `FermionField4d`, `CommMarks`) remain as convenience subclasses
  fixing `dtype`/`multiplicity`. Alias tags `Int64t`/`Int32t`/`Int8t`
  canonicalize. Generic handles delegate operations dynamically and implement
  the buffer protocol through `DataView`; `SelectedField`/`SelectedPoints`
  expose restored `to_numpy()`/`from_numpy(arr)` and `SelectedPoints` exposes
  public `init_from_sp_ssp`/`init_from_sf_ssp`.
- **LatData/DataView/DataType.** `LatDataT<T>` payload is `qlat::vector<T>`;
  `LatData` handle copy construction is cheap/shared, assignment deep, move
  cheap, and defaults to `Cpu` memory; the C++ `examples-cpp/lat-data` probe
  checks this shared-copy/deep-assignment contract. `collective_glb_sum_core`
  deep-assigns its working copy (`LatData work; work = ld;`), so
  `glb_sum(const LatData&)` leaves the source and shared aliases unchanged; the
  shared-copy audit also fixed `contract_two_point_wall_snk_function`
  (`contract-pion.h`) and `lat_data_cratio`/`lat_data_cratio_sqrt`/
  `get_wall_src_prop_norm_ratio_compute` in
  `examples-cpp/__load-select-data__/compute-wall-src-prop-norm-ratio.h` by
  deep-assigning their const inputs. The 2-rank `docs-lat_data.py` and
  `lat-data-mpi-collectives.py` examples pass in default and CUDA with
  unchanged references, and the new
  `TestGlbSumLatData.test_glb_sum_method_preserves_source` covers all six
  dtypes at 1 and 2 ranks. `DataView` has eight public fields
  (including `format`), accepts all 15 valid dtypes, derives full shape
  (logical + component shape), leaf itemsize/format and byte strides from
  `dtype_shape`/`dtype_itemsize`/`dtype_format`/`dtype_byte_size` (Char leaf
  `b`, Coordinate shape `(4,)`). `check_dataview_mem_type` accepts
  host-accessible `Cpu`, `Both` and `Uvm`; `Acc`/`CommAcc`/`Comm` and others
  throw tagged `"ValueError: DataView: memory type must be Cpu, Both or Uvm;
  got ..."` for `LatData::view()`, typed/generic field and selection views,
  and Python buffer exports. Python container buffer protocol uses `DataView`;
  `view_count` rejects structural mutation/re-init while a view is live.
  `LatData` defaults to `Cpu` when no explicit mem label is set; field
  payloads follow `get_default_mem_type()` (`Uvm` by default, matching
  `vector`; `q_default_mem_type` overridable) while preserving explicit
  `Uvm`/`Both` labels; `set_mem_type` changes only the payload, not geometry
  boxes.
- **Coordinate containers.** `Coordinate`/`CoordinateD` are supported by the
  generic `Field`/`SelectedField`/`SelectedPoints` init, buffers,
  copy/assignment, swap and `set_zero` (`dtype=ElemTypeCoordinate`/`ElemTypeCoordinateD`;
  no generated concrete classes and no populated dicts). Arithmetic, random
  initialization, I/O, `qnorm`/collectives and `to_lat_data`/`from_lat_data`
  are guarded out/not supported for these elements. `Char` remains an explicit leaf format (`b`) and does participate
  in the supported scalar/matrix adapter groups where documented.
- **Selected-shuffle names.** C++ local view variables were renamed to
  `sp0_vec`/`sp_vec`; docs and audits should not mention the old
  `view0_vec`/`view_vec` names.

Implementation evidence for the current generic-handle/CUDA-memory, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both and `IsBasicFieldType<uint8_t>` removal pass is the compressed-eigen Char build: the final default build (`tmp/task-uint8-default5.log`, exit 0, 11 builds, docs derivation included) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.58 s and links result `/nix/store/ibyfnjjlqgnb6spzy3p7537gld68zgqs-qlat-jhub-env`; qlat-utils is cached there from the passing `tmp/task-uint8-default3.log` check **694 passed, 3083 subtests** in 9.41 s, and the direct final-env run (`tmp/task-uint8-qlat-utils-final.log`) reports **694 passed** in 8.86 s (no subtest count in the direct environment). The `IsBasicFieldType<uint8_t>` compatibility specialization is removed and `IsBasicDataType<uint8_t>` is retained for raw bytes; `CompressedEigenSystemData` now derives from `FieldT<Char>`, with the four compressed-eigen byte I/O boundaries in `commpressed-eigen-io.cpp` using `Vector<Char>`/`ConstVector<Char>` and `uint8_t` views. The updated guards assert `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`; `test_lat_data_compat.py` data-type header compatibility counts are now 9 `value=true` and 5 `is_complex=false` (10->9, 6->5) with `assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)`, and `test_lat_data.py` updates its `is_complex=false` count 6->5 plus the same assertNotIn (no new tests/examples; test counts are unchanged). The targeted `CompressedEigenSystemData` probe compiles and runs clean (`tmp/task-uint8-compressed-probe-compile-final.log`, `tmp/task-uint8-compressed-probe-run-final.log`, CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`), exercising init, `get_elem` byte alias, all four adapted boundaries and the trait checks. No CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the source state's final lint and diff checks are clean (`tmp/task-uint8-lint-final.log`: `No changes needed.`; `tmp/task-uint8-diffcheck-final.log`); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. Test details: qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new test) and qlat-utils remains **694 tests / 3083 subtests** (22 modules). The uint8_t-removal guards in `test_data_view_error_taxonomy.cpp` (new static_assert) and `test_lat_data_compat.py`/`test_lat_data.py` (header `value=true` 10->9, `is_complex=false` 6->5, and `assertNotIn` for the removed field trait; `test_lat_data.py` also has lint normalization only) pass; existing test details: qlat-utils `TestExtendedDataTypeClass` (2 tests: `test_extended_members_and_derived_metadata`, `test_extended_aliases_and_latdata_rejection`); qlat `test_ref_parity.py` has 46 tests including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` (2 subtests for spatial/time smearing); `TestCoordinateContainers` (4 tests: `test_elemtype_metadata_and_type_classes`, `test_generic_dtype_forms_and_removed_factory_names`, `test_coordinate_field_buffers_copy_and_assign`, `test_coordinate_selected_field_and_points_buffers`), `TestGenericFieldCythonGuards` (2 tests: `test_no_templated_cython_field_declarations`, `test_field_handles_are_generic_non_template_classes`), `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py`'s `test_copy_without_data_allocates_fresh_metadata_preserving_objects` and C++ `test_geometry_box_both_lifecycle` harness, and `TestGlbSumLatData.test_glb_sum_method_preserves_source` (all six dtypes, 1 and 2 ranks) with the extended `test_glb_sum_copy_all_dtypes_and_shapes` source-preservation assertion after `q.glb_sum` dispatch. The C++ `examples-cpp/lat-data` probe continues to verify shared copy construction and independent deep assignment. Previous evidence is historical: the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `tmp/task202f-smear-fix-cuda1.log`, `tmp/task202f-smear-fix-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes (`tmp/task202f-smear-fixed-default.log`, `-cuda.log`, `-cudasupport.log`, checkdiff files 0 bytes), 2-rank `prop-smear`/`smear-api` passes (`tmp/task202f-prop-smear-{cuda,cudasupport}.log`, `tmp/task202f-smear-api-{cuda,cudasupport}.log`) and the new `TestSmearParity` pre-fix CUDA/cudasupport failures (`tmp/task202f-newtest-prefix-{cuda,cudasupport}.log`) vs post-fix 1/2-rank passes (`tmp/task202f-newtest-default.log`, `tmp/task202f-newtest-2rank-{default,cuda,cudasupport}.log`); the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with its 2-rank targeted `glb_sum` 11 passed/55 deselected, full 2-rank `test_lat_data.py` 66 passed per rank and 2-rank `docs-lat_data.py`/`lat-data-mpi-collectives.py` passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14 s / 38.02 s, qlat 193+2 skipped/584 in 7.75 s / 22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10
log (`tmp/build-current10.log`: qlat-utils 694/3083 in 9.81 s, qlat 192+2
skipped/584 in 7.72 s) and build20 log (`tmp/field-generic-build20.log`:
qlat-utils 694/3083 in 9.14 s, qlat 188+2 skipped/572 in 6.97 s; its docs
derivation failed on stale concrete-class autosummary) are historical.


## C++ migration

### `LatDataT<Element>`, the `LatData` handle, and element helpers

C++ **in-memory storage** is element-tagged: `LatDataT<Element>` is the only
container template, with the six element tags `ComplexD`, `RealD`,
`ComplexF`, `RealF`, `Long`, `Int`. There are no per-element container structs
and no aliases for the removed names.

| `DataType` | C++ element tag | Canonical NumPy dtype | C++ container |
|---|---|---|---|
| `DataType.ComplexD` | `ComplexD` | `complex128` | `LatDataT<ComplexD>` |
| `DataType.RealD` | `RealD` | `float64` | `LatDataT<RealD>` |
| `DataType.ComplexF` | `ComplexF` | `complex64` | `LatDataT<ComplexF>` |
| `DataType.RealF` | `RealF` | `float32` | `LatDataT<RealF>` |
| `DataType.Long` | `Long` | `int64` | `LatDataT<Long>` |
| `DataType.Int` | `Int` | `int32` | `LatDataT<Int>` |

- Free arithmetic on `LatDataT<T>` returns `LatDataT<T>` (not a handle).
- Element-type classification/mapping is the `IsBasicLatDataType<M>` trait
  (primary in `type-traits.h`, six full specializations in `data-type.h`;
  `value`, `is_complex`, `dtype`, `ElementaryType`, `get_type_name()`; see
  the C++ naming notes above). Unsupported types get `value=false`,
  `dtype=DataType::None` and `ElementaryType=IsBasicDataType<M>::ElementaryType`
  (`char` -> `Char`); `IsBasicLatDataType<DataType::None>` is invalid template
  syntax because `None` is an enum value.
  The `LatDataT` class-head
  `QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` guard and its
  in-class `static_assert`, `from_typed`/`as_typed`, and the unguarded free
  element helpers use `IsBasicLatDataType<T>::value`; `from_typed` uses
  `IsBasicLatDataType<T>::dtype`. The former public
  `LatDataElementTraits` struct/specializations are removed; the public
  replacement is `IsBasicLatDataType`. `IsLatDataElement<T>` and
  `is_lat_data_element_v<T>` were removed. The old `IsConcreteLatData`,
  `ConcreteLatDataFromElement` and `AlwaysFalse` helpers are removed. Generic
  `IsDataVectorType`/`IsDataValueType`/`IsGetDataType` infrastructure remains
  (primary definitions are now in `type-traits.h`; specializations stay in
  their original headers), but the unused
  `IsDataVectorType<LatDataT<T>>` specialization was removed;
  `LatDataT<T>` operations use the dedicated `lat-data-func.h` overloads (see
  the header/instantiation bullet below). External
  generic code relying on `is_data_vector_type<LatDataT<T>>()` or
  `is_get_data_type<LatDataT<T>>()` (or generic data-vector SFINAE helpers)
  needs those dedicated overloads; this is a header-level source break, not a
  library ABI change.
- **Namespace removal:** the `qlat::latdata` namespace is removed. The nine
  public functions `is_valid_dtype`, `dtype_is_complex`, `dtype_is_integer`,
  `dtype_name`, `dtype_from_name`, `can_cast`, `check_consistency`, `cast`
  and `qnorm` are now directly in `namespace qlat` with unchanged names and
  signatures; no public types/constants moved. The private codec and helpers
  (`encode_payload`, `decode_payload`, `is_valid_utf8`, existing detail
  helpers) are in `qlat::detail`; Cython extern blocks were merged into
  `namespace qlat`. The old `qlat::latdata::*` symbols disappear, so external
  callers and Cython extensions must be rebuilt.
- **Headers and explicit instantiation:** the minimal installed
  `qlat-utils/qlat_utils/include/qlat-utils/lat-data.h` includes
  `<qlat-utils/complex.h>`, `<qlat-utils/data-type.h>` and
  `<qlat-utils/type-traits.h>` directly plus the prerequisites needed to
  define `LatData` (`LatDim`/`LatInfo`, `LatDataT`'s definition,
  `LatDataPayload` and `DataType` via `data-type.h`), and forward-declares
  `DataView` and `QFile`; include `data-view.h`/`qar.h` explicitly when using
  `view()`/QFile methods. `lat-data.h` also declares the public static factory
  `LatData::from_info(const LatInfo&, const DataType)` (defined in
  `lib/lat-data-any.cpp`), which validates dtype/metadata and allocates an
  owned zero-filled container of the requested dtype, preserving names/labels
  (scalar one element; empty/huge-empty zero elements without NumPy or
  payload-byte conversion). The installed `lat-data-func.h` includes
  `lat-data.h` and holds the declarations (including the 5 non-template `LatDim`
  helpers and `get_data`/`get_data_const`, `lat_data_get`/`lat_data_get_const`,
  `glb_sum_in_place`, `bcast`, `glb_sum`, `LatDataT` `qnorm`,
  `check_consistency`, `cast`), plus the 5
  open-`VecS` and 3 complex-factor header templates. It has **no public
  header constants, public status/error enums or exception structs**: the four
  header/glimpse strings are hidden constants in private
  `lib/lat-data-internal.h`/`lib/lat-data-file.cpp`, and the MPI
  status/priority protocol is private. The closed helper definitions (including
  `get_data_const`), 5 `LatDataT` member definitions and 3
  `LatData::as_typed`/`from_typed` definitions live in the private
  non-installed `qlat-utils/qlat_utils/lib/lat-data-templates-impl.h` with
  explicit instantiations in `lib/lat-data-templates.cpp`; the 5 non-template
  `LatDim` helpers (`lat_info_size`, `lat_dim_idx(Long)`, `idx_name`,
  `operator==`, `operator!=`) are `API` definitions in `lib/lat-data.cpp`. The
  header has 0 `inline ` definitions, 0 `LatDataT<T, B>::` definitions and 0
  `QLAT_ENABLE_IF_ND` occurrences; `lat_info_size` and `lat_data_size` keep
  their `= 0` defaults only in the header declarations. The non-installed
  `qlat-utils/qlat_utils/lib/lat-data-internal.h` holds the metadata/shape
  limits, MPI descriptor, header constants, `qlat::detail::is_valid_utf8` and
  the hidden private payload codec declarations
  `qlat::detail::encode_payload`/`decode_payload`;
  there is no compatibility shim, so callers include `lat-data-func.h`
  explicitly. The public `encode_payload`/`decode_payload` declarations are
  gone from installed headers and `everything.pxd`; their definitions remain
  in `lib/lat-data-any.cpp` for the private `.lat`/MPI codec and C++ `cast`.
  The existing 14 element-helper families remain declared with
  `extern template` declarations for the six types in `lat-data-func.h` and
  defined in `lib/lat-data-templates.cpp` through the private impl; the moved
  closed helpers (including `get_data_const`), members and
  `as_typed`/`from_typed` are explicitly instantiated for all six types.
  `LatDataT` uses the direct class-head guard
  `template <typename T, QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)>`
  (`struct API LatDataT`), adding a second defaulted bool class parameter; its
  in-class `static_assert` is retained, layout is unchanged, and `LatDataT<T>`
  uses stay unchanged via the default. All 29 element-helper templates and 14
  split definitions are unguarded plain functions; the 5 `LatDataT` member
  definitions use `QLAT_ENABLE_IF_ND`
  (`IsBasicLatDataType<T>::value B`) and the 3 complex-factor operator
  definitions use `QLAT_ENABLE_IF_ND(is_complex<T>()) B` in the impl (8 uses,
  0 in the header). The removed `LatDataElementReturn<T, R>` alias is asserted
  absent by the static guards, so unrelated explicit template calls (for
  example `qnorm<ColorMatrix>`) still fail to match instead of instantiating
  `LatDataT<T>`. The defaulted bool class parameter changes `LatDataT` class
  arity and mangled names — default uses mangle as `LatDataT<T, true>` — so
  this requires a full rebuild; only the default `B=true` specialization is
  explicitly instantiated (`B=false` is an implementation-detail default with
  no current use); function parameter lists, calling conventions, data layout
  and explicit `<T>` calls are preserved.
- **Generic type traits and Sprng guards:** the installed self-contained
  `type-traits.h` includes `<qlat-utils/qacc.h>` (retained for
  installed-header compatibility), `<cstdint>`, `<string>` and
  `<type_traits>`, and owns the defaulted `QLAT_ENABLE_IF`
  (`std::enable_if_t<(X), bool> = true`), its no-default `QLAT_ENABLE_IF_ND`
  (`std::enable_if_t<(X), bool>`) macros, and the seven generic primary trait
  structs (`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`,
  `IsGetDataType`, `IsDataContainerType`, `IsBasicLatDataType`,
  `IsBasicFieldType`) in `namespace qlat`; all specializations remain in
  their original headers (`IsDataContainerType` in qlat vector-utils,
  `IsBasicLatDataType` and the 15 canonical `IsBasicFieldType`
  specializations in `data-type.h`). `IsDataContainerType` (former `GetBasicDataType`, removed
  with no alias) has primary `value=false`/`ElementaryType`/`get_type_name()`
  and ten wrapper specializations with conditional `value` from
  `IsBasicDataType` (`GaugeFieldT` uses `ColorMatrixT`, `Propagator4dT` uses
  `WilsonMatrixT`; unsupported-inner wrappers are false).
  qlat-utils `types.h` stays 37 `IsBasicDataType` (net composition: generic
  `WilsonVectorT<T>` partial added and dormant `ColorMatrixT<RealDD>` full
  specialization removed) + 2 `IsDataValueType`; `IsDataVectorType` has 10
  specializations (8 in `utils.h`, including `ConstVector`/`ConstArray`; 2 in
  `vector.h`: `vector`, `box`). With the qlat-level Geometry registration this
  is 71 specializations total.
  The new installed qlat-level `qlat/qlat/include/qlat/type-traits.h` includes
  only `<mpi.h>` and `<string>` and defines the `IsMpiDataType` primary;
  `qlat/mpi.h` includes it and retains the five specializations (`int8_t`,
  `int32_t`, `int64_t`, `RealF`, `RealD`) plus its helpers.
  `qlat::is_same` and `qlat::is_same_v` do not exist; use `std::is_same_v`
  directly with a direct `<type_traits>` include (152 direct uses). On NVCC
  use is value-only (`if constexpr`, static asserts, macro conditions);
  ODR-use, address, reference and function-pointer use in device code is
  unsupported. In source code (excluding test guards) there are
  100 `QLAT_ENABLE_IF` uses and 28 `QLAT_ENABLE_IF_ND` uses: the 8
  LatDataT-related ND uses are in the private impl (5 `LatDataT` member
  definitions and 3 complex-factor definitions; 0 in the LatData header), and
  the 16 qlat-level ND uses are in `core.h` (the `SelectedPoints` definition
  plus 15 out-of-line `Field`/`SelectedField`/`SelectedPoints` definitions),
  with the remaining 4 ND uses in `handle.h` (the `ConstVector`/`ConstArray`
  definitions plus the out-of-line `Vector::as_const`/`Array::as_const`
  definitions) and 0 direct `std::enable_if_t` function guards. The qlat-level
  `IsBasicDataType<Geometry>` specialization (qlat `core.h`, immediately
  after `Geometry`) mirrors `RngState` and makes
  `IsDataValueType<Geometry>::value` true with no direct specialization
  (`IsDataVectorType<Geometry>`/`IsGetDataType<Geometry>` also derive true);
  the
  `FieldT`/`SelectedFieldT` class heads and defaulted `SelectedPointsT`
  forward use `QLAT_ENABLE_IF(IsBasicFieldType<M>::value)`, and the
  `SelectedPointsT` definition plus those 15 out-of-line definitions use
  `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)`; no derived guards are
  added, and default uses mangle as `FieldT<M, true>` etc. (full rebuild
  required). The `SprngSha256` constructor
  and `seed` remain template-head `QLAT_ENABLE_IF` guards; the constructor's
  `std::is_same_v<Sseq, SprngSha256>` condition is double-parenthesized
  because the macro takes one argument, and `seed` uses
  `QLAT_ENABLE_IF(std::is_class<Sseq>::value)` with a `void` return.
- **Inherited data-container constraints:** `handle.h` provides unguarded
  generic bases `HandleGeneric`, `ConstHandleGeneric`, `VectorGeneric`,
  `ConstVectorGeneric`, `ArrayGeneric`, `ConstArrayGeneric`; `vector.h`
  provides `vectorGeneric`/`boxGeneric`. The memory API (alignment/chunk/
  cache/MemType helpers, `MemoryStats`/`MemCache`, alloc/free/copy/set,
  `clear_mem_cache`/`clear_all_caches` and `displayln_malloc_stats`) moved to
  the new installed `memory.h`; `vector.h` includes `memory.h`,
  `qacc-func.h`/`cache.h` include `memory.h` (`cache.h` no longer includes
  `vector.h`), and `lib/vector.cpp` includes `memory.h` and `qacc-func.h`.
  No API/ABI change resulted; include `memory.h` directly for memory APIs or
  `vector.h` for the containers. Public data wrappers are constrained
  derived classes: `Handle<M, B>`, `ConstHandle<M, B>`, `Vector<M, B>`,
  `ConstVector<M, B>`, `Array<M, N, B>`, `ConstArray<M, N, B>`, `vector<M, B>`
  and `box<M, B>` (B defaulted true; class head
  `QLAT_ENABLE_IF(IsDataValueType<M>::value)`, third parameter after `N` for
  `Array`/`ConstArray`). `ConstVector`/`ConstArray` are forward-declared with
  `QLAT_ENABLE_IF` and defined with `QLAT_ENABLE_IF_ND(...) B`;
  `Vector::as_const()` and `Array::as_const()` are out-of-line ND definitions
  with `B`. Constructors are inherited via `using Base::Base`, special members
  are defaulted, and explicit base conversions are provided. `ConstHandle`
  from `Handle`, `ConstVector` from `Vector`/assignment and `ConstArray` from
  `Array`/assignment are one-way conversions; `Vector::as_const()` returns
  `ConstVector`, `Array::as_const()` returns the new `ConstArray`, and the
  `ConstVector`/`ConstArray` `as_const()` return themselves; no reverse conversion
  exists. `Array` is also constructible from and assignable from `Vector<M>`
  (requiring `N == vec.size()`). `Vector`/`ConstVector` remain 16-byte views;
  `Array`/`ConstArray` are pointer-sized standard-layout views
  (`offsetof(..., p)==0`), and
  `ArrayGeneric` is access-only (constructors, `operator[]`, `data`, `size`,
  `data_size`, `as_const`, view assignment; no arithmetic, storage, resize,
  variable-length behavior or `get_data`). Defaulted bool parameters change
  class arity and mangled names (`Handle<M, true>`, `Vector<M, true>`,
  `ConstVector<M, true>`, `Array<M, N, true>`, `ConstArray<M, N, true>`,
  `vector<M, true>`, `box<M, true>`), requiring a full
  qlat/Cython/dependent-example rebuild; the `Handle`/`Vector`/`Array` view
  layouts are unchanged, while the owning `vector`/`box` embed
  `vectorGeneric`/`boxGeneric` (task-260/task-262: `vectorGeneric` has
  `MemoryView memory_view` + `n`, CPU-only 24 bytes and CUDA/HIP 32 bytes;
  `boxGeneric` has `MemoryView memory_view`, CPU-only 16 bytes and CUDA/HIP 24
  bytes; no inline `Memory`; an ABI change), and the Field/selection wrappers
  embedding them change layout with them. `handle.h` includes
  `type-traits.h` and needs `IsDataValueType<M>` specializations visible before
  public wrappers are instantiated: include `types.h` (or a header including it)
  first; generic bases remain usable without data traits. Cython/pxd
  declarations keep the public data containers; `vector[T]` exposes `Long n`
  and its methods (no `memory_index`), while `box[T]` exposes no fields (no
  `memory_index`, `n` or size accessor), and Cython code uses
  `data()`/`size()`/`get_memory_index()` instead of the former `.v.p`/`.v.n` (as
  `qm_action.pyx` does). Non-data `Handle`/`ConstHandle` declarations were
  migrated to the generic bases, and callers needing a public `Vector<M>`
  parameter construct it explicitly. All 33 `box<Geometry>` uses remain on
  public `box`; the 16 concrete non-data boxes use `boxGeneric`. No new
  `get_data`/`get_data_const` overloads were added; the existing 19 mutable
  and 19 read-only overloads keep their signatures. Default `box`/`boxGeneric`
  use `MemType::Both`; in CUDA/HIP that is dual CPU+Acc storage, so host writes
  after construction update only the CPU copy until sync. `prop_smear` fills
  `mom_factors_v` before constructing its default-`Both` `mom_factors` box; the
  audit found no other mutable host-written generic box (other boxes use
  explicit Acc or Uvm/read-only, and geometry boxes use Both helpers).
- **`Memory` public surface, `MemoryView` and internal memory bank (task-242, task-250, task-253, task-260, task-262):**
  The installed `memory.h` is now the minimal public memory header (162 lines)
  and includes `config.h`, `env.h`, `qacc.h`, `qassert.h`, `timer.h`, `<cstddef>`
  and, at the end, `<qlat-utils/memory-device.h>` (the installed internal
  `memory-device.h`, 146 lines, is listed next to `memory.h` in
  `qlat-utils/qlat_utils/include/qlat-utils/meson.build`, includes `memory.h`
  and holds the `qacc`/device inline definitions, so both include orders are
  self-contained and no non-installed header is included by an installed
  header); the guarded `<malloc.h>` moved with `displayln_malloc_stats` to
  `lib/cache.cpp`. It exposes only `MemoryView`, `get_alignment`, the MemType
  helpers, `alloc_mem`/`free_mem`/`copy_mem`/`set_mem`,
  `get_copy_exec_mem_type(dst, src)`, `sync_after_write(MemoryView&, exec)`,
  `clear_mem_cache`/`clear_all_caches` and `displayln_malloc_stats`; `Memory`,
  `MemoryStats`/`get_mem_stats`, `MemCache`/`mk_mem_cache_vec`/`get_mem_cache`,
  `alloc_mem_alloc`/`free_mem_free`, the tuning/stat helpers,
  `MemoryViewMap`/`get_memory_view_map`, the host memory bank and the
  `memory_view_*` lifecycle helpers live in non-installed
  `qlat-utils/qlat_utils/lib/memory-internal.h`. `lib/vector.cpp` and
  `lib/cache.cpp` include it; `lib/vector.cpp` defines the out-of-line
  `MemoryView` host methods, bank, `memory_view_find_bank_slot` and the other
  moved helpers. `vector.h`/`box` use only public `MemoryView` methods, and the
  old `get_memory()` methods are removed. `everything.pxd` no longer declares
  the `Memory` cppclass and keeps only the `memory.h` extern block with
  `displayln_malloc_stats`, `clear_mem_cache` and `clear_all_caches`.

  The installed `memory.h` (162 lines) and `memory-device.h` (146 lines) split
  declarations from device definitions. `memory.h` keeps the `MemoryView`
  layout fields and all public declarations and includes
  `<qlat-utils/memory-device.h>` at the end; `memory-device.h` includes
  `<qlat-utils/memory.h>`, holds the `qacc`/device definitions and declares the
  public `memory_view_find_bank_slot`. The allowlisted `qacc` items are declared
  in `memory.h` and defined inline in `memory-device.h`: `qacc bool
  is_both_dual_mem_type`, `qacc MemType get_storage_mem_type`, and
  `MemoryView`'s `qacc` `data()`, `data_acc()`, `get_p_acc()` and `null()`.
  Device-pass special members are `qacc` declarations under `#ifdef
  QLAT_IN_ACC` in `memory.h` and raw/no-map `qacc` definitions in
  `memory-device.h`; host special members and `clear()` are `API` declarations
  in `memory.h` defined out-of-line in `lib/vector.cpp` under `#ifndef
  QLAT_IN_ACC`. Neither installed memory header has inline function definitions
  or `API inline`; the public-surface guard enforces this and checks the
  allowlisted `qacc` markers and the external-memory tokens. Other
  non-template functions are out-of-line `API` declarations
  (`get_alignment`, `get_mem_type_comm_use_acc`, `is_same_mem_type`,
  `get_eff_mem_type`, `get_comm_mem_type`, `is_same_comm_mem_type`,
  `get_copy_exec_mem_type(MemType, MemType)`, `sync_after_write(MemoryView&,
  MemType)` in `lib/vector.cpp`; `displayln_malloc_stats` in `lib/cache.cpp`;
  `clear_mem_cache`/`clear_all_caches`, `alloc_mem`/`free_mem`/`copy_mem`/
  `set_mem` and the `MemoryView` host/bank/adopt methods out-of-line).

  `MemoryView` has exactly public `Long memory_index = -1`, `void* p = NULL`,
  and `void* p_acc = NULL` only under `#ifdef QLAT_USE_ACC` (16 bytes CPU-only,
  24 bytes CUDA/HIP); it has no `mem_type`, `size`, `n`, refcount or map node,
  is standard-layout and is not trivially copyable. Its bank-facing public
  declarations are `get_slot_mem_type`, `set_mem_type`, `set_slot_mem_type`
  (compatibility alias), `get_slot_size`, `get_slot_ref_count`, `is_slot_owned`,
  `is_slot_external`, `is_slot_empty`, `can_write_slot`, `get_storage_p`,
  `get_storage_p_acc`, `sync_to_acc`, `sync_to_cpu`, `clear_owned_storage`,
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
  `Memory::set_mem_type` rejects external memory with `qerr` including same-type
  and zero-size calls, allows shared owned slots, preserves `ref_count`, relabels
  zero-size or `is_same_mem_type` slots, and for a changed layout allocates/copies
  a temporary `Memory` and swaps. `adopt_external` validates size, positive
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
  mem_type`, `Int alignment = 1`, `bool is_external_memory = false`, then one
  private non-negative `Long ref_count` at the end (friends `MemoryView` and the
  four `memory_view_*` helpers). Its layout remains 40 bytes CPU-only and 48 bytes
  CUDA/HIP with `alignof(Memory) == 8`; it is not part of the installed ABI. The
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
  `Memory::set_mem_type` is a private storage-only friend of `MemoryView` (no
  bank index/map propagation); external memory is rejected with `qerr` (including
  same-type and zero-size calls), shared owned slots are allowed with the
  refcount preserved, zero-size or `is_same_mem_type` slots just relabel, and a
  changed layout allocates/copies a temporary `Memory` and swaps.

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
  storage is placement-constructed/destroyed; handle-bearing metadata requested
  as `Acc`/`CommAcc` uses managed `Uvm` while Cpu/Comm/Uvm targets are kept.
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
  registered live host views; empty slots and index -1 are absent; device
  copies are not registered. Host `qacc_for`/`qacc_forNB` `[=]` closure copies
  register and increment; device copies copy raw fields with no map/refcount
  work and no-op destructors.

  Strict access: host uses `p`, device uses `get_p_acc()`/`p_acc`; a missing
  required pointer gives a tagged host error or device assert with no fallback
  and no `MemType`/Both probe; Cpu/Comm have host only, Acc/CommAcc have Acc
  only in CUDA/HIP (CPU-only `get_p_acc()` is NULL), Uvm has both in CUDA (host
  only in CPU-only), Both has host+Acc in CUDA (host only in CPU-only), typed
  empty/default direct data access errors, while zero-element `get_data*`
  returns an empty `Vector`; box `null()`/empty `get_data*` is empty. All
  `MemoryAcc`, `get_memory_bank_acc*`, `memory_bank_acc*`, per-TU symbol/helper,
  `get_memory_acc` and `qacc_memory_*` mirror APIs are removed; `qacc_forNB`
  launches directly, `qacc_for` keeps `qacc_barrier`, and no RDC is required.
  `qacc_forNB` is asynchronous: callers must not mutate/free captured slots
  until synchronized; last release/`set_mem_type` wait, other mutations need
  caller sync. User `MemType::Uvm` storage and `qacc_MallocManaged` are
  unchanged and unrelated to the removed bank mirror.

  `Field` assignment uses `get_copy_exec_mem_type`/`sync_after_write`;
  `set_field_from_pointer` has no `is_copy`: it shares an existing bank slot
  found by `memory_view_find_bank_slot` (prefers owned; metadata mismatch or
  absent pointer errors), rejects Both and installs fresh geometry.
  `FieldG`/`SelectedFieldG` inherit `Field`/`SelectedField` and own a
  `vector_gpu<M> field_gpu`; for owned `field_gpu` storage,
  `set_ghost_field_pointer` allocates fresh owned `MemoryView` storage with
  `adopt_owned(size, target, alignof(M))`, sets the base `Field::n`, copies the
  legacy `field_gpu` data into it (after `MemoryView::sync_bank()` and
  `copy_mem`), releases the legacy `vector_gpu` buffer through its original
  path, and leaves `field_gpu` a non-owning alias (`is_copy=true`). Raw-pointer/
  `vector_gpu` overload paths and `set_field(FieldT<M>&, M*, ...)` alias external
  storage with `adopt_external` and preserve in-place writeback; external
  aliases do not keep the source allocation alive. `clear_copy` releases the
  base record and clears the external handle without freeing the external
  buffer.
  `FieldG::set_ghost_field`/`SelectedFieldG::set_ghost_field` copy path
  (`copy_data`) uses `data_acc()` under `QLAT_USE_ACC` and `data()` in CPU-only
  builds (where `data_acc()` would error because there is no `p_acc` member).

  Task-262 geometry boxes are always `MemType::Both`: `set_geo_box` keeps its
  `MemType` argument for API compatibility but ignores it and installs a fresh
  owning `Both` Geometry; `ensure_geo_box_both` converts a shared owned slot in
  place (all handles observe `Both`) and copies an external slot into a fresh
  `Both` box; `copy_geo_box_both` shares a box handle then enforces `Both`; and
  `swap_geo_boxes` enforces `Both` on both swapped boxes. `FieldT`/
  `SelectedFieldT` default construction, init, copy/move construction,
  copy/move assignment, generic `Field`/`SelectedField` handles, `FieldSelection`
  `f_rank`/`f_local_idx`, caches and `set_geo_from_psel` install or retain
  `Both`; `set_mem_type` remains payload-only. Geometry handle reuse in
  `FieldBoxT` copy/move/assign/init and swap and `FieldG::set_pointer` uses
  cheap `box<Geometry>` copies and `swap_box_handles`; updates install fresh
  `Both` boxes. In `field_shift_directT`'s local in-place branch
  (`shift_corrected == Coordinate()` with the same field pointer), the temporary
  `buf` pre-sets its field data label to `mem_comm`
  (`buf.field.set_mem_type(mem_comm)`) and installs a fresh `Both` geometry with
  `set_geo_box(buf.geo, geo, MemType::Both)` before deep-copying `fs[iv]`; this
  keeps the temporary geometry host+device accessible for Acc/CommAcc (which has
  no host pointer) and avoids the host `MemoryView::data()` qassert. `field_shift_local`'s read-only `FieldT<M> f0(fs)`
  remains a shared copy, and the single-field `field_shift_direct` wrapper uses
  shared `FieldT<M>(fr)`/`FieldT<M>(fs)` copies instead of the removed `set_view`
  APIs. `vector_field_cast` shares owned bank storage via `vector_share_cast` for
  element vectors and has a `std::vector<FieldT<M>>` overload using `as_type`;
  `vector_to_acc` copies elements and then restores the source `mem_type` instead
  of viewing. The C++ view API retains `as_selected_points()` on
  `PointsSelection`/`Field`/`SelectedField` and `SelectedPoints::as_type<N>()`
  (replacing `view_as_char()`); no Python API name or signature changed.
  Python `copy(is_copying_data=...)` is unchanged.

  Under the task-262 API/static policy, installed headers declare stateful
  getters as `API` declarations with out-of-line definitions and have no
  `API inline`/`API static` function bodies; all 85 `API inline` were removed,
  non-API stateful header functions moved into
  `qlat/qlat/lib/{compute,contract-field,qlat-analysis,qlat-setup,vector_utils_state}.cpp`,
  and `test_api_functions_with_static_state_are_out_of_line` in both packages
  enforces the rule. Deliberate blockers are the QUDA/CPS legacy headers, the
  broken `utils_mcg_reduction.h`, qacc/device/template statics, macro-expanded
  `TIMER*`/`SYNC_NODE`/`Qcheck`, the legacy/unbuilt `qlat-analysis.h`, `old/`,
  `qlat-grid`/`qlat-cps`, and Cython/PXD.

  No bank, map or `MemoryView` internals are exposed to Cython; Cython code uses
  `data()`/`size()`/`get_memory_index()` and never `.memory`. A source-wide
  audit of 83 `.pyx`/`.pxd`/`.pyx.in`/`.pxd.in` files finds zero `p_acc`,
  `memory_bank_alignment`, `memory_bank_`, `memory_index`, `MemoryView` or
  `cppclass Memory`; the qlat-utils guard checks all six tokens in its package,
  and the qlat guard checks `p_acc`. `test_memtype_both.cpp` includes `memory.h`
  before `vector.h` and asserts `MemoryView`/`vector`/`box` layouts (CPU-only
  16/24/16, CUDA/HIP 24/32/24), external adoption/bank-slot sharing, and the
  public API/lifecycle contract (`get_alignment(MemType::Both)` throws and
  non-Both alignments are positive); it no longer asserts a `Memory` layout.
  `test_memtype_both.py` has six tests: the C++ contract, the public-surface
  token/inline-policy guard over installed `memory.h` + `memory-device.h`
  (including `adopt_external`/`is_slot_external`/`memory_view_find_bank_slot`
  and the removal of the old view/bank names), the API/static-state out-of-line
  guard, the standalone `memory.h` compile probe, the `memory-device.h`
  self-contained probe and the expanded Cython/PXD guard. With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`).
  qlat `test_memtype_both_contract.py` has 6 tests and `test_geometry_cow.py`
  has 11 (including `test_no_field_selected_view_apis`, the C++ FieldG
  owned/external alias and `set_field_from_pointer` external-sharing checks, and
  the new copy(False) metadata test); current counts are qlat-utils **694** and
  qlat **197** (Nix 195 passed, 2 skipped, 592 subtests). The previous Memory
  ownership pass had qlat-utils 692 and qlat 186 (Nix 184 passed, 2 skipped,
  564 subtests). The public layouts measured in the previous Memory ownership
  pass remain `MemoryView` 16/24, `vector` 24/32, `box` 16/24 and typed
  `FieldT`/`SelectedFieldT`/`FieldSelection` 56/64/168 CPU-only and
  72/80/216 CUDA/HIP (the current generic handles are separate type-erased
  classes); the task-260 ABI break from inline-`Memory` handles and
  earlier `MemoryAcc` layouts remains historical and requires a full
  qlat-utils/qlat/Cython and dependent-example rebuild. Low-level
  `alloc_mem`/`free_mem`/`copy_mem`/`set_mem` and internal `MemCache`
  add/del/gc still reject Both; `FieldG`/`vector_gpu` guards are retained,
  while `FieldG`/`SelectedFieldG` manual views and `set_field` use external
  bank-slot aliases and keep the slot sizes consistent.
  sizes consistent.

- **Matrix/vector element restriction:** `IsMatrixVectorElementType<T>` in
  `mat-vec.h` is true exactly for `RealD`, `RealF`, `ComplexD` and `ComplexF`;
  `MatrixT` and `MvectorT` class heads use it with a second defaulted bool,
  while their `IsBasicDataType` specializations still derive
  `value`/`ElementaryType` from `IsBasicDataType<T>` (which agrees for those
  four). `IsBasicDataType<WilsonVectorT<T>>` is a constrained generic partial
  specialization (`IsMatrixVectorElementType<ComplexT<T>>::value`):
  `WilsonVectorT<RealD>`/`<RealF>` are data-valued and the public
  `ConstHandle` for them is valid; `WilsonVectorT<RealDD>` is excluded.
  `RealDD` remains a scalar double-double type for vector-utils/tests/ldouble
  and is intentionally not an allowed raw element of `MatrixT`/`MvectorT`;
  the dormant `IsBasicDataType<ColorMatrixT<RealDD>>` full specialization is
  removed.
- **`LatData` is the type-erased handle.** `LatData()` is a shape-`()`
  `DataType.ComplexD` scalar zero; `LatData(dtype)` constructs a scalar of that
  dtype. It is `struct API LatData` with public fields `LatDataPayload data`
  and `DataType dtype`; the public, non-explicit
  `LatData(LatDataPayload&& payload, const DataType dtype_arg)` constructor
  validates and adopts a caller-built payload (the former nested `RawTag` tag
  and its tagged constructor are removed, and `from_typed` uses this untagged
  constructor). The handle stores a `std::variant` over the six
  `LatDataT<T>` containers in `data` plus the authoritative full `DataType` in
  `dtype`.
- `LatData::from_typed<T>(const LatDataT<T>&)` wraps an element-tagged
  container; the template argument may be deduced
  (`LatData::from_typed(ld)`). It takes no dtype argument: the dtype is derived
  from `T` and validated. `LatData::as_typed<T>()` returns a direct
  `LatDataT<T>&` (or `const LatDataT<T>&` on a const handle); a mismatched
  request throws a standard tagged `TypeError` (mapped by the Cython handler;
  there are no public exception structs/status enums). There is no
  `LatDataTypedView`. The
  former `dtype()` accessor is removed (read `ld.dtype`; the Python
  `LatData.dtype` property remains).
- The handle exposes `is_scalar()`, `is_empty()`, `is_complex()`,
  logical-only `info()`, `view()`/`view() const`, and `set_info_in_place(const
  LatInfo&)`. The public metadata has no hidden `re-im` dimension.
- **DataView (C++ public-field struct):** `LatData::view()` returns a
  `DataView` declared in `qlat-utils/qlat_utils/include/qlat-utils/data-view.h`
  (a separate public header; `lat-data.h` only forward-declares `DataView`).
  `DataView` is a `struct API DataView` with **eight**
  public fields: `DataType dtype`, `const void* data`, `void* data_mut`,
  `std::size_t element_count`, `std::size_t itemsize`,
  `std::vector<Long> shape`, `std::vector<Long> strides` and
  `std::string format`. It is a non-template, runtime-typed, non-owning view
  of raw data with no `LatInfo`, names or ownership. `shape` is the full
  Python buffer shape: the logical shape followed by the dtype component shape
  (`dtype_shape`); `strides` are byte strides; `itemsize` is the leaf size
  (`dtype_itemsize`); `format` is the leaf struct format (`dtype_format`;
  `Char` uses `b` explicitly, matrices/vectors `Zd`/`Zf` etc.). All accessors
  and all seven mutators/kernels are removed: read the fields directly, and
  there is no zero/add/sub/negate/scalar-multiply method on `DataView`; Python
  arithmetic uses writable NumPy views. `data` is the const pointer and
  `data_mut` is the const-only marker: it is null for `LatData::view() const`
  and for a default-constructed view, and non-null for a mutable view. The
  default constructor has `dtype == DataType.ComplexD`, null pointers,
  `element_count == 0`, `itemsize == 0`, empty `shape`/`strides` and empty
  `format`. Validating constructors accept every valid non-`None` `DataType`
  (all 15, not just LatData's six scalar tags), derive `itemsize`/
  `element_count`/full shape/strides/format and throw `std::invalid_argument`
  for an invalid dtype, more than 32 dimensions after appending the component
  shape, a negative or oversized dimension (greater than `2^31 - 1`), or
  shape-product overflow; a legal huge-empty shape and a null data pointer
  are accepted. Direct writes to public fields bypass validation, so treat
  them as read-only after construction. `check_dataview_mem_type` is a shared
  host-accessible-memory check: `Cpu`, `Both` and `Uvm` are allowed; `Acc`,
  `Comm`, `CommAcc` and other memory types throw tagged
  `"ValueError: DataView: memory type must be Cpu, Both or Uvm; got ..."`
  (Python `ValueError`), used by `LatData::view()`, typed/generic field and
  selection views, and the Python buffer protocol. The owner must outlive the view and must not be
  structurally replaced while the view is used (C++ has no lifetime guard;
  the Python buffer protocol keeps `view_count`). `LatData::view()` of empty
  data has null pointers and retains the zero dimension, while a
  direct-constructed empty view retains the pointer supplied to its
  constructor and keeps non-negative strides. (Pass a typed
  pointer when constructing a raw view with a null data pointer, since an
  untyped `nullptr` is ambiguous between the const and mutable pointer
  overloads.)
- **Raw-byte `get_data`/`get_data_const`:** `Vector<Char> get_data(const
  DataView& view)` and `ConstVector<Char> get_data_const(const DataView& view)`
  are declared in `qlat-utils/qlat_utils/include/qlat-utils/utils.h` (which
  includes `data-view.h`) and defined out-of-line in
  `qlat-utils/qlat_utils/lib/utils.cpp` next to the `std::string` overloads.
  They are found through `utils.h` or headers that include it; `data-view.h`
  remains standalone and has no `get_data`/`get_data_const`.
  They return flat non-owning `Vector<Char>`/`ConstVector<Char>` views over
  the raw bytes, mirroring the `std::string` overloads, and read `view.data`
  (`data_mut` remains directly available). They are non-template raw-byte
  overloads with no element-type parameter and no Cython/Python API. They
  validate the `DataType`; `element_count == 0` returns an empty view after
  dtype validation; non-empty views validate `itemsize`, require a non-null
  `data` pointer, and reject a byte count that does not fit `Long`; invalid
  metadata throws `std::invalid_argument` (untagged; C++-only) with messages
  prefixed `get_data(DataView)`/`get_data_const(DataView)`.
- **Struct style and field renames:** all qlat C++ record types are plain
  `struct`s with public members and no redundant `public:` (or member
  `private:`/`protected:`) labels. Member order is: support declarations
  required by a non-static data field, then the data members in their original
  order, remaining nested types/enums/aliases/static constants/`static_assert`s,
  constructors/destructor, methods, and friends. Dependency exceptions keep
  required declarations before their data field (for example static
  constants/aliases/nested types before a field) and keep `QFileBase`'s
  virtual destructor in its ABI-required position; non-static data-member
  order is unchanged. `LatData` uses fields `data`/`dtype` and
  `MSCGOptionalBool` uses `set`/`value`; the old `dtype()`/`kind()`/`status()`
  accessors, public exception structs/status enums and trailing-underscore
  field names are removed. Errors use standard tagged exceptions (see the
  error contract above). Cython `cdef class`/`cdef cppclass` syntax is
  unchanged.
- **C++ `LatDataT<T>` arithmetic/set_zero:** free arithmetic on `LatDataT<T>`
  and `set_zero(LatDataT<T>&)` are declared in `lat-data-func.h` and defined
  in the private `lib/lat-data-templates-impl.h` (explicitly instantiated);
  they are independent of `DataView`. The generic C++ `set_zero` does not
  accept `DataView`.
- **Private payload codec:** the canonical little-endian element-byte codec
  (`encode_payload(const LatData&)`, `decode_payload(const LatInfo&, DataType,
  const std::string&)`) is no longer public: its declarations are only in
  non-installed `lib/lat-data-internal.h` in `namespace qlat::detail` (hidden
  visibility), its definitions remain in `lib/lat-data-any.cpp`, and it is
  used by the `.lat`/MPI codec implementations and C++ `cast`. Installed
  `lat-data-func.h` and `everything.pxd` have no codec declaration. The
  `.lat` bytes, MPI wire protocol/descriptor version 1 and golden bytes are
  unchanged; pickle v1 instead stores its NumPy data array, not payload bytes.
- Serialization and collectives: `save(path)` (node-0 only, no-op elsewhere),
  `save_node(path)` (local), `save_str()`, collective `load(path)`, local
  `load_node(path)`/`load_str`/`load(QFile&)`, and the free functions
  `bcast(LatData&, Int)`, `glb_sum_in_place(LatData&)` and
  `glb_sum(const LatData&)` declared in `lat-data-func.h` and defined in
  `lib/lat-data-mpi.cpp`. `bcast` and `glb_sum_in_place` return `Int`
  transport codes (0 on success); `glb_sum` returns a new `LatData`. The
  Python `LatData.bcast`/`glb_sum_in_place` methods return self and
  `glb_sum` returns a copy (wrappers ignore the C++ `Int`). Cython preflight
  runs before public `bcast` and collective `load`/`load_lat_data` through
  `mpi_auto_error`, and the old local-status helpers
  (`bcast_with_local_status`/`load_with_local_status`) are removed; see the
  collective-preflight section in [`qlat_lat_data.md`](../qlat-utils/qlat_lat_data.md#mpi-operations).
  Node helpers `lat_data_save_info(path, const LatData&)` and
  `lat_data_load_sync_node(...)` use the handle. `check_consistency(const
  LatInfo&, DataType)` replaces the old metadata check (empty string = OK).
- **C++17 baseline:** the headers use `std::variant`/`std::visit` and require
  C++17 (`cpp_std=c++17`); C++14/tagged-union copies are not supported.

### Changed/removed C++ surface

- The six concrete containers and `LatDataTypedView` are removed; replace
  `LatDataX` with `LatDataT<X>` and use direct references from `as_typed<T>()`.
- **No hidden-axis helpers:** `LatDataT<T>::is_complex()`/hidden-aware
  `ndim()`, `is_lat_info_complex`, `lat_dim_re_im`, `lat_data_cget`/
  `lat_data_cget_const`, the dual-mode `show_real`/`show_complex` display, and
  the public physical-metadata encode/decode helpers are removed from the
  general API. The `.lat` codec keeps private `re-im` translation only;
  public metadata (`info()`, `show()`, pickle `dims`) is logical-only.
- **Type-erased `.lat` I/O:** all `.lat` file I/O goes through the C++
  `LatData` handle. The old typed file API — `LatDataT<T>::save/load(QFile&)`,
  `lat_data_save_info`, typed `lat_data_load_sync_node` overloads, and the old
  typed `lat_data_load`/`lat_data_save` templates — is removed. Raw in-memory
  value accessors/kernels remain on `LatDataT<T>` for element-typed computation.
- **Default integer arithmetic:** C++ `LatDataT<T>` free arithmetic and
  `set_zero(LatDataT<T>&)` use ordinary C++ `Int`/`Long` operators; `DataView`
  has no arithmetic/mutator kernels (its seven mutators are removed and it
  exposes only public fields), and generic C++ `set_zero` does not accept
  `DataView`. The exported `int32_wrap_add/sub/mul/neg` and
  `int64_wrap_add/sub/mul/neg` helpers (plus the internal `int_to_bits`/
  `bits_to_int` and the Cython `everything.pxd` declarations) are removed; use
  ordinary C++ `Int`/`Long` `+`/`-`/`*`/unary `-` and do not rely on
  overflow results (signed overflow is undefined behavior). Python `LatData`
  arithmetic/`set_zero` are removed; use writable NumPy views, whose
  dtype/casting/overflow rules are NumPy's. The integer `glb_sum` adapters
  use the generic signed allreduce instead of unsigned MPI wrap; overflow is
  not guaranteed there either. Cast/`astype` conversion, payload byte layout
  and shape/stride guards are unchanged. `qnorm` is approximate-only: the
  public `RealD qnorm(const LatData&)` uses a double accumulator for all six
  dtypes, `LatDataT<T>::qnorm` returns `RealD`, and Python `qnorm()` always
  returns float; the former exact integer qnorm is a feature loss.
- **Enums/state:** the four-way `ElementKind` is replaced by the `DataType`
  enum in its LatData-independent, self-contained `data-type.h` header
  (includes `complex.h` for tag visibility, `type-traits.h` for the macros and
  `types.h` for the `IsBasicDataType` mappings, plus
  `<cstdint>`/`<string>`/`<type_traits>`; defines the six full
  `IsBasicLatDataType` specializations whose primary is in `type-traits.h`;
  the old `is_supported_element_by_lat_data<T>()`/`data_type_from_element<T>()`
  helpers are removed) (`enum class DataType : std::uint32_t`, with
  `None=0` as the invalid/absent sentinel and `ComplexD=1, RealD=2,
  ComplexF=3, RealF=4, Long=5, Int=6`); the old enum member names are removed.
  `LatDataState` is removed (no unshaped state). Helpers `is_valid_dtype`,
  `dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name` and
  `can_cast` live in `data-type.h` (namespace `qlat`) and operate on
  `DataType`; `dtype_name` returns member names, `dtype_from_name` accepts
  member names only and returns `DataType` (`None` for unknown names), and
  `dtype_name(DataType::None)` rejects with a tagged `ValueError`; C++
  diagnostics that name a dtype emit the same member names.
- **Cython declarations:** the `qlat_utils` Cython `LatData` class wraps the
  C++ handle and uses the public factory binding `cc.LatData.from_info`; the
  old
  concrete classes, typed `.xx` fields, `latdata_as_lat_data_*`,
  `latdata_lat_data_*_ptr` and `latdata_any_from_lat_data_*` helper families are
  gone, as are the private Python helpers `_any_from_info_and_payload` and
  `_zero_payload`. External Cython code should use the `LatData` handle methods and C++
  `DataView`/`as_typed<T>()` through Cython declarations it controls; qlat's
  in-tree Cython modules are migrated with the source batch. The C++ definition
  move adds no `.pxd` change except the public `from_info` static factory
  binding (Cython has no `LatDataT` cppclass declaration);
  Cython modules keep calling the same library symbols. All C++ exception
  declarations in the five packages' `.pxd` files use
  `except +qlat_latdata_handler`; the handler parses/strips the canonical
  tags and maps untagged standard exceptions by C++ type, with no private
  bridge. Cython collective `bcast`/`load` paths use the preflight protocol
  above.

### C++ migration map

The old `qlat::latdata` namespace is removed; `latdata::` spellings in the
table below are historical old names. The nine public functions
(`is_valid_dtype`, `dtype_is_complex`, `dtype_is_integer`, `dtype_name`,
`dtype_from_name`, `can_cast`, `check_consistency`, `cast`, `qnorm`) are now
directly in `namespace qlat`; the private codec/helpers moved to
`qlat::detail`.

| Old C++ use | New element-tagged use |
|---|---|
| old mixed-storage `LatData` for a complex table (with hidden `re-im` dim / re/im splitting) | `LatDataT<ComplexD>`; no hidden dim; direct `ComplexD` elements |
| old mixed-storage `LatData` for real double | `LatDataT<RealD>` |
| old dual-mode `LatDataRealF` (real `RealF` data) | `LatDataT<RealF>` |
| old dual-mode `LatDataRealF` (complex `RealF` data) | `LatDataT<ComplexF>` |
| `LatDataComplexD` / `LatDataRealD` / `LatDataComplexF` / `LatDataRealF` / `LatDataInt` / `LatDataLong` | `LatDataT<ComplexD>` / `LatDataT<RealD>` / `LatDataT<ComplexF>` / `LatDataT<RealF>` / `LatDataT<Long>` / `LatDataT<Int>` |
| `ld.info.push_back(lat_dim_re_im())` | removed; complexness comes from the element tag/`DataType` |
| `is_lat_info_complex`/`lat_data_cget`/`lat_data_cget_const` | removed; use element-tagged values directly |
| `LatDataAny::from_typed(ld, dtype)` (old handle name) | `LatData::from_typed(ld)` (dtype derived from `LatDataT<T>`) |
| `ld.as_typed<LatDataInt>()` | `ld.as_typed<Int>()` (returns `LatDataT<Int>&`) |
| `const LatDataTypedView<const LatDataInt> view = ...; *view.ld` | `const LatDataT<Int>& view = ld.as_typed<Int>()`; use `view` directly and `ld.dtype`/`ld.is_complex()` for handle metadata |
| `ld.dtype()` / old exception `kind()`/`status()` | public field `ld.dtype` (Python `LatData.dtype` remains a property); errors use standard tagged exceptions and `check_consistency` |
| `LatData(RawTag{}, std::move(payload), dtype)` | `LatData(std::move(payload), dtype)` (public non-explicit validated constructor) |
| `ld.bcast(root)` / `ld.glb_sum_in_place()` / `ld.glb_sum()` | free functions `bcast(ld, root)` / `glb_sum_in_place(ld)` (return `Int`, 0 = success) / `glb_sum(ld)` from `lat-data-func.h` |
| including only `lat-data.h` for helpers/collectives | include `lat-data-func.h` explicitly (it includes `lat-data.h`; no shim) |
| `latdata::IsConcreteLatData<T>` / `ConcreteLatDataFromElement<E>::type` | `qlat::IsBasicLatDataType<T>::value` / `LatDataT<E>` |
| `LatDataElementTraits<T>::value` / `::dtype` | `qlat::IsBasicLatDataType<T>::value` / `qlat::IsBasicLatDataType<T>::dtype` |
| `latdata::int32_wrap_*` / `int64_wrap_*` helpers | removed; use ordinary C++ `Int`/`Long` operators (overflow is not wrapped or guaranteed) |
| `qlat::latdata::` dtype/consistency/cast/`qnorm` helpers | same names in `qlat::`; `encode_payload`/`decode_payload` and `is_valid_utf8` are private `qlat::detail` internals |
| building a zero-filled handle by payload allocation | public static `LatData::from_info(info, dtype)` (validates dtype/metadata, allocates owned zero-filled storage, preserves names/labels, handles scalar/empty/huge-empty without NumPy or byte conversion) |
| `LatDataType::Complex128`/`Float64`/... | `DataType::ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int` |
| old typed save/load (`LatDataT<T>::save/load`, typed `lat_data_*` helpers) | C++ `LatData` handle `save`/`save_node`/`save_str`/`load`/`load_node`/`load_str` and node helpers |
| old raw pointers to a concrete container | `DataView` (`ld.view()`) public fields for runtime-typed inspection (no accessors/mutators), or `as_typed<T>()` for a statically known element |
| old `DataView` accessors/mutators | public fields `dtype`/`data`/`data_mut`/`element_count`/`itemsize`/`shape`/`strides`; for arithmetic use writable NumPy views in Python (no C++ `DataView` mutator kernels) |
| `is_shaped()`/unshaped checks | `is_scalar()`/`is_empty()` or logical `info()`; roots/receivers may have any shape |

Previous-release type-specific qlat readers can still read new `.lat` files when
metadata is old-representable (and previous files, including old mixed-storage
`LatData` real scalar files, are readable through the type-erased loader). The
file format remains the compatibility boundary; the old in-memory
representation does not.

### Node context (do not hang at two ranks)

The old typed `save`/`load` were local. The wrapper distinguishes node
semantics explicitly:

- `save(path)` writes on node 0 only and is a no-op on other ranks;
  `save_node(path)` writes locally. Use `save_node` when each rank owns a
  distinct path/buffer.
- `load(path)` is **collective** (node 0 reads, then broadcasts): all ranks
  must call it. Use `load_node(path)`/`load(QFile&)`/`load_str` for local or
  root-only reads inside an `if (get_id_node() == 0)` block, followed by the
  existing `bcast` if needed. Never call collective `load(path)` under a
  root-only guard; never call `load_node` where all ranks expect the broadcast.

---

## Examples, CLI and repository cleanup

- All 11 `examples-cpp/` files that used the old concrete names were migrated
  to `LatDataT<Element>`, the element tags, and the new `DataType::<member>`
  enum names; `examples-cpp-grid/` needed no changes. The `examples-cpp`
  string-policy pass then changed the 27 canonical dtype-string occurrences
  (failure-description labels and one comment) in
  `examples-cpp/lat-data/main.cpp` (plus one aligned internal cast label) and the
  one comment in `examples-cpp/__load-select-data__/data-load-base.h` to
  `DataType` member names; no `examples-cpp` reference log changed by that
  pass (the `lat-data` log was unchanged at that point). Python examples use
  `DataType` values for
  `LatData` dtype arguments; NumPy array constructors and NumPy `.dtype`
  displays keep canonical NumPy dtype names. The three Python example source
  files `docs-lat_data.py`, `lat-data-mpi-collectives.py` and
  `lat-data-typed-workflow.py` switched their LatData dtype labels/comments to
  member names, with the matching label-only updates in their three
  `.log.json` references; no `.log` reference file changed by that pass.
- The default-C++ integer-arithmetic cleanup removed the eight
  `int32_wrap_*`/`int64_wrap_*` probes and the two MPI integer-overflow probes
  from `examples-cpp/lat-data/main.cpp`, renamed the probe to
  `probe_qnorm_cast_payload`, and changed the aggregate CHECK text to
  `CHECK: qnorm, cast and payload helpers: ok=True`.
  `examples-cpp/lat-data/log` line 25 changed accordingly; the reference log
  remains 34 CHECK lines and no other line changed. No `.log.json` changed.
- CLI `lat-data-glimpse` and `lat-data-diff` use the generic loader and all six
  `DataType` dtypes; `lat-data-diff` fails cleanly when the inferred dtypes
  differ: it exits with status 1, writes nothing to stdout, and prints the
  `DataType` member names in a single stderr line,
  `lat-data-diff: inferred dtypes differ: '<file1>' is ComplexD, '<file2>' is RealD; convert one file explicitly with astype(dtype) before comparing`
  (`<file1>`/`<file2>` are the filenames; the labels are member names such as
  `ComplexD`/`RealD`, not NumPy dtype names). There is no implicit conversion; the
  dtype-mismatch path is covered by `qlat-utils/tests/test_cli.py`.
  `pickle-glimpse` pretty-prints the loaded object; the current `LatData`
  state is the 4-tuple `("v1", dtype_member_name, dims, data)` (old
  dictionary, 5-element, typed-class, unversioned and canonical-NumPy-string
  states are rejected).
- The DataView/arithmetic cleanup migrated the Python examples
  `docs-lat_data.py`, `lat-data-typed-workflow.py`, `lat-data-test1.py` and
  `lat-data-test2.py` to writable `np.asarray(ld)` views for zero/add/subtract/
  scalar-multiply/negate; all four pass with no `.log` or `.log.json`
  reference changes. `lat-data-diff` now computes its difference from a copy
  plus a writable view subtraction and checks `ld1.is_match(ld2)` explicitly,
  emitting a `lat-data-diff: metadata does not match: ... labels are ignored`
  diagnostic on metadata mismatch; matching/different values keep the 3-line
  output and exit semantics.
- The C++ public headers are now the minimal
  `qlat-utils/qlat_utils/include/qlat-utils/lat-data.h` plus the installed
  `lat-data-func.h` (renamed/split from the legacy `lat-io` header path);
  `lat-data.cpp` and the `lat-data-*` CLI/example names are the current names (the old `lat-io.cpp`/`lat-io-*` names are retained here as historical migration references). The
  DataView accessor/mutator and Python arithmetic/set_zero removal also
  removed the `qlat_utils.data` wrapper class and its five `TestDataWrapper`
  tests, leaving the module's helper functions and the qlat-utils suite at
  **687 tests** in the direct final task-242 default Nix environment (the
  direct run reports **687 tests / 3051 subtests**; the Nix install check
  reports **687 tests / 3039 subtests**; subtest counts are
  environment/condition-dependent and all 687 tests passed in both then), including
  the tagged-error/DataView,
  `mpi_auto_error`, Cython-preflight and read-only
  `get_data_const`/`ConstVector` tests and the static header/type-traits/
  class-head guards plus the `MemType::Both` C++ contract guards (CPU-only
  Cpu-equivalence and CUDA/HIP dual-buffer matrices, plus the task-260
  `Memory`/`MemoryView`/handle layout/member static asserts, map/refcount
  invariants, LIFO bank tests, external adoption/bank sharing, copy/move transfer, deep-copy
  assignment, mutation guards, typed-empty slots, strict `p`/`p_acc` access,
  `get_data` contracts, `test_sync_all_mem_types`,
  `test_memtype_conversions_and_both`, `test_sync_and_mutations`,
  `test_qacc_closures`, `test_memory_type_change_ownership_rules` and
  `test_non_plain_vector_shared_type_change`). For the previous task-262
  Memory ownership refactor and non-plain vector fix, the suite was **692
  tests / 3061 subtests** (qlat was 186 tests;
  qlat `test_memtype_both_contract.py` has 6 tests, `test_geometry_cow.py` then
  had 10). For the current large FieldT/type-erasure + LatData/DataView/DataType
  + LatData-MPI-copy + smear/prop_smear box-Both pass the current counts are
  qlat-utils **694 tests / 3083 subtests** (default 9.12 s, CUDA 37.94 s from the
  unchanged-source LatData-MPI logs; cudasupport unchanged/cache-hit, no fresh
  timing) and qlat **197 tests** (Nix 195 passed, 2 skipped, 592 subtests;
  default 8.44 s, CUDA 25.33 s, cudasupport 25.25 s; the new smear test adds
  1 test/+2 subtests; see the current evidence block above).
  The previous task-262 API/static audit and MemoryView/view/geometry cleanup
  had 692/3061 (qlat 185 tests; geometry 9); the memory-device pass had 691/3061
  (qlat 182+2 skipped/564, geometry 8).
  `test_memtype_both.py` has six tests (C++ public-API contract, installed
  `memory.h` + `memory-device.h` public-surface token/inline-policy guard, the
  new API/static-state out-of-line guard, standalone `memory.h` compile probe,
  `test_memory_device_header_self_contained` (`memory-device.h` self-contained
  probe), expanded Cython/PXD guard). With the Memory ownership refactor and non-plain vector fix, the test additionally guards the ownership API and non-plain vector surface: the internal `Memory` default/owned/explicit-pointer constructors, deleted copy construction/assignment, noexcept move construction/assignment, destructor, `swap`/`clear`/`reset`/`clear_storage`, public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`, public accessors/storage helpers, private `Memory::set_mem_type` rejecting external storage via `qerr` (including same-type and zero-size; no `ref_count == 1`), `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, removal of `memory_bank_set_mem_type`, non-plain relocation via `relocate_non_plain_elements`, and internal `Memory new_memory(...)` constructor tokens; `NonPlainElement` covers shared relocation and exception paths with refcount/index preservation, and non-plain `boxGeneric` has no element-lifetime support (use `vectorGeneric`). The public-surface guard requires `memory.h`'s
  include of `memory-device.h` and declarations only plus the device-header
  definitions, rejects internal tokens/forbidden includes and inline
  definitions/`API inline`, requires `API` declarations for the moved
  functions, and checks the allowlisted `qacc` markers. The standalone probes
  compile `memory.h` and `memory-device.h` alone and both include orders,
  exercising the moved accessors and predicates. `test_memtype_both.cpp`
  asserts the public `MemoryView`/`vector`/`box` layouts (CPU-only 16/24/16,
  CUDA/HIP 24/32/24) and lifecycle/strict-access/Both/qacc/alloc-alignment/
  low-level API contract (including `get_alignment(MemType::Both)` throws and
  non-Both alignments are positive), and no `Memory` layout.   The task-262 Memory ownership refactor and non-plain vector fix default, CUDA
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

  The previous task-262 API/static audit and MemoryView/view/geometry
  cleanup Nix checks reported qlat-utils **692 passed, 3061 subtests** (8.86 s
  default, 37.35 s CUDA, 37.38 s cudasupport) and qlat **183 passed, 2 skipped,
  564 subtests** (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport); its direct
  one-rank suites reported qlat-utils **692 passed** (9.60/34.38/34.19 s; no
  subtest count in that direct environment) and qlat **185 passed**
  (7.88/20.19/20.75 s), and its gate finished in **404.3 s** (all 14 builds). The earlier task-262 memory-device Nix checks
  reported qlat-utils 691 passed, 3061 subtests (8.89 s default, 38.34 s CUDA,
  37.13 s cudasupport) and qlat 182 passed, 2 skipped, 564 subtests (7.07 s
  default, 21.76 s CUDA, 21.80 s cudasupport); its direct suites reported
  qlat-utils 691/3073 (9.29/34.58/35.65 s) and qlat 184/564
  (7.79/20.57/22.70 s); its earlier two-rank run reported 184 passed, 566
  subtests per rank in both builds (13.31/13.14 s default, 23.89/23.91 s CUDA);
  its gate finished in 399.5 s (all 14 builds), and selected `selected-shuffle
  --cudasupport` and C++ `vector-utils --cudasupport` passed. Historical task-262 inline-policy evidence was qlat-utils 690/3050
  (7.78 s default, 31.33 s CUDA, 31.43 s cudasupport), qlat 182+2 skipped/564
  (7.12/22.67/22.77 s), direct not rerun (earlier public-surface direct
  690/7.36 s and 184/7.74 s; the `result-py-local` jhub environment lacks
  `pytest-subtests`, so direct runs report no subtest count), selected
  `selected-shuffle --cuda` and C++ `selected-field --cudasupport`, group gate
  254.3 s (all 10 builds). Earlier task-262 public-surface evidence was
  qlat-utils 690/3050 (7.71 s default, 31.51 s CUDA, 31.43 s cudasupport),
  qlat 182+2 skipped/564 (7.14/22.33/22.39 s), direct 690/7.36 s and 184/7.74 s,
  selected `gpt-qlat-auto-simple --cudasupport`, group gate 250.8 s. Earlier
  task-262 follow-up evidence was qlat-utils 688/3039 (7.79 s default, 35.15 s
  CUDA), qlat 182+2 skipped/564 (7.69/22.88 s), direct qlat-utils 688/3051
  (10.09/29.62 s) and qlat 184/564 (8.07/23.12 s), with gate 409.1 s. Task-253
  Nix was qlat-utils 687/3039 (7.96/31.19 s), qlat 181+2 skipped/564
  (7.59/25.62 s), gate 282.3 s; task-250 Nix 11.18/37.50 s and 8.63/23.05 s;
  task-245 direct 687/3051 (7.24/26.26 s) and 183/564 (8.00/22.02 s), task-242
  default 7.39 s and its two-rank 174 per rank remain historical.
The historical task-243 two-rank run before the geometry tests
  reported 174 passed per rank. No HIP toolchain was available; cudasupport was
  built and its selected checks passed, while clang was not run; the task-236
  wrapper smokes remain recorded and were not rerun through task-262. The
  public layouts are CPU `MemoryView` 16, `vector<int>` 24, `box<int>` 16,
  `FieldT<Char>` 56, `SelectedFieldT<Char>` 64 and `FieldSelection` 168; CUDA
  `MemoryView` 24, `vector<int>` 32, `box<int>` 24, `FieldT<Char>` 72,
  `SelectedFieldT<Char>` 80 and `FieldSelection` 216. The internal `Memory`
  record is 40 bytes CPU-only and 48 bytes CUDA/HIP with `alignof(Memory) == 8` (`bool is_external_memory`
  after `Int alignment`, private `ref_count` at the end); it is not
  installed/public. The public test and the
  unchanged layouts pass in the current suite.
- The old Python shim names, C++ concrete names, Cython helper families and
  integer wrap helpers have no remaining references in source, tests or
  examples (apart from historical notes and negative tests in this guide/docs).

---

## Migration checklist

1. Replace old `dtype=` strings, `np.dtype` objects and `ElemType*` values with
   `DataType` members; convert external input with `DataType.from_str` or
   `DataType.from_numpy`.
2. Replace `ld.dtype` string/`np.dtype` checks with `DataType` comparisons; use
   `ld.to_numpy().dtype` or `np.asarray(ld).dtype` for NumPy.
3. Replace removed Python shims with the single `LatData` and `DataType`; use
   `astype(DataType.<member>)` for conversions.
4. Replace `is_complex=` and old typed constructor/factory arguments with
   `dtype=DataType.<member>` as shown above.
5. Replace removed Python `LatData` arithmetic and `set_zero()` with writable
   `np.asarray(ld)` views (`view[...] = 0`, `view +=`, `view -=`, `view *=`,
   `view[...] = -view` for complex negation); check dtype/metadata explicitly,
   release views before structural/collective operations, and do not use
   `to_numpy()` (a copy) for in-place work. The generic `q.set_zero` helper no
   longer handles `LatData`.
6. Re-check `.lat` I/O: old files stay readable; old pickles must be regenerated
   (current pickles use the v1 4-tuple state with an owning little-endian
   NumPy data array or `None` for empty/huge-empty shapes).
7. Replace C++ `dtype_name`/`dtype_from_name` callers and any dtype-string
   diagnostics, labels or pickle states with `DataType` member names; canonical
   NumPy strings belong only at the `to_numpy()`/`from_numpy()`/NumPy boundary.
8. Update Python tests that expected strings/aliases/np.dtype inputs, and
   `isinstance(..., LatDataInt)`-style checks, to `DataType` assertions;
   remove tests for the removed Python arithmetic/operators and rewrite view
   arithmetic tests around `np.asarray(ld)`. Replace C++ integer-modulo-wrap
   tests with in-range expected values (the default C++ arithmetic has no
   wraparound guarantee).
9. Move C++ code from `LatDataX` to `LatDataT<X>`; use
   `from_typed`/`as_typed<T>()`. Include the minimal `lat-data.h` (which
   includes `complex.h`, `data-type.h` and `type-traits.h` directly) for the
   types and `lat-data-func.h` for element helpers, exceptions and
   collectives (it includes `lat-data.h`; moved closed helper/member/
   `as_typed`/`from_typed` definitions are in the prebuilt library, so link
   the library; there is no shim); include
   `data-view.h`/`qar.h` explicitly when using `view()`/QFile methods. Use
   `ld.data`/`ld.dtype` and the public untagged validated
   `LatData(LatDataPayload&&, DataType)` constructor instead of the removed
   accessors/`RawTag`; call free `bcast(ld, root)`, `glb_sum_in_place(ld)` and
   `glb_sum(ld)` instead of the removed member collectives. Update enum names
   to `DataType::ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int`. Replace
   `IsLatDataElement<T>`/`is_lat_data_element_v<T>` with
   `IsBasicLatDataType<T>::value`, replace `LatDataElementTraits<T>::value`/
   `::dtype` with `IsBasicLatDataType<T>::value`/`IsBasicLatDataType<T>::dtype`,
   and use the dedicated `LatDataT`
   overloads instead of the removed `IsDataVectorType<LatDataT<T>>`
   specialization. Use ordinary C++ `Int`/`Long` operators rather than the
   removed `int32_wrap_*`/`int64_wrap_*` helpers; overflow is not wrapped or
   guaranteed. `LatDataT<T>` free arithmetic and `set_zero` remain; `DataView`
   has only public fields (no accessors/mutators/kernels), and generic C++
   `set_zero` does not accept `DataView`. `LatDataT<T>` free arithmetic and
   `set_zero` are declared in `lat-data-func.h` and defined in the library.
   `type-traits.h` owns `QLAT_ENABLE_IF`/`QLAT_ENABLE_IF_ND` and the six
   generic primary traits (`IsBasicDataType`, `IsDataValueType`,
   `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`,
   `IsBasicLatDataType`), with specializations in their original headers
   (`IsBasicLatDataType`'s six in `data-type.h`); the qlat-level
   `qlat/qlat/include/qlat/type-traits.h` owns the `IsMpiDataType` primary and
   `qlat/mpi.h` keeps its five specializations. `Geometry` is registered as
   `IsBasicDataType<Geometry>` in qlat `core.h` (immediately after the Geometry
   class, like `RngState` in `types.h`) and `IsDataValueType<Geometry>` derives
   true with no direct specialization; qlat-utils `types.h` remains 37
   `IsBasicDataType` (net composition: generic `WilsonVectorT<T>` added and
   dormant `ColorMatrixT<RealDD>` removed) + 2 `IsDataValueType`;
   `IsDataVectorType` has 10 specializations (8 in `utils.h`, including
   `ConstVector`/`ConstArray`; 2 in `vector.h`), giving 71 total
   specializations including Geometry. `FieldT`/`SelectedFieldT` class heads and
   the defaulted `SelectedPointsT` forward use
   `QLAT_ENABLE_IF(IsBasicFieldType<M>::value)`, while the `SelectedPointsT`
   definition plus 15 out-of-line member definitions use
   `QLAT_ENABLE_IF_ND(IsBasicFieldType<M>::value)` (`Class<M, B>`); no derived
   guards; default uses mangle as `FieldT<M, true>` etc. (full rebuild). Public
   data containers `Handle`/`ConstHandle`/`Vector`/`ConstVector`/`Array`/
   `ConstArray`/`vector`/`box` are guarded derived classes over unguarded
   generic bases; `ConstArray` is new, conversions/`as_const()` are one-way,
   `ArrayGeneric` is access-only, and no new `get_data`/`get_data_const`
   overloads were added (full rebuild required; see the container bullet
   above). Use
   `std::is_same_v` directly with a direct `<type_traits>` include
   (`qlat::is_same`/`qlat::is_same_v` are removed; 152 direct uses; on NVCC
   keep value-only use). `LatData::from_info(info, dtype)` is the public
   zero-filled factory (declared in `lat-data.h`, defined in
   `lib/lat-data-any.cpp`); `encode_payload`/`decode_payload` are private
   hidden `qlat::detail` codec helpers (non-installed
   `lib/lat-data-internal.h`, no installed/pxd declaration) used by `.lat`/
   MPI and C++ `cast`. The old `qlat::latdata` namespace is removed; the nine
   public functions are directly in `qlat`, and external Cython/C++ callers
   must be rebuilt. `LatDataT` is guarded at its class head with
   `QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` (second defaulted
   bool class parameter; in-class `static_assert` retained; layout unchanged);
   the 29 element helpers and 14 split helpers are unguarded plain templates;
   the closed helper definitions (including `get_data_const`), 5 `LatDataT`
   member and 3 `LatData::as_typed`/`from_typed` definitions live in the
   private `lib/lat-data-templates-impl.h` with explicit instantiations in
   `lib/lat-data-templates.cpp` (8 LatDataT-related `QLAT_ENABLE_IF_ND` uses
   in the impl: 5 members + 3 complex-factor operators), and the 5 non-template `LatDim`
   helpers are `API` definitions in `lib/lat-data.cpp`. `lat-data-func.h` keeps
   only the 5 open-`VecS`/3 complex-factor templates and declarations (no
   public constants, status/error enums or exception structs; 0
   `inline ` definitions, 0 member definitions, 0 `QLAT_ENABLE_IF_ND`);
   `lat_info_size` and `lat_data_size` keep their `= 0` defaults only in the
   header. Read-only accessors return `ConstVector` (`get_elems_const`,
   `lat_data_get_const`, `get_data_const`); mutable `get_data` and write paths
   remain `Vector`; `Vector::as_const()` is one-way. Replace the removed
   public error types with standard tagged exceptions, `check_consistency`
   (empty = OK), and `mpi_auto_error` preflight for collectives; `qnorm` is
   approximate-only (`RealD`/Python float). This changes `LatDataT` class
   arity/mangled names (default uses mangle as `LatDataT<T, true>`) and
   requires a full rebuild.
10. Keep C++ `LatData` handles alive while using `DataView`, treat the public
    fields as read-only after construction, and keep `DataView` pointer
    construction explicit (`const void*`/`void*`). For raw bytes, include
    `qlat-utils/utils.h` and call `get_data(const DataView&)` (`Vector<Char>`)
    or `get_data_const(const DataView&)` (`ConstVector<Char>`); `data-view.h`
    alone has no `get_data`/`get_data_const`. Prefer the read-only
    `get_data_const`/`get_elems_const`/`lat_data_get_const` paths for const
    inputs; mutable write callers keep `get_data`.
11. For C++ `.lat` code: move file I/O to the type-erased C++ `LatData` handle,
   choose local vs collective `load`/`save` carefully (node-0 save, local
   `load_node`, collective `load` only when all ranks call), and build with
   C++17.
12. For external Cython code: migrate to the single `LatData` class and the
    handle-based API, and rebuild in lockstep.
13. Regenerate old pickles with the old release; keep old `.lat` files as they
    are (no regeneration needed).
14. When using `ElemType*`/Field/Selected code, keep it unchanged for now; use
    the selected-points `to_lat_data`/`from_lat_data` adapter mapping at the
    boundary and do not mix `ElemType*` with LatData `dtype=`.

For the new API details, examples and error taxonomy, see
[`qlat_utils.lat_data`](../qlat-utils/qlat_lat_data.md); for the `DataType` and
`ElemType` Python classes see
[`qlat_utils.types`](../qlat-utils/qlat_types.md); for file layout see
[`file-io.rst`](../file-io.rst).
