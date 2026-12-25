:orphan:

# LAT-IO format

Source code is split between the minimal types header
`qlat-utils/include/qlat-utils/lat-data.h` (includes `complex.h`,
`data-type.h` and `type-traits.h` directly) and the installed helper header
`qlat-utils/include/qlat-utils/lat-data-func.h` (which includes `lat-data.h`
and holds the declarations plus the 5 open-`VecS`/3 complex-factor header
templates). `lat-data.h` declares the public static factory
`LatData::from_info(const LatInfo&, const DataType)` (defined in
`lib/lat-data-any.cpp`; validates dtype/metadata and allocates an owned
zero-filled container of the requested dtype without NumPy or payload-byte
conversion, preserving names/labels). There are no public header constants,
public status/error
enums or exception structs: the four header/glimpse strings are hidden
constants in private `lib/lat-data-internal.h`/`lib/lat-data-file.cpp`, the
MPI status/priority protocol is private, and public errors use standard tagged
exceptions. The canonical payload codec
`qlat::detail::encode_payload`/`decode_payload` is private hidden internal
code (declarations only in non-installed `lib/lat-data-internal.h`,
definitions in `lib/lat-data-any.cpp`, used by `.lat`/MPI and C++ `cast`);
installed headers and `everything.pxd` do not declare it. The closed helper
definitions (including `get_data_const`), 5
`LatDataT` member definitions and 3 `LatData::as_typed`/`from_typed`
definitions live in the private non-installed
`lib/lat-data-templates-impl.h` with explicit instantiations in
`lib/lat-data-templates.cpp`; the 5 non-template `LatDim` helpers are `API`
definitions in `lib/lat-data.cpp`. The helper header has 0 `inline `
definitions, 0 `LatDataT<T, B>::` definitions and 0 `QLAT_ENABLE_IF_ND`
occurrences; `lat_info_size` and `lat_data_size` keep their defaults only in
the header declarations. Internal limits/MPI declarations and the header
constants live in the non-installed
`qlat-utils/qlat_utils/lib/lat-data-internal.h`. There is no shim: include
`lat-data-func.h` explicitly when using helpers or collectives.
`qlat-utils/include/qlat-utils/data-type.h` is independent of LatData and
standalone-compilable; it includes `complex.h` for the tag aliases,
`type-traits.h` and `types.h` (for the `IsBasicDataType` mappings), plus
`<cstdint>`/`<string>`/`<type_traits>`, defines the seven full
`IsBasicLatDataType` specializations (primary in `type-traits.h`; `value`,
`is_complex`, `dtype`, `ElementaryType` and `get_type_name()`, with
`ElementaryType = typename IsBasicDataType<...>::ElementaryType`; unsupported
types get `value=false`/`dtype=DataType::None`/`ElementaryType=IsBasicDataType<M>::ElementaryType`,
so `char` maps to `Char`, and `IsBasicLatDataType<DataType::None>` is invalid
template syntax because `None` is an enum value), and declares the dtype
helpers (`is_valid_dtype`, `dtype_is_complex`,
`dtype_is_integer`, `dtype_name`, `dtype_from_name` returning `DataType` with
unknown/`"None"` -> `None`, `can_cast`). The old
`is_supported_element_by_lat_data<T>()` and `data_type_from_element<T>()`
helpers are removed (no aliases). `DataType` has `None = 0` (C++-only)
plus the 23 valid values (seven scalar LatData tags: `RealD`, `RealF`,
`ComplexD`, `ComplexF`, `Long`, `Int` and `Char`, plus 16 matrix/vector/
coordinate tags including the `*F` variants), with aliases only in Python and
`is_lat_data_dtype` selecting the seven LatData storage tags. `data-type.h`
also carries the 23 canonical `IsBasicFieldType` specializations (plus internal
compatibility specializations with `dtype=DataType::None`); qlat adds the local
compatibility-only `IsBasicFieldType<RngState>` specialization in
`field-rng.h` (`value=true`, `is_complex=false`, `dtype=DataType::None`,
`ElementaryType=RngState`, `get_type_name()=="RngState"`; not canonical and
not exposed through the Python Field classes).
The installed self-contained `type-traits.h` (`qacc.h`, `<cstdint>`,
`<string>` + `<type_traits>`) owns the defaulted `QLAT_ENABLE_IF`, its
no-default `QLAT_ENABLE_IF_ND` companion, and the seven generic primary trait
structs `IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`,
`IsGetDataType`, `IsDataContainerType`, `IsBasicLatDataType` and
`IsBasicFieldType` in
`namespace qlat` (specializations remain in their original headers;
`IsDataContainerType`, the former `GetBasicDataType` removed without alias,
has primary `value=false` and ten wrapper specializations with conditional
`value` from `IsBasicDataType`, including `ColorMatrixT` for `GaugeFieldT`
and `WilsonMatrixT` for `Propagator4dT`; `IsBasicLatDataType` has its seven
specializations in `data-type.h`, alongside `IsBasicFieldType`'s 23 canonical
ones). The separate installed qlat-level
`qlat/qlat/include/qlat/type-traits.h` owns the `IsMpiDataType` primary;
`qlat/mpi.h` includes it and retains the five specializations and helpers.
`qacc.h` is retained for installed-header compatibility;
`qlat::is_same`/`qlat::is_same_v` are removed: use
`std::is_same_v` directly with `<type_traits>` (152 direct uses; value-only on
NVCC). `LatDataT` is guarded at its class head with
`QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` (second defaulted bool
class parameter; in-class `static_assert` retained; layout unchanged); the 29
element helpers and 14 split definitions are unguarded plain templates, and
the 5 out-of-line member definitions plus 3 complex-factor operator definitions
use `QLAT_ENABLE_IF_ND` in the impl (8 uses total; 0 in the header). Read-only
accessors return `ConstVector` (`get_elems_const`, `lat_data_get_const`, the
19 `get_data_const` overloads); `as_const()` is one-way.

Example code is `examples-cpp/lat-data/main.cpp` and `examples-py/lat-data.py`.

File format is

```
FILE-HEADER
BINARY-DATA
```

## FILE-HEADER

Example:

```
#!/usr/bin/env lat-io-glimpse
data_size
128
ndim: 3
"tsep"[4]: "0" "1" "2" "3"
"op"[2]: "0" "1"
"re-im"[2]: "re" "im"
crc32: 77A655DB
END_HEADER

```

## BINARY-DATA

Consist of the data stored in double precision (little endian) in sequential order.
