:orphan:

# LAT-IO format

Source code is split between the minimal types header
`qlat-utils/include/qlat-utils/lat-data.h` (includes `complex.h`,
`data-type.h` and `type-traits.h` directly) and the installed helper header
`qlat-utils/include/qlat-utils/lat-data-func.h` (which includes `lat-data.h`
and holds the declarations, the 5 open-`VecS`/3 complex-factor header
templates, 4 constants, 2 enums, 3 exception structs and the free collective
declarations).
The 9 closed helper definitions, 5 `LatDataT` member definitions and 3
`LatData::as_typed`/`from_typed` definitions live in the private non-installed
`lib/lat-data-templates-impl.h` with explicit instantiations in
`lib/lat-data-templates.cpp` (102 new targeted symbols: 54 helper + 30
class-member + 18 `as_typed`/`from_typed`; the existing 14 families/84 symbols
are unchanged); the 5 non-template `LatDim` helpers are `API` definitions in
`lib/lat-io.cpp`. The header has 0 `inline ` definitions, 0 `LatDataT<T, B>::`
definitions and 0 `QLAT_ENABLE_IF_ND` occurrences; `lat_info_size` and
`lat_data_size` keep their defaults only in the header declarations.
Internal limits/MPI declarations live in the non-installed
`qlat-utils/qlat_utils/lib/lat-data-internal.h`. There is no shim: include
`lat-data-func.h` explicitly when using helpers or collectives.
`qlat-utils/include/qlat-utils/data-type.h` is independent of LatData and
standalone-compilable; it includes `complex.h` for the tag aliases and
`type-traits.h` for `qlat::is_same`, and defines
`is_supported_element_by_lat_data<T>()` and `element_to_data_type<T>()`; it can be included
directly.
The installed self-contained `type-traits.h` (`qacc.h` + `<type_traits>`) owns
the defaulted `QLAT_ENABLE_IF`, its no-default `QLAT_ENABLE_IF_ND` companion
and `qlat::is_same`; `complex.h` includes it for compatibility, and only
`QLAT_ENABLE_IF` and `qlat::is_same` moved from `complex.h`
(`QLAT_ENABLE_IF_ND` is new). `LatDataT` is guarded at its class head with
`QLAT_ENABLE_IF(is_supported_element_by_lat_data<T>())` (second defaulted bool
class parameter; in-class `static_assert` retained; layout unchanged); the 29
element helpers and 14 split definitions are unguarded plain templates, and
the 5 out-of-line member definitions use
`QLAT_ENABLE_IF_ND(is_supported_element_by_lat_data<T>()) B` in the impl (0 in
the header).

Example code is `examples-cpp/latio/main.cpp` and `examples-py/lat-io.py`.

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
