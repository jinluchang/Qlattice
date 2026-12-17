:orphan:

# LAT-IO format

Source code is split between the minimal types header
`qlat-utils/include/qlat-utils/lat-data.h` and the installed helper header
`qlat-utils/include/qlat-utils/lat-data-func.h` (which includes `lat-data.h`
and provides the element helpers, exceptions and free collectives).
Internal limits/MPI declarations live in the non-installed
`qlat-utils/qlat_utils/lib/lat-data-internal.h`. There is no shim: include
`lat-data-func.h` explicitly when using helpers or collectives.
`qlat-utils/include/qlat-utils/data-type.h` is independent of LatData and
standalone-compilable; it includes `complex.h` for the tag aliases and defines
`is_supported_element_by_lat_data<T>()` and `element_to_data_type<T>()`; it can be included
directly.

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
