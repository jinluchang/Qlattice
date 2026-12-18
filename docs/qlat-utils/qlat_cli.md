# `qlat_utils.__main__` — Command-Line Interface

Source: `qlat-utils/qlat_utils/__main__.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [Usage](#usage)
3. [Subcommands](#subcommands)
   - [qlat-utils-config](#qlat-utils-config)
   - [crc32](#crc32)
   - [lat-data-glimpse](#lat-data-glimpse)
   - [lat-data-diff](#lat-data-diff)
   - [pickle-glimpse](#pickle-glimpse)
   - [qar-glimpse](#qar-glimpse)
   - [qar](#qar)
4. [Examples](#examples)

---

## Overview

The `qlat_utils.__main__` module provides the command-line interface (CLI) entry
point for the `qlat_utils` package. It is invoked via:

```bash
python3 -m qlat_utils <subcommand> [args...]
```

The module dispatches to one of several subcommands for inspecting, comparing, and
managing lattice QCD data files. Each subcommand is implemented in a separate script
under `qlat_utils/scripts/`.

The `lat-data-glimpse` and `lat-data-diff` tools use the single `LatData` class and
read the `.lat` format (all four element-kind headers and all six
`DataType` dtypes); old `.lat` files are accepted, old pickles are **not**
supported (new v1 pickles use a 4-tuple whose dtype element is a `DataType`
member name).  See [`qlat_lat_data`](qlat_lat_data.md) and
[the migration guide](../contents/latdata-migration.md).

---

## Usage

```
python3 -m qlat_utils qlat-utils-config ...
python3 -m qlat_utils crc32 ...
python3 -m qlat_utils lat-data-glimpse ...
python3 -m qlat_utils lat-data-diff ...
python3 -m qlat_utils pickle-glimpse ...
python3 -m qlat_utils qar-glimpse ...
python3 -m qlat_utils qar ...
```

Running without arguments prints the usage message and exits.

---

## Subcommands

### `qlat-utils-config`

```bash
python3 -m qlat_utils qlat-utils-config [args...]
```

Delegates to the `qlat_utils_config.__main__` module for querying build
configuration (compiler flags, library paths, etc.).

### `crc32`

```bash
python3 -m qlat_utils crc32 <file1> [file2] ...
```

Compute and print the CRC32 checksum of one or more files.

**Output format:** One line per file: `<hash> '<filename>'`

The hash is computed in 64 KB chunks using `zlib.crc32` and printed as an 8-digit
hexadecimal string.

### `lat-data-glimpse`

```bash
python3 -m qlat_utils lat-data-glimpse <file1> [file2] ...
```

Load and display the contents of one or more `LatData` files (`.lat`
format) via the generic loader, which auto-detects the dtype from the
element-kind header and the trailing hidden `re-im` dimension:

- old `.lat`, `.latf`, `.lati` and `.latl` files of all six `DataType`
  storage dtypes (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`) and
  scalar/empty/regular shapes are accepted;
- each file is loaded with the single `LatData` class and its contents are
  printed to stdout with a `# '<filename>'` header line followed by `show()`
  for that object's dtype; multiple files may be given (each load replaces the
  previous object and updates the dtype);
- a missing, unreadable or malformed file fails with a clear error message and
  a non-zero exit status instead of printing partial/empty output.

The extension is conventional only; the element-kind header inside the file is
authoritative.  Old pickles are not handled by this tool.

### `lat-data-diff`

```bash
python3 -m qlat_utils lat-data-diff <file1> <file2>
```

Compare two `LatData` files and print the norm of their difference.  Both files
are loaded with auto-detected dtype.

**Output (three lines):**
1. `qnorm(diff)` — squared norm of the difference, where `diff` is a copy of
   `ld1` whose writable `np.asarray(diff)` view is decremented by
   `np.asarray(ld2)` (the view is released before `qnorm`). This replaces the
   removed Python `LatData` subtraction operator.
2. `qnorm(ld1)` — squared norm of the first file.
3. `qnorm(ld2)` — squared norm of the second file.

Exactly two filenames must be provided.

**Dtype and metadata policy:** the two files must infer the **same dtype** and
have matching dimension names/sizes (labels are ignored). The tool checks
`ld1.dtype != ld2.dtype` and then `ld1.is_match(ld2)` explicitly before it
subtracts the views; these are checks in the CLI, not `LatData` arithmetic
preconditions. If the inferred dtypes differ, the tool exits with status 1,
writes nothing to stdout, and prints one clean diagnostic line to stderr using
`DataType` member names:

```text
lat-data-diff: inferred dtypes differ: '<file1>' is ComplexD, '<file2>' is RealD; convert one file explicitly with astype(dtype) before comparing
```

where `<file1>` and `<file2>` are the two filenames (the labels are `DataType`
member names such as `ComplexD` and `RealD`, not canonical NumPy dtype names).
It tells the user to convert one file explicitly and does **not** implicitly
cast under `same_kind` (complex→real and float→int are never silently
converted).

If the dimension names or sizes differ, the tool likewise exits with status 1,
writes nothing to stdout, and prints one diagnostic line to stderr:

```text
lat-data-diff: metadata does not match: '<file1>' has dim names ['t'] and dim sizes [4], '<file2>' has dim names ['t'] and dim sizes [8]; labels are ignored
```

Malformed or missing files fail with `lat-data-diff: cannot load '<file>': ...`,
and a failure while subtracting/checking produces `lat-data-diff: cannot compare
files: ...`; all failures exit with status 1. The dtype-mismatch and
metadata-mismatch paths are covered by `qlat-utils/tests/test_cli.py`.

### `pickle-glimpse`

```bash
python3 -m qlat_utils pickle-glimpse <file1> [file2] ...
```

Load and pretty-print the contents of one or more pickle files.

Each file is loaded via `q.load_pickle_obj(fn)` and displayed using
`pprint.pformat` with a header line showing the filename.

Note that the current `LatData` pickle state is the 4-tuple
`("v1", dtype_member_name, dims, data)` with an owning little-endian C-order
NumPy array (or `None` for empty/huge-empty shapes). Old dictionary,
5-element, typed-class, unversioned and canonical-NumPy-string states are
rejected and cannot be inspected with this tool.

### `qar-glimpse`

```bash
python3 -m qlat_utils qar-glimpse <path1.qar> [path2.qar] ...
```

List the contents of one or more QAR (Qlattice Archive) files.

Recursively enumerates entries in `.qar` archives, printing each entry with a
sequential index, source archive path, internal index, and the relative path of the
entry. Nested `.qar` files are traversed automatically.

### `qar`

```bash
python3 -m qlat_utils qar <action> [args...]
```

Full QAR archive management tool. Supports actions such as creating, extracting,
listing, and verifying QAR archives. This is a more feature-rich version of
`qar-glimpse` with additional operations.

---

## Examples

### Computing CRC32 Checksums

```bash
python3 -m qlat_utils crc32 data/config_001.lat data/config_002.lat
```

Output:
```
a1b2c3d4 'data/config_001.lat'
e5f6a7b8 'data/config_002.lat'
```

### Inspecting a Lattice Data File

```bash
python3 -m qlat_utils lat-data-glimpse data/propagator.lat
```

### Comparing Two Lattice Data Files

```bash
python3 -m qlat_utils lat-data-diff data/prop_v1.lat data/prop_v2.lat
```

Output:
```
1.23456e-10
4.56789e+02
4.56789e+02
```

### Inspecting a Pickle File

```bash
python3 -m qlat_utils pickle-glimpse results/analysis.pkl
```

### Listing QAR Archive Contents

```bash
python3 -m qlat_utils qar-glimpse data/gauge_config.qar
```

Output:
```
       0 'data/gauge_config.qar'        0 'header.txt'
       1 'data/gauge_config.qar'        1 'field.lat'
       2 'data/gauge_config.qar'        2 'metadata.json'
```
