# `qlat.fields_io` — Shuffled Binary Field I/O

Source: `qlat/qlat/fields_io.py`

> **Note:** Update this document when updating the source file.

## Outline

1. [Overview](#overview)
2. [`ShuffledFieldsWriter` Class](#shuffledfieldswriter-class)
3. [`ShuffledFieldsReader` Class](#shuffledfieldsreader-class)
4. [Module-Level Functions](#module-level-functions)
5. [Element Types and Serialization](#element-types-and-serialization)
6. [Examples](#examples)

---

## Overview

`qlat.fields_io` provides the public pure-Python archive writer/reader for
fields stored in a shuffled layout over an I/O node grid. It is implemented
over the private `fields_io_core` handles and works with all public generic
fields (`Field`, `SelectedField`) and their domain aliases.

Field I/O is template-free: the generic `Field.save`/`Field.load` and
`SelectedField.save`/`SelectedField.load` methods delegate to the type-erased
`LatData` codec, so no per-type `.pyx.in`/`.pxd.in` templates or generated
loaders are involved. `DataType.Char` storage uses the additive `.latc`
extension recommendation in the `.lat` family; other base dtypes use `.lat`.

```python
writer = q.open_fields(path, "w", q.Coordinate([1, 1, 1, 1]))
writer.write("field", f)
writer.close()

reader = q.open_fields(path, "r")
g = q.Field(q.DataType.RealD)
reader.read("field", g)
reader.close()
```

Close writers/readers explicitly with `close()`; the returned handles do not
implement the context-manager protocol. A reader/writer can also be passed
directly to `f.save(...)`/`f.load(...)` with a `field_name`.

---

## `ShuffledFieldsWriter` Class

```python
ShuffledFieldsWriter(path, new_size_node=None, is_append=False)
```

| Parameter | Type | Meaning |
|---|---|---|
| `path` | `str` | Archive directory path |
| `new_size_node` | `Coordinate`, 4-element sequence, or `None` | I/O node grid; `None` uses the default `Coordinate()` |
| `is_append` | `bool` | Append to an existing archive rather than create a new one |

### Methods and Properties

| Member | Meaning |
|---|---|
| `close()` | Close the writer and release resources |
| `path()` | Archive path |
| `new_size_node()` | I/O node grid as `Coordinate` |
| `num_node` | Total number of I/O nodes (property) |
| `list()` | Stored field names |
| `has(fn)` / `fn in writer` | Whether an entry exists |
| `flush()` | Flush buffered data |
| `write(fn, obj)` | Write a `Field`/`SelectedField`; delegates to `obj.save(self, field_name=fn)` |

---

## `ShuffledFieldsReader` Class

```python
ShuffledFieldsReader(path, new_size_node=None)
```

### Methods and Properties

| Member | Meaning |
|---|---|
| `close()` | Close the reader |
| `path()` | Archive path |
| `new_size_node()` | I/O node grid as `Coordinate` |
| `list()` | Stored field names |
| `has(fn)` / `fn in reader` | Whether an entry exists |
| `has_duplicates()` | Whether the archive contains duplicate names |
| `is_sparse_field(fn)` | Whether the entry was stored as a selected/sparse field |
| `read(fn, obj)` | Load an entry into an existing field via `obj.load(self, field_name=fn)` |
| `read_raw(fn)` | Read an entry as a raw `DataType.Char` `Field` or `SelectedField` |

`read_raw` returns `None` for a missing entry. Use `reader.read(fn, f)` when
the target's dtype and layout are already known.

---

## Module-Level Functions

| Function | Meaning |
|---|---|
| `open_fields(path, mode="r", new_size_node=None)` | Open a writer for `"w"`/`"a"` or reader for `"r"`; `"w"` requires `new_size_node` |
| `list_fields(path, new_size_node=None)` | List stored field names |
| `fields_has_duplicates(path, new_size_node=None)` | Check for duplicate entries |
| `fields_build_index(path, new_size_node=None)` | Build the archive index |
| `load_fields(path, new_size_node=None)` | Open the archive for reading |
| `save_fields(path, new_size_node=None)` | Open the archive for writing |
| `check_fields(path, is_check_all=True, new_size_node=None)` | Check consistency and return valid stored field names |

`ShuffledBitSet` is the public bit-set helper used internally for selected
field layouts; it is exported from `qlat` for compatibility.

---

## Element Types and Serialization

Fields store any canonical `DataType`; the archive records the dtype and
layout so readers can bind a target field. For a new target, construct it
with the expected `DataType` and `Geometry` and call `read(fn, obj)`. Use
`SelectedField` for sparse entries (`reader.is_sparse_field(fn)`) and `Field`
for dense entries; `read_raw` provides a raw Char view of either form.

Standalone `LatData`/`Field` files use the `.lat` family, with `.latc` for
`Char`; the field archive itself is a directory/index format and the same
generic codec is used for every stored element type. `precision` and `endian`
arguments on `save`/`load` are validated and passed to the codec.

---

## Examples

```python
import qlat as q

q.begin_with_mpi([[1, 1, 1, 1]])
geo = q.Geometry(q.Coordinate([4, 4, 4, 8]))
path = "tmp/fields-archive"

f = q.Field(q.DataType.RealD, geo, 1)
f.set_zero()

writer = q.ShuffledFieldsWriter(path, q.Coordinate([1, 1, 1, 1]))
writer.write("f", f)
writer.close()

reader = q.ShuffledFieldsReader(path)
print(reader.list())
g = q.Field(q.DataType.RealD, geo, 1)
reader.read("f", g)
reader.close()

q.end_with_mpi()
```
