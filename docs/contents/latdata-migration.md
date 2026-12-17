# Migrating to the Single-Class LatData, DataType, and C++ LatDataT/DataView

This guide covers migrating Python, Cython, C++ and CLI users from the old
typed `LatData` classes and string/`np.dtype` dtype arguments to the **single
Python `LatData` class plus the `DataType` singleton selector**, and from the
old C++ concrete `LatData*` structs to the element-tagged `LatDataT<T>`
container, the type-erased `LatData` handle and the public-field `DataView`. The
complete API references are
[`qlat_utils.lat_data`](../qlat-utils/qlat_lat_data.md) and
[`qlat_utils.types`](../qlat-utils/qlat_types.md).

The legacy `.lat` **file format is unchanged**: old `.lat` files remain
readable, and new files remain readable by previous-release type-specific
readers when their metadata is old-representable.  The format has no `dtype`
field and its bytes are unchanged; dtype is inferred from the element-kind
header plus the hidden `re-im` dimension. Old **pickles are not
supported**; new pickles use the versioned dictionary state (`version = 1`)
whose `dtype` field is a `DataType` member name; old v1 pickles with canonical
NumPy dtype strings are rejected. The Python typed-name shims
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
six-value C++ enum `qlat::DataType`:

- **Active change:** the single `LatData` class; its six `DataType` values;
  `DataType` validation/conversion (`from_str`, `from_numpy`, `to_str`,
  `to_numpy`); the scalar/empty/regular shape model; `astype`/copy/conversion;
  the removal of Python `LatData` arithmetic/`set_zero()` in favour of the
  writable NumPy view; legacy `.lat` I/O; pickle; buffer/MPI encoding; the
  element-tagged C++ `LatDataT<T>` container; the type-erased C++ `LatData`
  handle; the public-field C++ `DataView`; and the handler-based Cython
  bindings.
  In-memory storage holds `ComplexD`/`ComplexF`/`RealD`/`RealF`/`Long`/`Int`
  elements directly; the hidden trailing `re-im` dimension and the
  re/im-splitting logic exist **only** inside the legacy `.lat` codec.
- **C++ side naming:** the six-value C++ enum is `qlat::DataType`, defined in
  its own self-contained installed, LatData-independent header
  `qlat-utils/qlat_utils/include/qlat-utils/data-type.h` (standalone-compilable;
  includes `<qlat-utils/complex.h>` for the tag aliases and
  `<qlat-utils/type-traits.h>` for `qlat::is_same`, plus
  `<cstdint>`/`<type_traits>`; included directly by `lat-data.h` and
  `data-view.h`),
  declared `enum class DataType : std::uint32_t`. Its member
  values are `ComplexD = 1`, `RealD = 2`, `ComplexF = 3`, `RealF = 4`,
  `Long = 5`, `Int = 6`; `Long` maps to `int64` and `Int` to `int32`.
  `data-type.h` statically asserts the underlying type and all six values, and
  the Cython extern enum and C++ `LatDataPayload` variant use the same
  Long-before-Int order. The Cython `extern enum` in `everything.pxd` is a
  binding declaration only. `data-type.h` defines the independent constexpr
  function templates `is_supported_element_by_lat_data<T>()` (SFINAE-safe predicate) and
  `element_to_data_type<T>()` (tag-to-`DataType` mapping; `static_assert` only
  for unsupported `T`). The former public `LatDataElementTraits` struct and
  six specializations are removed. The old
  `Complex128`/`Float64`/`Complex64`/`Float32`/`Int32`/`Int64` names are gone.
  The generic name `DataType` is intentional: it is the seed for a future
  qlat-wide type system, which is a later step, not part of this release.
- **C++ containers:** there are no concrete `LatDataComplexD`, `LatDataRealD`,
  `LatDataComplexF`, `LatDataRealF`, `LatDataInt` or `LatDataLong` structs.
  `LatDataT<Element>` with element tags `ComplexD`/`RealD`/`ComplexF`/`RealF`/
  `Long`/`Int` is the only container template. The C++ `LatData` handle is
  type-erased (not a mixed real/complex storage container), and `DataView` is
  the non-owning runtime-typed public-field struct.
- **Unchanged for now:** the existing `ElemType*` classes in `qlat_utils.types`
  (class API, static metadata, alias pairs, buffer formats, `py_*` methods),
  Field/Selected `.ctype`, field/selected type registries, templates,
  `qlat.field_type_dict`, and C++ Field dispatch. `ElemType*` remain the
  Field/Selected element-type selectors; they are **not** `DataType` values or
  aliases and are rejected as `dtype=` inputs (`TypeError`).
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

`DEFAULT_DTYPE` is `DataType.ComplexD`; `SUPPORTED_DTYPES` is the tuple
`(DataType.ComplexD, DataType.RealD, DataType.ComplexF, DataType.RealF,
DataType.Long, DataType.Int)`. Both are exported from `qlat_utils.lat_data`,
`qlat_utils.c` and the package top level.

### Constructing and inspecting `DataType`

- The six members are singletons. `DataType(...)` direct construction raises
  `TypeError`; `DataType` instances are **not** ints.
- `DataType.from_str(s)` accepts **member names only** (`"ComplexD"`,
  `"RealD"`, `"ComplexF"`, `"RealF"`, `"Long"`, `"Int"`). A non-string raises
  `TypeError`; any other string (including canonical NumPy spellings and old
  aliases) raises `ValueError`.
- `DataType.from_numpy(value)` is the NumPy bridge used by
  `np.dtype(value).name`: it accepts a `np.dtype`, canonical or NumPy dtype
  strings (including byte-order forms), NumPy scalar classes and other
  dtype-like values, and maps `complex128`, `float64`, `complex64`, `float32`,
  `int64`, `int32` (`Long` maps to `int64`, `Int` to `int32`). `None` or an invalid dtype raises `TypeError`; a valid but
  unsupported NumPy dtype raises `ValueError` listing the supported `DataType`
  member names; a `DataType` value is rejected
  with `TypeError`.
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
used for the pickle v1 `dtype` field, `lat-io-diff` labels, C++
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
  payload cases in `.lat`, pickle and MPI. There is no root-shaped or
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
  `glb_sum`/`glb_sum_in_place` use ordinary C++/MPI `Int`/`Long` arithmetic
  instead of Python/NumPy modulo-wrap emulation. The old
  `int32_wrap_*`/`int64_wrap_*` helpers and their Cython declarations are
  removed; overflow behavior is not pinned or wrapped (signed C++ overflow is
  undefined behavior, and MPI integer reduction overflow is not guaranteed to
  wrap). There are no `DataView` arithmetic/mutator kernels; `DataView` is
  read/write through its public fields, and Python arithmetic uses NumPy's
  dtype/casting/overflow rules through the writable view. Cast/`astype`
  semantics, two's-complement payload bytes, shape/stride guards and exact
  `qnorm()` are unchanged.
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
| `load_lat_data_real_f(path)` | `load_lat_data(path)` (auto dtype; legacy `.latf` reads as `DataType.RealF`/`DataType.ComplexF`) |
| `load_lat_data_int(path)` / `load_lat_data_long(path)` | `load_lat_data(path)` (auto dtype) |
| `LatDataRealF().load(path)` | `LatData().load(path)` (auto-inferred legacy dtype/shape) |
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
| `ld.shape`/dims with hidden re/im | `shape`/`ndim()`/`info()` are logical only; the trailing `re-im` dimension exists only in the legacy `.lat` encoding |
| Old `.lat` files written by old qlat | **readable** by the generic loader (all four element-kind headers) |
| Old 5-element pickle state / old typed-class pickles | **not readable**; regenerate with the old release |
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
  its tagged raw constructor; the trivial accessors `LatData::dtype()`,
  `LatDataInvalidArgument`/`LatDataRuntimeError::kind()` and
  `LatDataCollectiveError::status()`; and the trailing-underscore fields
  `data_`, `dtype_`, `kind_`, `status_`, `set_`, `value_`. Use the public
  fields `data`/`dtype`, exception `kind`/`status`, and `MSCGOptionalBool`
  `set`/`value`; the untagged `LatData(LatDataPayload&&, DataType)`
  constructor is the validated payload constructor.
- The old `lat-io` header path under
  `qlat-utils/qlat_utils/include/qlat-utils/` (renamed to `lat-data.h`;
  helper/function declarations now live in `lat-data-func.h` with moved
  definitions in `lib/lat-data-templates-impl.h`/`lib/lat-data-templates.cpp`
  and the non-template `LatDim` helpers in `lib/lat-io.cpp`; internal
  limits/MPI declarations live in non-installed `lib/lat-data-internal.h`);
  `lat-io.cpp` and the `lat-io-*` CLI/example names are unchanged.

There is no deprecation window or implicit fallback for these names: callers
must update to `DataType` + the single `LatData` class. Legacy `.lat` support
comes from the file codec itself, not from the removed typed names. Old pickles
are rejected and must be regenerated with the old release.

---

## Legacy `.lat` compatibility and old pickles

The legacy `.lat` **file format is unchanged** and carries no `dtype` field:
the four headers, metadata text,
CRC and trailing-`re-im` payload layout are the same bytes old qlat wrote and
read. Complexness is encoded only at the codec boundary; in-memory storage is
element-typed and logical metadata has no hidden `re-im` dimension. Older
type-specific qlat readers can read new files when the metadata is
old-representable.

New pickles use the versioned dictionary state (`format = "qlat.latdata"`,
`version = 1`, `dtype` set to the `DataType` member name, `dims`, `payload`,
`payload_len`, `payload_crc32`). The format/version/keys and the payload,
length and CRC-32 are unchanged from the earlier v1 state; only the `dtype`
value now uses member names (`ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`,
`Int`). Old 5-element pickle states, old typed-class pickles and old
canonical-NumPy-string v1 states are **not** supported under the old-pickle
policy (a v1 `"dtype": "int32"` state is rejected with a `ValueError` naming
the supported DataType members; regenerate the pickle or use legacy `.lat`).
`.lat` bytes, pickle v1 payloads, MPI payloads and canonical saved payloads
use canonical element-byte images; the pickle `dtype` value is a serialization
detail, while the Python property `LatData.dtype` is a `DataType`. See
[`qlat_lat_data.md`](../qlat-utils/qlat_lat_data.md#legacy-lat-file-io) for the
file-layout details.

---

## qlat Python/Cython and MPI changes

- `q.bcast_lat_data*` and `q.glb_sum_lat_data*` work for all six `DataType`
  dtypes via `LatData.bcast`/`glb_sum*`; dtype, shape and metadata are
  preserved. `bcast_lat_data_in_place` mutates and returns the same object;
  `bcast_lat_data` copies first. In-place global-sum helpers mutate and return
  the same object; non-in-place helpers return a copy.
- Root handling: `root` is validated by `LatData.bcast`. Non-integer/`bool`
  roots raise `TypeError` locally; out-of-range integer roots enter the
  collective and raise `ValueError` on all ranks. Do not add local range checks
  in wrappers (it would diverge from the collective protocol).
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
  overflow is not guaranteed to wrap. See the integer-arithmetic policy in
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
  broadcast. Legacy `.lati` files remain readable.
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

  The logical layout is `idx` x `m` x `v` (no hidden axis is exposed in
  `shape`/`info()`). `from_lat_data` validates non-`LatData` input with
  `TypeError` and dtype/shape/name/size mismatches with `ValueError` before any
  C++ conversion. `SelectedPoints*.ctype` remains the old `ElemType*`; no
  `QType` is added and no Field/Selected registry/template/C++ dispatch is
  changed. In C++ the adapter fills the matching `LatDataT<Element>` container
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
- `q.contract_pion_field` and `q.contract_chvp3_field` return a base `LatData`
  whose dtype is derived from the C++ result: `DataType.ComplexD` when the
  result is complex (the current pion and HVP tables), `DataType.RealD` for a
  real result. The returned metadata is the C++ table layout (`tsep` for the
  pion, `tsep`/`mu` for the HVP).
- `qlat_scripts.v1.gen_data` uses the generic loader (`load_lat_data`) for both
  `.lati` and `.lat` files; old `.lati` files still infer `DataType.Int`.

---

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
- Element-type helpers live in namespace `qlat`: `is_supported_element_by_lat_data<T>()`
  (SFINAE-safe supported predicate) and `element_to_data_type<T>()`
  (tag-to-`DataType` mapping; `static_assert` only for an unsupported `T`) are
  independent constexpr function templates in `data-type.h`.
  The `LatDataT` class-head
  `QLAT_ENABLE_IF(is_supported_element_by_lat_data<T>())` guard and its
  in-class `static_assert`, `from_typed`/`as_typed`, and the unguarded free
  element helpers use `is_supported_element_by_lat_data<T>()`; `from_typed`
  uses `element_to_data_type<T>()` for the dtype. The former public
  `LatDataElementTraits` struct/specializations are removed. `IsLatDataElement<T>` and
  `is_lat_data_element_v<T>` were removed. The old `IsConcreteLatData`,
  `ConcreteLatDataFromElement` and `AlwaysFalse` helpers are removed. Generic
  `IsDataVectorType`/`IsDataValueType`/`IsGetDataType` infrastructure remains,
  but the unused `IsDataVectorType<LatDataT<T>>` specialization was removed;
  `LatDataT<T>` operations use the dedicated `lat-data-func.h` overloads (see
  the header/instantiation bullet below). External
  generic code relying on `is_data_vector_type<LatDataT<T>>()` or
  `is_get_data_type<LatDataT<T>>()` (or generic data-vector SFINAE helpers)
  needs those dedicated overloads; this is a header-level source break, not a
  library ABI change.
- **Headers and explicit instantiation:** the minimal installed
  `qlat-utils/qlat_utils/include/qlat-utils/lat-data.h` includes
  `<qlat-utils/complex.h>`, `<qlat-utils/data-type.h>` and
  `<qlat-utils/type-traits.h>` directly plus the prerequisites needed to
  define `LatData` (`LatDim`/`LatInfo`, `LatDataT`'s definition,
  `LatDataPayload` and `DataType` via `data-type.h`), and forward-declares
  `DataView` and `QFile`; include `data-view.h`/`qar.h` explicitly when using
  `view()`/QFile methods. The installed `lat-data-func.h` includes
  `lat-data.h` and holds the declarations (including `API` declarations for
  the 5 non-template `LatDim` helpers), the 5 open-`VecS`/3 complex-factor
  header templates (not fully six-instantiable), 4 constants, 2 enums, 3
  exception structs and the free collective declarations; the 9 closed helper
  definitions, 5 `LatDataT` member definitions and 3
  `LatData::as_typed`/`from_typed` definitions live in the private
  non-installed `qlat-utils/qlat_utils/lib/lat-data-templates-impl.h` with
  explicit instantiations in `lib/lat-data-templates.cpp` (102 new targeted
  symbols: 54 helper + 30 class-member + 18 `as_typed`/`from_typed`; the
  existing 14 families/84 symbols are unchanged), and the 5 non-template
  `LatDim` helpers (`lat_info_size`, `lat_dim_idx(Long)`, `idx_name`,
  `operator==`, `operator!=`) are `API` definitions in `lib/lat-io.cpp` (5
  strong symbols). The header has 0 `inline ` definitions, 0
  `LatDataT<T, B>::` definitions and 0 `QLAT_ENABLE_IF_ND` occurrences;
  `lat_info_size` and `lat_data_size` keep their `= 0` defaults only in the
  header declarations. The non-installed
  `qlat-utils/qlat_utils/lib/lat-data-internal.h` holds the metadata/shape
  limits, MPI descriptor and `latdata::is_valid_utf8`; there is no
  compatibility shim, so callers include `lat-data-func.h` explicitly.
  Fourteen existing element-helper function-template families are declared with
  `extern template` declarations for the six types (`ComplexD`, `RealD`,
  `ComplexF`, `RealF`, `Long`, `Int`) in `lat-data-func.h` and defined in
  `lib/lat-data-templates.cpp` through the private
  `lat-data-templates-impl.h` (84 unchanged explicit symbols); a second block
  explicitly instantiates the moved definitions for the same six types (102
  new targeted symbols). `LatDataT` uses the direct class-head guard
  `template <typename T, QLAT_ENABLE_IF(is_supported_element_by_lat_data<T>())>`
  (`struct API LatDataT`), adding a second defaulted bool class parameter; its
  in-class `static_assert` is retained, the data/member layout is unchanged,
  and `LatDataT<T>` uses stay unchanged via the default. All 29 element-helper
  templates and 14 split definitions are unguarded plain template functions
  (0 helper guards); the 9 closed helpers (`is_initialized`, `clear`,
  `lat_data_size`, `is_zero`, `get_data`, `set_zero`, `is_matching`, and the
  no-`VecS` `lat_data_get`/`lat_data_get_const`), the 5 `LatDataT` members
  (constructor, `init`, `ndim`, both `data` overloads), and the 3
  `LatData::as_typed`/`from_typed` definitions live in the private
  `lat-data-templates-impl.h`; the 5 member definitions use
  `template <typename T, QLAT_ENABLE_IF_ND(is_supported_element_by_lat_data<T>()) B>`
  with named second parameter `B`, and all 5 `QLAT_ENABLE_IF_ND` uses are in
  the impl (0 in the header). `lat-data-func.h` retains only the 5 open-`VecS`
  templates, the 3 complex-factor operator definitions, 4 constants, 2 enums,
  3 exception structs and declarations. The removed
  `latdata::LatDataElementReturn<T, R>` alias is asserted absent by the static
  guards, so unrelated explicit template calls (for example
  `qnorm<ColorMatrix>`) still fail to match instead of instantiating
  `LatDataT<T>`. The defaulted bool class parameter changes `LatDataT` class
  arity and mangled names — default uses mangle as `LatDataT<T, true>` — so
  this requires a full rebuild; only the default `B=true` specialization is
  explicitly instantiated (`B=false` is an implementation-detail default with
  no current use); function parameter lists, calling conventions, data layout
  and explicit `<T>` calls are preserved, while external code naming the
  removed alias breaks. Earlier template moves and the trait-to-constexpr
  change were already full-rebuild changes.
- **Generic type traits and Sprng guards:** the installed self-contained
  `type-traits.h` (includes `qacc.h` and `<type_traits>`) owns the defaulted
  `QLAT_ENABLE_IF` (`std::enable_if_t<(X), bool> = true`), its no-default
  `QLAT_ENABLE_IF_ND` companion (`std::enable_if_t<(X), bool>`), and
  `qlat::is_same<M, N>()`; `complex.h` includes it for compatibility, and
  direct users include `type-traits.h`. Only `QLAT_ENABLE_IF` and
  `qlat::is_same` moved from `complex.h` (`QLAT_ENABLE_IF_ND` is new); the
  domain traits `is_real`/`is_complex` remain there. `QLAT_ENABLE_IF_ND` is
  used for out-of-line member definitions so the class template's default
  argument is not redeclared: all 5 uses are the five `LatDataT` member
  definitions in the private `lat-data-templates-impl.h` (0 in the header).
  Repository-wide there are 70 `QLAT_ENABLE_IF` uses (67 existing + 1
  `LatDataT` class head + 2 `SprngSha256` guards), 5 `QLAT_ENABLE_IF_ND`
  uses, 0 direct `std::enable_if_t` function guards and 0 helper guards.
  The `SprngSha256` constructor and `seed` remain template-head
  `QLAT_ENABLE_IF` guards: the constructor's `qlat::is_same` condition is
  double-parenthesized because the macro takes one argument, and `seed` uses
  `QLAT_ENABLE_IF(std::is_class<Sseq>::value)` with a `void` return. Their
  template parameter lists/mangled names change if instantiated (full
  rebuild). `qlat::is_same` is preserved from the prior migration; 13 direct
  `std::is_same_v` uses remain intentional exceptions (there is no
  `qlat::is_same_v`; the sole direct `std::is_same` is the wrapper in
  `type-traits.h`).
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
  request throws `LatDataRuntimeError` with
  `LatDataErrorKind::WrongElementKind`. There is no `LatDataTypedView`. The
  former `dtype()` accessor is removed (read `ld.dtype`; the Python
  `LatData.dtype` property remains).
- The handle exposes `is_scalar()`, `is_empty()`, `is_complex()`,
  logical-only `info()`, `view()`/`view() const`, and `set_info_in_place(const
  LatInfo&)`. The public metadata has no hidden `re-im` dimension.
- **DataView (C++ public-field struct):** `LatData::view()` returns a
  `DataView` declared in `qlat-utils/qlat_utils/include/qlat-utils/data-view.h`
  (a separate public header; `lat-data.h` only forward-declares `DataView`).
  `DataView` is a `struct API DataView` with seven
  public fields: `DataType dtype`, `const void* data`, `void* data_mut`,
  `std::size_t element_count`, `std::size_t itemsize`,
  `std::vector<Long> shape` and `std::vector<Long> strides`. It is a
  non-template, runtime-typed, non-owning view of raw data (shape in elements,
  strides in bytes) with no `LatInfo`, names or ownership. All accessors and
  all seven mutators/kernels are removed: read the fields directly, and there
  is no zero/add/sub/negate/scalar-multiply method on `DataView`; Python
  arithmetic uses writable NumPy views. `data` is the const pointer and
  `data_mut` is the const-only marker: it is null for `LatData::view() const`
  and for a default-constructed view, and non-null for a mutable view. The
  default constructor has `dtype == DataType.ComplexD`, null pointers,
  `element_count == 0`, `itemsize == 0` and empty `shape`/`strides`. The
  validating constructors derive `itemsize`/`element_count`/`strides` and
  throw `std::invalid_argument` for an invalid dtype, `shape.size() > 32`, a
  negative or oversized dimension (greater than `2^31 - 1`), or shape-product
  overflow; a legal huge-empty shape is accepted. A null data pointer is
  allowed; direct writes to the public fields bypass validation, so treat the
  fields as read-only after construction. The owner `LatData` must outlive the
  view and must not be structurally replaced while the view is used (C++ has
  no lifetime guard; the Python buffer protocol keeps its own guard).
  `LatData::view()` of empty data has null pointers and retains the zero
  dimension, while a direct-constructed empty view retains the pointer
  supplied to its constructor and keeps non-negative strides. (Pass a typed
  pointer when constructing a raw view with a null data pointer, since an
  untyped `nullptr` is ambiguous between the const and mutable pointer
  overloads.)
- **Raw-byte `get_data`:** `Vector<Char> get_data(const DataView& view)` is
  declared in `qlat-utils/qlat_utils/include/qlat-utils/utils.h` (which
  includes `data-view.h`) and defined out-of-line in
  `qlat-utils/qlat_utils/lib/utils.cpp` next to `get_data(const std::string&)`.
  It is found through `utils.h` or headers that include it; `data-view.h`
  remains standalone and has no `get_data`.
  It returns a flat non-owning `Vector<Char>` over the raw bytes, mirroring
  `get_data(const std::string&)`, and reads `view.data` (`data_mut` remains
  directly available). It is a non-template raw-byte overload with no
  element-type parameter and no Cython/Python API. It validates the
  `DataType`; `element_count == 0` returns an empty `Vector<Char>` after
  dtype validation; non-empty views validate `itemsize`, require a non-null
  `data` pointer, and reject a byte count that does not fit `Long`; invalid
  metadata throws `std::invalid_argument`, consistent with the `DataView`
  constructors.
- **Struct style and field renames:** all qlat C++ record types are plain
  `struct`s with public members and no redundant `public:` (or member
  `private:`/`protected:`) labels. Member order is: support declarations
  required by a non-static data field, then the data members in their original
  order, remaining nested types/enums/aliases/static constants/`static_assert`s,
  constructors/destructor, methods, and friends. Dependency exceptions keep
  required declarations before their data field (for example static
  constants/aliases/nested types before a field) and keep `QFileBase`'s
  virtual destructor in its ABI-required position; non-static data-member
  order is unchanged. `LatData` uses fields `data`/`dtype`, the exception
  structs use `kind`/`status`, and `MSCGOptionalBool` uses `set`/`value`; the
  old `dtype()`/`kind()`/`status()` accessors and trailing-underscore field
  names are removed. Cython `cdef class`/`cdef cppclass` syntax is unchanged.
- **C++ `LatDataT<T>` arithmetic/set_zero:** free arithmetic on `LatDataT<T>`
  and `set_zero(LatDataT<T>&)` are declared in `lat-data-func.h` and defined
  in the private `lib/lat-data-templates-impl.h` (explicitly instantiated);
  they are independent of `DataView`. The generic C++ `set_zero` does not
  accept `DataView`.
- **Canonical payload helpers:** `encode_payload(const LatData&)` and
  `from_payload(const LatInfo&, DataType, const std::string&)` convert between a
  C++ `LatData` handle and the canonical little-endian element-byte image
  (complex elements are `(real, imag)` component pairs); they never carry a
  hidden `re-im` dimension or type tag. Pickle v1, MPI wire payloads and NumPy
  buffers use this canonical element-byte representation; protocol versions and
  golden bytes are unchanged.
- Serialization and collectives: `save(path)` (node-0 only, no-op elsewhere),
  `save_node(path)` (local), `save_str()`, collective `load(path)`, local
  `load_node(path)`/`load_str`/`load(QFile&)`, and the free functions
  `bcast(LatData&, Int)`, `glb_sum_in_place(LatData&)` and
  `glb_sum(const LatData&)` declared in `lat-data-func.h` and defined in
  `lib/lat-data-mpi.cpp`. The Python
  `LatData.bcast`/`glb_sum_in_place`/`glb_sum` methods remain wrappers. Node
  helpers `lat_data_save_info(path, const LatData&)` and
  `lat_data_load_sync_node(...)` use the handle.
- **C++17 baseline:** the headers use `std::variant`/`std::visit` and require
  C++17 (`cpp_std=c++17`); C++14/tagged-union copies are not supported.

### Changed/removed C++ surface

- The six concrete containers and `LatDataTypedView` are removed; replace
  `LatDataX` with `LatDataT<X>` and use direct references from `as_typed<T>()`.
- **No hidden-axis helpers:** `LatDataT<T>::is_complex()`/hidden-aware
  `ndim()`, `is_lat_info_complex`, `lat_dim_re_im`, `lat_data_cget`/
  `lat_data_cget_const`, the dual-mode `show_real`/`show_complex` display, and
  the public physical-metadata encode/decode helpers are removed from the
  general API. The legacy `.lat` codec keeps private `re-im` translation only;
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
  not guaranteed there either. Cast/`astype` conversion, payload byte layout,
  shape/stride guards and exact `qnorm()` are unchanged.
- **Enums/state:** the four-way `ElementKind` is replaced by the six-way
  `DataType` enum in its LatData-independent, self-contained `data-type.h`
  header (includes `complex.h` for tag visibility and `type-traits.h` for
  `qlat::is_same`; defines
  `is_supported_element_by_lat_data<T>()`/`element_to_data_type<T>()`)
  (`enum class DataType : std::uint32_t`, with `ComplexD=1, RealD=2,
  ComplexF=3, RealF=4, Long=5, Int=6`); the old enum member names are removed.
  `LatDataState` is removed (no unshaped state). Helpers `is_valid_dtype`,
  `dtype_is_complex`, `dtype_is_integer`, `dtype_name` and `dtype_from_name`
  operate on `DataType`; `dtype_name` returns member names and
  `dtype_from_name` accepts member names only (canonical NumPy strings are
  rejected); C++ diagnostics that name a dtype emit the same member names.
- **Cython declarations:** the `qlat_utils` Cython `LatData` class wraps the
  C++ handle and declares only `latdata_lat_data_from_any` as a helper; the old
  concrete classes, typed `.xx` fields, `latdata_as_lat_data_*`,
  `latdata_lat_data_*_ptr` and `latdata_any_from_lat_data_*` helper families are
  gone. External Cython code should use the `LatData` handle methods and C++
  `DataView`/`as_typed<T>()` through Cython declarations it controls; qlat's
  in-tree Cython modules are migrated with the source batch. The C++ definition
  move adds no `.pxd` change (Cython has no `LatDataT` cppclass declaration);
  Cython modules keep calling the same library symbols.

### C++ migration map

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
| `ld.dtype()` / exception `kind()`/`status()` | public fields `ld.dtype`, `e.kind`, `e.status` (Python `LatData.dtype` remains a property) |
| `LatData(RawTag{}, std::move(payload), dtype)` | `LatData(std::move(payload), dtype)` (public non-explicit validated constructor) |
| `ld.bcast(root)` / `ld.glb_sum_in_place()` / `ld.glb_sum()` | free functions `bcast(ld, root)` / `glb_sum_in_place(ld)` / `glb_sum(ld)` from `lat-data-func.h` |
| including only `lat-data.h` for helpers/collectives | include `lat-data-func.h` explicitly (it includes `lat-data.h`; no shim) |
| `latdata::IsConcreteLatData<T>` / `ConcreteLatDataFromElement<E>::type` | `qlat::is_supported_element_by_lat_data<T>()` / `LatDataT<E>` |
| `LatDataElementTraits<T>::value` / `::dtype` | `qlat::is_supported_element_by_lat_data<T>()` / `qlat::element_to_data_type<T>()` |
| `latdata::int32_wrap_*` / `int64_wrap_*` helpers | removed; use ordinary C++ `Int`/`Long` operators (overflow is not wrapped or guaranteed) |
| `LatDataType::Complex128`/`Float64`/... | `DataType::ComplexD`/`RealD`/`ComplexF`/`RealF`/`Long`/`Int` |
| old typed save/load (`LatDataT<T>::save/load`, typed `lat_data_*` helpers) | C++ `LatData` handle `save`/`save_node`/`save_str`/`load`/`load_node`/`load_str` and node helpers |
| old raw pointers to a concrete container | `DataView` (`ld.view()`) public fields for runtime-typed inspection (no accessors/mutators), or `as_typed<T>()` for a statically known element |
| old `DataView` accessors/mutators | public fields `dtype`/`data`/`data_mut`/`element_count`/`itemsize`/`shape`/`strides`; for arithmetic use writable NumPy views in Python (no C++ `DataView` mutator kernels) |
| `is_shaped()`/unshaped checks | `is_scalar()`/`is_empty()` or logical `info()`; roots/receivers may have any shape |

Previous-release type-specific qlat readers can still read new legacy files when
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
  `examples-cpp/latio/main.cpp` (plus one aligned internal cast label) and the
  one comment in `examples-cpp/__load-select-data__/data-load-base.h` to
  `DataType` member names; no `examples-cpp` reference log changed by that
  pass (the `latio` log was unchanged at that point). Python examples use
  `DataType` values for
  `LatData` dtype arguments; NumPy array constructors and NumPy `.dtype`
  displays keep canonical NumPy dtype names. The three Python example source
  files `docs-lat_data.py`, `lat-data-mpi-collectives.py` and
  `lat-data-typed-workflow.py` switched their LatData dtype labels/comments to
  member names, with the matching label-only updates in their three
  `.log.json` references; no `.log` reference file changed by that pass.
- The default-C++ integer-arithmetic cleanup removed the eight
  `int32_wrap_*`/`int64_wrap_*` probes and the two MPI integer-overflow probes
  from `examples-cpp/latio/main.cpp`, renamed the probe to
  `probe_qnorm_cast_payload`, and changed the aggregate CHECK text to
  `CHECK: qnorm, cast and payload helpers: ok=True`.
  `examples-cpp/latio/log` line 25 changed accordingly; the reference log
  remains 34 CHECK lines and no other line changed. No `.log.json` changed.
- CLI `lat-io-glimpse` and `lat-io-diff` use the generic loader and all six
  `DataType` dtypes; `lat-io-diff` fails cleanly when the inferred dtypes
  differ: it exits with status 1, writes nothing to stdout, and prints the
  `DataType` member names in a single stderr line,
  `lat-io-diff: inferred dtypes differ: '<file1>' is ComplexD, '<file2>' is RealD; convert one file explicitly with astype(dtype) before comparing`
  (`<file1>`/`<file2>` are the filenames; the labels are member names such as
  `ComplexD`/`RealD`, not NumPy dtype names). There is no implicit conversion; the
  dtype-mismatch path is covered by `qlat-utils/tests/test_cli.py`.
  `pickle-glimpse` still inspects only the versioned dictionary state (old
  pickles, including canonical-NumPy-string v1 states, are rejected).
- The DataView/arithmetic cleanup migrated the Python examples
  `docs-lat_data.py`, `lat-data-typed-workflow.py`, `lat-io-test1.py` and
  `lat-io-test2.py` to writable `np.asarray(ld)` views for zero/add/subtract/
  scalar-multiply/negate; all four pass with no `.log` or `.log.json`
  reference changes. `lat-io-diff` now computes its difference from a copy
  plus a writable view subtraction and checks `ld1.is_match(ld2)` explicitly,
  emitting a `lat-io-diff: metadata does not match: ... labels are ignored`
  diagnostic on metadata mismatch; matching/different values keep the 3-line
  output and exit semantics.
- The C++ public headers are now the minimal
  `qlat-utils/qlat_utils/include/qlat-utils/lat-data.h` plus the installed
  `lat-data-func.h` (renamed/split from the legacy `lat-io` header path);
  `lat-io.cpp` and the `lat-io-*` CLI/example names are unchanged. The
  DataView accessor/mutator and Python arithmetic/set_zero removal also
  removed the `qlat_utils.data` wrapper class and its five `TestDataWrapper`
  tests, leaving the module's helper functions and the qlat-utils suite at
  673 tests / 2893 subtests (the 2893 includes the static-guard scan of the
  two new `lat-data-templates` implementation files and the
  type-traits/class-head/declaration-location static guards; +36 subtests
  from the new moved-location guards, 673 tests unchanged).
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
6. Re-check `.lat` I/O: old files stay readable; old pickles must be regenerated.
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
   `is_supported_element_by_lat_data<T>()`, replace `LatDataElementTraits<T>::value`/
   `::dtype` with `is_supported_element_by_lat_data<T>()`/`element_to_data_type<T>()`,
   and use the dedicated `LatDataT`
   overloads instead of the removed `IsDataVectorType<LatDataT<T>>`
   specialization. Use ordinary C++ `Int`/`Long` operators rather than the
   removed `int32_wrap_*`/`int64_wrap_*` helpers; overflow is not wrapped or
   guaranteed. `LatDataT<T>` free arithmetic and `set_zero` remain; `DataView`
   has only public fields (no accessors/mutators/kernels), and generic C++
   `set_zero` does not accept `DataView`. `LatDataT<T>` free arithmetic and
   `set_zero` are declared in `lat-data-func.h` and defined in the library.
   Include `type-traits.h` directly when using `QLAT_ENABLE_IF`,
   `QLAT_ENABLE_IF_ND` or `qlat::is_same` (`complex.h` includes it for
   compatibility; only `QLAT_ENABLE_IF` and `qlat::is_same` moved from
   `complex.h`, and `QLAT_ENABLE_IF_ND` is the new no-default companion).
   `LatDataT` is guarded at its class head with
   `QLAT_ENABLE_IF(is_supported_element_by_lat_data<T>())` (second defaulted
   bool class parameter; in-class `static_assert` retained; layout unchanged);
   the 29 element helpers and 14 split helpers are unguarded plain templates
   (0 helper guards); the 9 closed helper, 5 `LatDataT` member and 3
   `LatData::as_typed`/`from_typed` definitions live in the private
   `lib/lat-data-templates-impl.h` with explicit instantiations in
   `lib/lat-data-templates.cpp` (102 new targeted symbols; existing 14
   families/84 symbols unchanged), and the 5 non-template `LatDim` helpers are
   `API` definitions in `lib/lat-io.cpp`. `lat-data-func.h` keeps only the 5
   open-`VecS`/3 complex-factor templates, 4 constants, 2 enums, 3 exception
   structs and declarations (0 `inline ` definitions, 0 member definitions, 0
   `QLAT_ENABLE_IF_ND`); `lat_info_size` and `lat_data_size` keep their `= 0`
   defaults only in the header. This changes `LatDataT` class arity/mangled
   names (default uses mangle as `LatDataT<T, true>`) and requires a full
   rebuild.
10. Keep C++ `LatData` handles alive while using `DataView`, treat the public
    fields as read-only after construction, and keep `DataView` pointer
    construction explicit (`const void*`/`void*`). For raw bytes, include
    `qlat-utils/utils.h` and call `get_data(const DataView&)`
    (`Vector<Char>`); `data-view.h` alone has no `get_data`.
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
