# Legacy `.lat` fixture corpus (P1-01 freeze)

Status: **frozen** (2026-12-16, tree `tree-ed4eb57772647237`, HEAD
`eed7c09c1`). This directory is the normative fixture corpus for the legacy
`.lat` format described in r5 §7.1 of
`tmp/latdata-single-class-design.md`. Tests read it source-relative and must
**never regenerate, rewrite, or "update"** any file here. The authoritative
file list, hashes, expected new-loader results, and recorded old-reader results
live in `manifest.json`.

## Contents

| Path | Count | Role |
|---|---:|---|
| `golden/` | 5 | Normative r5 §7.1 byte strings: `D.lat`, `S.lat`, `E.lat`, `R1.lat`, `R2.lat`. Never regenerate. |
| `old-writer/` | 63 | Valid corpus emitted by the pre-change old qlat writer: all four element-kind headers, all six canonical dtypes, scalar/empty/multi-dim empty/regular shapes, labels and no labels, old bare defaults, metadata edge cases, and valid boundary cases. |
| `invalid/` | 31 | Committed negative fixtures: old-writer limitation outputs plus malformed/derived invalid content. All are rejected by the r5 contract with `ValueError`. |
| `manifest.json` | 1 | Normative schema, hashes, writer specs, expected new-reader results, recorded old-reader results, known-answer CRC, derived and synthetic cases. |
| `README.md` | 1 | This provenance and usage note. |

The five golden files match r5 §7.1 exactly:

| File | Bytes | SHA-256 | `data_size` | header `crc32` |
|---|---:|---|---:|---|
| `golden/D.lat` | 116 | `16b33e2a4e1ace6ffcd1506132f58dbea0d133b1873421e98469314b94667269` | 16 | `ECBB4B55` |
| `golden/S.lat` | 85 | `4e50deec5af45254b106e2935ac70e5b548820308fdbd3fdae41ed21679f8be4` | 4 | `2144DF1C` |
| `golden/E.lat` | 85 | `af1243a42f87a1169aed3935d7aad2bad54b604c7ea3936612970e0ea72917f6` | 0 | `00000000` |
| `golden/R1.lat` | 107 | `5b6fe9550ff05a0d714b37512442bbf9a87f51acb1381724a85f10db6c786d17` | 8 | `CF8F9871` |
| `golden/R2.lat` | 131 | `1ea491867e13ae9104da57f34724c04e6650a0a814efe39623a68c2232c5a659` | 16 | `3A41A4C6` |

Known-answer CRC: `CRC32("123456789") = 0xCBF43926` (CRC-32/ISO-HDLC, zlib).
`.lat` stores CRC-32 of the little-endian payload bytes only in the header
field; there is no trailer CRC and `00000000` is the empty-payload value.

## Provenance: pre-change old build

The corpus was generated and checked with the **pre-change old build**, before
any LatData source change, using the old typed classes (`LatData`,
`LatDataRealF`, `LatDataInt`, `LatDataLong`) from the installed
`result-py-local` environment:

- git HEAD during freeze: `eed7c09c185f7edf39bb556764e0c9b6f0670dac`
  (`docs: update test, environment, and LatData documentation`);
- `result-py-local` target:
  `/nix/store/pqn1qmwjgj0r82v3kjzc09zgz22cri9p-qlat-jhub-env`;
- installed `qlat_utils`:
  `/nix/store/495ssznqks4p9kikx92pdg43m8nfaasz-python3-3.14.10-env/lib/python3.14/site-packages/qlat_utils`;
- Python 3.14.10, NumPy 2.5.4.

The old environment is retained as a scratch snapshot under
`tmp/legacy-lat-snapshot/` (resolved copy of the installed `qlat_utils`
package plus `env.json` and a small reader probe); that path is **not
committed** and CI tests must not depend on `tmp/`. The scratch generator and
probe scripts used to produce this corpus live under `tmp/p1-01-work/` and are
likewise not committed. The manifest records the old environment and the
per-file writer specification so the corpus can be audited without `tmp/`.

The five golden files were copied byte-for-byte from
`tmp/legacy-probe/golden/` (never regenerated) and were independently
reproduced byte-for-byte with the pre-change old writer from the r5 object
definitions; the reproduction flags are in `manifest.json`
(`verification.golden_old_writer_reproduction`).

Old-reader results in the manifest are **frozen evidence** from this
pre-change snapshot. The old typed API is removed during P1-06, so CI can
assert the frozen expected new-loader results and golden bytes but cannot rerun
the old reader; the snapshot under `tmp/` is for the later new-writer →
old-reader compatibility cross-check.

## Manifest schema

Paths are relative to this directory. Every entry in `manifest.json["files"]`
has:

- `path`, `category` (`golden`, `old-writer`, or `invalid`), `size`, `sha256`,
  and short `provenance`;
- `data_size` and `crc32_field` for accepted files;
- `writer_spec`: for golden/old-writer, the old class, construction, canonical
  `dtype`, logical `shape`, logical `info`, and flat `values` (plus
  `construction_notes` for edge cases and `bare_old_default`); for invalid
  files, the requested metadata/values or the derivation from golden bytes;
- `expected_new`: `status` `accepted` with `dtype`/`shape`/`info`/`values`, or
  `status` `rejected` with `error: "ValueError"` and a reason. At freeze time
  the new loader did not yet exist; these expectations were derived from r5
  §7.1 with an independent reference parser, not measured against the new
  implementation;
- `expected_old`: the recorded old type-specific reader result (`reader`,
  `load_accepts`, `accepts`, `outcome`, plus dtype/shape/info/values when it
  accepted, or the recorded error/note otherwise).

`info` is a list of **logical** dims `[name, size, [labels...]]` with the
hidden `re-im` dim stripped. `values` are flat row-major logical values:
complex entries are `[real, imag]`, real/int entries are JSON numbers; a scalar
shape `()` has one entry and an empty array has `[]`. Labels may be shorter
than the dim size.

Top-level extras:

- `known_answers`: golden sizes/SHA-256/headers/`data_size`/`crc32` values,
  the four element-kind header strings, and `CRC32("123456789")`;
- `provenance`: the old build, snapshot, plan/r5 contract, and evidence
  handling;
- `verification`: run counts and reproduction flags;
- `old_reader_scope`: declared per-reader dtype scope and `verified_samples`
  from probing all four old readers against one representative valid fixture
  for each canonical dtype;
- `derived_valid_cases`: two valid trailing-bytes cases (append
  `append_hex` to the named golden `base` in memory; bytes after the declared
  payload are ignored and not CRC-covered);
- `synthetic_invalid_cases`: larger/unsafe limit cases generated in tests
  (header > 64 MiB, labels per dim > 1,000,000, total labels > 4,000,000,
  checked dimension-product overflow).

## Old-reader compatibility results (recorded evidence)

Accepted scope of the old type-specific readers:

| Old reader | Element-kind header | Canonical dtypes |
|---|---|---|
| `LatData` | `#!/usr/bin/env lat-io-glimpse` | `float64`, `complex128` |
| `LatDataRealF` | `#!/usr/bin/env lat-io-real-f-glimpse` | `float32`, `complex64` |
| `LatDataInt` | `#!/usr/bin/env lat-io-int-glimpse` | `int32` |
| `LatDataLong` | `#!/usr/bin/env lat-io-long-glimpse` | `int64` |

Results recorded in the manifest:

- All 5 golden files and all 63 `old-writer/` fixtures were accepted by their
  matching old type-specific reader, with the recorded dtype, logical info,
  shape, and values.
- The old-reader scope matrix (all four readers × six canonical-dtype
  representatives) accepts exactly the declared reader for each family.
- All 31 invalid fixtures are rejected by the r5 contract (`ValueError`).

Old readers were **not** uniformly strict, and the manifest records the actual
outcomes rather than assuming old rejection:

- `invalid/empty.lat` (zero bytes): old loader treats it as the old default
  `LatData()` real `float64` scalar and accepts it; r5 explicitly rejects
  empty/headerless files as `ValueError` because dtype is ambiguous.
- Old readers accepted `old-writer-labels-exceed-size`, `old-writer-ndim-exceeds-32`,
  `old-writer-oversized-name`, `old-writer-oversized-label`, and
  `old-writer-size-exceeds-max`; old readers did not enforce the r5
  compatibility limits (labels ≤ `min(size, 1,000,000)`, ndim ≤ 32, 1024-byte
  UTF-8 metadata, dim size ≤ 2^31-1, total labels ≤ 4,000,000, header ≤ 64 MiB).
  New loading rejects them as documented compatibility limits.
- Non-UTF-8 name/label files: old `load_node` accepts the raw bytes, but old
  public accessors raise `UnicodeDecodeError`; the new loader rejects them as
  `ValueError`.
- Ambiguous trailing `re-im` (real, last dim `re-im` labels `x y`): old
  `load_node` accepts, but old public accessors assert via
  `is_lat_info_complex` (`RuntimeError`); the new loader rejects as
  `ValueError`. A new save must also reject a non-complex object whose last
  public dim is named `re-im`.
- Complex Int/Long element-kind headers: the old Python type-specific readers
  reject with `ValueError` after loading (the old raw C++ `LatDataT<Int/Long>::load`
  does not itself check complexness); r5 declares complex Int/Long invalid, and
  the new loader rejects as `ValueError`.
- Malformed headers/metadata, missing or bad `END_HEADER`, bad `data_size`,
  CRC mismatch, and truncated headers/payloads: old readers raise
  `RuntimeError` (`qassert`/`qerr` diagnostics); the new loader rejects as
  `ValueError`.

Old-writer behavior pinned by valid fixtures includes: the four bare old
defaults are real scalar zero (`float64`/`float32`/`int32`/`int64`); complex
scalars carry only the hidden `re-im` dim; old `set_dim_name` replaced a
requested newline in a label with two spaces; old `show` truncated a requested
NUL in metadata to the prefix (`meta-label-newline-sanitized`,
`meta-nul-truncated`); `~` names, UTF-8 metadata, empty names/labels, partial
or duplicate labels, space/tab/backslash/CR inside quoted metadata, non-trailing
user `re-im`, and complex trailing user `re-im` followed by the hidden dim are
all valid. Boundary-valid fixtures pin `ndim == 32`, `1024`-byte name and
label, and max dim size `2^31-1` with a zero second dim.

## Test use

- Resolve files from the test module, e.g.
  `Path(__file__).parent / "data/legacy_lat" / entry["path"]`; never use
  `tmp/` or an installed package path.
- Golden files are both byte-for-byte save expectations and load inputs; do
  not regenerate them. Use `sha256`/`size` from the manifest as assertions.
- Valid `old-writer/` entries must load with the `expected_new` dtype, logical
  shape, info, and values; invalid entries must raise `ValueError`.
- Trailing-bytes cases are built in memory from the golden `base` plus
  `append_hex`; synthetic invalid cases are generated in tests according to
  their `construction` descriptions (commit no large limit files).
- Fixtures are source-relative under `qlat-utils/tests/data/legacy_lat/`; the
  tests directory is not installed by Meson and is included in the sdist under
  the existing tests packaging contract. P1-07's `test_packaging.py` should
  assert that the fixtures are present in the sdist and not installed.

Do not edit this corpus in place. If a future task intentionally needs a new
fixture, add it as a new normally-named file with manifest evidence and update
this README and `manifest.json` in the same change; never mutate an existing
golden or old-writer file.
