# Frozen old-code field I/O fixtures

These files are standalone evidence of the on-disk formats produced by the
pre-redesign qlat code. They must never be regenerated with the new I/O code.

- Old commit: `6c185ae3c8d79294c8f77205e23e750abb388821`
- Old clean environment: `/nix/store/y7div4410rlbwlhxcx8fj1jlqyx4jj31-qlat-jhub-env`
- Full corpus and generator scripts: `tmp/field-io-baseline/`
  (`manifest.json`, `generate_fixtures.py`, C++ selected-field oracle,
  CPS/Grid oracle scripts). The full manifest SHA256 is recorded in
  `manifest.json` here.
- This directory is a representative subset (76 entries, 753 KB of files).
- Every manifest entry records the old API call, the exact new call/options
  (`precision`, `endian`, `new_size_node`, `skip_if_exists`), dtype, geometry,
  multiplicity, selection/points, value recipe, file sizes and SHA256; archive
  snapshots also record entry lists and old `read_as_char` expectations.

Coverage: Field local direct/64/double/float-precision/explicit big/little;
SelectedField local and C++ non-default `new_size_node` single-file variants;
SelectedPoints own path/`to_bytes`; LatData 12 field types; shuffled/QAR
archives (sparse/dense, skip-if-exists, new_size_node, raw Char reads); Field
distributed/QAR `new_size_node` directory; NERSC GaugeField; CPS GaugeTransform;
CPS propagator; Grid float/double propagators.

NERSC gauge format has a wall-clock `ARCHIVE_DATE` header field: byte
comparisons canonicalize only that line and require every other byte identical.
Old `load_gauge_field` unitarizes the 2-row `4D_SU3_GAUGE` fixture, so the old
`load()->save()` output is stored as `gauge_field_nersc_loaded` with its own
canonical hash; old loaded values and both canonical hashes are in the
manifest.

Old code supports only 13 field dtypes for field/selected writes. Coordinate
and CoordinateD have no old I/O baseline: new generic Field/SelectedField I/O
supports them with the existing layout/header/encoding (additive capability, no
dtype tag), verified by qlat-ref round-trip/structural tests. SelectedPoints' own format supports all 15 field dtypes (new user ruling):
Char via new LatData Char support, Coordinate stored as Int and CoordinateD
as RealD with component multiplicity x4 (component order/layout preserved).
Old code accepted only 12; those three are additive and have no old-byte
baseline (new-API roundtrip/representation tests).

Compatibility tests:
`qlat/tests/test_field_io_format.py`, `qlat/tests/test_field_io_cps_grid.py`,
and `qlat-utils/tests/test_io_format_freeze.py` (QAR/LatData frozen evidence).
They read these frozen bytes with the new erased API, require byte-identical
equivalent new writes, check skip/new_size_node/error semantics, and include
static guards that the final tree has no typed/templated I/O implementations.
The tests never use old typed I/O kernels.
