qlat
====

The main lattice-QCD library: geometry, gauge and fermion fields, HMC,
propagators and contractions (``qlat/auto_contractor/``), topology, Wilson
flow, lattice I/O and the job scripts.  It is a packaged C++17 / Cython /
Python package built on ``qlat_utils`` and imported as ``qlat`` (usually
``import qlat as q``); its runtime dependencies are ``qlat-utils``, ``sympy``
and ``mpi4py``.  With nix it is the ``qlat`` attribute of
``nixpkgs/q-pkgs.nix`` — part of the ``qlat-jhub-env`` and ``qlat-tests``
package sets, so it is present in the ``./result-py-local`` environment — and
in the ``./scripts`` flow it is installed by ``./scripts/qlat.sh``.

.. toctree::
   :maxdepth: 1

   qlat/qlat_geometry.md

   qlat/qlat_field_base.md

   qlat/qlat_field_indexing.md

   qlat/qlat_field_types.md

   qlat/qlat_mpi.md

   qlat/qlat_wilson_flow.md

   qlat/qlat_utils_io.md

   qlat/qlat_smear.md

   qlat/qlat_topology.md

   qlat/qlat_muon_line.md

   qlat/qlat_propagator.md

   qlat/qlat_qcd.md

   qlat/qlat_hlbl_contract.md

   qlat/qlat_field_selection.md

   qlat/qlat_fields_io.md

   qlat/qlat_gauge_action.md

   qlat/qlat_gauge_fixing.md

   qlat/qlat_hmc.md
   qlat/qlat_cgfhmc.md

   qlat/qlat_field_utils.md

   qlat/qlat_selected_field_types.md

   qlat/qlat_selected_points_types.md

   qlat/qlat_smear_prop.md

   qlat/qlat_mat_mpi.md

   qlat/qlat_qm_action.md

   qlat/qlat_scalar_action.md

   qlat/qlat_psel_split.md

   qlat/qlat_mpi_utils.md

   qlat/qlat_inverter.md

   qlat/qlat_field_type_dict.md

   qlat/qlat_hmc_stats.md

   qlat/qlat_fthmc.md

   qlat/qlat_fermion_action.md

   qlat/qlat_field_analysis.md

   qlat/qlat_cli.md

   qlat/qlat_contract_hvp.md

   qlat/qlat_field_double.md

   qlat/qlat_vector_utils.md

   qlat/qlat_contract_pion.md

   qlat/qlat_contract_field.md

   qlat/qlat_instanton_map.md

   qlat/qlat_flow_scale.md

   qlat/qlat_tempita.md

   qlat/qlat_c.md

.. automodule:: qlat
   :members:

.. autosummary::
   :toctree: generated

   Geometry

   FieldSelection
   PointsSelection

   FieldBase
   Field

   SelectedFieldBase
   SelectedField

   SelectedPointsBase
   SelectedPoints

Utilities
---------

.. autosummary::
   :toctree: generated

   merge_fields_ms
   mk_merged_fields_ms

   get_mpi_chunk

   gf_plaq_field
   gf_plaq_flow_force

Self-Checks
-----------

The tests are a standard-library ``unittest`` suite in ``qlat/tests/`` — **8
test modules, 197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11);
``test_lat_data.py`` has 66 tests (including the 4 ``TestCoordinateContainers``
tests, the 2 ``TestGenericFieldCythonGuards`` tests,
``TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem``,
and the new ``TestGlbSumLatData.test_glb_sum_method_preserves_source`` source-preservation test),
``test_constvector_contract.py`` has 5 ``ConstVector``/``get_data_const``
contract tests, ``test_memtype_both_contract.py`` has 6 ``MemType::Both`` static
guard tests (including the task-242 no-Both-probe/sync-helper guard, the
task-262 Cython/PXD ``p_acc`` guard, and the
``test_api_functions_with_static_state_are_out_of_line`` guard), and
``test_geometry_cow.py`` has 11 Geometry copy-on-write tests (8 static/Cython/
example guards including ``test_no_field_selected_view_apis``, a C++ contract
compile/run harness, a Python ``swap_sp_cast`` return/immutability check, and
``test_copy_without_data_allocates_fresh_metadata_preserving_objects``); all
static guard tests pass against the headers. Current evidence for the CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both and `IsBasicFieldType<uint8_t>` removal pass is the compressed-eigen Char build: the final default build (`tmp/task-uint8-default5.log`, exit 0, 11 builds, docs derivation included) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.58 s and links result `/nix/store/ibyfnjjlqgnb6spzy3p7537gld68zgqs-qlat-jhub-env`; qlat-utils is cached there from the passing `tmp/task-uint8-default3.log` check **694 passed, 3083 subtests** in 9.41 s, and the direct final-env run (`tmp/task-uint8-qlat-utils-final.log`) reports **694 passed** in 8.86 s (no subtest count in the direct environment). The `IsBasicFieldType<uint8_t>` compatibility specialization is removed and `IsBasicDataType<uint8_t>` is retained for raw bytes; `CompressedEigenSystemData` now derives from `FieldT<Char>`, with the four compressed-eigen byte I/O boundaries in `commpressed-eigen-io.cpp` using `Vector<Char>`/`ConstVector<Char>` and `uint8_t` views. The updated guards assert `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`; `test_lat_data_compat.py` data-type header compatibility counts are now 9 `value=true` and 5 `is_complex=false` (10->9, 6->5) with `assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)`, and `test_lat_data.py` updates its `is_complex=false` count 6->5 plus the same assertNotIn (no new tests/examples; test counts are unchanged). The targeted `CompressedEigenSystemData` probe compiles and runs clean (`tmp/task-uint8-compressed-probe-compile-final.log`, `tmp/task-uint8-compressed-probe-run-final.log`, CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`), exercising init, `get_elem` byte alias, all four adapted boundaries and the trait checks. No CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the source state's final lint and diff checks are clean (`tmp/task-uint8-lint-final.log`: `No changes needed.`; `tmp/task-uint8-diffcheck-final.log`); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. Test details: qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new test) and qlat-utils remains **694 tests / 3083 subtests** (22 modules). The uint8_t-removal guards in `test_data_view_error_taxonomy.cpp` (new static_assert) and `test_lat_data_compat.py`/`test_lat_data.py` (header `value=true` 10->9, `is_complex=false` 6->5, and `assertNotIn` for the removed field trait; `test_lat_data.py` also has lint normalization only) pass; existing test details: qlat-utils `TestExtendedDataTypeClass` (2 tests: `test_extended_members_and_derived_metadata`, `test_extended_aliases_and_latdata_rejection`); qlat `test_ref_parity.py` has 46 tests including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` (2 subtests for spatial/time smearing); `TestCoordinateContainers` (4 tests: `test_elemtype_metadata_and_type_classes`, `test_generic_dtype_forms_and_removed_factory_names`, `test_coordinate_field_buffers_copy_and_assign`, `test_coordinate_selected_field_and_points_buffers`), `TestGenericFieldCythonGuards` (2 tests: `test_no_templated_cython_field_declarations`, `test_field_handles_are_generic_non_template_classes`), `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py`'s `test_copy_without_data_allocates_fresh_metadata_preserving_objects` and C++ `test_geometry_box_both_lifecycle` harness, and `TestGlbSumLatData.test_glb_sum_method_preserves_source` (all six dtypes, 1 and 2 ranks) with the extended `test_glb_sum_copy_all_dtypes_and_shapes` source-preservation assertion after `q.glb_sum` dispatch. The C++ `examples-cpp/lat-data` probe continues to verify shared copy construction and independent deep assignment. Previous evidence is historical: the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `tmp/task202f-smear-fix-cuda1.log`, `tmp/task202f-smear-fix-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes (`tmp/task202f-smear-fixed-default.log`, `-cuda.log`, `-cudasupport.log`, checkdiff files 0 bytes), 2-rank `prop-smear`/`smear-api` passes (`tmp/task202f-prop-smear-{cuda,cudasupport}.log`, `tmp/task202f-smear-api-{cuda,cudasupport}.log`) and the new `TestSmearParity` pre-fix CUDA/cudasupport failures (`tmp/task202f-newtest-prefix-{cuda,cudasupport}.log`) vs post-fix 1/2-rank passes (`tmp/task202f-newtest-default.log`, `tmp/task202f-newtest-2rank-{default,cuda,cudasupport}.log`); the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with its 2-rank targeted `glb_sum` 11 passed/55 deselected, full 2-rank `test_lat_data.py` 66 passed per rank and 2-rank `docs-lat_data.py`/`lat-data-mpi-collectives.py` passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14 s / 38.02 s, qlat 193+2 skipped/584 in 7.75 s / 22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10
evidence (``tmp/build-current10.log``: 192 passed, 2 skipped, 584 subtests in
7.72 s) and large FieldT/type-erasure build20 evidence
(``tmp/field-generic-build20.log``: 188 passed, 2 skipped, 572 subtests in 6.97
s; docs derivation failed on stale concrete-class autosummary) are historical. The previous task-262 Memory ownership
refactor and non-plain vector fix qlat Nix install check reported **184 passed,
2 skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport),
with direct one-rank suite **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s
cudasupport; no subtest count in that direct environment); the last two-rank
run reported **32 passed per rank** (0.35/0.34 s). The previous task-262
external-memory and remaining view-API cleanup Nix checks reported **184
passed, 2 skipped, 564 subtests** (7.16 s default, 21.99 s CUDA, 21.94 s
cudasupport) and its direct one-rank suite **186 passed, 564 subtests** (7.84 s
default, 7.87 s CUDA, 7.88 s cudasupport).

The previous task-262 API/static audit and
MemoryView/view/geometry cleanup Nix checks reported 183 passed, 2 skipped, 564
subtests (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport), its direct
one-rank suite 185 passed (7.88/20.19/20.75 s), and its gate 404.3 s (all 14
builds). The earlier task-262 memory-device Nix checks were 182 passed, 2
skipped, 564 subtests (7.07 s default, 21.76 s CUDA, 21.80 s cudasupport), its
direct suite 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA, 22.70 s
cudasupport), and its earlier two-rank run **184 passed, 566 subtests per
rank** (default 13.31/13.14 s; CUDA 23.89/23.91 s). Historical task-262
inline-policy Nix checks were 182+2 skipped/564 (7.12 s default, 22.67 s CUDA,
22.77 s cudasupport), with its earlier public-surface direct run 184/7.74 s. Task-253 Nix checks were 181+2 skipped/564 (7.59 s default,
25.62 s CUDA); task-250 Nix checks were 181+2 skipped/564 (8.63 s default,
23.05 s CUDA); a task-245 recheck reported 183 passed, 564
subtests (8.00 s default, 22.02 s CUDA) and 181 passed, 2 skipped, 564 subtests
(7.12 s default, 24.59 s CUDA). A task-243 two-rank run before the geometry tests
reported **174 passed per rank** (0 skipped; 4.69 s and 4.67 s; that
environment lacks pytest-subtests, so it reports no subtest counts); the
follow-up did not rerun the two-rank suite; the earlier task-262 memory-device run reported
184 passed, 566 subtests per rank in both builds. The modules cover: 46
numerical parity tests against the pure-NumPy
``qlat_ref`` (``test_ref_parity.py``, including the new
``TestSmearParity.test_prop_smear_standard_constant_field_is_preserved``),
16 interface-parity tests
(``test_ref_interface_parity.py``), 32 MPI tests including 7
``TestMpiAutoError`` tests (``test_mpi.py``), 15 tests of the import guard itself
(``test_path_guard.py``), 66 LatData tests in ``test_lat_data.py`` (exports,
the extended ``DataType`` API, coordinate container buffer/copy tests, generic field Cython guards, ``bcast``/``glb_sum`` collectives (including the new source-preservation test), collective load with
Cython preflight, PointsSelection/SelectedPoints adapters, ``contract_*``
wrappers, and the Cython/C++ static guards, including enum-order,
underlying-type, member-name pickle/string-policy, and the
``TestFieldSelectedGuardContract`` Field/Selected class-head and Geometry
basic-type checks, ``TestCoordinateContainers`` 4 coordinate tests, and ``TestGenericFieldCythonGuards`` 2 tests),
5 ``ConstVector``/``get_data_const`` contract tests
(``test_constvector_contract.py``), 6 ``MemType::Both`` static guard tests in
``test_memtype_both_contract.py`` (3 wrapper/FieldG/``vector_gpu`` rejection
guards plus the task-242 no-Both-probe/sync-helper guard, the task-262
Cython/PXD ``p_acc`` guard, and the new ``test_api_functions_with_static_state_are_out_of_line`` guard), and
11 Geometry COW
tests (``test_geometry_cow.py``, including
``test_copy_without_data_allocates_fresh_metadata_preserving_objects``).
These are the cross-checks that used to live in ``qlat-ref/tests/``; ``qlat``
owns them because it is the package that depends on ``qlat_ref``, now as an
unconditional check-time dependency.  The suite is part of the source tree and
of the sdist but not installed with the package, so it runs against the
**installed** ``qlat``.  It is driven by pytest + pytest-xdist, which ship in
the Nix environments via ``qlat-py-pkgs`` and remain a *test* extra for pip
installs (``pip install -e '.[test]'``, which also installs ``qlat-ref``), never
a runtime dependency::

    cd qlat
    python3 -m pytest             # -n auto --maxprocesses=4 --dist loadfile
    python3 -m pytest -n 0        # sequential, in one interpreter
    python3 -m pytest tests/test_mpi.py -v

The default run is single rank, in process: ``q.begin_with_mpi([[1, 1, 1, 1]])``
matches mpi4py's singleton ``MPI.COMM_WORLD`` of size 1, so no ``mpiexec`` is
needed.  ``--dist loadfile`` keeps every test file on a single worker, which is
a correctness requirement: the MPI-owning module initializes the process-global
qlat geometry in ``setUpModule``, so all of a file's tests must share one
interpreter.

``tests/_path_guard.py`` and ``tests/conftest.py`` strip the unbuilt source
root from ``sys.path`` and bind the **installed** ``qlat`` (a checkout has no
generated ``qlat/c.py``).  Because that guard is load-bearing, it has its own
unit-test module, ``tests/test_path_guard.py``: canonical resolution of every
path spelling the runners produce, the unbuilt-source-root predicate, a
per-module re-sweep that does not accumulate entries, and a symlink-aware
purge.

For a multi-node run xdist must not fork workers per rank, so switch it off
with ``-n 0`` (one interpreter per rank under ``mpiexec``)::

    cd qlat
    mpiexec -n 2 --oversubscribe --bind-to none python3 -m pytest -n 0 tests/test_mpi.py

The suite is rank-aware (``q.Geometry`` picks a ``1x1x1xN`` decomposition at
``N`` ranks and the suite derives ``total_site`` from it): the task-243
two-rank run before the geometry tests passed 174 per rank; the earlier
task-262 run reported 184 passed, 566 subtests per rank in both builds.
``tests/test_mpi.py`` branches on
``q.get_num_node()`` instead of skipping, so its 32 tests run at both one and
two ranks.  For a plain pip install without the test extra (no xdist), the
equivalent override is ``-o addopts= -o required_plugins= -p no:cacheprovider``.

Without the test extra the identical suite runs on the standard library::

    cd qlat
    python3 -m unittest discover -s tests -t . -v

or, from the repository root::

    python3 -m unittest discover -s qlat/tests -t qlat -v

For the previous task-262 Memory ownership refactor and non-plain vector fix, the
qlat Nix install checks report **184 passed, 2 skipped, 564 subtests** (7.07 s
default, 21.62 s CUDA, 21.55 s cudasupport), the two skips being the sibling-tree
static guards absent from a qlat-only source build (build logs
``tmp/memown-*-build*.log``). The direct one-rank suite reports **186 passed**
(9.41 s default, 20.36 s CUDA, 20.91 s cudasupport; no subtest count in that
direct environment). The full two-rank suite was not rerun; the last default
two-rank check ran ``tests/test_mpi.py`` only and reported **32 passed per
rank** (0.35/0.34 s). The full ``--group tests`` gate was not rerun for this
refactor (**gate held**); ``lint.py --check`` and ``git diff --check`` were not
rerun for this docs-only pass. The C++ ``dist-io`` and ``selected-field``
examples passed in default, CUDA and cudasupport (exit 0;
``tmp/memown-examples-*``). The previous task-262 external-memory and
remaining view-API cleanup Nix checks reported **184 passed, 2 skipped, 564
subtests** (7.16/21.99/21.94 s), its direct suite **186 passed, 564 subtests**
(7.84/7.87/7.88 s), and its gate **400.9 s** (all 14 builds).

The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks reported 183 passed, 2 skipped, 564 subtests (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport), its direct suite 185 passed (7.88/20.19/20.75 s), and its gate 404.3 s (all 14 builds). The earlier task-262 memory-device Nix checks were 182 passed, 2 skipped, 564 subtests (7.07 s default, 21.76 s CUDA, 21.80 s cudasupport), its direct suite 184 passed, 564 subtests (7.79 s default, 20.57 s CUDA, 22.70 s cudasupport), and its earlier two-rank run reported **184 passed, 566 subtests per rank** in both default and CUDA builds (13.31/13.14 s default, 23.89/23.91 s CUDA). Historical task-262 inline-policy Nix checks were 182+2 skipped/564 (7.12 s default, 22.67 s CUDA, 22.77 s cudasupport) with its earlier public-surface direct run 184/7.74 s.  Task-253
Nix checks were 181+2 skipped/564 (7.59 s default, 25.62 s
CUDA); task-250 Nix checks were 181+2 skipped/564 (8.63 s default, 23.05 s
CUDA); task-245 reported 183 passed, 564 subtests (8.00 s default, 22.02 s
CUDA) and 181 passed, 2 skipped, 564 subtests (7.12 s default, 24.59 s CUDA).
A task-243 two-rank run before the geometry tests reported **174 passed per
rank** (0 skipped; 4.69 s and 4.67 s).  There are no rank-dependent
or ``qlat_ref``-import skips in the direct full-tree runs.
The parity modules import ``qlat_ref``
unconditionally, so a missing package is a collection error rather than a skip.

The nix derivation runs the same suite as an install check with
``pytestCheckHook`` + pytest + pytest-xdist (plus ``mpiCheckPhaseHook``), so a
failing test fails the nix build; the ``-pypi`` variants skip the check because
the released sdists carry no ``tests/``.  In the ``./scripts`` flow,
``./scripts/qlat-tests.sh`` runs the suite in the configured prefix (do not
confuse it with ``./scripts/qlat-test.sh``, which runs a single example).
