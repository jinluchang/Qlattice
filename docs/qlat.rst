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

   qlat/qlat_c.md

.. automodule:: qlat
   :members:

.. autosummary::
   :toctree: generated

   Geometry

   FieldSelection
   PointsSelection

   Field

   SelectedField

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

The tests are a standard-library ``unittest`` suite in ``qlat/tests/`` — the
final memory-policy build reports **16 test modules, 278 tests / 1071
subtests** (Nix install check **278 passed, 1071 subtests** in both default and
cudasupport environments, 0 skipped/0 xfailed; direct suite **278 passed, 1071
subtests**). The per-module collection is ``test_alias_removal.py`` 1,
``test_constvector_contract.py`` 5, ``test_fft_cpp_contract.py`` 4,
``test_fft_selected_shuffle.py`` 18, ``test_field_io_format.py`` 16,
``test_field_public_api.py`` 4, ``test_geometry_cow.py`` 11,
``test_lat_data.py`` 68, ``test_memory_policy.py`` 6,
``test_mem_type_api.py`` 18, ``test_memtype_both_contract.py`` 6,
``test_mpi.py`` 32, ``test_no_uvm_selection.py`` 12,
``test_path_guard.py`` 15, ``test_ref_interface_parity.py`` 16 and
``test_ref_parity.py`` 46 (sum 278).
``test_lat_data.py`` has 68 tests (including the 4 ``TestCoordinateContainers``
tests, the 2 ``TestGenericFieldCythonGuards`` tests,
``TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem``,
and ``TestGlbSumLatData.test_glb_sum_method_preserves_source``);
``test_constvector_contract.py`` has 5 ``ConstVector``/``get_data_const``
contract tests; ``test_memtype_both_contract.py`` has 6 ``MemType::Both``
static guard tests (including the task-242 no-Both-probe/sync-helper guard, the
task-262 Cython/PXD ``p_acc`` guard, and the
``test_api_functions_with_static_state_are_out_of_line`` guard);
``test_mem_type_api.py`` has 18 tests (the memory-API surface, payload/selection
spellings and data preservation, ``view_count`` sequence/read-only, active-view
guard/same-type no-op, buffer auto-conversion, shared selection-slot pinning,
conversion-only-needed, objects keeping their type,
``test_shared_viewed_selection_metadata_replacement_succeeds``,
``test_unique_viewed_selection_payload_replacement_raises``,
``test_viewed_field_handle_move_raises_catchable`` and three static guards);
``test_memory_policy.py`` has 6 tests (probe compile, fresh-process default
``Cpu``, env-override matrix, both-requested and invalid-name rejection, C++
contract in ``test_memory_policy.cpp``); ``test_no_uvm_selection.py`` has 12
tests (scanner self-checks plus real-tree no-``Uvm`` selections and no
production ``Uvm`` string literal outside ``vector_utils``); and
``test_geometry_cow.py`` has 11 Geometry copy-on-write tests (8 static/Cython/
example guards including ``test_no_field_selected_view_apis``, a C++ contract
compile/run harness, a Python ``swap_sp_cast`` return/immutability check, and
``test_copy_without_data_allocates_fresh_metadata_preserving_objects``); all
static guard tests pass against the headers. Current evidence is the final memory-policy build 7 (2026-12-24, run dir `tmp/integration/runs/20261224-190906`, HEAD `d29cc57434d2f1adc9d77ed660b806efbe89ba95`, source fingerprint `9d3f28cffcee6c0ef9798e978a7f472e1f144141df1fd8928da202cdb825b445`): the default and cudasupport Nix builds pass (exit 0, 351.5 s / 697.7 s), producing `/nix/store/7szx2b6n2kp6jrmlm7ygvhlbyaclzd3n-qlat-jhub-env` and `/nix/store/vcwawx12wh83c1lwgx1k108j0g5n5g24-qlat-jhub-env-cudasupport`; the qlat Nix install check reports **278 passed, 1071 subtests** in both environments (21.26 s default, 38.49 s cudasupport, 0 skipped), the qlat-utils Nix install check is a cached derivation reporting **709 passed, 3357 subtests** (`tmp/integration/runs/20261224-160643/build-*.log`, unchanged since that build), and the direct suites report qlat **278 passed, 1071 subtests** (24.69 s / 46.81 s), qlat-utils **709 passed, 3368 subtests** (11.49 s / 38.24 s), qlat-ref **444 passed, 423 subtests** (40.76 s / 41.15 s) and repo-tests **7 passed, 2 subtests** (9.87 s / 10.85 s), all with 0 skipped/0 xfailed. All 40 example runs pass (20 per environment: 18 examples-py including `cqlat-vec-props`, plus `smear-tests` and `fft-shuffle-tests` in C++; cudasupport `cqlat-vec-props` PASS 3.907 s), and no reference `.log`/`.log.json` was regenerated. The full `--group tests` gate was run for the default environment only (exit 0, 19:30:53 -> 19:35:06, 252.2 s, 11 builds covering examples-py, examples-py-gpt, examples-cpp, examples-cpp-grid, examples-py-cps, repo-tests and qlat-tests; evidence `tmp/integration/gate-tests-build7.log`); cudasupport was verified by its build, direct suites and 20 example runs rather than a full gate. `lint.py --check` flags only five pre-existing lint items (`examples-py-gpt/gpt-qlat-data-gen-demo.py` full-file diff; `qlat/qlat/include/qlat/selected-field.h`, `qlat/qlat/include/qlat/selected-points.h`, `qlat/qlat/lib/qed.cpp`, `qlat/qlat/lib/selected-points.cpp`); all other changed files are clean and `git diff --check` is clean. The tree has 146 changed non-tmp paths (including `AGENTS.md`, 16 `docs/` paths, 15 test files and 16 example paths; 5 untracked non-tmp test files).

Previous evidence for the CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both, `IsBasicFieldType<uint8_t>` removal and template-Cython removal pass was the template-Cython removal build: the final default build (`tmp/task-cython-template-default2.log`, exit 0, 11 builds, result `/nix/store/ckc8jci4j42yjmkg63i20qnmfa0nry96-qlat-jhub-env`) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.57 s; qlat-utils **693 passed, 3078 subtests** in 9.52 s from `tmp/task-cython-template-default1.log` (source/tests unchanged since; default2 reuses the qlat-utils store result). The template-Cython machinery is removed: `qlat/qlat/tempita.py` and `qlat-utils/qlat_utils/tempita.py` are deleted; the former `c.py` template is removed and `qlat/qlat/c.py` is now a plain checked-in loader installed directly by `qlat/qlat/meson.build` in `py_files` (no `custom_target`); there are no `.pyx.in`/`.pxd.in` templates or Tempita references left, and all Cython sources are plain `.pyx`/`.pxd`. The plain `c.py` keeps a load-bearing import order (`.mpi` before `.field_base`; `field_base -> mpi_utils -> mpi -> mpi_utils`) with `# ruff: noqa: I001`: Ruff sorting broke `pythonImportsCheck` in the intermediate build (`tmp/task-cython-template-default1.log`: `ImportError: cannot import name glb_sum`), while the final build's `pythonImportsCheck = ["qlat"]` verifies the import. Tests/guards are updated for plain `.pyx`/`.pxd` suffixes and the `lib/libqlat.so`/`lib/libqlat.dylib` built-tree marker (`_path_guard.py`, `test_path_guard.py`, `__init__.py`, `test_lat_data.py`, `test_memtype_both_contract.py`, qlat-utils `test_memtype_both.py`); `test_lat_data_compat.py` drops the `.pyx.in`/`.pxd.in` absence loop, `test_packaging.py` drops the tempita `BUILD_ONLY_MODULES` exclusion/test, and `examples-py/cqlat-fields.py` points at `c.py`. qlat-utils test count drops from 694 tests/3083 subtests to **693 tests/3078 subtests** (one tempita-only packaging test and template-only subtests removed); qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new tests/examples). Source-state final lint and diff checks are clean (`tmp/task-cython-template-lint-final.log`: `No changes needed.`; `tmp/task-cython-template-diffcheck-final.log`); no CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. The final default build's docs derivation ran before this docs-only template-reference update; the updated pages are docs-only changes. Test details: qlat-utils remains **22 modules, 693 tests / 3078 subtests** (existing `TestExtendedDataTypeClass` 2 tests, the DataView/DataType/LatData static guards, and the uint8_t raw-byte field-trait guard remain) and qlat remains **197 tests** (8 modules: `test_ref_parity.py` 46 including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved`, `TestCoordinateContainers` 4, `TestGenericFieldCythonGuards` 2, `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py` 11, and `TestGlbSumLatData.test_glb_sum_method_preserves_source`); the C++ `examples-cpp/lat-data` probe still verifies shared copy construction and independent deep assignment. Previous evidence is historical: the `IsBasicFieldType<uint8_t>` removal / compressed-eigen Char build (`tmp/task-uint8-default5.log`, exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.58 s; qlat-utils cached from `tmp/task-uint8-default3.log` 694 passed/3083 subtests in 9.41 s; direct final-env `tmp/task-uint8-qlat-utils-final.log` 694 passed in 8.86 s; `CompressedEigenSystemData : FieldT<Char>`; probe `tmp/task-uint8-compressed-probe-run-final.log` CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`; the uint8_t trait/test-guard updates); the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `-cuda1.log`, `-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes, 2-rank `prop-smear`/`smear-api` passes and `TestSmearParity` pre/post-fix runs; the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with 2-rank `glb_sum`/`test_lat_data.py`/docs-lat_data passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14/38.02 s, qlat 193+2 skipped/584 in 7.75/22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10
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
``qlat_ref`` (``test_ref_parity.py``, including
``TestSmearParity.test_prop_smear_standard_constant_field_is_preserved``),
16 interface-parity tests
(``test_ref_interface_parity.py``), 32 MPI tests including 7
``TestMpiAutoError`` tests (``test_mpi.py``), 15 tests of the import guard itself
(``test_path_guard.py``), 68 LatData tests in ``test_lat_data.py`` (exports,
the extended ``DataType`` API, coordinate container buffer/copy tests, generic field Cython guards, ``bcast``/``glb_sum`` collectives (including the source-preservation test), collective load with
Cython preflight, PointsSelection/SelectedPoints adapters, ``contract_*``
wrappers, and the Cython/C++ static guards, including enum-order,
underlying-type, member-name pickle/string-policy, and the
``TestFieldSelectedGuardContract`` Field/Selected class-head and Geometry
basic-type checks, ``TestCoordinateContainers`` 4 coordinate tests, and ``TestGenericFieldCythonGuards`` 2 tests),
5 ``ConstVector``/``get_data_const`` contract tests
(``test_constvector_contract.py``), 6 ``MemType::Both`` static guard tests in
``test_memtype_both_contract.py`` (3 wrapper/FieldG/``vector_gpu`` rejection
guards plus the task-242 no-Both-probe/sync-helper guard, the task-262
Cython/PXD ``p_acc`` guard, and the ``test_api_functions_with_static_state_are_out_of_line`` guard), and
11 Geometry COW
tests (``test_geometry_cow.py``, including
``test_copy_without_data_allocates_fresh_metadata_preserving_objects``); the
remaining modules are ``test_alias_removal.py`` 1,
``test_fft_cpp_contract.py`` 4, ``test_fft_selected_shuffle.py`` 18,
``test_field_io_format.py`` 16, ``test_field_public_api.py`` 4,
``test_mem_type_api.py`` 18, ``test_memory_policy.py`` 6 and
``test_no_uvm_selection.py`` 12 (sum 278 across all 16 modules).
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
built ``qlat/lib/libqlat.so`` or ``libqlat.dylib`` marker; ``qlat/c.py`` is now
plain checked-in source, not generated).  Because that guard is load-bearing, it has its own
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
